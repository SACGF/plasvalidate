"""Polish each barcode's consensus assembly with Medaka.

Takes the reconcile consensus (draft) per barcode and the barcode's reads, and
runs Medaka to correct residual assembly/basecalling errors (especially
homopolymer indels) using the read pileup — the step that delivers final
per-base accuracy.

Uses the ``medaka_consensus`` wrapper (aligns reads with minimap2, runs the
Medaka neural-network consensus). Medaka is a subprocess and must be on PATH:
``conda install -c bioconda medaka``. Matching ``--medaka-model`` to the
basecaller/chemistry gives the best result; omitted, Medaka uses its default.
"""

from __future__ import annotations

import logging
import multiprocessing as mp
import shlex
import shutil
import subprocess
import time
import zlib
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from ..fastq import (FASTQ_SUFFIXES, FastqRecord, even_sample, iter_records, open_text,
                     write_record)
from .assemble import _kill_proc_tree
from .reconcile import _exact_terminal_overlap

# Medaka's --bacteria auto-selects its bacterial methylation model, but only if it can read
# the basecaller metadata from the reads' FASTQ headers. Reads whose headers were stripped
# (many converters do) make it refuse; this is the same model, named explicitly.
_BACTERIAL_MODEL = "r1041_e82_400bps_bacterial_methylation"
# A Medaka SUBSTITUTION is reverted when the reads overwhelmingly say otherwise. Across the
# 384-barcode benchmark Medaka made 6 substitutions: 3 agreed with the read majority, 1 had
# too little depth to judge, and 2 contradicted >=90% of >=20 reads - and those 2 were exactly
# the clones where the published design (and EPI2ME) had the other base. Indel corrections,
# which is where Medaka earns its keep (homopolymers), are never touched.
_GUARD_MIN_AGREEMENT = 0.90
_GUARD_MIN_DEPTH = 20
_BACTERIA_INCOMPATIBLE = "--bacteria was specified but input data was not compatible"
# Medaka's consensus is a per-position pileup call, and a plasmid run carries thousands of
# reads over a few kb (8,856x on a typical benchmark barcode). Everything past a few hundred x
# only makes minimap2 and the feature pass longer; the call itself stops moving well before
# that. Reads are handed to Medaka as an even sample of ~this depth. 0 = every read.
_SAMPLE_SUFFIX = ".medaka_reads.fastq.gz"
# Medaka aligns reads to the draft as a linear sequence, so a read that runs across the
# circle's origin can only align in two pieces. On a plasmid built from a long direct repeat
# (barcode75) the aligner prefers one longer alignment shifted by a whole repeat copy, which
# lands each junction's reads on the other junction and wrecks Medaka's call there. Such reads
# are cut at the origin first, placed on the doubled draft the way refine places them.
_SPLIT_SUFFIX = ".medaka_split.fastq.gz"
_MIN_PIECE = 100            # bp; a shorter piece cannot be placed, so it is dropped
# What reading a reads file can raise: a malformed record (ValueError), a truncated gzip
# (EOFError, which is not an OSError), corrupt compressed data (zlib.error), or I/O (OSError).
_READ_ERRORS = (OSError, ValueError, EOFError, zlib.error)

if TYPE_CHECKING:
    from ..progress import BarcodeProgress

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "polish_summary.tsv"


@dataclass
class PolishResult:
    """Result of polishing one barcode."""

    barcode: str
    output: Path | None
    polished_length: int | None
    # "ok"            = Medaka polished successfully
    # "polish_failed" = Medaka failed but the un-polished draft was delivered (loud WARN in QC)
    # "failed"        = Medaka failed AND there was no draft to fall back to
    # "no_reads"      = no reads to polish with
    status: str = "ok"
    seconds: float = 0.0
    trimmed_overlap: int = 0    # terminal self-overlap bp removed from the output
    note: str = ""              # failure reason (surfaced in QC when status == polish_failed)
    model: str = ""             # the Medaka model/mode used (for the report's provenance)
    reads_sampled: int = 0      # reads handed to Medaka when the depth cap sampled them (0 = all)


def _read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = None
    seq: list[str] = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq)))
                name = line[1:]
                seq = []
            else:
                seq.append(line)
    if name is not None:
        records.append((name, "".join(seq)))
    return records


def _write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i : i + 60] + "\n")


def _tolerant_terminal_overlap(seq: str, cap: int, min_identity: float) -> int:
    """Length of an *imperfect* terminal over-read via alignment, or 0.

    A circular over-read repeats the start at the end, but polishing can leave the
    two copies slightly different, so an exact ``seq[:k] == seq[-k:]`` test misses
    it. Here we align the tail (last *cap* bases) back to the head (first ~2*cap):
    a genuine over-read shows the tail's END mapping to the head's START. This
    specifically detects end-duplicates-start (a wrap-around), which distinct
    internal repeats (e.g. lentiviral LTRs) or an internal segmental duplication
    do not produce — so those are left untouched.
    """
    import mappy

    n = len(seq)
    if cap < 20:
        return 0
    aligner = mappy.Aligner(seq=seq[: 2 * cap], preset="map-ont")
    if not aligner:
        return 0
    tail = seq[n - cap:]
    best = 0
    for hit in aligner.map(tail):
        if hit.strand != 1 or not hit.blen:
            continue
        # tail's suffix (q_en ~ cap) aligns to the head's start (r_st ~ 0)
        if hit.r_st <= 5 and hit.q_en >= cap - 5 and hit.mlen / hit.blen >= min_identity:
            best = max(best, cap - hit.q_st)
    return best


def _trim_self_overlap(seq: str, max_overlap: int = 1000, min_identity: float = 0.9) -> tuple[str, int]:
    """Remove terminal redundancy where the sequence's end repeats its start.

    A circular assembly can linearise with a wrap-around overlap: the first *k*
    bases are duplicated as the last *k* bases. Left in, that redundant fragment
    ships to the client and, if the sequence is later rotated, moves internally
    where it reads as an insertion. We trim the largest terminal overlap up to
    *max_overlap* and return ``(sequence, bp_removed)``.

    Two detectors: an exact ``seq[:k] == seq[-k:]`` scan (k >= 20, shared with
    reconcile), then an alignment-based tolerant pass for larger/imperfect over-reads
    whose two copies differ from polishing. Both target *wrap-around* redundancy only
    (end duplicating start); distinct internal repeats and internal segmental
    duplications (a mis-assembly, better handled by de-concatenation) are left untouched.

    The exact scan must not go below 20 bp: a clean circle shares its first and last
    few bases by chance about a third of the time, and trimming those cut 1-4 real
    bases off the seam (213 of 761 benchmark consensuses; none of the 1-19 bp hits
    was genuine redundancy).
    """
    n = len(seq)
    if max_overlap <= 0 or n < 4:
        return seq, 0
    cap = min(max_overlap, n // 2)
    exact_k = _exact_terminal_overlap(seq, cap)
    # Tolerant terminal over-read (imperfect duplicate copies); ignore tiny hits so
    # a coincidental short alignment is never mistaken for an over-read.
    tol_k = _tolerant_terminal_overlap(seq, cap, min_identity)
    k = max(exact_k, tol_k if tol_k >= 10 else 0)
    if k:
        return seq[: n - k], k
    return seq, 0


# Medaka's work dir keeps the full read alignment (calls_to_draft.bam, ~60 MB for a deep
# barcode) and its probability store. Nothing reads them once the consensus is out, and in
# the portal this sits in tmpfs (RAM) until the whole barcode finishes, twice over when the
# repolish pass runs. Drop the heavy files, keep the small consensus for provenance.
_WORK_HEAVY = ("calls_to_draft.bam", "calls_to_draft.bam.bai", "consensus_probs.hdf")


def _read_base_calls(draft_path: Path) -> dict[int, tuple[float, float]]:
    """{draft position: (depth, agreement)} from refine's full-resolution calls file, which
    sits next to the draft. Empty when the draft didn't come from refine."""
    from .refine import CALLS_SUFFIX

    path = Path(draft_path).with_suffix("")
    path = path.parent / f"{path.name}.{CALLS_SUFFIX}"
    out: dict[int, tuple[float, float]] = {}
    if not path.exists():
        return out
    try:
        with open(path, encoding="utf-8") as fh:
            next(fh, None)
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3 or parts[2] == "":
                    continue
                out[int(parts[0])] = (float(parts[1]), float(parts[2]))
    except (OSError, ValueError):
        return {}
    return out


def _guard_medaka_substitutions(draft: str, polished: str, calls: dict) -> tuple[str, int]:
    """Undo Medaka substitutions the reads contradict.

    Aligns the pre-polish draft to the polished sequence (circular-aware, so a rotation or a
    seam trim doesn't matter) and, at every single-base substitution, restores the draft base
    when the reads behind it were >= _GUARD_MIN_AGREEMENT at >= _GUARD_MIN_DEPTH. Returns
    ``(sequence, n_reverted)``; the sequence is unchanged when nothing qualifies.
    """
    if not calls or not draft or not polished:
        return polished, 0
    import mappy

    aligner = mappy.Aligner(seq=polished + polished, preset="asm5")
    if not aligner:
        return polished, 0
    hit = next((h for h in aligner.map(draft) if h.strand == 1), None)
    if hit is None or hit.mlen < 0.9 * len(draft):
        return polished, 0
    out = list(polished)
    L = len(polished)
    r, q = hit.r_st, hit.q_st          # r: polished (doubled), q: draft
    reverted = 0
    for length, op in hit.cigar:
        if op == 0:                    # M: compare base by base
            for i in range(length):
                dq, dr = draft[q + i], polished[(r + i) % L]
                if dq == dr:
                    continue
                depth, agree = calls.get(q + i, (0.0, 0.0))
                if depth >= _GUARD_MIN_DEPTH and agree >= _GUARD_MIN_AGREEMENT:
                    out[(r + i) % L] = dq
                    reverted += 1
            r += length
            q += length
        elif op == 1:                  # I: the DRAFT has extra bases here (indel, left alone)
            q += length
        elif op in (2, 3):             # D/N: the polished sequence has extra bases
            r += length
    return "".join(out), reverted


def _depth_capped_reads(barcode: str, reads_path: Path, draft_path: Path, out_dir: Path,
                        max_depth: float) -> "tuple[Path, int]":
    """Return the reads to hand Medaka, capped to ``max_depth`` x of the draft.

    Writes an every-k-th-read sample beside the output and returns ``(path, kept)``; when the
    reads are already at or under the cap (or the cap is off, or anything goes wrong reading
    them) it returns the original file and ``0``, so a failure here costs speed, never a
    result. The sample is deleted once Medaka has run.
    """
    if not max_depth or max_depth <= 0:
        return reads_path, 0
    sampled = out_dir / f"{barcode}{_SAMPLE_SUFFIX}"
    try:
        draft_len = sum(len(seq) for _, seq in _read_fasta(draft_path))
        keep, _ = even_sample(reads_path, draft_len, max_depth)
        if keep(1):                       # k == 1: every read is already within the cap
            return reads_path, 0
        kept = 0
        with open_text(sampled, "wt") as fh:
            for i, rec in enumerate(iter_records(reads_path)):
                if keep(i):
                    write_record(fh, rec)
                    kept += 1
    except _READ_ERRORS as exc:
        sampled.unlink(missing_ok=True)   # never leave a partial sample behind
        log.warning("%s: could not sample reads for polishing (%s); using all of them",
                    barcode, exc)
        return reads_path, 0
    if not kept:
        return reads_path, 0
    log.info("%s: polishing on %d reads (~%.0fx cap)", barcode, kept, max_depth)
    return sampled, kept


def _piece_header(header: str, tag: str) -> str:
    """*header* with *tag* appended to the read name, the rest (separator included) kept.

    The name ends at the first whitespace of either kind: Dorado separates its tags with TABs,
    and its ``DS:Z:`` tag contains a space, so splitting at the first space would put the tag
    inside ``DS:Z:`` and leave both pieces of a read with the same name."""
    for i, ch in enumerate(header):
        if ch.isspace():
            return f"{header[:i]}{tag}{header[i:]}"
    return f"{header}{tag}"


def _longest_hit(hits):
    """The placement covering the most of the read (the first of equals), or None: the one a
    read is cut by, as refine places reads."""
    best = None
    for h in hits:
        if best is None or (h.q_en - h.q_st) > (best.q_en - best.q_st):
            best = h
    return best


def _origin_cut(hit, qlen: int, L: int) -> int | None:
    """Index in the read, as sequenced, that *hit* (on the doubled draft) aligns to the
    draft's origin, or None when the alignment does not run across it."""
    if not (hit.r_st < L < hit.r_en):
        return None
    r = hit.r_st
    q = hit.q_st if hit.strand == 1 else qlen - hit.q_en    # walk in reference direction
    for length, op in hit.cigar:
        if op in (0, 7, 8):                                   # M / = / X
            if r + length >= L:
                q += L - r
                break
            r += length
            q += length
        elif op == 1:                                         # I
            q += length
        elif op in (2, 3):                                    # D / N
            if r + length >= L:
                break
            r += length
    return q if hit.strand == 1 else qlen - q


def _split_at_origin(barcode: str, reads_path: Path, draft_path: Path,
                     out_dir: Path) -> "tuple[Path, int]":
    """Cut every read whose placement runs across the draft's origin into its two pieces.

    Returns ``(path, reads_cut)``. Only when at least one read is cut is a new file written
    (removed once Medaka has run); otherwise, or if anything goes wrong, the input path comes
    back with 0, so this can cost a better call at the origin but never a polish. Pieces keep
    the read's strand, qualities and header metadata; names get ``_o1`` / ``_o2``.
    """
    out = out_dir / f"{barcode}{_SPLIT_SUFFIX}"
    try:
        import mappy

        draft = "".join(seq for _, seq in _read_fasta(draft_path)).upper()
        L = len(draft)
        aligner = mappy.Aligner(seq=draft + draft, preset="map-ont") if L else None
        if not aligner:
            return reads_path, 0
        buf = mappy.ThreadBuffer()
        cut_reads = 0
        with open_text(out, "wt") as fh:
            for rec in iter_records(reads_path):
                best = _longest_hit(aligner.map(rec.seq, buf=buf))
                cut = _origin_cut(best, len(rec.seq), L) if best is not None else None
                if cut is None:
                    write_record(fh, rec)
                    continue
                cut_reads += 1
                for tag, lo, hi in (("_o1", 0, cut), ("_o2", cut, len(rec.seq))):
                    if hi - lo >= _MIN_PIECE:
                        write_record(fh, FastqRecord(_piece_header(rec.header, tag),
                                                     rec.seq[lo:hi], rec.plus,
                                                     rec.qual[lo:hi]))
    except (ImportError, *_READ_ERRORS) as exc:
        out.unlink(missing_ok=True)       # never leave a partial file behind
        log.warning("%s: could not cut reads at the origin (%s); polishing without it",
                    barcode, exc)
        return reads_path, 0
    if not cut_reads:
        out.unlink(missing_ok=True)
        return reads_path, 0
    log.info("%s: cut %d reads at the draft's origin for Medaka", barcode, cut_reads)
    return out, cut_reads


def _prune_work_dir(work_dir: Path) -> int:
    freed = 0
    for name in _WORK_HEAVY:
        f = work_dir / name
        try:
            if f.is_file():
                freed += f.stat().st_size
                f.unlink()
        except OSError:
            pass
    for mmi in work_dir.glob("*.mmi"):               # minimap2 index, also regenerable
        try:
            freed += mmi.stat().st_size
            mmi.unlink()
        except OSError:
            pass
    return freed


def _fasta_length(path: Path) -> int:
    total = 0
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                total += len(line.strip())
    return total


def _deliver_unpolished(
    draft_path: Path, out_path: Path, max_overlap: int
) -> tuple[Path, int, int] | None:
    """Write the un-polished draft as the deliverable when Medaka fails.

    Fail-loud fallback (Feature 02): a broken polish must not discard a good assembly
    NOR pass off a zero-length final as success. We still trim the wrap-around seam so
    the delivered draft is clean, and return ``(out_path, length, trimmed_bp)``. Returns
    ``None`` when the draft is unreadable/empty (then there is genuinely nothing to ship
    and the caller marks a hard ``failed``).
    """
    try:
        records = _read_fasta(draft_path)
    except OSError:
        return None
    if not records:
        return None
    trimmed_total = 0
    out_records: list[tuple[str, str]] = []
    for name, seq in records:
        trimmed, cut = _trim_self_overlap(seq, max_overlap)
        trimmed_total += cut
        out_records.append((name, trimmed))
    length = sum(len(seq) for _, seq in out_records)
    if length <= 0:
        return None
    _write_fasta(out_path, out_records)
    return out_path, length, trimmed_total


def _find_reads(reads_dir: Path, barcode: str) -> Path | None:
    for suffix in FASTQ_SUFFIXES:
        candidate = reads_dir / f"{barcode}{suffix}"
        if candidate.exists():
            return candidate
    return None


def _error_line(output: str) -> str:
    lines = [ln.strip() for ln in output.splitlines() if ln.strip()]
    errors = [ln for ln in lines if "error" in ln.lower()]
    if errors:
        return " | ".join(errors[-2:])
    return lines[-1] if lines else "(no output)"


def polish_barcode(
    barcode: str,
    draft_path: Path,
    reads_path: Path | None,
    out_dir: Path,
    *,
    model: str | None = None,
    threads: int = 1,
    medaka_cmd: str = "medaka_consensus",
    max_overlap: int = 200,
    bacteria: bool = False,
    timeout: int = 0,
    max_depth: float = 0.0,
    progress: "BarcodeProgress | None" = None,
) -> PolishResult:
    """Polish one barcode's draft with Medaka.

    On any Medaka failure (non-zero exit, no ``consensus.fasta``, or an *empty*
    consensus) this does NOT return an empty success: it delivers the un-polished draft
    as the final FASTA and marks ``status="polish_failed"`` with the reason (a loud WARN
    in QC), so a broken polish neither discards a good assembly nor ships a zero-length
    result. Only when there is no draft to fall back to is the status a hard ``failed``.
    """
    if progress is not None:
        progress.start(barcode, 0)
    start = time.perf_counter()

    if reads_path is None:
        elapsed = time.perf_counter() - start
        if progress is not None:
            progress.finish()
        log.warning("%s: no reads found for polishing, skipped", barcode)
        return PolishResult(barcode, None, None, "no_reads", elapsed)

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)     # don't depend on the caller having made it
    work_dir = out_dir / barcode
    try:
        (output, polished_length, status, trimmed_overlap, note, polisher,
         reads_sampled) = _polish(barcode, Path(draft_path), Path(reads_path), out_dir, work_dir,
                                  model=model, threads=threads, medaka_cmd=medaka_cmd,
                                  max_overlap=max_overlap, bacteria=bacteria,
                                  timeout=timeout, max_depth=max_depth)
    finally:
        # The reads handed to Medaka are transient (the full reads are still where they were).
        # Their names are fixed, so this clears them on every exit path, including an error
        # part-way through writing one and Medaka not being installed.
        for suffix in (_SAMPLE_SUFFIX, _SPLIT_SUFFIX):
            transient = out_dir / f"{barcode}{suffix}"
            if transient != Path(reads_path):
                transient.unlink(missing_ok=True)
        freed = _prune_work_dir(work_dir)
        if freed:
            log.debug("%s: freed %.0f MB of Medaka working files", barcode, freed / 1024**2)

    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    return PolishResult(barcode, output, polished_length, status, elapsed,
                        trimmed_overlap, note, model=polisher, reads_sampled=reads_sampled)


def _polish(barcode: str, draft_path: Path, reads_path: Path, out_dir: Path, work_dir: Path, *,
            model, threads, medaka_cmd, max_overlap, bacteria, timeout, max_depth):
    """Run Medaka on the prepared reads and deliver the polished (or, on failure, the draft)
    sequence. Returns ``(output, polished_length, status, trimmed_overlap, note, polisher,
    reads_sampled)``; the caller removes the transient read files whatever happens here."""
    medaka_reads, reads_sampled = _depth_capped_reads(
        barcode, reads_path, draft_path, out_dir, max_depth)
    medaka_reads, _ = _split_at_origin(barcode, medaka_reads, draft_path, out_dir)
    cmd = shlex.split(medaka_cmd) + [
        "-i", str(medaka_reads), "-d", str(draft_path),
        "-o", str(work_dir), "-t", str(threads),
    ]
    # --bacteria selects Medaka's bacterial methylation model and overrides -m.
    if bacteria:
        cmd += ["--bacteria"]
        polisher = "bacterial methylation (--bacteria)"
    elif model and model.lower() != "auto":
        cmd += ["-m", model]
        polisher = model
    else:
        polisher = "auto"

    out_path = out_dir / f"{barcode}.fasta"
    output: Path | None = None
    polished_length: int | None = None
    trimmed_overlap = 0
    note = ""
    # Medaka parallelises across contigs/regions, so a single small plasmid barely uses -t; the
    # real lever for a one-contig polish is the ML/BLAS backend's intra-op thread count, set via
    # these env vars. Together with -t (alignment) this lets polish actually use `threads`.
    import os
    env = os.environ.copy()
    if threads and threads > 0:
        for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "TF_NUM_INTRAOP_THREADS"):
            env[var] = str(threads)
    def _start(command):
        try:
            return subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    text=True, env=env)
        except FileNotFoundError as exc:
            raise RuntimeError(
                f"'{shlex.split(medaka_cmd)[0]}' not found on PATH "
                "(conda install -c bioconda medaka, or pass --medaka-cmd)"
            ) from exc

    proc = _start(cmd)

    # Per-polish wall-clock cap, the analogue of Flye's timeout (see assemble._kill_proc_tree).
    # Medaka stays in the caller's process group (no start_new_session) so the portal's external
    # group-kill still reaps it; the timeout instead kills only medaka_consensus's subtree (its
    # minimap2 / inference children) via _kill_proc_tree, which is horse-safe (never the RQ
    # work-horse). A pathological input can wedge Medaka indefinitely; with no cap it blocks the
    # whole batch, like the Flye barcode45 hang. On timeout we treat it as a polish failure, so
    # the fail-loud path (Feature 02) delivers the un-polished draft. timeout<=0 means no cap
    # (the default, unchanged for CLI users).
    try:
        stdout, _ = proc.communicate(timeout=timeout if timeout and timeout > 0 else None)
        returncode = proc.returncode
    except subprocess.TimeoutExpired:
        _kill_proc_tree(proc.pid)          # kill medaka + children, not the work-horse
        try:
            proc.communicate(timeout=30)   # bounded drain; a wedged pipe must not hang us
        except subprocess.TimeoutExpired:
            pass
        returncode = -1
        stdout = f"ERROR: Medaka exceeded the {timeout}s timeout"
        log.warning("%s: Medaka exceeded the %ds timeout; killed and treating as a polish "
                    "failure (the un-polished draft is delivered).", barcode, timeout)

    # Reads with stripped headers carry no basecaller metadata, so --bacteria refuses. Retry
    # naming the same bacterial methylation model explicitly (what Medaka's error asks for)
    # instead of shipping an un-polished draft.
    if returncode != 0 and bacteria and _BACTERIA_INCOMPATIBLE in (stdout or ""):
        log.info("%s: --bacteria rejected these reads (no basecaller metadata in the FASTQ "
                 "headers); retrying with -m %s", barcode, _BACTERIAL_MODEL)
        shutil.rmtree(work_dir, ignore_errors=True)
        retry = [c for c in cmd if c != "--bacteria"] + ["-m", _BACTERIAL_MODEL]
        proc = _start(retry)
        try:
            stdout, _ = proc.communicate(timeout=timeout if timeout and timeout > 0 else None)
            returncode = proc.returncode
        except subprocess.TimeoutExpired:
            _kill_proc_tree(proc.pid)
            try:
                proc.communicate(timeout=30)          # bounded drain, as on the first attempt
            except subprocess.TimeoutExpired:
                pass
            returncode = -1
            stdout = f"ERROR: Medaka exceeded the {timeout}s timeout"
        if returncode == 0:
            polisher = f"bacterial methylation ({_BACTERIAL_MODEL})"

    consensus = work_dir / "consensus.fasta"
    if returncode == 0 and consensus.exists():
        # Trim any terminal self-overlap (wrap-around circular redundancy) before
        # writing the final FASTA, so the deliverable carries no duplicated seam.
        # Undo any substitution Medaka made against overwhelming read evidence (see
        # _guard_medaka_substitutions). Read support comes from refine's per-base calls,
        # written next to the draft; without that file this is a no-op.
        calls = _read_base_calls(draft_path)
        guarded = []
        reverted = 0
        draft_seq = _read_fasta(draft_path)
        draft_seq = draft_seq[0][1] if draft_seq else ""
        for name, seq in _read_fasta(consensus):
            seq, n_rev = _guard_medaka_substitutions(draft_seq, seq, calls)
            reverted += n_rev
            guarded.append((name, seq))
        if reverted:
            log.info("%s: kept the reads' base at %d position(s) Medaka had substituted "
                     "against >=%.0f%% read support", barcode, reverted,
                     _GUARD_MIN_AGREEMENT * 100)
        records = [(name, _trim_self_overlap(seq, max_overlap)) for name, seq in guarded]
        length = sum(len(trimmed) for _, (trimmed, _) in records)
        if length > 0:
            trimmed_overlap = sum(cut for _, (_, cut) in records)
            out_records = [(name, trimmed) for name, (trimmed, _) in records]
            _write_fasta(out_path, out_records)
            if trimmed_overlap:
                log.info("%s: trimmed %d bp terminal self-overlap", barcode, trimmed_overlap)
            output = out_path
            polished_length = length
        else:
            note = "Medaka produced an empty consensus"
    elif returncode != 0:
        note = f"Medaka exit {returncode}: {_error_line(stdout)}"
    else:
        note = "Medaka produced no consensus.fasta"

    status = "ok"
    if output is None:
        # Fail loud, but DELIVER the un-polished draft (labelled) rather than nothing.
        delivered = _deliver_unpolished(draft_path, out_path, max_overlap)
        if delivered is not None:
            output, polished_length, trimmed_overlap = delivered
            status = "polish_failed"
            log.warning("%s: Medaka polish failed (%s); delivering un-polished draft (%d bp)",
                        barcode, note, polished_length)
        else:
            status = "failed"
            log.warning("%s: Medaka polish failed (%s) and no draft to deliver", barcode, note)

    return output, polished_length, status, trimmed_overlap, note, polisher, reads_sampled


def _polish_worker(task) -> PolishResult:
    (barcode, draft_path, reads_path, out_dir, model, threads,
     medaka_cmd, max_overlap, bacteria, timeout, max_depth) = task
    return polish_barcode(
        barcode, draft_path, reads_path, out_dir,
        model=model, threads=threads, medaka_cmd=medaka_cmd,
        max_overlap=max_overlap, bacteria=bacteria, timeout=timeout,
        max_depth=max_depth, progress=None,
    )


def write_summary(path: Path, results: list[PolishResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\tmodel\treads_sampled\n")
        for r in results:
            length = "" if r.polished_length is None else str(r.polished_length)
            note = (r.note or "").replace("\t", " ").replace("\n", " ").replace("\r", " ")
            model = (r.model or "").replace("\t", " ").replace("\n", " ").replace("\r", " ")
            fh.write(f"{r.barcode}\t{length}\t{r.trimmed_overlap}\t{r.status}\t{note}\t{model}"
                     f"\t{r.reads_sampled}\n")


def run(
    drafts_dir: Path,
    reads_dir: Path,
    output_dir: Path,
    *,
    processes: int = 1,
    model: str | None = None,
    threads: int = 1,
    medaka_cmd: str = "medaka_consensus",
    max_overlap: int = 200,
    bacteria: bool = False,
    timeout: int = 0,
    max_depth: float = 0.0,
    progress: "BarcodeProgress | None" = None,
) -> list[PolishResult]:
    """Polish every consensus FASTA in *drafts_dir* using reads from *reads_dir*."""
    drafts_dir = Path(drafts_dir)
    reads_dir = Path(reads_dir)
    output_dir = Path(output_dir)
    processes = max(1, processes)

    output_dir.mkdir(parents=True, exist_ok=True)
    drafts = sorted(drafts_dir.glob("*.fasta"))
    if not drafts:
        # No consensus was reconciled — e.g. nothing assembled, or no alignment survived.
        # That's a genuine FAILURE of the sample, not a pipeline crash: skip polishing so
        # the run completes with "no assembly produced" (a FAIL verdict) instead of raising
        # and erroring the whole job.
        log.warning("no consensus FASTA in %s — assembly failed, nothing to polish", drafts_dir)
        write_summary(output_dir / SUMMARY_FILENAME, [])   # marker so the stage reads 'done'
        return []

    tasks = [
        (draft.stem, draft, _find_reads(reads_dir, draft.stem), output_dir,
         model, threads, medaka_cmd, max_overlap, bacteria, timeout, max_depth)
        for draft in drafts
    ]

    results: list[PolishResult] = []
    if processes == 1:
        for bc, draft, reads, od, mdl, th, mcmd, mov, bact, tmo, mdep in tasks:
            results.append(
                polish_barcode(bc, draft, reads, od, model=mdl, threads=th,
                               medaka_cmd=mcmd, max_overlap=mov, bacteria=bact,
                               timeout=tmo, max_depth=mdep, progress=progress)
            )
    else:
        with mp.Pool(processes=processes) as pool:
            for result in pool.imap_unordered(_polish_worker, tasks):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds)
        results.sort(key=lambda r: r.barcode)

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
