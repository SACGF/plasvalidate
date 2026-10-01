"""Polish each barcode's consensus assembly with Medaka.

Takes the reconcile consensus (draft) per barcode and the barcode's reads, and
runs Medaka to correct residual assembly/basecalling errors (especially
homopolymer indels) using the read pileup — the step that delivers final
per-base accuracy.

Runs the three steps of Medaka's ``medaka_consensus`` wrapper directly (align the reads with
``mini_align``, ``medaka inference``, ``medaka sequence``), with the model check and both
Medaka steps in one Python process, instead of the wrapper's six Python start-ups per polish;
see ``_polish_direct``. A custom
``--medaka-cmd`` still goes through that command. Medaka must be on PATH:
``conda install -c bioconda medaka``. Matching ``--medaka-model`` to the
basecaller/chemistry gives the best result; omitted, Medaka uses its default.
"""

from __future__ import annotations

import itertools
import json
import logging
import multiprocessing as mp
import os
import queue
import shlex
import shutil
import subprocess
import threading
import time
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from ..fastq import (FASTQ_SUFFIXES, ZLIB_ERRORS, FastqRecord, even_sample, gzip_open,
                     iter_records, open_text, write_record)
from .assemble import _kill_proc_tree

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
# (EOFError, which is not an OSError), corrupt compressed data (ZLIB_ERRORS), or I/O (OSError).
_READ_ERRORS = (OSError, ValueError, EOFError, *ZLIB_ERRORS)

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


def transfer_base_calls(src_fasta: Path, dst_fasta: Path) -> int:
    """Carry refine's per-base read calls from *src_fasta* (the draft they were made on) to
    *dst_fasta*, the same molecule rotated and maybe on the other strand, and write them
    beside it, so a Medaka pass over *dst_fasta* is guarded as the first pass was. Returns
    how many positions were carried; 0 (nothing written) when they can't be placed."""
    from .refine import CALLS_SUFFIX

    calls = _read_base_calls(src_fasta)
    src = _read_fasta(src_fasta)
    dst = _read_fasta(dst_fasta)
    if not calls or not src or not dst:
        return 0
    src_seq, dst_seq = src[0][1].upper(), dst[0][1].upper()
    import mappy

    aligner = mappy.Aligner(seq=dst_seq + dst_seq, preset="asm5")
    if not aligner:
        return 0
    hit = max(aligner.map(src_seq), key=lambda h: h.mlen, default=None)
    if hit is None or hit.mlen < 0.9 * len(src_seq):
        return 0
    L, n = len(dst_seq), len(src_seq)
    out: dict[int, tuple[float, float]] = {}
    r = hit.r_st
    q = hit.q_st if hit.strand == 1 else n - hit.q_en     # along the aligned strand
    for length, op in hit.cigar:
        if op == 0:
            for i in range(length):
                s = q + i if hit.strand == 1 else n - 1 - (q + i)
                if s in calls:
                    out[(r + i) % L] = calls[s]
            r += length
            q += length
        elif op == 1:
            q += length
        elif op in (2, 3):
            r += length
    stem = Path(dst_fasta).with_suffix("")
    with open(stem.parent / f"{stem.name}.{CALLS_SUFFIX}", "w", encoding="utf-8") as fh:
        fh.write("pos\tdepth\tagreement\n")
        for pos in sorted(out):
            depth, agree = out[pos]
            fh.write(f"{pos}\t{depth}\t{agree}\n")
    return len(out)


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


class _PassTimeout(Exception):
    """The polish pass ran out of its time budget (``--medaka-timeout``)."""


def _check_deadline(deadline: float | None) -> None:
    if deadline is not None and time.monotonic() >= deadline:
        raise _PassTimeout()


def _time_left(deadline: float | None) -> float | None:
    """Seconds left before *deadline* (None: no budget); raises once it has passed."""
    if deadline is None:
        return None
    left = deadline - time.monotonic()
    if left <= 0:
        raise _PassTimeout()
    return left


def _depth_keep(barcode: str, reads_path: Path, draft_path: Path, max_depth: float):
    """The even-sample test for the depth cap (``keep(i)`` for the i-th read), or None when
    every read goes to Medaka: the cap is off, the reads are already within it, or they could
    not be sized (a failure here costs speed, never a result)."""
    if not max_depth or max_depth <= 0:
        return None
    try:
        draft_len = sum(len(seq) for _, seq in _read_fasta(draft_path))
        keep, _ = even_sample(reads_path, draft_len, max_depth)
    except _READ_ERRORS as exc:
        log.warning("%s: could not sample reads for polishing (%s); using all of them",
                    barcode, exc)
        return None
    return None if keep(1) else keep      # k == 1: every read is already within the cap


def _depth_capped_reads(barcode: str, reads_path: Path, draft_path: Path, out_dir: Path,
                        max_depth: float, *, deadline: float | None = None) -> "tuple[Path, int]":
    """Return the reads to hand Medaka, capped to ``max_depth`` x of the draft.

    Writes an every-k-th-read sample beside the output and returns ``(path, kept)``; when the
    reads are already at or under the cap (or the cap is off, or anything goes wrong reading
    them) it returns the original file and ``0``, so a failure here costs speed, never a
    result. The sample is deleted once Medaka has run. Raises :class:`_PassTimeout` if the
    pass's *deadline* goes by while sampling.
    """
    keep = _depth_keep(barcode, reads_path, draft_path, max_depth)
    if keep is None:
        return reads_path, 0
    sampled = out_dir / f"{barcode}{_SAMPLE_SUFFIX}"
    try:
        kept = 0
        with open_text(sampled, "wt") as fh:
            for i, rec in enumerate(iter_records(reads_path)):
                if not i & 63:
                    _check_deadline(deadline)
                if keep(i):
                    write_record(fh, rec)
                    kept += 1
    except _PassTimeout:
        sampled.unlink(missing_ok=True)
        raise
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


def _origin_splitter(draft_path: Path):
    """A function giving, for one read, None (use it as it is) or its pieces cut at the
    draft's origin; None when reads cannot be placed (the draft is empty). Raises ImportError
    without mappy and a read error for an unreadable draft."""
    import mappy

    draft = "".join(seq for _, seq in _read_fasta(draft_path)).upper()
    L = len(draft)
    aligner = mappy.Aligner(seq=draft + draft, preset="map-ont") if L else None
    if not aligner:
        return None
    buf = mappy.ThreadBuffer()

    def split(rec: FastqRecord):
        best = _longest_hit(aligner.map(rec.seq, buf=buf))
        cut = _origin_cut(best, len(rec.seq), L) if best is not None else None
        if cut is None:
            return None
        return [FastqRecord(_piece_header(rec.header, tag), rec.seq[lo:hi], rec.plus,
                            rec.qual[lo:hi])
                for tag, lo, hi in (("_o1", 0, cut), ("_o2", cut, len(rec.seq)))
                if hi - lo >= _MIN_PIECE]

    return split


def _split_at_origin(barcode: str, reads_path: Path, draft_path: Path,
                     out_dir: Path, *, deadline: float | None = None) -> "tuple[Path, int]":
    """Cut every read whose placement runs across the draft's origin into its two pieces.

    Returns ``(path, reads_cut)``. Only when at least one read is cut is a new file written
    (removed once Medaka has run); otherwise, or if anything goes wrong, the input path comes
    back with 0, so this can cost a better call at the origin but never a polish. Pieces keep
    the read's strand, qualities and header metadata; names get ``_o1`` / ``_o2``. Raises
    :class:`_PassTimeout` if the pass's *deadline* goes by while cutting.
    """
    out = out_dir / f"{barcode}{_SPLIT_SUFFIX}"
    try:
        split = _origin_splitter(draft_path)
        if split is None:
            return reads_path, 0
        cut_reads = 0
        with open_text(out, "wt") as fh:
            for i, rec in enumerate(iter_records(reads_path)):
                if not i & 63:
                    _check_deadline(deadline)
                pieces = split(rec)
                if pieces is None:
                    write_record(fh, rec)
                    continue
                cut_reads += 1
                for piece in pieces:
                    write_record(fh, piece)
    except _PassTimeout:
        out.unlink(missing_ok=True)
        raise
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


class _ReadsUnreadable(Exception):
    """The reads could not be read while streaming them to Medaka."""


def _medaka_records(barcode: str, reads_path: Path, draft_path: Path, max_depth: float,
                    counts: dict, deadline: float | None):
    """The reads Medaka polishes with, as a stream: the same reads, in the same order, that
    :func:`_depth_capped_reads` then :func:`_split_at_origin` would write to disk. Nothing is
    written, so a deep barcode with the depth cap off no longer puts a copy of every read in
    (tmpfs) scratch. ``counts`` receives ``sampled`` (reads kept when the cap sampled them,
    else 0) and ``cut``. Raises :class:`_ReadsUnreadable` or :class:`_PassTimeout`.
    """
    keep = _depth_keep(barcode, reads_path, draft_path, max_depth)
    try:
        split = _origin_splitter(draft_path)
    except (ImportError, *_READ_ERRORS) as exc:
        log.warning("%s: could not cut reads at the origin (%s); polishing without it",
                    barcode, exc)
        split = None
    counts["sampled"] = counts["cut"] = 0
    try:
        for i, rec in enumerate(iter_records(reads_path)):
            if not i & 63:
                _check_deadline(deadline)
            if keep is not None:
                if not keep(i):
                    continue
                counts["sampled"] += 1
            pieces = split(rec) if split is not None else None
            if pieces is None:
                yield rec
            else:
                counts["cut"] += 1
                yield from pieces
    except _READ_ERRORS as exc:
        raise _ReadsUnreadable(f"{type(exc).__name__}: {exc}") from exc


# --- Medaka without its wrapper ---------------------------------------------------------------
# medaka_consensus spends most of a plasmid's polish starting Python: before it aligns a read it
# runs `medaka --version`, `tools list_models`, `tools resolve_model`, `medaka_version_report`,
# `tools is_compatible`, `tools is_rle_model` and `tools get_alignment_params`, each importing
# torch (about 2.4 s apiece, 14.5 s of a 22 s pass on the benchmark). The work itself is three
# steps: mini_align, `medaka inference` and `medaka sequence`. Polish runs those three with the
# wrapper's own arguments, and resolves the model, its read encoding and the alignment
# parameters once per process with medaka's own functions (in the process that then runs the
# two Medaka steps), from the same first 100 reads the wrapper inspects, so it reaches the
# wrapper's answer. The reads are streamed into mini_align,
# so no read file is written. A custom --medaka-cmd, a model this path does not handle
# (run-length encoded, or needing dwell tags), or any failure to resolve falls back to the
# wrapper, as does PLASVALIDATE_MEDAKA_WRAPPER=1.
_MEDAKA_WRAPPER = "medaka_consensus"
_WRAPPER_BATCH_SIZE = "100"           # medaka_consensus's -b default
_MODEL_PEEK = 100                     # medaka reads the basecaller model from the first 100 reads
_FORCE_WRAPPER_ENV = "PLASVALIDATE_MEDAKA_WRAPPER"
_RESOLVED: dict = {}                  # (bacteria, model, reads' model tags) -> resolution
# One Python process per polish does all of Medaka's own work: the model check, then
# `medaka inference` and `medaka sequence`. Each start-up imports medaka and torch before doing
# anything (~2.9 CPU-s and 660 MB a time), and these were three. It reads one JSON request per
# line: a model check, answered on one line after _CHILD_TAG (it waits while the reads are
# aligned), or the steps, which end it. Each step runs as `medaka <step>` would, in the work
# dir, from the environment polish gave it (inference changes the thread variables), and the
# first to fail ends the process with its own exit code and output, so nothing after it runs,
# as when each step was its own process.
_CHILD_TAG = "@@plasvalidate-medaka "
_MEDAKA_CHILD = """
import json, os, sys
tag, env = sys.argv[1], dict(os.environ)
os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
import medaka.medaka as mm, medaka.models as mdl, medaka.options as opt


def resolve(bacteria, model_arg, data):
    try:
        if model_arg:                                   # medaka_consensus -m <model>
            model = mdl.resolve_model(model_arg)
        else:                                           # medaka_consensus [--bacteria], auto model
            try:
                model = mdl.resolve_model(mdl.model_from_basecaller(
                    data, variant=False, bacteria=bacteria))
            except Exception as exc:
                if bacteria:                            # the wrapper refuses; the caller retries -m
                    return {"incompatible": str(exc)}
                model = mdl.resolve_model(opt.default_models["consensus"])
        model = os.path.abspath(model)
        dwells, haplotype = mm.encoder_needs_dwells_and_haplotype(model)
        return {"model": model, "rle": bool(mm.is_rle_encoder(model)),
                "align_params": mm.get_alignment_params(model),
                "needs_dwells": bool(dwells or haplotype)}
    except Exception as exc:
        return {"error": f"{type(exc).__name__}: {exc}"}


for line in sys.stdin:
    req = json.loads(line)
    if "resolve" in req:
        print(tag + json.dumps(resolve(*req["resolve"])), flush=True)
        continue
    os.chdir(req["cwd"])
    for step in req["steps"]:
        os.environ.clear()
        os.environ.update(env)
        sys.argv = [req["prog"], *step]
        try:
            mm.main()
        except SystemExit as exc:
            if exc.code not in (None, 0):
                raise
    break
"""


class _MedakaChild:
    """The Python process that runs Medaka's model check and steps (see _MEDAKA_CHILD), started
    on first use. Output before the steps only explains a failed model check; the steps'
    output is returned as their own process's was."""

    def __init__(self, python: str, env: dict):
        self.python, self.env = python, env
        self.proc: subprocess.Popen | None = None
        self.lines: queue.Queue = queue.Queue()

    def _started(self) -> subprocess.Popen:
        if self.proc is None:
            self.proc = subprocess.Popen(
                [self.python, "-c", _MEDAKA_CHILD, _CHILD_TAG], stdin=subprocess.PIPE,
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8",
                errors="replace", env=self.env)
            threading.Thread(target=self._read, args=(self.proc,), daemon=True).start()
        return self.proc

    def _read(self, proc: subprocess.Popen) -> None:
        for line in proc.stdout:
            self.lines.put(line)
        self.lines.put(None)                          # end of output

    def _send(self, request: dict) -> None:
        proc = self._started()
        try:
            proc.stdin.write(json.dumps(request) + "\n")
            proc.stdin.flush()
        except OSError:
            pass               # it has already exited; its output says why

    def resolve(self, bacteria: bool, model_arg: str, data: str,
                deadline: float | None) -> dict:
        """The model check's answer, or ``{"error": why}`` when the process ended first."""
        self._send({"resolve": [bacteria, model_arg, data]})
        seen = []
        while True:
            try:
                line = self.lines.get(timeout=_time_left(deadline))
            except queue.Empty as exc:
                raise _PassTimeout() from exc
            if line is None:
                return {"error": _error_line("".join(seen))}
            if line.startswith(_CHILD_TAG):
                return json.loads(line[len(_CHILD_TAG):])
            seen.append(line)

    def steps(self, prog: str, steps: list, work_dir: Path,
              deadline: float | None) -> tuple[int, str]:
        """Run the steps in *work_dir*; ``(returncode, output)``. Raises :class:`_PassTimeout`
        when the budget runs out (the caller stops the process)."""
        try:
            proc = self._started()
        except FileNotFoundError as exc:
            raise RuntimeError(f"'{self.python}' not found (medaka's Python; conda install -c "
                               "bioconda medaka, or pass --medaka-cmd)") from exc
        self._send({"prog": prog, "steps": steps, "cwd": os.path.abspath(work_dir)})
        try:
            proc.wait(timeout=_time_left(deadline))
        except subprocess.TimeoutExpired as exc:
            raise _PassTimeout() from exc
        out = []
        while True:
            try:
                line = self.lines.get(timeout=30)     # bounded: a held pipe must not hang us
            except queue.Empty:
                break
            if line is None:
                break
            out.append(line)
        return proc.returncode, "".join(out)

    def stop(self) -> None:
        """Kill the process and its children if it is still running."""
        if self.proc is not None and self.proc.poll() is None:
            _kill_proc_tree(self.proc.pid)
            try:
                self.proc.wait(timeout=30)
            except subprocess.TimeoutExpired:
                pass


def _script_python(script: str) -> str | None:
    """The interpreter an installed Python entry point (e.g. ``medaka``) runs with."""
    try:
        with open(script, "rb") as fh:
            first = fh.readline().decode("utf-8", "replace").strip()
    except OSError:
        return None
    if not first.startswith("#!"):
        return None
    parts = first[2:].split()
    if not parts:
        return None
    if os.path.basename(parts[0]) == "env" and len(parts) > 1:
        return shutil.which(parts[1])
    return parts[0] if os.access(parts[0], os.X_OK) else None


def _direct_tools(medaka_cmd: str):
    """``(medaka, its python, mini_align)`` when Medaka can be run without its wrapper, else
    None (a custom --medaka-cmd, a tool missing, or PLASVALIDATE_MEDAKA_WRAPPER=1)."""
    if os.environ.get(_FORCE_WRAPPER_ENV) == "1":
        return None
    if shlex.split(medaka_cmd) != [_MEDAKA_WRAPPER]:
        return None
    medaka, mini_align = shutil.which("medaka"), shutil.which("mini_align")
    python = _script_python(medaka) if medaka else None
    if not (medaka and mini_align and python):
        return None
    return medaka, python, mini_align


def _basecaller_signature(records) -> tuple:
    """What medaka reads from the first reads to choose a model: for each read, the values of
    its ``RG:Z:``, ``basecall_model_version_id=`` and ``model_version_id=`` comment fields.
    Reads with the same signature resolve to the same model."""
    sig = set()
    for rec in records:
        parts = rec.header.split(None, 1)
        comment = parts[1] if len(parts) > 1 else ""
        vals = []
        for key in ("RG:Z:", "basecall_model_version_id=", "model_version_id="):
            j = comment.find(key)
            rest = comment[j + len(key):].split() if j >= 0 else []
            vals.append(rest[0] if rest else None)
        sig.add(tuple(vals))
    return tuple(sorted(sig, key=repr))


def _resolve_model(child: _MedakaChild, bacteria: bool, model_arg: str | None, peek: list,
                   work_dir: Path, deadline: float | None) -> dict | None:
    """Medaka's model for these reads, as medaka_consensus would choose it: a dict with
    ``model``, ``rle``, ``align_params`` and ``needs_dwells``, ``{"incompatible": why}`` when
    --bacteria cannot be used with these reads, or None when it cannot be worked out here
    (the caller then falls back to the wrapper). Cached for the process, so *child* is asked
    only for reads from a basecaller not seen yet."""
    key = (bacteria, model_arg or "", None if model_arg else _basecaller_signature(peek))
    hit = _RESOLVED.get(key)
    if hit is not None and ("incompatible" in hit or os.path.exists(hit["model"])):
        return hit
    sample = work_dir / "_model_reads.fastq"
    try:
        with open(sample, "w", encoding="utf-8") as fh:
            for rec in peek:
                write_record(fh, rec)
        res = child.resolve(bacteria, model_arg or "", str(sample), deadline)
    except OSError as exc:
        log.info("could not resolve the Medaka model directly (%s); using %s", exc,
                 _MEDAKA_WRAPPER)
        return None
    finally:
        sample.unlink(missing_ok=True)
    if "error" in res:
        log.info("could not resolve the Medaka model directly (%s); using %s", res["error"],
                 _MEDAKA_WRAPPER)
        return None
    _RESOLVED[key] = res
    return res


def _start(command, env: dict, **kw) -> subprocess.Popen:
    try:
        return subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, encoding="utf-8", errors="replace", env=env, **kw)
    except FileNotFoundError as exc:
        raise RuntimeError(
            f"'{command[0]}' not found on PATH "
            "(conda install -c bioconda medaka, or pass --medaka-cmd)"
        ) from exc


def _kill_quietly(proc: subprocess.Popen) -> None:
    _kill_proc_tree(proc.pid)          # the tool and its children, never the work-horse
    try:
        proc.communicate(timeout=30)   # bounded drain; a wedged pipe must not hang us
    except (subprocess.TimeoutExpired, OSError, ValueError):
        pass


def _wait(proc: subprocess.Popen, deadline: float | None) -> str:
    """Wait for *proc* within the pass's budget and return its output. On running out of time
    it kills the process and its children (see assemble._kill_proc_tree: never the portal's
    work-horse) and raises :class:`_PassTimeout`."""
    try:
        out, _ = proc.communicate(timeout=_time_left(deadline))
        return out or ""
    except (subprocess.TimeoutExpired, _PassTimeout) as exc:
        _kill_quietly(proc)
        raise _PassTimeout() from exc


def _stream_into(proc: subprocess.Popen, records, deadline: float | None) -> str:
    """Feed *records* to *proc*'s stdin as FASTQ, then wait for it and return its output. A
    timer kills the process at the deadline even if it has stopped reading. An error from the
    stream (unreadable reads, or the deadline passing between reads) kills the process and
    propagates."""
    chunks: list[str] = []
    reader = threading.Thread(target=lambda: chunks.append(proc.stdout.read()), daemon=True)
    reader.start()
    timed_out = threading.Event()
    timer = None
    try:
        left = _time_left(deadline)
        if left is not None:
            def expire():
                timed_out.set()
                _kill_proc_tree(proc.pid)
            timer = threading.Timer(left, expire)
            timer.daemon = True
            timer.start()
        it = iter(records)
        while True:
            batch = list(itertools.islice(it, 64))     # stream errors propagate from here
            if not batch:
                break
            try:
                proc.stdin.write("".join(f"{r.header}\n{r.seq}\n{r.plus}\n{r.qual}\n"
                                         for r in batch))
            except OSError:
                break          # the aligner stopped reading (it failed or was killed); see rc
        try:
            proc.stdin.close()
        except OSError:
            pass
        proc.wait(timeout=_time_left(deadline))
    except subprocess.TimeoutExpired as exc:
        _kill_quietly(proc)
        raise _PassTimeout() from exc
    except BaseException:
        _kill_quietly(proc)
        raise
    finally:
        if timer is not None:
            timer.cancel()
        reader.join(timeout=30)
    if timed_out.is_set():
        raise _PassTimeout()
    return "".join(chunks)


def _medaka_direct(records, draft_path: Path, work_dir: Path, tools, res: dict, threads: int,
                   env: dict, deadline: float | None, child: _MedakaChild) -> tuple[int, str]:
    """medaka_consensus's alignment, inference and stitching, run directly. Returns
    ``(returncode, output)`` of the first step that failed, or of the last one."""
    medaka, _, mini_align = tools
    draft = os.path.realpath(draft_path)
    output = []
    # 1. mini_align, reading the reads from stdin. -f rebuilds the draft's indexes, so an index
    #    left beside a same-named draft by an earlier run can never be reused.
    align = [mini_align, "-i", "-", "-r", draft, "-p", "calls_to_draft", "-t", str(threads),
             "-f", "-m", *res["align_params"].split()]
    proc = _start(align, env, cwd=work_dir, stdin=subprocess.PIPE)
    output.append(_stream_into(proc, records, deadline))
    if proc.returncode != 0:
        return proc.returncode, "".join(output)
    # 2. medaka inference and 3. medaka sequence, with the wrapper's arguments, in one process.
    steps = [
        ["inference", "calls_to_draft.bam", "consensus_probs.hdf", "--model",
         res["model"], "--batch_size", _WRAPPER_BATCH_SIZE, "--threads", str(threads)],
        ["sequence", "consensus_probs.hdf", draft, "consensus.fasta",
         "--threads", str(threads)] + (["--no-fillgaps"] if res["rle"] else []),
    ]
    returncode, out = child.steps(medaka, steps, work_dir, deadline)
    output.append(out)
    return returncode, "".join(output)


def _r9_note(reads_path: Path, n: int = 50) -> str:
    """" on R9 reads" when the first reads' headers name an R9 basecaller model (the default
    bacterial model is for R10.4.1), else ""."""
    opener = gzip_open if str(reads_path).endswith(".gz") else open
    try:
        with opener(reads_path, "rt", encoding="utf-8", errors="replace") as fh:
            for k, line in enumerate(fh):
                if k >= 4 * n:
                    break
                if k % 4 == 0 and any(m in line.lower() for m in ("dna_r9", "r941", "r9.4")):
                    return " on R9 reads"
    except (OSError, EOFError):
        pass
    return ""


def _polish_direct(barcode: str, draft_path: Path, reads_path: Path, work_dir: Path, tools, *,
                   bacteria: bool, model_arg: str | None, polisher: str, threads: int,
                   max_depth: float, env: dict, deadline: float | None, counts: dict):
    """Polish without medaka_consensus. Returns ``(returncode, output, polisher)``, or None
    to fall back to the wrapper (decided before anything is aligned)."""
    shutil.rmtree(work_dir, ignore_errors=True)
    work_dir.mkdir(parents=True, exist_ok=True)
    records = _medaka_records(barcode, reads_path, draft_path, max_depth, counts, deadline)
    peek = list(itertools.islice(records, _MODEL_PEEK))
    child = _MedakaChild(tools[1], env)
    try:
        res = _resolve_model(child, bacteria, model_arg, peek, work_dir, deadline)
        named_bacterial = False
        if res is not None and "incompatible" in res:
            # What medaka_consensus --bacteria refuses: reads whose headers carry no basecaller
            # metadata. Name the same bacterial methylation model explicitly, as its error asks.
            log.info("%s: --bacteria rejected these reads (no basecaller metadata in the FASTQ "
                     "headers); retrying with -m %s", barcode, _BACTERIAL_MODEL)
            res = _resolve_model(child, False, _BACTERIAL_MODEL, peek, work_dir, deadline)
            named_bacterial = True
        if res is None or res["rle"] or res["needs_dwells"]:
            return None
        returncode, output = _medaka_direct(itertools.chain(peek, records), draft_path,
                                            work_dir, tools, res, threads, env, deadline, child)
    finally:
        child.stop()       # whatever happened, never leave it (or a step's children) running
    if counts["sampled"]:
        log.info("%s: polishing on %d reads (~%.0fx cap)", barcode, counts["sampled"], max_depth)
    if counts["cut"]:
        log.info("%s: cut %d reads at the draft's origin for Medaka", barcode, counts["cut"])
    if named_bacterial and returncode == 0:
        polisher = f"bacterial methylation ({_BACTERIAL_MODEL})" + _r9_note(reads_path)
    return returncode, output, polisher


def _polish_wrapper(barcode: str, draft_path: Path, reads_path: Path, out_dir: Path,
                    work_dir: Path, *, medaka_cmd: str, bacteria: bool, model_arg: str | None,
                    polisher: str, threads: int, max_depth: float, env: dict,
                    deadline: float | None, counts: dict):
    """Polish through medaka_consensus (or a custom --medaka-cmd) with read files on disk.
    Returns ``(returncode, output, polisher)``."""
    medaka_reads, counts["sampled"] = _depth_capped_reads(
        barcode, reads_path, draft_path, out_dir, max_depth, deadline=deadline)
    medaka_reads, counts["cut"] = _split_at_origin(barcode, medaka_reads, draft_path, out_dir,
                                                   deadline=deadline)
    cmd = shlex.split(medaka_cmd) + [
        "-i", str(medaka_reads), "-d", str(draft_path),
        "-o", str(work_dir), "-t", str(threads),
    ]
    # --bacteria selects Medaka's bacterial methylation model and overrides -m.
    if bacteria:
        cmd += ["--bacteria"]
    elif model_arg:
        cmd += ["-m", model_arg]
    shutil.rmtree(work_dir, ignore_errors=True)    # never reuse an earlier run's alignment
    proc = _start(cmd, env)
    stdout = _wait(proc, deadline)
    returncode = proc.returncode
    # Reads with stripped headers carry no basecaller metadata, so --bacteria refuses. Retry
    # naming the same bacterial methylation model explicitly (what Medaka's error asks for)
    # instead of shipping an un-polished draft.
    if returncode != 0 and bacteria and _BACTERIA_INCOMPATIBLE in (stdout or ""):
        log.info("%s: --bacteria rejected these reads (no basecaller metadata in the FASTQ "
                 "headers); retrying with -m %s", barcode, _BACTERIAL_MODEL)
        shutil.rmtree(work_dir, ignore_errors=True)
        retry = [c for c in cmd if c != "--bacteria"] + ["-m", _BACTERIAL_MODEL]
        proc = _start(retry, env)
        stdout = _wait(proc, deadline)
        returncode = proc.returncode
        if returncode == 0:
            polisher = f"bacterial methylation ({_BACTERIAL_MODEL})" + _r9_note(reads_path)
    return returncode, stdout, polisher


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
    NOR pass off a zero-length final as success. The draft is delivered as it is (refine
    already settled its seam from the reads) and ``(out_path, length, 0)`` returned. Returns
    ``None`` when the draft is unreadable/empty (then there is genuinely nothing to ship
    and the caller marks a hard ``failed``).
    """
    try:
        records = _read_fasta(draft_path)
    except OSError:
        return None
    if not records:
        return None
    length = sum(len(seq) for _, seq in records)
    if length <= 0:
        return None
    _write_fasta(out_path, records)
    return out_path, length, 0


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


def _reads_are_hac(reads_path: Path, n: int = 50) -> bool:
    """True when the first reads' headers name a hac basecaller model (Dorado's
    ``..._hac@v...``, in RG:Z: or basecall_model_version_id=)."""
    try:
        opener = gzip_open if str(reads_path).endswith(".gz") else open
        with opener(reads_path, "rt", encoding="utf-8", errors="replace") as fh:
            for k, line in enumerate(fh):
                if k >= 4 * n:
                    break
                if k % 4 == 0 and "_hac@" in line:
                    return True
    except (OSError, EOFError):
        pass
    return False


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
    hac_hybrid: bool = False,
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
    # hac reads get the hac model, which Medaka picks from their headers, as EPI2ME does. On
    # the 384 hac benchmark drafts the bacterial methylation model reproduced 339 designs
    # exactly and the hac model 343: the bacterial model adds a base to long C/G runs in hac
    # reads, the hac model miscalls some methylated GATC sites (barcode50). Taking the
    # bacterial call at Dam/Dcm sites as well rested on that one design, and without it was
    # worse than the hac model alone. sup reads keep the bacterial model.
    hac = bacteria and _reads_are_hac(Path(reads_path))
    try:
        (output, polished_length, status, trimmed_overlap, note, polisher,
         reads_sampled) = _polish(barcode, Path(draft_path), Path(reads_path), out_dir, work_dir,
                                  model="auto" if hac else model, threads=threads,
                                  medaka_cmd=medaka_cmd, max_overlap=max_overlap,
                                  bacteria=False if hac else bacteria,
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
    if hac:
        polisher = f"hac model, matched to the reads ({polisher})"
    if hac and hac_hybrid and status == "ok" and output is not None:
        polisher, polished_length, note = _hac_strand_hybrid(
            barcode, Path(draft_path), Path(reads_path), out_dir, Path(output), polisher,
            polished_length, note, threads=threads, medaka_cmd=medaka_cmd,
            max_overlap=max_overlap, timeout=timeout, max_depth=max_depth)

    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    return PolishResult(barcode, output, polished_length, status, elapsed,
                        trimmed_overlap, note, model=polisher, reads_sampled=reads_sampled)


def _hac_strand_hybrid(barcode, draft_path, reads_path, out_dir, output, polisher,
                       polished_length, note, *, threads, medaka_cmd, max_overlap, timeout,
                       max_depth):
    """Polish hac reads with the bacterial model too, and combine the two by
    the full strand rule (steps/strand_hybrid). The combined sequence replaces *output*; the
    bacterial polish is kept in _bacterial/ for provenance. If the second pass fails, the hac
    polish stands. Returns (polisher, polished_length, note)."""
    from . import strand_hybrid
    out_b = out_dir / "_bacterial"
    out_b.mkdir(parents=True, exist_ok=True)
    work_b = out_b / barcode
    try:
        out_path_b, _, status_b, _, _, _, _ = _polish(
            barcode, draft_path, reads_path, out_b, work_b, model=_BACTERIAL_MODEL,
            threads=threads, medaka_cmd=medaka_cmd, max_overlap=max_overlap, bacteria=False,
            timeout=timeout, max_depth=max_depth)
    finally:
        for suffix in (_SAMPLE_SUFFIX, _SPLIT_SUFFIX):
            transient = out_b / f"{barcode}{suffix}"
            if transient != Path(reads_path):
                transient.unlink(missing_ok=True)
        _prune_work_dir(work_b)
    if status_b != "ok" or out_path_b is None:
        log.warning("%s: bacterial pass for the strand hybrid failed (%s); keeping the hac "
                    "polish", barcode, status_b)
        return polisher, polished_length, note
    (name, a), = _read_fasta(output)
    (_, b), = _read_fasta(Path(out_path_b))
    seq, stats = strand_hybrid.combine(a, b, reads_path)
    _write_fasta(output, [(name, seq)])
    msg = (f"hac + bacterial models, strand rule: {stats['switched']} of {stats['blocks']} "
           f"differences from the bacterial model")
    log.info("%s: %s", barcode, msg)
    return (f"{polisher}; {msg}", len(seq), f"{note}; {msg}" if note else msg)


def _polish(barcode: str, draft_path: Path, reads_path: Path, out_dir: Path, work_dir: Path, *,
            model, threads, medaka_cmd, max_overlap, bacteria, timeout, max_depth):
    """Run Medaka on the prepared reads and deliver the polished (or, on failure, the draft)
    sequence. Returns ``(output, polished_length, status, trimmed_overlap, note, polisher,
    reads_sampled)``; the caller removes any transient read files whatever happens here.

    ``timeout`` is the whole pass's budget: preparing the reads, the model check, alignment,
    inference and stitching. On running out, the running tool and its children are killed
    (see assemble._kill_proc_tree, never the portal's work-horse) and the un-polished draft is
    delivered. A pathological input can wedge Medaka indefinitely; with no cap it blocks the
    whole batch, like the Flye barcode45 hang. timeout<=0 means no cap (the CLI default).
    """
    # --bacteria selects Medaka's bacterial methylation model and overrides -m.
    model_arg = None if bacteria else (model if model and model.lower() != "auto" else None)
    polisher = "bacterial methylation (--bacteria)" if bacteria else (model_arg or "auto")

    out_path = out_dir / f"{barcode}.fasta"
    output: Path | None = None
    polished_length: int | None = None
    trimmed_overlap = 0
    note = ""
    # Medaka parallelises across contigs/regions, so a single small plasmid barely uses -t; the
    # real lever for a one-contig polish is the ML/BLAS backend's intra-op thread count, set via
    # these env vars. Together with -t (alignment) this lets polish actually use `threads`.
    env = os.environ.copy()
    if threads and threads > 0:
        for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "TF_NUM_INTRAOP_THREADS"):
            env[var] = str(threads)
    deadline = time.monotonic() + timeout if timeout and timeout > 0 else None
    counts = {"sampled": 0, "cut": 0}
    try:
        done = None
        tools = _direct_tools(medaka_cmd)
        if tools is not None:
            done = _polish_direct(barcode, draft_path, reads_path, work_dir, tools,
                                  bacteria=bacteria, model_arg=model_arg, polisher=polisher,
                                  threads=threads, max_depth=max_depth, env=env,
                                  deadline=deadline, counts=counts)
        if done is None:
            done = _polish_wrapper(barcode, draft_path, reads_path, out_dir, work_dir,
                                   medaka_cmd=medaka_cmd, bacteria=bacteria,
                                   model_arg=model_arg, polisher=polisher, threads=threads,
                                   max_depth=max_depth, env=env, deadline=deadline,
                                   counts=counts)
        returncode, stdout, polisher = done
    except _PassTimeout:
        returncode = -1
        stdout = f"ERROR: Medaka exceeded the {timeout}s timeout"
        log.warning("%s: Medaka exceeded the %ds timeout; killed and treating as a polish "
                    "failure (the un-polished draft is delivered).", barcode, timeout)
    except _ReadsUnreadable as exc:
        returncode = 1
        stdout = f"ERROR: could not read the reads for Medaka ({exc})"
    reads_sampled = counts["sampled"]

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
        # No sequence-only seam trim: refine's read pileup on the doubled draft already
        # removed a real duplicated seam, and trimming any exact start == end cut whole
        # units off a correct plasmid that starts inside an exact tandem array.
        records = [(name, (seq, 0)) for name, seq in guarded]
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
     medaka_cmd, max_overlap, bacteria, timeout, max_depth, hac_hybrid) = task
    return polish_barcode(
        barcode, draft_path, reads_path, out_dir,
        model=model, threads=threads, medaka_cmd=medaka_cmd,
        max_overlap=max_overlap, bacteria=bacteria, timeout=timeout,
        max_depth=max_depth, progress=None, hac_hybrid=hac_hybrid,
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
    hac_hybrid: bool = False,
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
         model, threads, medaka_cmd, max_overlap, bacteria, timeout, max_depth, hac_hybrid)
        for draft in drafts
    ]

    results: list[PolishResult] = []
    if processes == 1:
        for bc, draft, reads, od, mdl, th, mcmd, mov, bact, tmo, mdep, hyb in tasks:
            results.append(
                polish_barcode(bc, draft, reads, od, model=mdl, threads=th,
                               medaka_cmd=mcmd, max_overlap=mov, bacteria=bact,
                               timeout=tmo, max_depth=mdep, progress=progress,
                               hac_hybrid=hyb)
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
