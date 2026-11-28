"""Reorient each barcode's assembly to a reference (rotate + strand-normalize).

Circular plasmids have no fixed start, so different assemblies linearise the
circle at different points (and possibly opposite strand). This replicates
EPI2ME's ``reorientateFastqAndGetFasta``: align a provided reference to the
(doubled) assembly, rotate the assembly to the reference's start, and
reverse-complement if it aligned on the minus strand. Skipped if no reference is
given or the reference aligns to less than ``min_coverage`` of its length
(EPI2ME uses 0.5) — matching EPI2ME, which only reorients when a reference exists.

Uses ``mappy`` (minimap2) for alignment and pure-Python rotation/revcomp (the
same result as EPI2ME's ``seqkit restart`` / ``seqkit seq -rp``).
"""

from __future__ import annotations

import logging
import multiprocessing as mp
import shutil
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ..progress import BarcodeProgress

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "reorient_summary.tsv"
# Reference file names, matched case-insensitively, each optionally gzipped.
_REFERENCE_SUFFIXES = (".fasta", ".fa", ".fna", ".fas", ".fsa")
_GENBANK_SUFFIXES = (".gb", ".gbk", ".genbank", ".gbff")
# every IUPAC code to its complement (R, A or G, to Y, C or T; W and S are their own), so a
# design's ambiguity codes keep their meaning when it is turned round (1.3.5)
_COMPLEMENT = str.maketrans("ACGTURYSWKMBDHVNacgturyswkmbdhvn", "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn")
# A reference was asked for (--references) but none matched this barcode, or the file that
# matched could not be used. Distinct from "no_reference" (none asked for), so neither
# passes silently as if the sample had been checked.
REFERENCE_NOT_FOUND = "reference_not_found"
REFERENCE_UNUSABLE = "reference_unusable"
_IUPAC_LETTERS = set("ACGTURYSWKMBDHVN")


class ReferenceError(ValueError):
    """A reference file that exists but cannot be used for this barcode."""


@dataclass
class ReorientResult:
    barcode: str
    output: Path | None
    length: int | None
    coverage: float
    # reference-based: "ok" | "no_reference" | "low_coverage" | "no_alignment" | "empty"
    # reference-free: "origin" (rotated to an origin of replication, named in ``anchor``) |
    # "sequence_canonical" (no origin recognised: a fixed sequence-based frame) |
    # "sequence_unsearched" (the same frame, because the origin search could not run) | "empty"
    status: str
    seconds: float = 0.0
    anchor: str = ""


def revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def read_fasta_records(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = None
    seq: list[str] = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq)))
                parts = line[1:].split()               # '>' + only whitespace -> [] (no IndexError)
                name = parts[0] if parts else ""
                seq = []
            else:
                seq.append(line)
    if name is not None:
        records.append((name, "".join(seq)))
    return records


def _longest_seq(path: Path) -> str | None:
    records = read_fasta_records(path)
    if not records:
        return None
    return max(records, key=lambda r: len(r[1]))[1]


def _align_offset(assembly: str, reference: str):
    """Return (strand, offset, coverage) aligning *reference* to doubled assembly."""
    import mappy

    length = len(assembly)
    aligner = mappy.Aligner(seq=assembly + assembly, preset="map-ont")
    if not aligner:
        return None

    best = None
    for hit in aligner.map(reference):
        if best is None or (hit.q_en - hit.q_st) > (best.q_en - best.q_st):
            best = hit
    if best is None:
        return None

    coverage = (best.q_en - best.q_st) / len(reference)
    offset = (best.r_st - best.q_st) % length
    return best.strand, offset, coverage


def reorient_sequence(assembly: str, reference: str, min_coverage: float = 0.5):
    """Rotate/flip *assembly* to start where *reference* starts.

    Returns (sequence_or_None, coverage, status). The sequence keeps every base: the
    reference only sets where it starts and which strand it reads on. It used to be trimmed
    back to the reference's length when its first and last extra bases matched, which cut
    a real base from 1 in 4 genuine insertions and hid a duplicated seam from the comparison.
    """
    seq, coverage, status, _to_plasmid = orient(assembly, reference, min_coverage)
    return seq, coverage, status


def orient(assembly: str, reference: str, min_coverage: float = 0.5):
    """As reorient_sequence, plus a function mapping a 0-based index in the returned
    sequence to its 1-based position on *assembly* (None when not oriented)."""
    result = _align_offset(assembly, reference)
    if result is None:
        return None, 0.0, "no_alignment", None
    strand, offset, coverage = result
    if coverage < min_coverage:
        return None, coverage, "low_coverage", None

    n = len(assembly)
    if strand == -1:
        # Flip, then re-derive the (now forward-strand) offset.
        assembly = revcomp(assembly)
        result = _align_offset(assembly, reference)
        if result is not None:
            _strand, offset, coverage = result
        rotated = assembly[offset:] + assembly[:offset]
        return rotated, coverage, "ok", lambda idx: n - ((offset + idx) % n)
    rotated = assembly[offset:] + assembly[:offset]
    return rotated, coverage, "ok", lambda idx: ((offset + idx) % n) + 1


def _write_fasta(path: Path, name: str, seq: str) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i : i + 80] + "\n")


def _reference_stem(path: Path) -> str | None:
    """File name without its reference suffix (and .gz), or None if not a reference file."""
    name = path.name
    base = name[:-3] if name.lower().endswith(".gz") else name
    for suffix in _REFERENCE_SUFFIXES + _GENBANK_SUFFIXES:
        if base.lower().endswith(suffix):
            return base[: -len(suffix)]
    return None


def find_reference(references: Path | None, barcode: str,
                   alias: str | None = None) -> Path | None:
    """The reference for *barcode*: a single file (used for every barcode), or the file in a
    directory named after the barcode (any zero-padding) or, failing that, its alias (as
    written or filename-safe: EPI2ME names references after the alias). Extensions match
    case-insensitively and may be gzipped; hidden files (macOS ._ forks) are skipped."""
    if references is None:
        return None
    references = Path(references)
    if references.is_file():
        return references  # single reference used for all barcodes
    if not references.is_dir():
        return None
    from ..samplesheet import barcode_key, sanitize_alias

    alias_names = {a.lower() for a in (alias, sanitize_alias(alias) if alias else None) if a}
    by_alias = None
    for p in sorted(references.iterdir()):
        if p.name.startswith(".") or not p.is_file():
            continue
        stem = _reference_stem(p)
        if stem is None:
            continue
        if barcode_key(stem) == barcode_key(barcode):
            return p
        if by_alias is None and stem.lower() in alias_names:
            by_alias = p
    return by_alias


def _clean_sequence(raw: str, source: str) -> str:
    """Upper-case sequence with whitespace and digits (a sequence pasted from a GenBank or
    SnapGene view) removed; anything else that is not an IUPAC letter is an error."""
    seq = "".join(ch for ch in raw if not ch.isspace() and not ch.isdigit()).upper()
    bad = sorted(set(seq) - _IUPAC_LETTERS)
    if bad:
        raise ReferenceError(f"{source}: not a DNA sequence (contains {''.join(bad)[:12]!r})")
    return seq


def _reference_records(path: Path) -> list[tuple[str, str]]:
    """(header, raw sequence) records from a FASTA or GenBank file, gzipped or not. A file
    that can't be read to the end (a truncated or corrupt .gz, a broken GenBank entry) is a
    ReferenceError, like any other unusable reference."""
    from ..fastq import ZLIB_ERRORS
    try:
        return _read_reference_records(path)
    except (EOFError, *ZLIB_ERRORS, ValueError, AssertionError) as exc:
        if isinstance(exc, ReferenceError):
            raise
        raise ReferenceError(f"{path.name}: cannot be read ({type(exc).__name__}: "
                             f"{str(exc).splitlines()[0] if str(exc) else 'damaged'})") from exc


def _read_reference_records(path: Path) -> list[tuple[str, str]]:
    from ..fastq import gzip_open

    stem_name = path.name[:-3] if path.name.lower().endswith(".gz") else path.name
    opener = gzip_open if path.name.lower().endswith(".gz") else open
    if stem_name.lower().endswith(_GENBANK_SUFFIXES):
        try:
            from Bio import SeqIO
        except ImportError as exc:
            raise ReferenceError(f"{path.name}: reading GenBank needs Biopython") from exc
        with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
            return [(f"{r.name} {r.id} {r.description}", str(r.seq))
                    for r in SeqIO.parse(fh, "genbank")]
    records: list[tuple[str, str]] = []
    header, chunks = None, []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks)))
                header, chunks = line[1:].strip(), []
            elif header is not None:
                chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def load_reference(path: Path, barcode: str, alias: str | None = None) -> str:
    """The upper-cased reference sequence for *barcode* from *path*.

    One record: that record. Several (one file holding the whole plate): the record whose
    name is the barcode (any zero-padding) or its alias; otherwise ReferenceError, rather
    than the longest record being used for every barcode as before.
    """
    return load_reference_record(path, barcode, alias)[1]


def load_reference_record(path: Path, barcode: str,
                          alias: str | None = None) -> tuple[str, str]:
    """:func:`load_reference` with the record's name: the first word of its header, or the
    file's name for a record without one."""
    from ..samplesheet import barcode_key, sanitize_alias

    path = Path(path)
    records = _reference_records(path)
    if not records:
        raise ReferenceError(f"{path.name}: no sequence records")

    def name_of(header: str) -> str:
        words = (header or "").split()
        return words[0] if words else (_reference_stem(path) or path.stem)

    if len(records) == 1:
        return name_of(records[0][0]), _clean_sequence(records[0][1], path.name)
    wanted = {barcode_key(barcode)} | {a.lower() for a in
                                       (alias, sanitize_alias(alias) if alias else None) if a}
    for header, seq in records:
        tokens = {barcode_key(t) for t in header.replace(",", " ").split()}
        if tokens & wanted:
            return name_of(header), _clean_sequence(seq, f"{path.name} record {header.split()[0]}")
    names = ", ".join(h.split()[0] if h else "?" for h, _ in records[:6])
    raise ReferenceError(
        f"{path.name} has {len(records)} records ({names}) and none is named {barcode}"
        f"{' or ' + alias if alias else ''}: name each record after its barcode or alias, "
        f"or give one file per sample")


def reorient_barcode(
    barcode: str,
    draft_path: Path,
    reference_path: Path | None,
    out_path: Path,
    *,
    min_coverage: float = 0.5,
    alias: str | None = None,
    reference_requested: bool = False,
    progress: "BarcodeProgress | None" = None,
) -> ReorientResult:
    if progress is not None:
        progress.start(barcode, 0)
    start = time.perf_counter()

    assembly = _longest_seq(draft_path)
    if not assembly:
        elapsed = time.perf_counter() - start
        if progress is not None:
            progress.finish()
        return ReorientResult(barcode, None, None, 0.0, "empty", elapsed)

    def passthrough(status: str) -> ReorientResult:
        _write_fasta(out_path, barcode, assembly)
        if progress is not None:
            progress.finish()
        return ReorientResult(barcode, out_path, len(assembly), 0.0, status,
                              time.perf_counter() - start)

    # No reference -> pass through unchanged, like EPI2ME. When one was asked for but none
    # matched this barcode, say so rather than looking like a run without references.
    if reference_path is None:
        if reference_requested:
            log.warning("%s: no reference matched this barcode; orientation left as assembled",
                        barcode)
            return passthrough(REFERENCE_NOT_FOUND)
        return passthrough("no_reference")
    try:
        ref_seq = load_reference(reference_path, barcode, alias)
    except (ReferenceError, OSError) as exc:
        log.warning("%s: reference not usable: %s", barcode, exc)
        return passthrough(REFERENCE_UNUSABLE)

    seq, coverage, status = reorient_sequence(assembly, ref_seq, min_coverage)
    if seq is None:
        # Alignment failed / too low: keep original orientation (EPI2ME skips).
        _write_fasta(out_path, barcode, assembly)
        seq_out, length = assembly, len(assembly)
    else:
        seq_out, length = seq, len(seq)
        _write_fasta(out_path, barcode, seq_out)

    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    return ReorientResult(barcode, out_path, length, coverage, status, elapsed)


def _reorient_worker(task) -> ReorientResult:
    barcode, draft_path, reference_path, out_path, min_coverage, alias, requested = task
    return reorient_barcode(
        barcode, draft_path, reference_path, out_path,
        min_coverage=min_coverage, alias=alias, reference_requested=requested, progress=None,
    )


def write_summary(path: Path, results: list[ReorientResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tlength\tref_coverage\tstatus\tanchor\n")
        for r in results:
            length = "" if r.length is None else str(r.length)
            fh.write(f"{r.barcode}\t{length}\t{r.coverage:.2f}\t{r.status}\t{r.anchor}\n")


def run(
    drafts_dir: Path,
    output_dir: Path,
    references: Path | None = None,
    *,
    processes: int = 1,
    min_coverage: float = 0.5,
    aliases: dict[str, str] | None = None,
    match: str = "name",
    inserts=(),
    progress: "BarcodeProgress | None" = None,
) -> list[ReorientResult]:
    """Reorient every FASTA in *drafts_dir* to a matching reference. *aliases* maps a
    barcode to its sample-sheet alias, for alias-named references. *match* "closest" takes,
    for each draft, the reference it differs from least (reference_match), recorded under
    ``reference_match/`` in *output_dir*."""
    aliases = aliases or {}
    drafts_dir = Path(drafts_dir)
    output_dir = Path(output_dir)
    processes = max(1, processes)

    output_dir.mkdir(parents=True, exist_ok=True)
    drafts = sorted(drafts_dir.glob("*.fasta"))
    if not drafts:
        # A barcode whose assembly failed has no draft: that is a clean no-assembly FAIL,
        # not a pipeline error. Emit an empty summary and return (matching run_canonical /
        # polish.run) instead of raising and aborting the run.
        log.warning("no FASTA to reorient in %s: skipping (no assembly for this barcode)", drafts_dir)
        write_summary(output_dir / SUMMARY_FILENAME, [])
        return []

    def reference_for(draft: Path) -> Path | None:
        if match == "closest" and references is not None:
            from ..reference_match import resolve
            picked = resolve(references, draft.stem, _longest_seq(draft) or "",
                             output_dir / "reference_match", mode="closest",
                             alias=aliases.get(draft.stem), inserts=inserts)
            if picked is not None:
                return picked
        return find_reference(references, draft.stem, aliases.get(draft.stem))

    tasks = [
        (draft.stem, draft, reference_for(draft),
         output_dir / f"{draft.stem}.fasta", min_coverage, aliases.get(draft.stem),
         references is not None)
        for draft in drafts
    ]

    results: list[ReorientResult] = []
    if processes == 1:
        for bc, draft, ref, out_path, min_cov, alias, requested in tasks:
            results.append(
                reorient_barcode(bc, draft, ref, out_path, min_coverage=min_cov, alias=alias,
                                 reference_requested=requested, progress=progress)
            )
    else:
        with mp.Pool(processes=processes) as pool:
            for result in pool.imap_unordered(_reorient_worker, tasks):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds)
        results.sort(key=lambda r: r.barcode)

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results


# --------------------------------------------------------------------------- #
# Reference-free canonical orientation: start every plasmid at its origin of replication.
#
# Without a reference the draft starts wherever the assembler linearised it, so the same
# plasmid came out at a different start and strand on every run and flow cell (0 of 94
# exact clones written identically across four). The sequence is now rotated so its
# highest-ranked bacterial origin of replication (pUC/pMB1 ori first, then p15A, pSC101 ...)
# starts at base 1 on the forward strand: pLannotate's rotate_to_origin, run in its own
# process as the annotation step already runs pLannotate. When no origin is recognised, or
# pLannotate is unavailable, the sequence goes into a fixed sequence-based frame instead (the
# least rotation over both strands), so a plasmid without a known origin is still written
# the same way every time. A pure rotation (and possibly reverse complement): no base is
# added or removed. dnaapler, which this replaces, looked for dnaA/repA/terL and rotated
# nothing on any cloning vector in the benchmark (768 of 768 runs).
# --------------------------------------------------------------------------- #
_ROTATE_TIMEOUT = 300
_ORIGIN_SCRIPT = """
import json, sys
try:
    from plannotate import rotate_to_origin
except Exception as exc:
    print(json.dumps({"error": f"{type(exc).__name__}: {exc}"}))
    sys.exit(0)
out = []
for seq in json.load(sys.stdin):
    try:
        r = rotate_to_origin(seq, cores=1)
        out.append({"seq": r.rotated_seq, "ori": r.ori_name, "found": not r.fallback_used})
    except Exception as exc:
        out.append({"error": f"{type(exc).__name__}: {exc}"})
print(json.dumps({"results": out}))
"""


def _plannotate_origins(seqs: list[str]) -> list[dict] | None:
    """pLannotate's origin rotation for each sequence, run in its own process: a list of
    ``{"seq", "ori", "found"}`` (or ``{"error"}``) per sequence, or None when pLannotate is
    not installed or the call fails. In this process's pLannotate helper unless that is
    switched off (plannotate_helper)."""
    import os
    import sys
    import tempfile

    from .. import plannotate_helper

    # its own temporary folder, removed whatever happens: pLannotate leaves its scratch
    # behind when it is killed
    tmp = tempfile.mkdtemp(prefix="pv-origin-")
    if plannotate_helper.enabled():
        # the pipeline process's pLannotate helper: the same search without importing
        # pLannotate again for it (plannotate_helper)
        try:
            payload = plannotate_helper.origins(sys.executable, seqs, _ROTATE_TIMEOUT,
                                                dict(os.environ, TMPDIR=tmp))
        except plannotate_helper.HelperTimeout:
            log.warning("origin rotation unavailable (timed out after %d seconds); using the "
                        "sequence-based frame", _ROTATE_TIMEOUT)
            return None
        except OSError as exc:
            log.warning("origin rotation unavailable (%s); using the sequence-based frame", exc)
            return None
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        if payload is None:
            log.warning("origin rotation unavailable (the pLannotate helper ended); using the "
                        "sequence-based frame")
            return None
    else:
        payload = _origins_process(seqs, tmp)
        if payload is None:
            return None
    if "error" in payload:
        log.warning("origin rotation unavailable (%s); using the sequence-based frame",
                    payload["error"])
        return None
    return payload.get("results")


def _origins_process(seqs: list[str], tmp: str) -> dict | None:
    """The origin search in a process of its own, in temp folder *tmp* (removed here)."""
    import json
    import os
    import sys

    from .assemble import _kill_proc_tree

    try:
        proc = subprocess.Popen([sys.executable, "-c", _ORIGIN_SCRIPT], stdin=subprocess.PIPE,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                                env=dict(os.environ, TMPDIR=tmp))
        try:
            stdout, _ = proc.communicate(json.dumps(seqs), timeout=_ROTATE_TIMEOUT)
        except subprocess.TimeoutExpired:
            # the search's blastn is a grandchild: kill the whole tree, not just the child
            _kill_proc_tree(proc.pid)
            try:
                proc.communicate(timeout=30)
            except subprocess.TimeoutExpired:
                pass
            raise
        payload = json.loads(stdout.strip().splitlines()[-1])
    except (OSError, subprocess.TimeoutExpired, ValueError, IndexError) as exc:
        log.warning("origin rotation unavailable (%s); using the sequence-based frame", exc)
        return None
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return payload


def _least_rotation(s: str) -> int:
    """Start of the lexicographically least rotation of *s* (Booth's algorithm, O(n))."""
    ss = s + s
    fail = [-1] * len(ss)
    k = 0
    for j in range(1, len(ss)):
        c = ss[j]
        i = fail[j - k - 1]
        while i != -1 and c != ss[k + i + 1]:
            if c < ss[k + i + 1]:
                k = j - i - 1
            i = fail[i]
        if c != ss[k + i + 1]:            # here i == -1
            if c < ss[k]:
                k = j
            fail[j - k] = -1
        else:
            fail[j - k] = i + 1
    return k % len(s) if s else 0


def sequence_canonical(seq: str) -> tuple[str, bool]:
    """The fixed frame for a circle with no recognised origin: the least rotation of the
    sequence or of its reverse complement, whichever is smaller (forward on a tie). Any
    rotation or strand of the same circle gives the same string. Returns
    ``(rotated, flipped)``."""
    if not seq:
        return seq, False
    fwd_k = _least_rotation(seq)
    fwd = seq[fwd_k:] + seq[:fwd_k]
    rc = revcomp(seq)
    rev_k = _least_rotation(rc)
    rev = rc[rev_k:] + rc[:rev_k]
    return (rev, True) if rev < fwd else (fwd, False)


_ORIGIN_TIE_K = 40


def _break_origin_ties(seq: str, k: int = _ORIGIN_TIE_K) -> str:
    """*seq* starts at the origin pLannotate chose. When that origin's start occurs again, on
    either strand (barcode75: two identical copies of a unit holding the origin), every
    occurrence is an equally good anchor, and pLannotate's tie-break (earliest position)
    depends on where the input started. Choose the smallest of those rotations instead: the
    set of candidates is the same however the input was rotated, so the answer is too. A
    plasmid with one origin keeps pLannotate's frame."""
    n = len(seq)
    if n < 2 * k:
        return seq
    anchor = seq[:k]
    candidates = []
    for strand in (seq, revcomp(seq)):
        dbl = strand + strand[:k - 1]
        i = dbl.find(anchor)
        while i != -1 and i < n:
            candidates.append(strand[i:] + strand[:i])
            i = dbl.find(anchor, i + 1)
    return min(candidates) if candidates else seq


def _is_rotation(candidate: str, seq: str) -> bool:
    """*candidate* is a rotation of *seq* or of its reverse complement."""
    return len(candidate) == len(seq) and (candidate in seq + seq or
                                           candidate in revcomp(seq) * 2)


def canonical_rotate_barcode(
    barcode: str,
    draft_path: Path,
    out_path: Path,
    *,
    runner=_plannotate_origins,
    progress: "BarcodeProgress | None" = None,
) -> ReorientResult:
    """Rotate one barcode's sequence to its origin of replication, else to the fixed
    sequence-based frame. Always writes *out_path* when there is a sequence."""
    if progress is not None:
        progress.start(barcode, 0)
    start = time.perf_counter()

    assembly = (_longest_seq(draft_path) or "").upper()
    if not assembly:
        if progress is not None:
            progress.finish()
        return ReorientResult(barcode, None, None, 0.0, "empty", time.perf_counter() - start)

    found = (runner([assembly]) or [None])[0] or {}
    rotated = (found.get("seq") or "").upper()
    if found.get("found") and _is_rotation(rotated, assembly):
        seq, status, anchor = _break_origin_ties(rotated), "origin", found.get("ori") or ""
    else:
        if found.get("found"):
            log.warning("%s: origin rotation returned something other than a rotation; "
                        "using the sequence-based frame", barcode)
        seq, _ = sequence_canonical(assembly)
        # no answer at all, or an error, means the search never ran (pLannotate or its
        # blastn missing): not the same as searching and finding no origin
        searched = "found" in found and "error" not in found
        status, anchor = ("sequence_canonical" if searched else "sequence_unsearched"), ""

    _write_fasta(out_path, barcode, seq)
    if progress is not None:
        progress.finish()
    return ReorientResult(barcode, out_path, len(seq), 0.0, status,
                          time.perf_counter() - start, anchor)


def run_canonical(
    input_dir: Path,
    output_dir: Path,
    *,
    threads: int = 1,
    runner=_plannotate_origins,
    progress: "BarcodeProgress | None" = None,
) -> list[ReorientResult]:
    """Rotate every FASTA in *input_dir* to its origin of replication (no reference)."""
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    fastas = sorted(input_dir.glob("*.fasta"))
    if not fastas:
        # Nothing polished upstream (assembly failed) -> skip gracefully, like annotate.
        log.warning("no FASTA to reorient in %s: skipping canonical rotation", input_dir)
        write_summary(output_dir / SUMMARY_FILENAME, [])
        return []

    results = [canonical_rotate_barcode(f.stem, f, output_dir / f"{f.stem}.fasta",
                                        runner=runner, progress=progress)
               for f in fastas]
    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
