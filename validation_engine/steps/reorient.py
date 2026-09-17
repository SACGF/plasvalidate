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
_REFERENCE_SUFFIXES = (".fasta", ".fa", ".fna")
_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@dataclass
class ReorientResult:
    barcode: str
    output: Path | None
    length: int | None
    coverage: float
    # reference-based: "ok" | "no_reference" | "low_coverage" | "no_alignment" | "empty"
    # reference-free (dnaapler): "canonical" | "no_gene" | "dnaapler_failed" | "dnaapler_missing"
    status: str
    seconds: float = 0.0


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


def _trim_circular_overlap(assembly: str, reference: str, max_excess: int = 200) -> str:
    """Remove terminal redundancy (circular overlap) using the reference length.

    Circular assemblies often carry a small overlap (the start repeated at the
    end). If left in, rotating the sequence relocates that duplicate base
    internally, where it reads as a frameshift-causing insertion. Since the
    reference gives the canonical length, we can safely trim: only when the excess
    over the reference is small AND is a genuine terminal duplication
    (``assembly[:excess] == assembly[-excess:]``). A real length difference
    (indel) is NOT a terminal duplication, so it is preserved.
    """
    excess = len(assembly) - len(reference)
    if 0 < excess <= max_excess and assembly[:excess] == assembly[len(assembly) - excess:]:
        return assembly[: len(assembly) - excess]
    return assembly


def reorient_sequence(assembly: str, reference: str, min_coverage: float = 0.5):
    """Rotate/flip *assembly* to start where *reference* starts.

    Returns (sequence_or_None, coverage, status).
    """
    # Trim any circular overlap first, so rotation can't push it internally.
    assembly = _trim_circular_overlap(assembly, reference)

    result = _align_offset(assembly, reference)
    if result is None:
        return None, 0.0, "no_alignment"
    strand, offset, coverage = result
    if coverage < min_coverage:
        return None, coverage, "low_coverage"

    if strand == -1:
        # Flip, then re-derive the (now forward-strand) offset.
        assembly = revcomp(assembly)
        result = _align_offset(assembly, reference)
        if result is not None:
            _strand, offset, coverage = result

    rotated = assembly[offset:] + assembly[:offset]
    return rotated, coverage, "ok"


def _write_fasta(path: Path, name: str, seq: str) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i : i + 80] + "\n")


def find_reference(references: Path | None, barcode: str) -> Path | None:
    if references is None:
        return None
    references = Path(references)
    if references.is_dir():
        for suffix in _REFERENCE_SUFFIXES:
            candidate = references / f"{barcode}{suffix}"
            if candidate.exists():
                return candidate
        return None
    if references.is_file():
        return references  # single reference used for all barcodes
    return None


def reorient_barcode(
    barcode: str,
    draft_path: Path,
    reference_path: Path | None,
    out_path: Path,
    *,
    min_coverage: float = 0.5,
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

    # No reference (or unresolved) -> pass through unchanged, like EPI2ME.
    if reference_path is None:
        _write_fasta(out_path, barcode, assembly)
        elapsed = time.perf_counter() - start
        if progress is not None:
            progress.finish()
        return ReorientResult(barcode, out_path, len(assembly), 0.0, "no_reference", elapsed)

    ref_seq = _longest_seq(reference_path) or ""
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
    barcode, draft_path, reference_path, out_path, min_coverage = task
    return reorient_barcode(
        barcode, draft_path, reference_path, out_path,
        min_coverage=min_coverage, progress=None,
    )


def write_summary(path: Path, results: list[ReorientResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tlength\tref_coverage\tstatus\n")
        for r in results:
            length = "" if r.length is None else str(r.length)
            fh.write(f"{r.barcode}\t{length}\t{r.coverage:.2f}\t{r.status}\n")


def run(
    drafts_dir: Path,
    output_dir: Path,
    references: Path | None = None,
    *,
    processes: int = 1,
    min_coverage: float = 0.5,
    progress: "BarcodeProgress | None" = None,
) -> list[ReorientResult]:
    """Reorient every FASTA in *drafts_dir* to a matching reference."""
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

    tasks = [
        (draft.stem, draft, find_reference(references, draft.stem),
         output_dir / f"{draft.stem}.fasta", min_coverage)
        for draft in drafts
    ]
    total = len(tasks)

    results: list[ReorientResult] = []
    if processes == 1:
        for bc, draft, ref, out_path, min_cov in tasks:
            results.append(
                reorient_barcode(bc, draft, ref, out_path, min_coverage=min_cov, progress=progress)
            )
    else:
        if progress is not None:
            progress.begin_parallel(total)
        with mp.Pool(processes=processes) as pool:
            for done, result in enumerate(
                pool.imap_unordered(_reorient_worker, tasks), start=1
            ):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds, done, total)
        results.sort(key=lambda r: r.barcode)

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results


# --------------------------------------------------------------------------- #
# Reference-free canonical rotation (dnaapler) — Feature 05
#
# With no reference, the reference-based path above passes the assembly through at
# Flye's arbitrary linearisation point/strand, so the same input can emit a
# differently-rotated sequence run to run. dnaapler `all` auto-detects the replicon
# type and rotates to a canonical start gene (priority dnaA > repA > terL, plasmids
# to repA on the forward strand), giving a deterministic, comparable orientation with
# no operator input. It is a pure rotation + optional reverse-complement: no base is
# added or removed, so the length is unchanged (benchmark unaffected).
#
# dnaapler is a subprocess: ``conda install -c bioconda dnaapler``. When it is absent,
# fails, or finds no start gene, we keep the assembly's existing orientation rather
# than fabricate or drop it — a canonical start is a nicety, not a validation gate.
# --------------------------------------------------------------------------- #
def _last_line(output: str) -> str:
    lines = [ln.strip() for ln in (output or "").splitlines() if ln.strip()]
    errors = [ln for ln in lines if "error" in ln.lower() or "traceback" in ln.lower()]
    if errors:
        return " | ".join(errors[-2:])
    return lines[-1] if lines else "(no output)"


# Wall-clock cap for a single dnaapler run (seconds). ``dnaapler all`` gene-finds
# (pyrodigal) then searches (mmseqs2/blast) a single small plasmid, so a healthy run
# finishes in seconds; this only ever kills a runaway that would otherwise wedge the
# whole batch, mirroring the per-Flye ``flye_timeout``. On timeout we treat it as a
# dnaapler failure and keep the assembly's existing orientation (a canonical start is
# a nicety, not a validation gate).
_DNAAPLER_TIMEOUT = 600


def _run_dnaapler(fasta_path: Path, out_dir: Path, prefix: str, threads: int):
    """Invoke ``dnaapler all``; return the CompletedProcess, or None if not installed."""
    cmd = [
        "dnaapler", "all",
        "-i", str(fasta_path),
        "-o", str(out_dir),
        "-p", prefix,
        "-t", str(max(1, threads)),
        "-f",                       # overwrite the output dir (idempotent re-runs)
    ]
    try:
        return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, timeout=_DNAAPLER_TIMEOUT)
    except FileNotFoundError:
        return None
    except subprocess.TimeoutExpired as exc:
        # Runaway dnaapler: killed at the cap. Report a failed run so the caller keeps
        # the current orientation (same passthrough as any other dnaapler failure).
        return subprocess.CompletedProcess(
            cmd, -1,
            stdout=(exc.output or "") + f"\ndnaapler timed out after {_DNAAPLER_TIMEOUT}s",
        )


def _pick_reoriented(work_dir: Path, prefix: str) -> Path | None:
    """dnaapler writes ``<prefix>_reoriented.fasta``; glob defensively across versions."""
    for pattern in (
        f"{prefix}_reoriented.fasta",
        f"{prefix}*reoriented*.fa*",
        "*_reoriented.fasta",
        "*reoriented*.fa*",
    ):
        hits = sorted(work_dir.glob(pattern))
        if hits:
            return hits[0]
    return None


def _dnaapler_found_gene(work_dir: Path, prefix: str) -> bool:
    """True if dnaapler actually matched a start gene (repA/dnaA/terL).

    dnaapler >=1.x writes a *passthrough* ``<prefix>_reoriented.fasta`` (byte-identical to
    the input) even when it finds NO start gene -- e.g. engineered cloning vectors with a
    ColE1-type origin and no dnaA/repA. So the mere presence of the reoriented FASTA does
    NOT mean the sequence was canonically rotated; without this check every no-hit sample
    is mislabelled ``canonical``. dnaapler records the gene in the ``Gene_Reoriented``
    column of its ``*_reorientation_summary.tsv``, which reads ``No_MMseqs2_hits`` /
    ``No_BLAST_hits`` when nothing matched. An absent or unparseable summary -> assume a
    gene was found (the older, pre-summary behaviour), so this only ever *downgrades* a
    genuine no-hit to ``no_gene``; it never invents a rotation that did not happen.
    """
    for pattern in (f"{prefix}*reorientation_summary*.tsv", "*reorientation_summary*.tsv"):
        hits = sorted(work_dir.glob(pattern))
        if not hits:
            continue
        try:
            lines = hits[0].read_text(encoding="utf-8").splitlines()
        except OSError:
            return True
        if len(lines) < 2:
            return True
        header = lines[0].split("\t")
        try:
            gi = header.index("Gene_Reoriented")
        except ValueError:
            return True
        for row in lines[1:]:
            cols = row.split("\t")
            if gi < len(cols) and not cols[gi].strip().lower().startswith("no_"):
                return True   # a real gene name in at least one contig row
        return False          # every row is a "No_..._hits" sentinel -> no start gene
    return True


def canonical_rotate_barcode(
    barcode: str,
    draft_path: Path,
    out_path: Path,
    work_dir: Path,
    *,
    threads: int = 1,
    runner=_run_dnaapler,
    progress: "BarcodeProgress | None" = None,
) -> ReorientResult:
    """Rotate one barcode's assembly to a canonical start with dnaapler (no reference).

    Always writes *out_path* (rotated on success, unchanged on any failure) so the
    downstream stages read the same sequence they would have without this step.
    """
    if progress is not None:
        progress.start(barcode, 0)
    start = time.perf_counter()

    assembly = _longest_seq(draft_path)
    if not assembly:
        elapsed = time.perf_counter() - start
        if progress is not None:
            progress.finish()
        return ReorientResult(barcode, None, None, 0.0, "empty", elapsed)

    work_dir.mkdir(parents=True, exist_ok=True)
    proc = runner(draft_path, work_dir, barcode, threads)

    if proc is None:
        log.warning(
            "%s: 'dnaapler' not found on PATH; leaving orientation unchanged "
            "(conda install -c bioconda dnaapler)", barcode,
        )
        seq, status = assembly, "dnaapler_missing"
    else:
        reoriented = _pick_reoriented(work_dir, barcode)
        if reoriented is not None and _dnaapler_found_gene(work_dir, barcode):
            seq = _longest_seq(reoriented) or assembly
            status = "canonical"
            if proc.returncode != 0:
                log.info("%s: dnaapler exited %d but produced a reoriented FASTA",
                         barcode, proc.returncode)
        elif proc.returncode == 0:
            # Ran cleanly but no start gene matched (dnaapler >=1.x still writes a
            # passthrough *_reoriented.fasta on 0 hits) -> keep the current orientation.
            log.info("%s: dnaapler found no start gene; leaving orientation unchanged", barcode)
            seq, status = assembly, "no_gene"
        else:
            log.warning("%s: dnaapler failed (exit %d): %s",
                        barcode, proc.returncode, _last_line(proc.stdout))
            seq, status = assembly, "dnaapler_failed"

    _write_fasta(out_path, barcode, seq)

    # Tidy dnaapler's scratch (logs + intermediates) on success; keep it on failure
    # so a broken run can be inspected.
    if status == "canonical":
        shutil.rmtree(work_dir, ignore_errors=True)

    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    return ReorientResult(barcode, out_path, len(seq), 0.0, status, elapsed)


def run_canonical(
    input_dir: Path,
    output_dir: Path,
    *,
    threads: int = 1,
    runner=_run_dnaapler,
    progress: "BarcodeProgress | None" = None,
) -> list[ReorientResult]:
    """Canonically rotate every FASTA in *input_dir* with dnaapler (no reference)."""
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    fastas = sorted(input_dir.glob("*.fasta"))
    if not fastas:
        # Nothing polished upstream (assembly failed) -> skip gracefully, like annotate.
        log.warning("no FASTA to reorient in %s: skipping canonical rotation", input_dir)
        write_summary(output_dir / SUMMARY_FILENAME, [])
        return []

    work_root = output_dir / "_dnaapler"
    results: list[ReorientResult] = []
    for fasta in fastas:
        bc = fasta.stem
        results.append(
            canonical_rotate_barcode(
                bc, fasta, output_dir / f"{bc}.fasta", work_root / bc,
                threads=threads, runner=runner, progress=progress,
            )
        )
    shutil.rmtree(work_root, ignore_errors=True)

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
