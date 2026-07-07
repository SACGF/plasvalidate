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
    status: str          # "ok" | "no_reference" | "low_coverage" | "no_alignment" | "empty"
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
                name = line[1:].split()[0] if len(line) > 1 else ""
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

    drafts = sorted(drafts_dir.glob("*.fasta"))
    if not drafts:
        raise FileNotFoundError(f"No FASTAs found in {drafts_dir}.")

    output_dir.mkdir(parents=True, exist_ok=True)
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
