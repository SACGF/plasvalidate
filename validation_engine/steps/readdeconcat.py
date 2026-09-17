"""Read-level de-concatenation: collapse tandem-concatemeric reads to one monomer.

Nanopore plasmid libraries (rapid kits / rolling-circle products) yield some reads
that contain several tandem copies of the plasmid. A handful of these long tandem
reads can mislead the assembler into emitting a multimer or a chimeric join — the
intermittent "~2.4x concatemer" that assembly-level de-concatenation cannot cleanly
collapse (a non-integer multiple has no clean unit to fold to).

This runs BEFORE assembly: each read that is a clean near-integer tandem of the
predicted monomer size is trimmed to a single copy, so the assembler only ever
sees monomer-length evidence. Monomer reads and reads that are not clean tandems
pass through untouched — conservative by design (we never fabricate a monomer from
an ambiguous partial concatemer).

Pure-Python and alignment-free: a cheap k-mer self-overlap test confirms a candidate
monomer really repeats — no per-read minimap2 index (which used to dominate the runtime
on concatemer-heavy libraries).
"""

from __future__ import annotations

import logging
import multiprocessing as mp
import time
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from ..fastq import FastqRecord, iter_records, open_text, write_record
from .predict import read_predicted_sizes
from .reconcile import base_barcode

if TYPE_CHECKING:
    from ..progress import BarcodeProgress

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "readdeconcat_summary.tsv"


@dataclass
class ReadDeconcatResult:
    barcode: str
    output: Path | None
    reads_in: int = 0
    reads_collapsed: int = 0
    bp_removed: int = 0
    status: str = "ok"          # ok | no_size
    seconds: float = 0.0


# Tandem confirmation via a cheap k-mer self-overlap (replaces a per-read minimap2
# index build). Calibrated on synthetic tandems: a true 2x/3x tandem shares a large
# fraction of its second-copy k-mers with the first copy even at high nanopore error
# (~0.06 at 12%; 0.17-0.65 at the 2-8% typical of sup basecalling), while an unrelated
# / chimeric second half shares ~0. A 5% threshold cleanly separates the two.
_TANDEM_K = 13
_TANDEM_ANCHORS = 64            # enough for a stable fraction; more just costs time
_TANDEM_MIN_KMER_FRAC = 0.05


def _is_tandem(seq: str, predicted: int, min_identity: float = 0.8) -> bool:
    """True if the read is a tandem repeat of a ~*predicted*-size monomer.

    Alignment-free and indel-tolerant: sample ~120 anchor k-mers evenly across the
    *rest* (everything past the first monomer) and count how many occur anywhere in the
    first monomer via ``str.find`` (a fast C substring scan — no per-read alignment
    index, no Python set build). Splitting at the reliable *predicted* size means
    independent per-copy nanopore error doesn't matter — matching is position-free. A
    genuine tandem shares a large fraction of these k-mers (>=~0.06 even at 12 % error;
    0.17-0.65 at the 2-8 % typical of sup); a chimeric second half shares ~0.
    ``min_identity`` is kept for API compatibility; the decision uses the k-mer
    threshold.
    """
    first = seq[:predicted]
    rest = seq[predicted:]
    if len(first) < 200 or len(rest) < 200:
        return False
    k = _TANDEM_K
    span = len(rest) - k + 1
    if span <= 0 or len(first) < k:
        return False
    step = max(1, span // _TANDEM_ANCHORS)
    checked = hits = 0
    for i in range(0, span, step):
        checked += 1
        if rest[i:i + k] in first:          # fast C substring scan; no index build
            hits += 1
    return checked > 0 and (hits / checked) >= _TANDEM_MIN_KMER_FRAC


def deconcatenate_read(
    seq: str,
    predicted: int | None,
    *,
    copy_tol: float = 0.15,
    min_identity: float = 0.8,
    min_monomer: int = 200,
) -> tuple[str, int]:
    """Collapse a tandem-concatemeric read to one monomer.

    Returns ``(monomer_or_original, copies)``. ``copies == 1`` means unchanged.
    Only reads whose length is a near-integer multiple (within ``copy_tol`` of a
    whole number) of *predicted*, AND whose implied monomer verifiably repeats,
    are collapsed — everything else is returned untouched.
    """
    L = len(seq)
    if not predicted or predicted <= 0:
        return seq, 1
    ratio = L / predicted
    k = round(ratio)
    if k < 2 or abs(ratio - k) > copy_tol:
        return seq, 1                       # not a clean whole-number multiple
    m = round(L / k)
    if m < min_monomer:
        return seq, 1
    if _is_tandem(seq, predicted, min_identity):
        return seq[:m], k
    return seq, 1


def deconcatenate_fastq(
    in_path: Path,
    out_path: Path,
    predicted: int | None,
    *,
    copy_tol: float = 0.15,
    min_identity: float = 0.8,
) -> tuple[int, int, int]:
    """De-concatenate every read in *in_path* -> *out_path*.

    Returns ``(reads_in, reads_collapsed, bp_removed)``.
    """
    reads_in = reads_collapsed = bp_removed = 0
    with open_text(out_path, "wt") as out:
        for rec in iter_records(in_path):
            reads_in += 1
            mono, copies = deconcatenate_read(
                rec.seq, predicted, copy_tol=copy_tol, min_identity=min_identity
            )
            if copies > 1:
                reads_collapsed += 1
                bp_removed += len(rec.seq) - len(mono)
                rec = FastqRecord(rec.header, mono, rec.plus, rec.qual[:len(mono)])
            write_record(out, rec)
    return reads_in, reads_collapsed, bp_removed


def count_tandem_reads(
    in_path: Path,
    predicted: int | None,
    *,
    copy_tol: float = 0.15,
    min_identity: float = 0.8,
) -> tuple[int, int, int]:
    """Classify every read in *in_path* WITHOUT writing an output file.

    Same per-read decision as :func:`deconcatenate_fastq` (``deconcatenate_read`` is a
    deterministic pure function), so the counts returned here match exactly what that
    function would report. Lets a caller check whether anything would collapse before
    materialising a de-concat'd copy. Returns ``(reads_in, reads_collapsed, bp_removed)``.
    """
    reads_in = reads_collapsed = bp_removed = 0
    for rec in iter_records(in_path):
        reads_in += 1
        mono, copies = deconcatenate_read(
            rec.seq, predicted, copy_tol=copy_tol, min_identity=min_identity
        )
        if copies > 1:
            reads_collapsed += 1
            bp_removed += len(rec.seq) - len(mono)
    return reads_in, reads_collapsed, bp_removed


def readdeconcat_barcode(
    barcode: str,
    reads_path: Path,
    out_path: Path,
    predicted: int | None,
    *,
    copy_tol: float = 0.15,
    min_identity: float = 0.8,
    progress: "BarcodeProgress | None" = None,
) -> ReadDeconcatResult:
    if progress is not None:
        progress.start(barcode, 0)
    start = time.perf_counter()

    if predicted is None:
        # No monomer estimate -> copy through unchanged (still emit a file).
        reads_in = 0
        with open_text(out_path, "wt") as out:
            for rec in iter_records(reads_path):
                reads_in += 1
                write_record(out, rec)
        elapsed = time.perf_counter() - start
        if progress is not None:
            progress.finish()
        return ReadDeconcatResult(barcode, out_path, reads_in, 0, 0, "no_size", elapsed)

    reads_in, collapsed, bp = deconcatenate_fastq(
        reads_path, out_path, predicted, copy_tol=copy_tol, min_identity=min_identity
    )
    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    return ReadDeconcatResult(barcode, out_path, reads_in, collapsed, bp, "ok", elapsed)


def _worker(task) -> ReadDeconcatResult:
    barcode, reads_path, out_path, predicted, copy_tol, min_identity = task
    return readdeconcat_barcode(
        barcode, reads_path, out_path, predicted,
        copy_tol=copy_tol, min_identity=min_identity, progress=None,
    )


def write_summary(path: Path, results: list[ReadDeconcatResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\treads_in\treads_collapsed\tbp_removed\tstatus\n")
        for r in results:
            fh.write(f"{r.barcode}\t{r.reads_in}\t{r.reads_collapsed}\t{r.bp_removed}\t{r.status}\n")


def run(
    reads_dir: Path,
    output_dir: Path,
    sizes_path: Path,
    *,
    processes: int = 1,
    copy_tol: float = 0.15,
    min_identity: float = 0.8,
    progress: "BarcodeProgress | None" = None,
) -> list[ReadDeconcatResult]:
    """De-concatenate every per-barcode/subsample FASTQ in *reads_dir*."""
    from ..fastq import find_barcode_files

    reads_dir = Path(reads_dir)
    output_dir = Path(output_dir)
    processes = max(1, processes)

    files = find_barcode_files(reads_dir)
    if not files:
        raise FileNotFoundError(f"No FASTQ files found in {reads_dir}.")

    sizes = read_predicted_sizes(sizes_path)
    output_dir.mkdir(parents=True, exist_ok=True)

    tasks = []
    for name, path in files:
        predicted = sizes.get(base_barcode(name))
        out_path = output_dir / path.name
        tasks.append((name, path, out_path, predicted, copy_tol, min_identity))
    total = len(tasks)

    results: list[ReadDeconcatResult] = []
    if processes == 1:
        for name, path, out_path, predicted, ct, mi in tasks:
            results.append(
                readdeconcat_barcode(name, path, out_path, predicted,
                                     copy_tol=ct, min_identity=mi, progress=progress)
            )
    else:
        if progress is not None:
            progress.begin_parallel(total)
        with mp.Pool(processes=processes) as pool:
            for done, result in enumerate(pool.imap_unordered(_worker, tasks), start=1):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds, done, total)
        results.sort(key=lambda r: r.barcode)

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
