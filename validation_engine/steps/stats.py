"""Step 1.2 — per-read stats and length/quality filtering.

Reads each concatenated per-barcode FASTQ, computes each read's length and mean
quality, filters reads by length and quality thresholds, and writes the passing
reads to a new per-barcode FASTQ. Aggregate per-barcode statistics are collected
and written to ``stats.tsv`` alongside the filtered outputs.

This is the pipeline's first analytical pass (concat is a pure byte copy), so it
also validates each record via the FASTQ reader.
"""

from __future__ import annotations

import logging
import multiprocessing as mp
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

from .. import fastq
from ..fastq import find_barcode_files, iter_records, open_text, write_record

if TYPE_CHECKING:
    from ..progress import BarcodeProgress

log = logging.getLogger(__name__)


@dataclass
class BarcodeStats:
    """Aggregate stats for one barcode, before and after filtering."""

    barcode: str
    output: Path
    reads_in: int
    reads_out: int
    bases_in: int
    bases_out: int
    sum_q_in: float
    sum_q_out: float
    seconds: float = 0.0
    # Read-length histogram of the KEPT reads: bin_start -> count.
    length_hist: dict[int, int] = field(default_factory=dict)
    # Reads longer than fastq.MAX_READ_BASES, skipped unread (in none of the counts above).
    reads_too_long: int = 0

    @property
    def mean_len_in(self) -> float:
        return self.bases_in / self.reads_in if self.reads_in else 0.0

    @property
    def mean_len_out(self) -> float:
        return self.bases_out / self.reads_out if self.reads_out else 0.0

    @property
    def mean_q_in(self) -> float:
        return self.sum_q_in / self.reads_in if self.reads_in else 0.0

    @property
    def mean_q_out(self) -> float:
        return self.sum_q_out / self.reads_out if self.reads_out else 0.0

    @property
    def frac_kept(self) -> float:
        return self.reads_out / self.reads_in if self.reads_in else 0.0


def stats_barcode(
    barcode: str,
    in_path: Path,
    out_path: Path,
    *,
    min_length: int = 0,
    max_length: int = 0,
    min_quality: float = 9.0,
    hist_bin: int = 100,
    progress: "BarcodeProgress | None" = None,
) -> BarcodeStats:
    """Compute stats and write length/quality-filtered reads for one barcode.

    Also builds a read-length histogram (bin width ``hist_bin`` bp) over the
    KEPT reads, for the downstream plasmid-length predictor and the report.
    """
    if progress is not None:
        progress.start(barcode, 0)

    start = time.perf_counter()
    reads_in = reads_out = 0
    bases_in = bases_out = 0
    sum_q_in = sum_q_out = 0.0
    length_hist: dict[int, int] = {}
    too_long: list[int] = []

    with open_text(out_path, "wt") as out:
        for record in iter_records(in_path, too_long=too_long):
            length = record.length
            quality = record.mean_quality
            reads_in += 1
            bases_in += length
            sum_q_in += quality

            if length < min_length:
                continue
            if max_length > 0 and length > max_length:
                continue
            if quality < min_quality:
                continue

            write_record(out, record)
            reads_out += 1
            bases_out += length
            sum_q_out += quality

            bin_start = (length // hist_bin) * hist_bin
            length_hist[bin_start] = length_hist.get(bin_start, 0) + 1

    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    if too_long:
        log.warning("%s: skipped %d read(s) longer than %s bases (the longest %s bases): not "
                    "plasmid reads, and too long to load (PLASVALIDATE_MAX_READ_BASES)",
                    barcode, len(too_long), f"{fastq.MAX_READ_BASES:,}", f"{max(too_long):,}")

    return BarcodeStats(
        barcode, out_path, reads_in, reads_out, bases_in, bases_out,
        sum_q_in, sum_q_out, elapsed, length_hist, reads_too_long=len(too_long),
    )


def _stats_worker(task) -> BarcodeStats:
    barcode, in_path, out_path, min_length, max_length, min_quality, hist_bin = task
    return stats_barcode(
        barcode, in_path, out_path,
        min_length=min_length, max_length=max_length, min_quality=min_quality,
        hist_bin=hist_bin, progress=None,
    )


def write_length_hist(path: Path, results: list[BarcodeStats]) -> None:
    """Write the per-barcode read-length histogram in long format.

    Columns: barcode, bin_start, count. Consumed by the predict step and the
    report so neither has to re-read the FASTQ.
    """
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tbin_start\tcount\n")
        for r in results:
            for bin_start in sorted(r.length_hist):
                fh.write(f"{r.barcode}\t{bin_start}\t{r.length_hist[bin_start]}\n")


def write_stats_tsv(path: Path, results: list[BarcodeStats]) -> None:
    """Write a machine-readable per-barcode summary for downstream steps/reports."""
    header = (
        "barcode", "reads_in", "reads_out", "frac_kept",
        "bases_in", "bases_out", "mean_len_in", "mean_len_out",
        "mean_q_in", "mean_q_out",
    )
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for r in results:
            fh.write(
                f"{r.barcode}\t{r.reads_in}\t{r.reads_out}\t{r.frac_kept:.4f}\t"
                f"{r.bases_in}\t{r.bases_out}\t{r.mean_len_in:.1f}\t{r.mean_len_out:.1f}\t"
                f"{r.mean_q_in:.2f}\t{r.mean_q_out:.2f}\n"
            )


def run(
    input_dir: Path,
    output_dir: Path,
    *,
    processes: int = 1,
    min_length: int = 0,
    max_length: int = 0,
    min_quality: float = 9.0,
    hist_bin: int = 100,
    compress: bool = True,
    progress: "BarcodeProgress | None" = None,
) -> list[BarcodeStats]:
    """Run the trim step over every per-barcode FASTQ in *input_dir*."""
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    processes = max(1, processes)

    files = find_barcode_files(input_dir)
    if not files:
        raise FileNotFoundError(
            f"No FASTQ files found in {input_dir} (expected concat output)."
        )

    output_dir.mkdir(parents=True, exist_ok=True)
    ext = ".fastq.gz" if compress else ".fastq"
    tasks = [
        (bc, path, output_dir / f"{bc}{ext}", min_length, max_length, min_quality, hist_bin)
        for bc, path in files
    ]
    results: list[BarcodeStats] = []
    if processes == 1:
        for bc, path, out_path, minl, maxl, minq, hbin in tasks:
            results.append(
                stats_barcode(
                    bc, path, out_path,
                    min_length=minl, max_length=maxl, min_quality=minq,
                    hist_bin=hbin, progress=progress,
                )
            )
    else:
        with mp.Pool(processes=processes) as pool:
            for result in pool.imap_unordered(_stats_worker, tasks):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds)
        results.sort(key=lambda r: r.barcode)

    write_stats_tsv(output_dir / "stats.tsv", results)
    write_length_hist(output_dir / "length_hist.tsv", results)
    return results
