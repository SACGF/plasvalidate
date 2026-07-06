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
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from ..fastq import FASTQ_SUFFIXES, is_fastq, iter_records, open_text, write_record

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


def _barcode_name(path: Path) -> str:
    name = path.name
    for suffix in FASTQ_SUFFIXES:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return path.stem


def find_barcode_files(input_dir: Path) -> list[tuple[str, Path]]:
    """List (barcode_name, path) for each per-barcode FASTQ in *input_dir*."""
    return [
        (_barcode_name(p), p)
        for p in sorted(input_dir.iterdir())
        if p.is_file() and is_fastq(p)
    ]


def stats_barcode(
    barcode: str,
    in_path: Path,
    out_path: Path,
    *,
    min_length: int = 0,
    max_length: int = 0,
    min_quality: float = 9.0,
    progress: "BarcodeProgress | None" = None,
) -> BarcodeStats:
    """Compute stats and write length/quality-filtered reads for one barcode."""
    if progress is not None:
        progress.start(barcode, 0)

    start = time.perf_counter()
    reads_in = reads_out = 0
    bases_in = bases_out = 0
    sum_q_in = sum_q_out = 0.0

    with open_text(out_path, "wt") as out:
        for record in iter_records(in_path):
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

    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()

    return BarcodeStats(
        barcode, out_path, reads_in, reads_out, bases_in, bases_out,
        sum_q_in, sum_q_out, elapsed,
    )


def _stats_worker(task) -> BarcodeStats:
    barcode, in_path, out_path, min_length, max_length, min_quality = task
    return stats_barcode(
        barcode, in_path, out_path,
        min_length=min_length, max_length=max_length, min_quality=min_quality,
        progress=None,
    )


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
    compress: bool = True,
    progress: "BarcodeProgress | None" = None,
) -> list[BarcodeStats]:
    """Run Step 1.2 over every per-barcode FASTQ in *input_dir*."""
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
        (bc, path, output_dir / f"{bc}{ext}", min_length, max_length, min_quality)
        for bc, path in files
    ]
    total = len(tasks)

    results: list[BarcodeStats] = []
    if processes == 1:
        for bc, path, out_path, minl, maxl, minq in tasks:
            results.append(
                stats_barcode(
                    bc, path, out_path,
                    min_length=minl, max_length=maxl, min_quality=minq,
                    progress=progress,
                )
            )
    else:
        if progress is not None:
            progress.begin_parallel(total)
        with mp.Pool(processes=processes) as pool:
            for done, result in enumerate(
                pool.imap_unordered(_stats_worker, tasks), start=1
            ):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds, done, total)
        results.sort(key=lambda r: r.barcode)

    write_stats_tsv(output_dir / "stats.tsv", results)
    return results
