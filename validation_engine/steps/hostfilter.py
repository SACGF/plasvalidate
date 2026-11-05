"""Step 2 — filter out host reference reads.

Aligns each barcode's reads to a host reference genome using minimap2 (via the
``mappy`` binding, so alignments match minimap2 ``-x map-ont``) and removes reads
that come from the host, keeping the rest (the plasmid reads).

Keep/drop rule: a read is dropped when the aligned fraction of its best host hit
is at least ``min_coverage``.

    * ``min_coverage = 0.5`` (default) — drop reads that are >=50% host. This
      keeps plasmid reads that merely clip a host-shared gene (e.g. a shared
      resistance gene), which EPI2ME would discard.
    * ``min_coverage = 0`` — drop on *any* alignment, reproducing EPI2ME's
      ``filterHostReads`` behaviour exactly (keep only unmapped reads). Useful
      for benchmarking against the reference workflow.

This step is optional and only runs when a host reference is supplied.
"""

from __future__ import annotations

import logging
import multiprocessing as mp
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from ..fastq import find_barcode_files, iter_records, open_text, write_record

if TYPE_CHECKING:
    from ..progress import BarcodeProgress

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "hostfilter_summary.tsv"

# Per-process aligner, built once per worker via the pool initializer so the
# host index is not rebuilt for every barcode.
_ALIGNER = None


@dataclass
class HostFilterResult:
    """Result of host-filtering one barcode."""

    barcode: str
    output: Path
    reads_in: int
    reads_kept: int
    seconds: float = 0.0

    @property
    def reads_removed(self) -> int:
        return self.reads_in - self.reads_kept

    @property
    def frac_removed(self) -> float:
        return self.reads_removed / self.reads_in if self.reads_in else 0.0


def build_aligner(reference: Path, *, preset: str = "map-ont"):
    """Build a minimap2 aligner for the host reference (raises if unusable)."""
    try:
        import mappy
    except ImportError as exc:  # pragma: no cover - environment dependent
        raise RuntimeError(
            "host filtering requires the 'mappy' package (pip install mappy)"
        ) from exc

    aligner = mappy.Aligner(str(reference), preset=preset, n_threads=1)
    if not aligner:
        raise RuntimeError(f"Failed to load/index host reference: {reference}")
    return aligner


def _thread_buffer():
    """A ``mappy.ThreadBuffer`` when mappy is loaded (build_aligner loaded it), else None:
    the aligner is then a stand-in, and mappy is not imported for it."""
    mappy = sys.modules.get("mappy")
    return mappy.ThreadBuffer() if mappy is not None else None


def is_host_read(aligner, seq: str, min_coverage: float, buf=None) -> bool:
    """True if *seq* should be dropped as host-derived.

    Uses the single best alignment's query coverage. ``min_coverage <= 0`` drops
    on any alignment (EPI2ME behaviour); otherwise drops when the best hit covers
    at least ``min_coverage`` of the read.
    """
    read_len = len(seq)
    if read_len == 0:
        return False

    best_cov = 0.0
    for hit in aligner.map(seq, buf=buf):
        cov = (hit.q_en - hit.q_st) / read_len
        if cov > best_cov:
            best_cov = cov
            if best_cov >= 1.0:
                break

    if best_cov <= 0.0:
        return False  # no alignment -> keep
    return best_cov >= min_coverage  # min_coverage == 0 -> any alignment drops


def hostfilter_barcode(
    barcode: str,
    in_path: Path,
    out_path: Path,
    aligner,
    *,
    min_coverage: float = 0.5,
    progress: "BarcodeProgress | None" = None,
) -> HostFilterResult:
    """Write host-depleted reads for one barcode."""
    if progress is not None:
        progress.start(barcode, 0)

    start = time.perf_counter()
    reads_in = reads_kept = 0
    buf = _thread_buffer()                # one for every read (map() makes one per call without)
    with open_text(out_path, "wt") as out:
        for record in iter_records(in_path):
            reads_in += 1
            if is_host_read(aligner, record.seq, min_coverage, buf):
                continue
            write_record(out, record)
            reads_kept += 1
    elapsed = time.perf_counter() - start

    if progress is not None:
        progress.finish()
    return HostFilterResult(barcode, out_path, reads_in, reads_kept, elapsed)


def _init_worker(reference: Path, preset: str) -> None:
    global _ALIGNER
    _ALIGNER = build_aligner(reference, preset=preset)


def _hostfilter_worker(task) -> HostFilterResult:
    barcode, in_path, out_path, min_coverage = task
    return hostfilter_barcode(
        barcode, in_path, out_path, _ALIGNER, min_coverage=min_coverage, progress=None
    )


def write_summary(path: Path, results: list[HostFilterResult]) -> None:
    """Persist the host-vs-non-host split so the report can surface a contamination %.

    Previously this number (``frac_removed``) was computed and thrown away — the pipeline
    discarded ``run()``'s return value and only the CLI printed a table. Feature 12 makes
    it a first-class report output, which needs it on disk like every other stage summary.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\treads_in\treads_kept\treads_removed\tfrac_removed\n")
        for r in sorted(results, key=lambda x: x.barcode):
            fh.write(f"{r.barcode}\t{r.reads_in}\t{r.reads_kept}\t"
                     f"{r.reads_removed}\t{r.frac_removed:.4f}\n")


def run(
    input_dir: Path,
    output_dir: Path,
    host_reference: Path,
    *,
    processes: int = 1,
    min_coverage: float = 0.5,
    preset: str = "map-ont",
    compress: bool = True,
    progress: "BarcodeProgress | None" = None,
) -> list[HostFilterResult]:
    """Run Step 2 over every per-barcode FASTQ in *input_dir*."""
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    host_reference = Path(host_reference)
    processes = max(1, processes)

    if not host_reference.exists():
        raise FileNotFoundError(f"Host reference not found: {host_reference}")

    files = find_barcode_files(input_dir)
    if not files:
        raise FileNotFoundError(
            f"No FASTQ files found in {input_dir} (expected concat/host-filter input)."
        )

    output_dir.mkdir(parents=True, exist_ok=True)
    ext = ".fastq.gz" if compress else ".fastq"
    tasks = [
        (bc, path, output_dir / f"{bc}{ext}", min_coverage) for bc, path in files
    ]

    results: list[HostFilterResult] = []
    if processes == 1:
        aligner = build_aligner(host_reference, preset=preset)
        for bc, path, out_path, min_cov in tasks:
            results.append(
                hostfilter_barcode(
                    bc, path, out_path, aligner, min_coverage=min_cov, progress=progress
                )
            )
    else:
        with mp.Pool(
            processes=processes,
            initializer=_init_worker,
            initargs=(host_reference, preset),
        ) as pool:
            for result in pool.imap_unordered(_hostfilter_worker, tasks):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds)
        results.sort(key=lambda r: r.barcode)

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
