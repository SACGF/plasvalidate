"""Refined de novo assembly per barcode with Flye.

Runs Flye (``--nano-hq``) on each barcode's coverage-capped subsample and reads
the plasmid length + circularity from Flye's ``assembly_info.txt``. This is the
refined pass; ``predict`` did the rough length estimate that drove subsampling.

Flye is a subprocess and must be on PATH: ``conda install -c bioconda flye``.
"""

from __future__ import annotations

import logging
import multiprocessing as mp
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

from ..assembly import Contig
from ..fastq import find_barcode_files

if TYPE_CHECKING:
    from ..progress import BarcodeProgress

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "assembly_summary.tsv"


@dataclass
class AssembleResult:
    """Result of assembling one barcode."""

    barcode: str
    output: Path | None
    contigs: list = field(default_factory=list)
    seconds: float = 0.0

    @property
    def n_contigs(self) -> int:
        return len(self.contigs)

    @property
    def primary(self) -> "Contig | None":
        return max(self.contigs, key=lambda c: c.length) if self.contigs else None

    @property
    def length(self) -> int | None:
        p = self.primary
        return p.length if p else None

    @property
    def circular(self) -> bool:
        p = self.primary
        return p.circular if p else False


def _flye_error(output: str) -> str:
    """Extract a meaningful failure reason from Flye's combined output."""
    lines = [ln.strip() for ln in output.splitlines() if ln.strip()]
    errors = [ln for ln in lines if "ERROR" in ln.upper()]
    if errors:
        return " | ".join(errors[-2:])
    return lines[-1] if lines else "(no output)"


def parse_flye_info(info_path: Path) -> list[Contig]:
    """Parse Flye's assembly_info.txt (#seq_name length cov. circ. ...)."""
    contigs: list[Contig] = []
    with open(info_path, encoding="utf-8") as fh:
        fh.readline()  # header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            name, length, _cov, circ = parts[0], parts[1], parts[2], parts[3]
            contigs.append(Contig(name, int(length), circ.strip().upper().startswith("Y")))
    return contigs


def assemble_barcode(
    barcode: str,
    reads_path: Path,
    out_dir: Path,
    *,
    threads: int = 1,
    progress: "BarcodeProgress | None" = None,
) -> AssembleResult:
    """Assemble one barcode with Flye."""
    if progress is not None:
        progress.start(barcode, 0)
    start = time.perf_counter()

    bc_dir = out_dir / barcode
    bc_dir.mkdir(parents=True, exist_ok=True)

    contigs: list[Contig] = []
    try:
        proc = subprocess.run(
            ["flye", "--nano-hq", str(reads_path), "--out-dir", str(bc_dir),
             "--threads", str(threads)],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
    except FileNotFoundError as exc:
        raise RuntimeError(
            "'flye' not found on PATH (conda install -c bioconda flye)"
        ) from exc

    if proc.returncode != 0:
        log.warning(
            "%s: Flye failed (exit %d): %s", barcode, proc.returncode,
            _flye_error(proc.stdout),
        )

    info = bc_dir / "assembly_info.txt"
    if info.exists():
        contigs = parse_flye_info(info)
    fasta = bc_dir / "assembly.fasta"
    output = fasta if fasta.exists() else None

    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    return AssembleResult(barcode, output, contigs, elapsed)


def _assemble_worker(task) -> AssembleResult:
    barcode, reads_path, out_dir, threads = task
    return assemble_barcode(barcode, reads_path, out_dir, threads=threads, progress=None)


def write_summary(path: Path, results: list[AssembleResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tn_contigs\tlength\tcircular\n")
        for r in results:
            length = "" if r.length is None else str(r.length)
            fh.write(f"{r.barcode}\t{r.n_contigs}\t{length}\t{'yes' if r.circular else 'no'}\n")


def run(
    reads_dir: Path,
    output_dir: Path,
    *,
    processes: int = 1,
    threads: int = 1,
    progress: "BarcodeProgress | None" = None,
) -> list[AssembleResult]:
    """Assemble every per-barcode FASTQ in *reads_dir* with Flye."""
    reads_dir = Path(reads_dir)
    output_dir = Path(output_dir)
    processes = max(1, processes)

    files = find_barcode_files(reads_dir)
    if not files:
        raise FileNotFoundError(f"No FASTQ files found in {reads_dir}.")

    output_dir.mkdir(parents=True, exist_ok=True)
    tasks = [(bc, path, output_dir, threads) for bc, path in files]
    total = len(tasks)

    results: list[AssembleResult] = []
    if processes == 1:
        for bc, path, od, th in tasks:
            results.append(assemble_barcode(bc, path, od, threads=th, progress=progress))
    else:
        if progress is not None:
            progress.begin_parallel(total)
        with mp.Pool(processes=processes) as pool:
            for done, result in enumerate(
                pool.imap_unordered(_assemble_worker, tasks), start=1
            ):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds, done, total)
        results.sort(key=lambda r: r.barcode)

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
