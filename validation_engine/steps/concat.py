"""Step 1 — concatenate FASTQ chunks per barcode.

A MinKNOW run writes each barcode's reads as several hourly ``.fastq.gz``
chunks. This step merges the chunks *within* each barcode into a single file per
barcode (barcodes are never merged with one another).

Concatenation is done at the **byte level**: gzip members concatenate into a
single valid gzip stream (the same trick as ``cat a.gz b.gz > c.gz``), so no
decompression or re-compression happens and throughput matches ``cat``. Per-read
statistics (counts, lengths, quality) are produced by a later dedicated stats
step rather than here, to keep this step I/O-bound and fast.
"""

from __future__ import annotations

import gzip
import logging
import multiprocessing as mp
import os
import shutil
import time
from dataclasses import dataclass
from pathlib import Path
from typing import IO, TYPE_CHECKING

from ..fastq import is_fastq

if TYPE_CHECKING:
    from ..progress import BarcodeProgress

log = logging.getLogger(__name__)

# Barcode directories that are not client samples and are excluded by default.
_NON_SAMPLE_DIRS = {"unclassified"}

# Copy buffer for byte-level concatenation.
_BUFSIZE = 1024 * 1024  # 1 MiB

# gzip level for the compress-on-the-fly path (plain input -> .gz output). This is a
# transient tmpfs intermediate re-read once by the next stage, so level 9 (GzipFile's
# default) is pure waste — level 1 compresses ~5x faster for ~25% larger output, which
# on tmpfs is free. Decompression speed is level-independent, so nothing downstream pays.
_GZIP_LEVEL = 1


@dataclass
class BarcodeConcat:
    """Result of concatenating one barcode."""

    barcode: str
    output: Path
    n_chunks: int
    n_bytes: int
    seconds: float = 0.0


def resolve_input_dir(input_dir: Path) -> Path:
    """Return the directory that actually holds the ``barcode*`` subdirectories.

    Accepts either the ``fastq_pass`` directory directly, or a parent that
    contains a ``fastq_pass`` (e.g. a MinKNOW run folder) for convenience.
    """
    if _has_barcode_dirs(input_dir):
        return input_dir
    candidate = input_dir / "fastq_pass"
    if candidate.is_dir() and _has_barcode_dirs(candidate):
        log.info("Using %s", candidate)
        return candidate
    return input_dir


def _has_barcode_dirs(directory: Path) -> bool:
    return any(
        child.is_dir() and child.name.lower().startswith("barcode")
        for child in directory.iterdir()
    )


def find_barcode_dirs(input_dir: Path, *, include_unclassified: bool = False) -> list[Path]:
    """List the per-barcode input directories, sorted by name."""
    dirs: list[Path] = []
    for child in sorted(input_dir.iterdir()):
        if not child.is_dir():
            continue
        name = child.name.lower()
        if name.startswith("barcode"):
            dirs.append(child)
        elif name in _NON_SAMPLE_DIRS:
            if include_unclassified:
                dirs.append(child)
            else:
                log.info("Skipping %s (use --include-unclassified to keep)", child.name)
    return dirs


def _append_chunk(chunk: Path, out: IO[bytes], out_compressed: bool) -> None:
    """Append one chunk to the output stream, transcoding only if necessary.

    When the chunk's compression matches the output's, raw bytes are copied
    (fast path — this is the ``cat`` case). Otherwise the chunk is decompressed
    or compressed on the fly, still without per-record parsing.
    """
    in_compressed = str(chunk).endswith(".gz")
    if in_compressed == out_compressed:
        # Same container: copy raw bytes. For .gz this yields a valid
        # multi-member gzip stream; for plain FASTQ it is a plain concatenation.
        with open(chunk, "rb") as fin:
            shutil.copyfileobj(fin, out, _BUFSIZE)
    elif in_compressed:
        # gz input, plain output: decompress bytes into the output.
        with gzip.open(chunk, "rb") as fin:
            shutil.copyfileobj(fin, out, _BUFSIZE)
    else:
        # plain input, gz output: write this chunk as its own gzip member.
        gz = gzip.GzipFile(fileobj=out, mode="wb", compresslevel=_GZIP_LEVEL)
        try:
            with open(chunk, "rb") as fin:
                shutil.copyfileobj(fin, gz, _BUFSIZE)
        finally:
            gz.close()


def concat_barcode(
    barcode_dir: Path,
    out_path: Path,
    *,
    compress: bool = True,
    progress: "BarcodeProgress | None" = None,
) -> BarcodeConcat:
    """Byte-level concatenation of one barcode's FASTQ chunks into *out_path*."""
    chunks = sorted(p for p in barcode_dir.iterdir() if p.is_file() and is_fastq(p))
    total = len(chunks)
    if progress is not None:
        progress.start(barcode_dir.name, total)

    start = time.perf_counter()
    # One chunk already in the output's container (the usual web upload: a single FASTQ per
    # barcode) needs no rewrite at all - hardlink it. The bytes are identical either way, and
    # the link costs nothing instead of copying hundreds of MB. Unlinking the copy later (the
    # portal frees it once trim has run) leaves the uploaded file untouched, as it is a
    # separate name for the same inode. Falls back to copying across filesystems.
    linked = False
    if total == 1 and str(chunks[0]).endswith(".gz") == bool(compress):
        try:
            out_path.unlink(missing_ok=True)
            os.link(chunks[0], out_path)
            linked = True
            if progress is not None:
                progress.update(1)
        except OSError:
            linked = False
    if not linked:
        with open(out_path, "wb") as out:
            for i, chunk in enumerate(chunks, start=1):
                _append_chunk(chunk, out, compress)
                if progress is not None:
                    progress.update(i)
    elapsed = time.perf_counter() - start

    n_bytes = out_path.stat().st_size
    if progress is not None:
        progress.finish()
    return BarcodeConcat(barcode_dir.name, out_path, total, n_bytes, elapsed)


def _concat_worker(task: tuple[Path, Path, bool]) -> BarcodeConcat:
    """Picklable entry point for one barcode in a worker process (no progress)."""
    barcode_dir, out_path, compress = task
    return concat_barcode(barcode_dir, out_path, compress=compress, progress=None)


def run(
    input_dir: Path,
    output_dir: Path,
    *,
    processes: int = 1,
    include_unclassified: bool = False,
    compress: bool = True,
    progress: "BarcodeProgress | None" = None,
) -> list[BarcodeConcat]:
    """Run Step 1 over every barcode found under *input_dir*.

    With ``processes == 1`` barcodes are concatenated serially with inline
    per-chunk progress. With ``processes > 1`` they are concatenated in parallel
    across a process pool (barcodes are independent), and progress is reported as
    a completion line per barcode as each finishes.
    """
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    resolved = resolve_input_dir(input_dir)
    processes = max(1, processes)

    barcode_dirs = find_barcode_dirs(resolved, include_unclassified=include_unclassified)
    if not barcode_dirs:
        raise FileNotFoundError(
            f"No barcode directories found under {resolved} "
            "(expected 'barcode*' subfolders, e.g. a fastq_pass directory)."
        )

    output_dir.mkdir(parents=True, exist_ok=True)
    ext = ".fastq.gz" if compress else ".fastq"
    tasks = [(bdir, output_dir / f"{bdir.name}{ext}", compress) for bdir in barcode_dirs]

    results: list[BarcodeConcat] = []
    if processes == 1:
        for bdir, out_path, comp in tasks:
            results.append(concat_barcode(bdir, out_path, compress=comp, progress=progress))
    else:
        with mp.Pool(processes=processes) as pool:
            # imap_unordered yields results as each barcode finishes, so progress
            # reflects real completion order.
            for result in pool.imap_unordered(_concat_worker, tasks):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, result.n_chunks, result.seconds)
        # Parallel completion order is nondeterministic; restore barcode order.
        results.sort(key=lambda r: r.barcode)

    return results
