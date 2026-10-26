"""Step 1 — concatenate FASTQ chunks per barcode.

A MinKNOW run writes each barcode's reads as several hourly ``.fastq.gz``
chunks (or unaligned ``.bam`` ones, which bam.py turns into FASTQ text here). This step merges the chunks *within* each barcode into a single file per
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
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import IO, TYPE_CHECKING

from ..bam import BamInputError, write_fastq as bam_to_fastq
from ..fastq import (ZLIB_ERRORS, FastqFormatError, gzip_open, is_bam, is_gz, is_reads,
                     iter_records, open_text, write_record)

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


# What a damaged chunk raises when read: a truncated or corrupt gzip stream, or FASTQ text
# that stops mid-record or is not FASTQ at all.
READ_ERRORS = (FastqFormatError, EOFError, gzip.BadGzipFile, *ZLIB_ERRORS, UnicodeDecodeError)


class NoReadsError(ValueError):
    """A barcode folder holding no FASTQ file at all."""


class ChunkReadError(ValueError):
    """A FASTQ chunk that cannot be read to the end (truncated or corrupt)."""


@dataclass
class BarcodeConcat:
    """Result of concatenating one barcode."""

    barcode: str
    output: Path
    n_chunks: int
    n_bytes: int
    seconds: float = 0.0
    # (chunk name, complete reads kept, error) for each chunk a salvage pass cut short
    salvaged: list[tuple[str, int, str]] = field(default_factory=list)


def _no_reads_message(barcode_dir: Path) -> str:
    """Why *barcode_dir* has no reads, naming what it holds instead."""
    others = [p for p in barcode_dir.iterdir() if p.is_file() and not p.name.startswith(".")]
    if not others:
        return f"no FASTQ reads in {barcode_dir}: the folder is empty"
    kinds = Counter("".join(p.suffixes[-2:]).lower() or p.name for p in others)
    found = ", ".join(f"{n} {k} file(s)" for k, n in kinds.most_common(4))
    hint = ""
    if any(".sam" in k or ".cram" in k for k in kinds):
        hint = "; SAM/CRAM is not supported: give FASTQ or unaligned BAM"
    elif any(k.endswith((".fasta", ".fa", ".fna")) or k.endswith((".fasta.gz", ".fa.gz"))
             for k in kinds):
        hint = "; FASTA reads have no qualities and are not supported"
    elif any(k.endswith((".bz2", ".xz", ".zip")) for k in kinds):
        hint = "; only plain or gzipped FASTQ is supported"
    return f"no FASTQ reads in {barcode_dir}: found {found}{hint}"


def resolve_input_dir(input_dir: Path) -> Path:
    """Return the directory that actually holds the ``barcode*`` subdirectories.

    Accepts either the ``fastq_pass`` (or ``bam_pass``) directory directly, or a parent that
    contains one (e.g. a MinKNOW run folder) for convenience.
    """
    if _has_barcode_dirs(input_dir):
        return input_dir
    for name in ("fastq_pass", "bam_pass"):
        candidate = input_dir / name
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
    or compressed on the fly, still without per-record parsing. A BAM chunk is
    written as FASTQ text (bam.py), compressed as its own member for a gzip output.
    """
    if is_bam(chunk):
        if not out_compressed:
            bam_to_fastq(chunk, out)
            return
        gz = gzip_open(out, "wb", compresslevel=_GZIP_LEVEL)
        try:
            bam_to_fastq(chunk, gz)
        finally:
            gz.close()
        return
    in_compressed = is_gz(chunk)
    if in_compressed == out_compressed:
        # Same container: copy raw bytes. For .gz this yields a valid
        # multi-member gzip stream; for plain FASTQ it is a plain concatenation.
        with open(chunk, "rb") as fin:
            shutil.copyfileobj(fin, out, _BUFSIZE)
    elif in_compressed:
        # gz input, plain output: decompress bytes into the output.
        with gzip_open(chunk, "rb") as fin:
            shutil.copyfileobj(fin, out, _BUFSIZE)
    else:
        # plain input, gz output: write this chunk as its own gzip member.
        gz = gzip_open(out, "wb", compresslevel=_GZIP_LEVEL)
        try:
            with open(chunk, "rb") as fin:
                shutil.copyfileobj(fin, gz, _BUFSIZE)
        finally:
            gz.close()


def _salvage_chunk(chunk: Path, out: IO[str]) -> tuple[int, str | None]:
    """Copy *chunk* record by record, stopping at the first unreadable byte. Returns
    ``(complete reads written, error or None)``."""
    kept = 0
    text = chunk
    try:
        if is_bam(chunk):            # as FASTQ first; what samtools can't read is lost
            text = out_path_for_bam(chunk)
            with open(text, "wb") as fh:
                bam_to_fastq(chunk, fh)
        for rec in iter_records(text):
            write_record(out, rec)
            kept += 1
    except (*READ_ERRORS, BamInputError) as exc:
        return kept, f"{type(exc).__name__}: {exc}"
    finally:
        if text is not chunk:
            Path(text).unlink(missing_ok=True)
    return kept, None


def out_path_for_bam(chunk: Path) -> Path:
    """Where a salvage pass writes a BAM chunk's FASTQ for a moment: the temporary folder,
    never beside the user's reads (the input folder may not be writable)."""
    import tempfile
    fd, name = tempfile.mkstemp(prefix=f".{chunk.stem}.", suffix=".fastq")
    os.close(fd)
    return Path(name)


def _salvage(chunks: list[Path], out_path: Path, barcode_dir: Path) -> list[tuple[str, int, str]]:
    """Re-read every chunk record by record into *out_path*, keeping all complete reads.

    The byte-level fast path cannot tell where a damaged chunk goes wrong (a raw gzip copy
    does not decompress at all); this slower pass runs only after a read error, keeps every
    complete record, and names each chunk it had to cut short."""
    salvaged: list[tuple[str, int, str]] = []
    total = 0
    with open_text(out_path, "wt") as out:
        for chunk in chunks:
            kept, err = _salvage_chunk(chunk, out)
            total += kept
            if err is not None:
                salvaged.append((chunk.name, kept, err))
                log.warning("%s: %s is damaged (%s); kept its %d complete read(s)",
                            barcode_dir.name, chunk.name, err, kept)
    if total == 0:
        detail = "; ".join(f"{name}: {err}" for name, _kept, err in salvaged)
        raise ChunkReadError(f"no readable reads in {barcode_dir}: {detail}")
    return salvaged


def concat_barcode(
    barcode_dir: Path,
    out_path: Path,
    *,
    compress: bool = True,
    salvage: bool = False,
    progress: "BarcodeProgress | None" = None,
) -> BarcodeConcat:
    """Concatenate one barcode's FASTQ chunks into *out_path*.

    Normally byte-level (see the module docstring). A chunk that cannot be read to the end
    raises :class:`ChunkReadError` naming it; ``salvage=True`` instead re-reads every chunk
    record by record and keeps all complete reads. A folder with no FASTQ at all raises
    :class:`NoReadsError` saying what it holds instead.
    """
    chunks = sorted(p for p in barcode_dir.iterdir() if p.is_file() and is_reads(p))
    total = len(chunks)
    if not chunks:
        raise NoReadsError(_no_reads_message(barcode_dir))
    if progress is not None:
        progress.start(barcode_dir.name, total)

    start = time.perf_counter()
    # The output may be a hardlink to a raw chunk from an earlier run: writing through it
    # would overwrite the user's reads, so drop the name first.
    out_path.unlink(missing_ok=True)
    if salvage:
        salvaged = _salvage(chunks, out_path, barcode_dir)
        if progress is not None:
            progress.finish()
        return BarcodeConcat(barcode_dir.name, out_path, total, out_path.stat().st_size,
                             time.perf_counter() - start, salvaged)
    # One chunk already in the output's container (the usual web upload: a single FASTQ per
    # barcode) needs no rewrite at all - hardlink it. The bytes are identical either way, and
    # the link costs nothing instead of copying hundreds of MB. Unlinking the copy later (the
    # portal frees it once trim has run) leaves the uploaded file untouched, as it is a
    # separate name for the same inode. Falls back to copying across filesystems.
    # A single PLAIN chunk is linked as plain .fastq even when gzip is wanted: gzip exists to
    # save disk, and a link takes none, while gzipping it cost CPU for nothing (41 s over 16
    # profiled barcodes) and every later reader would have had to decompress it again.
    linked = False
    if total == 1 and not is_bam(chunks[0]) and (is_gz(chunks[0]) == bool(compress)
                                                  or not is_gz(chunks[0])):
        target = out_path
        if not is_gz(chunks[0]) and is_gz(out_path):
            target = out_path.with_name(out_path.name[:-3])     # barcode.fastq.gz -> .fastq
        try:
            target.unlink(missing_ok=True)
            os.link(chunks[0], target)
            linked = True
            out_path = target
            if progress is not None:
                progress.update(1)
        except OSError:
            linked = False
    if not linked:
        with open(out_path, "wb") as out:
            for i, chunk in enumerate(chunks, start=1):
                try:
                    _append_chunk(chunk, out, compress)
                except BamInputError:
                    raise                   # aligned, or no samtools: salvage can't help
                except READ_ERRORS as exc:
                    raise ChunkReadError(
                        f"{barcode_dir.name}: cannot read {chunk.name} to the end "
                        f"({type(exc).__name__}: {exc})") from exc
                if progress is not None:
                    progress.update(i)
    elapsed = time.perf_counter() - start

    n_bytes = out_path.stat().st_size
    if progress is not None:
        progress.finish()
    return BarcodeConcat(barcode_dir.name, out_path, total, n_bytes, elapsed)


def _concat_or_skip(barcode_dir: Path, out_path: Path, compress: bool,
                    progress) -> BarcodeConcat | None:
    """One barcode of a multi-barcode run: a folder with no FASTQ (or only an aligned BAM) is
    skipped with a warning rather than stopping every other barcode."""
    try:
        return concat_barcode(barcode_dir, out_path, compress=compress, progress=progress)
    except (NoReadsError, BamInputError) as exc:
        log.warning("skipping %s: %s", barcode_dir.name, exc)
        return None


def _concat_worker(task: tuple[Path, Path, bool]) -> BarcodeConcat | None:
    """Picklable entry point for one barcode in a worker process (no progress)."""
    barcode_dir, out_path, compress = task
    return _concat_or_skip(barcode_dir, out_path, compress, None)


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
            result = _concat_or_skip(bdir, out_path, comp, progress)
            if result is not None:
                results.append(result)
    else:
        with mp.Pool(processes=processes) as pool:
            # imap_unordered yields results as each barcode finishes, so progress
            # reflects real completion order.
            for result in pool.imap_unordered(_concat_worker, tasks):
                if result is None:
                    continue
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, result.n_chunks, result.seconds)
        # Parallel completion order is nondeterministic; restore barcode order.
        results.sort(key=lambda r: r.barcode)

    return results
