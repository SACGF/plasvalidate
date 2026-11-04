"""FASTQ reading and writing helpers.

ONT FASTQ is strictly 4 lines per record (header / sequence / '+' / quality);
these helpers assume that layout and do not handle line-wrapped sequences.
Both plain (``.fastq``) and gzipped (``.fastq.gz``) files are supported. Every gzip
stream in the engine and portal goes through :func:`gzip_open` (or
:func:`gzip_decompressor`), which uses ISA-L when python-isal is installed.
"""

from __future__ import annotations

import gzip
import logging
import math
import os
import zlib
from dataclasses import dataclass
from pathlib import Path
from typing import IO, Iterator

import numpy as np

log = logging.getLogger(__name__)


def _gzip_backend():
    """(gzip module, zlib module) for every gzip stream the engine and portal open: ISA-L's
    (python-isal) when it is installed, else the stdlib's. ISA-L writes the same format about
    2.5x faster at level 1 and reads it about 2.6x faster (409 MB of FASTQ: 6.6 s -> 2.6 s
    to write, 2.2 s -> 0.83 s to read), and the stdlib reads its files byte for byte."""
    try:
        from isal import igzip, isal_zlib
    except ImportError:
        return gzip, zlib
    return igzip, isal_zlib


_gzip, _zlib = _gzip_backend()

# What corrupt compressed data raises: zlib.error from the stdlib, ISA-L's own error (which
# is not a zlib.error) from python-isal. Catch this wherever zlib.error was caught.
ZLIB_ERRORS: tuple[type[Exception], ...] = tuple(dict.fromkeys((zlib.error, _zlib.error)))


def _level(compresslevel: int) -> int:
    """The backend's level for a stdlib gzip level. ISA-L has levels 0-3 (3 its best), so
    anything above 3 asks for its best, 3; the stdlib takes the level as given."""
    return min(compresslevel, 3) if _gzip is not gzip else compresslevel


def gzip_open(file, mode: str = "rb", *, compresslevel: int = 1, **kwargs):
    """``gzip.open`` through the faster backend. *file* is a path or an open binary file
    (a writer on a file object adds one gzip member and leaves the file open). Levels are
    the stdlib's (1 fastest, 9 smallest); see :func:`_level` for how ISA-L maps them."""
    return _gzip.open(file, mode, compresslevel=_level(compresslevel), **kwargs)


def gzip_decompressor():
    """A streaming decompressor for one gzip member (``zlib.decompressobj(31)``), from the
    same backend; it raises one of :data:`ZLIB_ERRORS` on corrupt data."""
    return _zlib.decompressobj(31)


# Recognised FASTQ file extensions (order matters for the ``.gz`` variants).
FASTQ_SUFFIXES: tuple[str, ...] = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
# Unaligned BAM, read through samtools (bam.py).
BAM_SUFFIX = ".bam"


def _max_read_bases(default: int = 1_000_000) -> int:
    """PLASVALIDATE_MAX_READ_BASES, or *default* when it is unset, not a number or below 1."""
    try:
        value = int(os.environ.get("PLASVALIDATE_MAX_READ_BASES", ""))
    except ValueError:
        return default
    return value if value > 0 else default


# The longest read iter_records loads. A plasmid read, a concatemer of a large plasmid
# included, is far shorter (tens of kb); a line of millions of bases is not sequencing data.
# Held whole, a read costs about 17 bytes of RAM per base (the strings, then mean_error_prob's
# float64 per base), so one 1 Gb "read" ran a worker out of memory. A longer read is skipped,
# read in pieces so it is never held whole, and counted. Read at call time, so tests can set it.
MAX_READ_BASES = _max_read_bases()
_SKIP_PIECE = 1 << 18           # characters read at a time while skipping an over-long line

# Phred offset for Sanger/Illumina 1.8+/ONT FASTQ.
_QUAL_OFFSET = 33
# Precomputed error probability for every possible quality byte, so mean quality
# is a table lookup + sum rather than a pow() per base.
_ERROR_PROB = np.array([
    10.0 ** (-(o - _QUAL_OFFSET) / 10.0) if o >= _QUAL_OFFSET else 1.0
    for o in range(256)
], dtype=np.float64)


def mean_error_prob(qual: str) -> float:
    """Mean per-base error probability for a quality string.

    The one place a read's mean error probability (and so its mean quality) is computed,
    so every step agrees on a read that sits on a threshold. numpy looks up each base's
    probability and a cumulative sum adds them left to right, the order the pure-Python
    loop this replaced used, so the result is the same float to the last bit; ``.mean()``
    and ``.sum()`` add pairwise and differ by about 1e-14. About twice as fast as the loop.
    """
    if not qual:
        return 1.0
    probs = _ERROR_PROB[np.frombuffer(qual.encode("ascii", "replace"), dtype=np.uint8)]
    return float(probs.cumsum()[-1]) / len(probs)


def mean_quality(qual: str) -> float:
    """Mean read quality as a Phred score.

    Computed the way fastcat/ONT report it: average the per-base error
    probabilities, then convert back to Phred (``-10*log10(mean_p)``). This is
    more meaningful than a naive mean of Phred scores.
    """
    p = mean_error_prob(qual)
    return -10.0 * math.log10(p) if p > 0 else 0.0


@dataclass(frozen=True, slots=True)
class FastqRecord:
    """A single FASTQ record with newlines stripped."""

    header: str  # includes the leading '@'
    seq: str
    plus: str  # includes the leading '+'
    qual: str

    @property
    def length(self) -> int:
        return len(self.seq)

    @property
    def mean_quality(self) -> float:
        return mean_quality(self.qual)


class FastqFormatError(ValueError):
    """A FASTQ file that is truncated or malformed."""


def is_gz(path: Path) -> bool:
    """True if *path* is gzipped by its name, in any case (.gz, .GZ)."""
    return str(path).lower().endswith(".gz")


def is_fastq(path: Path) -> bool:
    """True if *path* looks like a FASTQ file by extension, in any case (.fastq, .FQ.GZ).
    Hidden files are not reads: a macOS copy leaves ``._name.fastq.gz`` AppleDouble files
    beside the real ones, and concatenating one in failed the barcode."""
    return not path.name.startswith(".") and path.name.lower().endswith(FASTQ_SUFFIXES)


def is_bam(path: Path) -> bool:
    """True if *path* is a BAM file by extension, in any case: unaligned reads as Dorado writes
    them (bam.py turns them into FASTQ as a barcode's chunks are joined). Not hidden files."""
    return not path.name.startswith(".") and path.name.lower().endswith(BAM_SUFFIX)


def is_reads(path: Path) -> bool:
    """True if *path* is an input read file: FASTQ (any of FASTQ_SUFFIXES) or BAM."""
    return is_fastq(path) or is_bam(path)


def peek_reads(source: Path, n: int = 100) -> list[str]:
    """The header lines of the first *n* reads: of *source* itself when it is a read file, else
    of the first read chunk in a barcode folder in sorted order (as concat joins them). A BAM
    is read through bam.peek_fastq. [] when there are none, or they can't be read."""
    source = Path(source)
    if source.is_dir():
        chunks = sorted(p for p in source.iterdir() if p.is_file() and is_reads(p))
        if not chunks:
            return []
        source = chunks[0]
    if not source.is_file():
        return []
    if is_bam(source):
        from .bam import peek_fastq
        return peek_fastq(source, n)
    heads: list[str] = []
    try:
        with open_text(source) as fh:
            for i, line in enumerate(fh):
                if i % 4 == 0:
                    if len(heads) >= n:
                        break
                    heads.append(line.rstrip("\n"))
    except (OSError, EOFError, ValueError, *ZLIB_ERRORS):
        return heads
    return heads


def barcode_name(path: Path) -> str:
    """Barcode name from a per-barcode read file's path (strips the FASTQ or BAM suffix, any
    case)."""
    name = path.name
    for suffix in FASTQ_SUFFIXES + (BAM_SUFFIX,):
        if name.lower().endswith(suffix):
            return name[: -len(suffix)]
    return path.stem


def find_barcode_files(input_dir: Path) -> list[tuple[str, Path]]:
    """List (barcode_name, path) for each per-barcode FASTQ in *input_dir*."""
    return [
        (barcode_name(p), p)
        for p in sorted(input_dir.iterdir())
        if p.is_file() and is_fastq(p)
    ]


def open_text(path: Path, mode: str = "rt", *, compresslevel: int = 1) -> IO[str]:
    """Open *path* as a text stream, transparently handling gzip by extension.

    Default gzip level is 1: these are transient tmpfs intermediates (trim/subsample
    output) re-read once, so fast-and-slightly-bigger beats slow-and-small. Pass a
    higher ``compresslevel`` for anything durable.
    """
    if is_gz(path):
        return gzip_open(path, mode, compresslevel=compresslevel, encoding="utf-8")
    return open(path, mode, encoding="utf-8")


def _rest_of_line(readline) -> int:
    """Read past the rest of an over-long line, a piece at a time so it is never held whole.
    Returns how many characters that rest had, its newline not counted."""
    n = 0
    while True:
        piece = readline(_SKIP_PIECE)
        if not piece:
            return n
        if piece[-1] == "\n":
            return n + len(piece) - 1
        n += len(piece)


def iter_records(path: Path, *, too_long: "list[int] | None" = None) -> Iterator[FastqRecord]:
    """Yield :class:`FastqRecord` objects from a FASTQ file.

    Raises :class:`FastqFormatError` (a ``ValueError``) on a truncated final record or an
    obviously malformed header/separator line, so problems surface loudly rather than
    silently corrupting downstream steps.

    A record with a line longer than :data:`MAX_READ_BASES` (a read longer than that, in
    practice) is checked the same way but not yielded: each line is read at most that long,
    and the rest of an over-long one is passed over in pieces, so it is never held whole.
    Its read length is appended to *too_long* when given, for the caller to report;
    otherwise a warning gives their number once the file has been read.
    """
    cap = MAX_READ_BASES + 1        # a longer line fills a read of cap without its newline
    skipped = 0
    with open_text(path, "rt") as fh:
        readline = fh.readline
        while True:
            header = readline(cap)
            if not header:  # clean EOF
                break
            long_header = len(header) == cap and header[-1] != "\n"
            if long_header:
                _rest_of_line(readline)
            elif not header.strip():  # stray blank line (trailing/between records): skip, not truncation
                continue
            seq = readline(cap)
            seq_len = cap + _rest_of_line(readline) if len(seq) == cap and seq[-1] != "\n" else None
            plus = readline(cap)
            long_plus = len(plus) == cap and plus[-1] != "\n"
            if long_plus:
                _rest_of_line(readline)
            qual = readline(cap)
            qual_len = cap + _rest_of_line(readline) if len(qual) == cap and qual[-1] != "\n" else None
            if not qual:
                raise FastqFormatError(f"Truncated FASTQ record at end of {path}")

            if long_header or long_plus or seq_len is not None or qual_len is not None:
                # the same checks as a record that is kept, on what was read of it
                if not header.startswith("@"):
                    raise FastqFormatError(f"Malformed FASTQ header in {path}: {header[:40]!r}")
                if not plus.startswith("+"):
                    raise FastqFormatError(f"Malformed FASTQ separator in {path}: {plus[:40]!r}")
                n_seq = len(seq.rstrip("\n")) if seq_len is None else seq_len
                n_qual = len(qual.rstrip("\n")) if qual_len is None else qual_len
                if n_seq != n_qual:
                    raise FastqFormatError(
                        f"Sequence/quality length mismatch in {path} for {header[:40]!r}"
                    )
                skipped += 1
                if too_long is not None:
                    too_long.append(n_seq)
                continue

            header = header.rstrip("\n")
            seq = seq.rstrip("\n")
            plus = plus.rstrip("\n")
            qual = qual.rstrip("\n")

            if not header.startswith("@"):
                raise FastqFormatError(f"Malformed FASTQ header in {path}: {header[:40]!r}")
            if not plus.startswith("+"):
                raise FastqFormatError(f"Malformed FASTQ separator in {path}: {plus[:40]!r}")
            if len(seq) != len(qual):
                raise FastqFormatError(
                    f"Sequence/quality length mismatch in {path} for {header[:40]!r}"
                )

            yield FastqRecord(header, seq, plus, qual)
    if skipped and too_long is None:
        log.warning("%s: skipped %d read(s) longer than %s bases (PLASVALIDATE_MAX_READ_BASES)",
                    path, skipped, f"{cap - 1:,}")


def write_record(fh: IO[str], record: FastqRecord) -> None:
    """Write a single record as 4 newline-terminated lines."""
    fh.write(record.header)
    fh.write("\n")
    fh.write(record.seq)
    fh.write("\n")
    fh.write(record.plus)
    fh.write("\n")
    fh.write(record.qual)
    fh.write("\n")


def read_totals(reads_path: Path) -> "tuple[int, int] | None":
    """(reads, bases) for *reads_path* from the trim stage's ``stats.tsv``, which counted
    exactly this file (reads_out/bases_out). None when it isn't there, e.g. a stand-alone
    run, in which case the caller has to count for itself."""
    from .tsv import read_tsv

    stats = Path(reads_path).parent / "stats.tsv"
    if not stats.exists():
        return None
    barcode = Path(reads_path).name.split(".")[0]
    try:
        header, rows = read_tsv(stats)
        col = {name: i for i, name in enumerate(header)}
        bc_i, r_i, b_i = col["barcode"], col["reads_out"], col["bases_out"]
        for row in rows:
            if len(row) > max(bc_i, r_i, b_i) and row[bc_i] == barcode:
                return int(row[r_i]), int(row[b_i])
    except (OSError, KeyError, ValueError, IndexError):
        return None
    return None


def read_hash(rec: "FastqRecord") -> float:
    """Where a read falls in [0, 1) by the md5 of its ID (the header's first word), the way
    refine orders reads: fixed per read, whatever the file order."""
    import hashlib

    name = rec.header[1:].split()[0] if rec.header else ""
    return int.from_bytes(hashlib.md5(name.encode()).digest()[:8], "big") / 2 ** 64


def totals(reads_path: Path) -> tuple[int, int]:
    """(reads, bases) in *reads_path*: from the trim stats (read_totals) when they are there,
    else counted."""
    totals = read_totals(reads_path)
    if totals is not None:
        return totals
    reads = bases = 0
    for rec in iter_records(reads_path):
        reads += 1
        bases += rec.length
    return reads, bases


# The most read bases hash_ordered_reads holds at once, one batch of reads (about 60 MB).
WALK_BATCH_BASES = 50_000_000


def hash_ordered_reads(reads_path: Path, L: int, max_depth: float):
    """Every read of *reads_path* in hash order (read_hash), as ``FastqRecord``s without
    qualities, for a check that stops once its reads have aligned ``max_depth`` x ``L``
    bases of the plasmid: the same reads in any file order are met in the same order, so the
    check stops at the same read (greedy clustering and first-N samples depend on the order).

    The reads come in batches by hash range, one pass over the file each, so memory is one
    batch, not the run. The first batch holds about twice the bases the cap needs, enough
    when most of the bases are plasmid; each further batch is twice as wide as the last, up to
    WALK_BATCH_BASES. A run that is half host DNA takes two passes. The stop is the caller's:
    the totals only size the batches, so they can't change which reads are met."""
    _, total_bases = totals(reads_path)
    total_bases = max(total_bases, 1)
    need = max_depth * L if max_depth and max_depth > 0 and L > 0 else total_bases
    limit = WALK_BATCH_BASES / total_bases
    width = min(2.0 * need / total_bases, limit)
    lo = 0.0
    while True:
        hi = lo + width
        last = hi > 1.0 - 1e-9                 # sums of float widths can fall a hair short
        batch = []
        for rec in iter_records(reads_path):
            h = read_hash(rec)
            if h >= lo and (last or h < hi):
                batch.append((h, rec.header, rec.seq))
        batch.sort()
        for _, header, seq in batch:
            yield FastqRecord(header, seq, "+", "")
        if last:
            return
        lo, width = hi, min(2.0 * width, limit)


def even_sample(reads_path: Path, L: int, max_depth: float):
    """Every-k-th-read sampler sized to ~``max_depth`` x of an ``L`` bp sequence, and the
    read-file totals.

    Returns ``(keep, reads_total)`` where ``keep(i)`` says whether read ``i`` (0-based, file
    order) is used. Taking every k-th read rather than the first N spreads the sample over
    the whole run, so a sample is not one corner of the flow cell. With no cap it does no
    counting at all and returns ``reads_total=None``; with a cap it reads the totals from the
    trim stats (same file, already counted) and only falls back to a counting pass when those
    aren't available.
    """
    if not max_depth or max_depth <= 0 or L <= 0:
        return (lambda i: True), None
    totals = read_totals(reads_path)
    if totals is not None:
        total_reads, total_bases = totals
    else:
        total_reads = total_bases = 0
        for rec in iter_records(reads_path):
            total_reads += 1
            total_bases += rec.length
    if total_bases <= max_depth * L:
        return (lambda i: True), total_reads
    k = math.ceil(total_bases / (max_depth * L))
    return (lambda i: i % k == 0), total_reads
