"""BAM input: reads as Dorado writes them by default (and MinKNOW's ``bam_pass``), unaligned or
aligned to a reference.

A BAM chunk is turned into FASTQ text by ``samtools fastq`` (samtools comes with Medaka) as
the barcode's chunks are joined (steps/concat.py), so every later step reads FASTQ as before.
The read tags Dorado writes in its own FASTQ header are copied into the comment, so a BAM gives
the same header as ``dorado basecaller --emit-fastq``: in particular ``RG:Z:``, which names the
basecaller model Medaka picks its model from (polish._basecaller_signature). Long per-base
arrays (the move table ``mv``, modified bases ``MM``/``ML``) are left out.

An unaligned BAM is read exactly as before 1.3.1. An aligned BAM (one with ``@SQ`` reference
lines) is read through its primary and unmapped records (``-F 0x900``: secondary and
supplementary records are left out), and reverse-strand reads are turned back, as samtools
does. It is refused when any primary record is hard-clipped: those reads have lost their
clipped bases, so they are not the reads as sequenced. Hard clips in supplementary records
don't matter, since those are left out. Its reads come in coordinate order, so a knife-edge
clone can come out differently from its FASTQ (the subsample draw and Medaka's depth sample
follow file order); the verdicts are expected to match.
"""

from __future__ import annotations

import logging
import shutil
import subprocess
from pathlib import Path
from typing import IO

log = logging.getLogger(__name__)

# Dorado's read tags in its FASTQ header (dorado basecaller --emit-fastq), in its order.
FASTQ_TAGS = "qs,du,ns,ts,mx,ch,st,rn,fn,sm,sd,sv,dx,RG"
_TIMEOUT = 3600
# secondary (0x100) and supplementary (0x800) records: left out of an aligned BAM
_NOT_PRIMARY = "0x900"


class BamInputError(ValueError):
    """A BAM that can't be used as reads: hard-clipped, unreadable, or samtools is missing."""


def _samtools() -> str:
    exe = shutil.which("samtools")
    if exe is None:
        raise BamInputError("reading BAM needs samtools, which is not installed here; "
                            "convert it with 'samtools fastq', or basecall with --emit-fastq")
    return exe


def _hard_clipped(path: Path, error: str) -> BamInputError:
    return BamInputError(
        f"{path.name} is aligned with hard clipping: {error} of its reads have lost their "
        "clipped bases, so they are not the reads as sequenced. Give the unaligned BAM from "
        "basecalling, FASTQ, or a BAM aligned with soft clipping")


def _count_hard_clipped(path: Path) -> int:
    """Primary records with an ``H`` in their CIGAR, every one counted."""
    out = subprocess.run([_samtools(), "view", "-c", "-F", _NOT_PRIMARY, "-e", 'cigar=~"H"',
                          str(path)], capture_output=True, text=True, timeout=_TIMEOUT)
    if out.returncode != 0:
        err = out.stderr.strip()
        if "invalid option" in err or "unrecognized option" in err:
            raise BamInputError("reading an aligned BAM needs samtools 1.12 or later")
        why = (err.splitlines() or ["failed"])[-1]
        raise BamInputError(f"{path.name}: cannot read it to the end ({why})")
    try:
        return int(out.stdout.strip() or 0)
    except ValueError:
        raise BamInputError(f"{path.name}: samtools gave no count") from None


def _sample_hard_clipped(path: Path, n: int) -> int:
    """Hard-clipped records among the first *n* primary records (a quick look)."""
    found = 0
    with subprocess.Popen([_samtools(), "view", "-F", _NOT_PRIMARY, str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True) as proc:
        assert proc.stdout is not None
        try:
            for i, line in enumerate(proc.stdout):
                if i >= n:
                    break
                cols = line.split("\t", 6)
                if len(cols) > 5 and "H" in cols[5]:
                    found += 1
        finally:
            proc.kill()
    return found


def check_usable(path: Path, *, sample: int | None = None) -> bool:
    """True for an aligned BAM, False for an unaligned one; BamInputError for one that can't
    be read, or whose primary records are hard-clipped. ``sample=N`` looks at the first N
    primary records only (the portal's quick check at upload); None counts them all."""
    try:
        out = subprocess.run([_samtools(), "view", "-H", str(path)], capture_output=True,
                             text=True, timeout=120)
    except (OSError, subprocess.SubprocessError) as exc:
        raise BamInputError(f"{path.name}: samtools could not read it ({exc})") from exc
    if out.returncode != 0:
        why = (out.stderr.strip().splitlines() or ["not a BAM file"])[-1]
        raise BamInputError(f"{path.name}: not a readable BAM file ({why})")
    if not any(line.startswith("@SQ") for line in out.stdout.splitlines()):
        return False
    try:
        n = _sample_hard_clipped(path, sample) if sample is not None \
            else _count_hard_clipped(path)
    except (OSError, subprocess.SubprocessError) as exc:
        raise BamInputError(f"{path.name}: samtools could not read it ({exc})") from exc
    if n:
        raise _hard_clipped(path, f"{n:,}")
    return True


def _fastq_cmd(path: Path, aligned: bool, tags: str = FASTQ_TAGS) -> list[str]:
    # -F 0x900 is samtools fastq's default anyway; it is given only for an aligned BAM so the
    # unaligned command stays the one from before 1.3.1, byte for byte
    return [_samtools(), "fastq", *(["-F", _NOT_PRIMARY] if aligned else []), "-T", tags,
            str(path)]


def write_fastq(path: Path, out: IO[bytes]) -> None:
    """Write *path*'s reads to *out* as FASTQ text (BamInputError if it can't be read)."""
    aligned = check_usable(path)
    if aligned:
        log.info("%s/%s is aligned to a reference: its primary records are read (secondary "
                 "and supplementary records are left out)", path.parent.name, path.name)
    with subprocess.Popen(_fastq_cmd(path, aligned),
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE) as proc:
        assert proc.stdout is not None
        shutil.copyfileobj(proc.stdout, out, 1 << 20)
        try:
            _, err = proc.communicate(timeout=_TIMEOUT)
        except subprocess.TimeoutExpired:
            proc.kill()
            raise BamInputError(f"{path.name}: samtools took too long") from None
    if proc.returncode != 0:
        why = (err.decode("utf-8", "replace").strip().splitlines() or ["failed"])[-1]
        raise BamInputError(f"{path.name}: cannot read it to the end ({why})")


def peek_fastq(path: Path, n: int = 100) -> list[str]:
    """The FASTQ header lines (with the RG tag) of the first *n* reads of *path*, or [] when
    it can't be read. For telling which basecaller made the reads without converting them."""
    try:
        exe = _samtools()
    except BamInputError:
        return []
    heads: list[str] = []
    try:
        with subprocess.Popen([exe, "fastq", "-T", "RG", str(path)], stdout=subprocess.PIPE,
                              stderr=subprocess.DEVNULL, text=True) as proc:
            assert proc.stdout is not None
            try:
                for i, line in enumerate(proc.stdout):
                    if i % 4 == 0:
                        if len(heads) >= n:
                            break
                        heads.append(line.rstrip("\n"))
            finally:
                proc.kill()
    except OSError:
        return []
    return heads
