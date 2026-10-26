"""Unaligned BAM input: reads as Dorado writes them by default (and MinKNOW's ``bam_pass``).

A BAM chunk is turned into FASTQ text by ``samtools fastq`` (samtools comes with Medaka) as
the barcode's chunks are joined (steps/concat.py), so every later step reads FASTQ as before.
The read tags Dorado writes in its own FASTQ header are copied into the comment, so a BAM gives
the same header as ``dorado basecaller --emit-fastq``: in particular ``RG:Z:``, which names the
basecaller model Medaka picks its model from (polish._basecaller_signature). Long per-base
arrays (the move table ``mv``, modified bases ``MM``/``ML``) are left out.

An aligned BAM (one with ``@SQ`` reference lines) is refused: its reads may be clipped,
split or reverse-complemented to the reference, so they are not the reads as sequenced.
"""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path
from typing import IO

# Dorado's read tags in its FASTQ header (dorado basecaller --emit-fastq), in its order.
FASTQ_TAGS = "qs,du,ns,ts,mx,ch,st,rn,fn,sm,sd,sv,dx,RG"
_TIMEOUT = 3600


class BamInputError(ValueError):
    """A BAM that can't be used as reads: aligned, unreadable, or samtools is missing."""


def _samtools() -> str:
    exe = shutil.which("samtools")
    if exe is None:
        raise BamInputError("reading BAM needs samtools, which is not installed here; "
                            "convert it with 'samtools fastq', or basecall with --emit-fastq")
    return exe


def check_unaligned(path: Path) -> None:
    """Raise BamInputError unless *path* is a readable, unaligned BAM."""
    try:
        out = subprocess.run([_samtools(), "view", "-H", str(path)], capture_output=True,
                             text=True, timeout=120)
    except (OSError, subprocess.SubprocessError) as exc:
        raise BamInputError(f"{path.name}: samtools could not read it ({exc})") from exc
    if out.returncode != 0:
        why = (out.stderr.strip().splitlines() or ["not a BAM file"])[-1]
        raise BamInputError(f"{path.name}: not a readable BAM file ({why})")
    if any(line.startswith("@SQ") for line in out.stdout.splitlines()):
        raise BamInputError(
            f"{path.name} is aligned to a reference: its reads may be clipped or split to fit "
            "it. Give the unaligned BAM from basecalling (or FASTQ) instead")


def write_fastq(path: Path, out: IO[bytes]) -> None:
    """Write *path*'s reads to *out* as FASTQ text (BamInputError if it can't be read)."""
    check_unaligned(path)
    with subprocess.Popen([_samtools(), "fastq", "-T", FASTQ_TAGS, str(path)],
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
