"""Read-guided consensus for a `size_conflict` (Feature 13).

When Flye collapses a plasmid (a tandem/repeat array squashed to one copy, or a dimer
halved) but the READS themselves span the whole molecule — bc75: ~54% of reads are
full-length — the correct sequence is present in the reads even though every assembler
draft is the wrong length. This step recovers it WITHOUT an assembler:

  1. select the **full-length** reads (length within a window of the read-length
     ``predicted`` size — one full turn of the circle);
  2. orient them to a common frame (a circular plasmid read starts at a random locus, so
     align each to a seed read's DOUBLED sequence, reverse-complement minus-strand reads,
     and rotate to the seed origin);
  3. take an **abPOA** consensus of the oriented reads (a partial-order alignment collapses
     the ~5-10% ONT error to a clean draft);
  4. trim the circular seam.

The result is a full-length **draft** that is then handed to the SAME downstream path as
any other consensus: the read-anchored refine step (08b) realigns every read and majority-
calls it, Medaka polishes it, and — crucially — the size anchor re-checks it. So this can
only recover the real molecule or leave the barcode honestly ``size_conflict``: it never
ships the collapsed length as if it were confident (hard-won rule #4).

``mappy`` (orientation) and ``pyabpoa`` (POA) are imported lazily, so this module imports
under plain Windows Python and the pure logic (read selection, gating, seam trim, the
orchestration) is unit-tested with injected fakes. The heavy path runs in WSL.
"""

from __future__ import annotations

import logging
import statistics
from dataclasses import dataclass
from pathlib import Path

from ..fastq import iter_records
from .reconcile import _exact_terminal_overlap
from .reorient import revcomp

log = logging.getLogger(__name__)


@dataclass(frozen=True)
class ReadConsensusParams:
    window_low: float = 0.85      # a read counts as full-length in [low, high] x predicted
    window_high: float = 1.5      # (upper bound excludes 2x dimers / long chimeras)
    min_reads: int = 10           # need at least this many full-length reads to try
    min_fraction: float = 0.15    # ...and they must be at least this fraction of all reads
    max_reads: int = 60           # cap the POA input (abPOA is O(n*L); more adds little)
    min_align_fraction: float = 0.5   # a read must align over >= this fraction to be oriented
    overlap_cap: int = 300        # bp; circular seam trim cap (matches reconcile)
    wrap_margin: float = 0.05     # a read is rotated if it starts >= this x length from the seed origin
    min_wrap_fraction: float = 0.75   # ...and at least this share of oriented reads must be
                                      # (a linear molecule's reads: ~0.5; a circle's: 0.85-0.97)


@dataclass
class ReadConsensusResult:
    barcode: str
    sequence: str | None
    length: int | None
    circular: bool
    n_full_length: int            # full-length reads found
    n_used: int                   # reads that oriented + went into the POA
    # "ok" | "no_prediction" | "too_few_full_length" | "no_seed" | "orient_failed"
    # | "poa_failed" | "no_reads"
    status: str = "ok"


# --------------------------------------------------------------------------- #
# Pure logic (unit-tested under Windows Python)
# --------------------------------------------------------------------------- #
def select_full_length(records, predicted: int, p: ReadConsensusParams):
    """Return ``(n_full_length, [(name, seq), ...])`` for reads one full turn of the circle.

    The first element is the TRUE number of full-length reads found; the list is those
    nearest the reads' own full-length peak (the median length inside the window), capped at
    ``max_reads`` so the POA input is bounded. Taking the longest instead filled the input
    with chimeras from the window's upper edge (barcode75: 6-7 kb drafts of a 4.7 kb plasmid
    on every flow cell); centring on the anchor instead would follow an operator's rough size.
    The gate in :func:`build_read_consensus` must use the true count, not the capped
    length -- otherwise a high-depth barcode (total reads >> max_reads) fails the
    ``min_fraction`` test on ``max_reads / n_total`` and is wrongly rejected.

    *records* is any iterable of objects with ``.seq`` and ``.length`` (FastqRecord) OR
    plain ``(name, seq)`` tuples (for tests).
    """
    lo, hi = p.window_low * predicted, p.window_high * predicted
    picked: list[tuple[str, str]] = []
    for rec in records:
        if isinstance(rec, tuple):
            name, seq = rec
        else:
            name, seq = "", rec.seq
        if lo <= len(seq) <= hi:
            picked.append((name, seq))
    if picked:
        peak = statistics.median(len(s) for _, s in picked)
        picked.sort(key=lambda ns: abs(len(ns[1]) - peak))
    return len(picked), picked[: p.max_reads]


def should_attempt(n_full_length: int, n_total: int, p: ReadConsensusParams) -> bool:
    """The gate: enough full-length reads AND they're a real fraction of the pool."""
    if n_full_length < p.min_reads:
        return False
    if n_total > 0 and n_full_length / n_total < p.min_fraction:
        return False
    return True


def pick_seed(full_length):
    """The seed defines the common frame: the read whose length is the MEDIAN of the
    full-length set (a typical full turn, not an over/under-length outlier)."""
    if not full_length:
        return None
    ordered = sorted(full_length, key=lambda ns: len(ns[1]))
    return ordered[len(ordered) // 2]


def reads_wrap(offsets, length: int, p: ReadConsensusParams) -> bool:
    """Do the full-length reads start all round the circle? *offsets* are where each oriented
    read had to be cut to start at the seed's origin. Reads of a circular plasmid are rotations
    that start anywhere (rapid-kit transposase cuts at random); reads of a linear molecule all
    start at its one end, so they need almost no rotation. This is the circularity evidence
    for a POA consensus, whose ends overlap by only a few bases (barcode75: 1-3 bp against the
    20 bp a seam trim needs) because the reads were already rotated to one frame."""
    if not offsets or length <= 0:
        return False
    margin = p.wrap_margin * length
    rotated = sum(1 for k in offsets if min(k % length, length - k % length) >= margin)
    return rotated / len(offsets) >= p.min_wrap_fraction


def circularize(seq: str, cap: int) -> tuple[str, bool]:
    """Trim a clean terminal overlap (start repeated at the end) and report circular."""
    k = _exact_terminal_overlap(seq, cap)
    if k:
        return seq[: len(seq) - k], True
    return seq, False


# --------------------------------------------------------------------------- #
# Heavy path (mappy + pyabpoa; runs in WSL). Isolated + injectable for tests.
# --------------------------------------------------------------------------- #
def orient_reads(reads, seed_seq: str, p: ReadConsensusParams,
                 offsets_out: list | None = None) -> list[str]:
    """Rotate/strand-normalise every read to the *seed* frame (mappy vs the doubled seed).

    A circular plasmid read starts at a random locus, so we align it to ``seed+seed``,
    reverse-complement it if it mapped to the minus strand, and rotate it so the base that
    aligns to the seed's origin comes first. Approximate (indels shift it a little), but
    that is exactly what the POA and the downstream read-anchored refine are for.
    Each oriented read's rotation is appended to *offsets_out* when given (see
    :func:`reads_wrap`).
    """
    import mappy

    aligner = mappy.Aligner(seq=seed_seq + seed_seq, preset="map-ont")
    if not aligner:
        return [seed_seq]
    oriented = [seed_seq]                      # the seed itself defines the frame
    seed_len = len(seed_seq)
    for _name, seq in reads:
        if seq == seed_seq:
            continue
        best = None
        for hit in aligner.map(seq):
            if best is None or (hit.q_en - hit.q_st) > (best.q_en - best.q_st):
                best = hit
        if best is None or (best.q_en - best.q_st) < p.min_align_fraction * len(seq):
            continue
        s = revcomp(seq) if best.strand == -1 else seq
        if best.strand == -1:
            # re-map the flipped read to read the forward-frame offset
            b2 = None
            for hit in aligner.map(s):
                if b2 is None or (hit.q_en - hit.q_st) > (b2.q_en - b2.q_st):
                    b2 = hit
            if b2 is None:
                continue
            q_st, r_st = b2.q_st, b2.r_st
        else:
            q_st, r_st = best.q_st, best.r_st
        # read index q_st aligns to seed index r_st -> seed origin sits at read index
        # (q_st - r_st), and again every seed length along the read; rotate the read to start
        # there. (Modulo the SEED length: modulo the read's own length put the origin 300 bp
        # out on a read 10% longer than the seed.) A read too short to contain the origin
        # cannot be put in frame by any rotation, so it stays out of the POA.
        k = (q_st - (r_st % seed_len)) % seed_len
        if k >= len(s):
            continue
        oriented.append(s[k:] + s[:k])
        if offsets_out is not None:
            offsets_out.append(k)
    return oriented


def poa_consensus(oriented: list[str]) -> str | None:
    """abPOA consensus of the oriented reads (pyabpoa)."""
    if not oriented:
        return None
    import pyabpoa as pa

    aligner = pa.msa_aligner()
    res = aligner.msa(oriented, out_cons=True, out_msa=False)
    cons = getattr(res, "cons_seq", None)
    if not cons:
        return None
    return cons[0]


# --------------------------------------------------------------------------- #
# Orchestrator
# --------------------------------------------------------------------------- #
def build_read_consensus(
    barcode: str,
    reads_path: Path,
    predicted: int | None,
    params: ReadConsensusParams | None = None,
    *,
    orient=orient_reads,
    poa=poa_consensus,
) -> ReadConsensusResult:
    """Build a full-length draft from the reads. Returns a status result (never raises)."""
    p = params or ReadConsensusParams()
    if not predicted:
        return ReadConsensusResult(barcode, None, None, False, 0, 0, "no_prediction")

    reads_path = Path(reads_path)
    if not reads_path.exists():
        return ReadConsensusResult(barcode, None, None, False, 0, 0, "no_reads")
    records = list(iter_records(reads_path))
    if not records:
        return ReadConsensusResult(barcode, None, None, False, 0, 0, "no_reads")

    n_full_length, full_length = select_full_length(records, predicted, p)
    if not should_attempt(n_full_length, len(records), p):
        return ReadConsensusResult(barcode, None, None, False, n_full_length, 0,
                                   "too_few_full_length")

    seed = pick_seed(full_length)
    if seed is None:
        return ReadConsensusResult(barcode, None, None, False, n_full_length, 0, "no_seed")

    offsets: list[int] = []
    oriented = orient(full_length, seed[1], p, offsets_out=offsets)
    if not oriented:
        return ReadConsensusResult(barcode, None, None, False, n_full_length, 0,
                                   "orient_failed")

    cons = poa(oriented)
    if not cons:
        return ReadConsensusResult(barcode, None, None, False, n_full_length,
                                   len(oriented), "poa_failed")

    seq, circular = circularize(cons, p.overlap_cap)
    circular = circular or reads_wrap(offsets, len(seq), p)
    return ReadConsensusResult(barcode, seq, len(seq), circular,
                               n_full_length, len(oriented), "ok")
