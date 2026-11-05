"""Read-guided consensus for a `size_conflict` (Feature 13).

When Flye collapses a plasmid (a tandem/repeat array squashed to one copy, or a dimer
halved) but the READS themselves span the whole molecule — bc75: ~54% of reads are
full-length — the correct sequence is present in the reads even though every assembler
draft is the wrong length. This step recovers it WITHOUT an assembler:

  1. select the **full-length** reads (length within a window of the read-length
     ``predicted`` size, one full turn of the circle), reading the file twice instead of
     holding it;
  2. orient them to a common frame (a circular plasmid read starts at a random locus, so
     align each to a seed read's DOUBLED sequence, reverse-complement minus-strand reads,
     and rotate each to start where it aligns to an anchor in the seed's least repetitive
     stretch);
  3. take an **abPOA** consensus window by window along the seed (a partial-order alignment
     collapses the ~5-10% ONT error to a clean draft), each read cut where its alignment
     crosses the window ends, and turn it back to start at the seed's origin. The windows
     join end to end, so the draft has no seam overlap to trim.

The result is a full-length **draft** that is then handed to the SAME downstream path as
any other consensus: the read-anchored refine step (08b) realigns every read and majority-
calls it, Medaka polishes it, and — crucially — the size anchor re-checks it. So this can
only recover the real molecule or leave the barcode honestly ``size_conflict``: it never
ships the collapsed length as if it were confident (hard-won rule #4).

``mappy`` (orientation) and ``pyabpoa`` (POA) are imported lazily, so this module imports
under plain Windows Python and the pure logic (read selection, gating, window cuts, the
orchestration) is unit-tested with injected fakes. The heavy path runs in WSL.

Why windows: abPOA reserves its whole DP matrix (graph nodes x read length) and the band it
touches widens with every read, so one POA of 60 whole reads grew with the square of the
plasmid length: ~39 bytes x L^2, 19.1 GB on a 22 kb plasmid (ELP p12) and 5.9 GB on 11.7 kb
(p10). Per 1 kb window it stays near 0.1 GB at any length. And why the anchor: the reads
used to be rotated to the seed's origin from their FIRST aligned base, which inside a tandem
repeat can sit one or more repeat units out of phase. On p12 (82% repeat) that put the cuts
over 3.7 kb apart, the POA graph ballooned and the draft came out 3.2 kb long. The old seam
trim (the longest exact start/end overlap up to 300 bp) could also remove a whole repeat unit
from a correct draft that started inside the array; there is no seam to trim now.
"""

from __future__ import annotations

import heapq
import logging
import statistics
from dataclasses import dataclass
from pathlib import Path

from ..fastq import iter_records
from .reorient import revcomp

log = logging.getLogger(__name__)

# The POA runs on windows of this many bp of the seed, as racon does, so its memory depends
# on this, not on the plasmid length.
_WINDOW = 1000
# A rotated read starts and ends at the anchor, as the rotated seed does; when minimap2 leaves
# up to this many bp of either end unaligned, the read's own end is taken.
_EDGE = 30


@dataclass(frozen=True)
class ReadConsensusParams:
    window_low: float = 0.85      # a read counts as full-length in [low, high] x predicted
    window_high: float = 1.5      # (upper bound excludes 2x dimers / long chimeras)
    min_reads: int = 10           # need at least this many full-length reads to try
    min_fraction: float = 0.15    # ...and they must be at least this fraction of all reads
    max_reads: int = 60           # cap the POA input (abPOA is O(n*L); more adds little)
    min_align_fraction: float = 0.5   # a read must align over >= this fraction to be oriented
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
    plain ``(name, seq)`` tuples (for tests). It is read twice (see :func:`full_length_peak`
    and :func:`nearest_peak`, which :func:`build_read_consensus` runs on the file itself).
    """
    _n_total, n_full_length, peak = full_length_peak(records, predicted, p)
    return n_full_length, nearest_peak(records, predicted, peak, p)


def _full_length(records, predicted: int, p: ReadConsensusParams):
    """``(name, seq)`` of each read one full turn long, in file order."""
    lo, hi = p.window_low * predicted, p.window_high * predicted
    for rec in records:
        if isinstance(rec, tuple):
            name, seq = rec
        else:
            name, seq = "", rec.seq
        if lo <= len(seq) <= hi:
            yield name, seq


def full_length_peak(records, predicted: int, p: ReadConsensusParams):
    """First pass: ``(reads, full-length reads, median full-length read length)``. Keeps only
    the lengths, so memory doesn't grow with the reads' bases."""
    lo, hi = p.window_low * predicted, p.window_high * predicted
    n_total = 0
    lengths: list[int] = []
    for rec in records:
        n_total += 1
        n = len(rec[1]) if isinstance(rec, tuple) else len(rec.seq)
        if lo <= n <= hi:
            lengths.append(n)
    peak = statistics.median(lengths) if lengths else None
    return n_total, len(lengths), peak


def nearest_peak(records, predicted: int, peak, p: ReadConsensusParams):
    """Second pass: the ``max_reads`` full-length reads nearest *peak*, ties in file order
    (``heapq.nsmallest`` is the same as a stable sort cut to that many, holding only those)."""
    return heapq.nsmallest(p.max_reads, _full_length(records, predicted, p),
                           key=lambda ns: abs(len(ns[1]) - peak))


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
    """Do the full-length reads start all round the circle? *offsets* are where the seed's
    origin falls in each oriented read. Reads of a circular plasmid are rotations
    that start anywhere (rapid-kit transposase cuts at random); reads of a linear molecule all
    start at its one end, so they need almost no rotation. This is the circularity evidence
    for a POA consensus, whose windows join end to end and so leave no seam overlap to show
    it."""
    if not offsets or length <= 0:
        return False
    margin = p.wrap_margin * length
    rotated = sum(1 for k in offsets if min(k % length, length - k % length) >= margin)
    return rotated / len(offsets) >= p.min_wrap_fraction


def unique_anchor(seed: str, window: int = _WINDOW, k: int = 15) -> int:
    """A position in the seed's least repetitive stretch: the centre of the circular *window*
    with the fewest *k*-mers that occur more than once in the seed. On a plasmid with no
    repeat that is the first window's centre."""
    from collections import Counter

    n = len(seed)
    if n < 4 * k:
        return 0
    s2 = seed + seed[: k - 1]
    counts = Counter(s2[i:i + k] for i in range(n))
    repeated = [1 if counts[s2[i:i + k]] > 1 else 0 for i in range(n)]
    w = min(window, n // 4)
    cur = sum(repeated[:w])
    best, best_i = cur, 0
    for i in range(1, n):
        cur += repeated[(i + w - 1) % n] - repeated[i - 1]
        if cur < best:
            best, best_i = cur, i
    return (best_i + w // 2) % n


# --------------------------------------------------------------------------- #
# Heavy path (mappy + pyabpoa; runs in WSL). Isolated + injectable for tests.
# --------------------------------------------------------------------------- #
def orient_reads(reads, seed_seq: str, p: ReadConsensusParams,
                 offsets_out: list | None = None, anchor: int = 0) -> list[str]:
    """Rotate/strand-normalise every read to start at the seed's *anchor* (mappy vs the
    doubled seed). Returns the seed rotated the same way, then the reads.

    A circular plasmid read starts at a random locus, so we align it to ``seed+seed``,
    reverse-complement it if it mapped to the minus strand, and rotate it so the read base
    aligned to the seed's *anchor* comes first. The anchor is in the seed's least repetitive
    stretch (:func:`unique_anchor`): there the alignment says exactly where a read is, while
    inside a tandem repeat its first aligned base can sit whole repeat units out of phase.
    Every read then starts and ends in the same unique sequence, so each aligns end to end to
    the rotated seed for the windowed POA (:func:`window_consensus`). A read whose alignment
    misses the anchor (it starts right at it) is rotated from its first aligned base.
    Where the seed's ORIGIN falls in each read is appended to *offsets_out* when given: the
    circularity evidence (see :func:`reads_wrap`).
    """
    import mappy

    seed_len = len(seed_seq)
    rotated_seed = seed_seq[anchor:] + seed_seq[:anchor]
    aligner = mappy.Aligner(seq=seed_seq + seed_seq, preset="map-ont")
    if not aligner:
        return [rotated_seed]
    oriented = [rotated_seed]
    buf = mappy.ThreadBuffer()            # one for every read (map() makes one per call without)
    for _name, seq in reads:
        if seq == seed_seq:
            continue
        best = None
        for hit in aligner.map(seq, buf=buf):
            if best is None or (hit.q_en - hit.q_st) > (best.q_en - best.q_st):
                best = hit
        if best is None or (best.q_en - best.q_st) < p.min_align_fraction * len(seq):
            continue
        s = revcomp(seq) if best.strand == -1 else seq
        if best.strand == -1:
            # re-map the flipped read to read the forward-frame offset
            b2 = None
            for hit in aligner.map(s, buf=buf):
                if b2 is None or (hit.q_en - hit.q_st) > (b2.q_en - b2.q_st):
                    b2 = hit
            if b2 is None:
                continue
            best = b2
        # read index q aligns to seed index r -> seed origin sits at read index (q - r), and
        # again every seed length along the read. (Modulo the SEED length: modulo the read's
        # own length put the origin 300 bp out on a read 10% longer than the seed.) Read at
        # the anchor when the alignment covers it, else at the first aligned base. A read too
        # short to contain the origin cannot be put in frame by any rotation, so it stays out
        # of the POA.
        at = _query_positions(best, (anchor, anchor + seed_len))
        q, r = next(((at[x], x) for x in (anchor, anchor + seed_len) if x in at),
                    (best.q_st, best.r_st))
        k = (q - (r % seed_len)) % seed_len
        if k >= len(s):
            continue
        cut = (k + anchor) % seed_len % len(s)
        oriented.append(s[cut:] + s[:cut])
        if offsets_out is not None:
            offsets_out.append(k)
    return oriented


def _query_positions(hit, positions) -> dict:
    """``{ref position: read index}`` for each of *positions* (ascending) that *hit* spans,
    walking its CIGAR once. A position inside a deletion gets the read index after the bases
    before it; an insertion goes with the bases before it; the alignment's end maps to
    ``q_en``."""
    out = {}
    targets = [r for r in positions if hit.r_st <= r <= hit.r_en]
    i = 0
    q, r = hit.q_st, hit.r_st
    for ln, op in hit.cigar:
        if op in (0, 7, 8):                         # M, =, X: both advance
            while i < len(targets) and targets[i] < r + ln:
                out[targets[i]] = q + targets[i] - r
                i += 1
            q += ln
            r += ln
        elif op == 1:                               # I: read only
            q += ln
        elif op in (2, 3):                          # D, N: reference only
            while i < len(targets) and targets[i] < r + ln:
                out[targets[i]] = q
                i += 1
            r += ln
    while i < len(targets):                         # the alignment's end
        out[targets[i]] = q
        i += 1
    return out


def window_bounds(length: int, window: int = _WINDOW, origin: int = 0) -> list[int]:
    """Window ends along a *length* bp seed: every *window* bp from 0, and again from
    *origin* when given, with a last window under half a window merged into the one before."""
    def run(n):
        bounds = list(range(0, n, window)) + [n]
        if len(bounds) > 2 and bounds[-1] - bounds[-2] < window // 2:
            bounds.pop(-2)
        return bounds

    if 0 < origin < length:
        return run(origin) + [origin + b for b in run(length - origin)[1:]]
    return run(length)


def window_segments(hit, read_len: int, bounds: list[int], edge: int = _EDGE) -> dict:
    """``{window: (start, end)}``: where one rotated read's alignment *hit* to the rotated
    seed crosses each window's ends. The read was cut where it aligned to the seed's start,
    so it should align from end to end; if minimap2 leaves up to *edge* bp of either end
    unaligned, the read's own end is taken. A window whose ends the read doesn't reach gets
    no piece from it."""
    q_at = _query_positions(hit, bounds)
    if hit.r_st <= edge and hit.q_st <= edge:
        q_at[bounds[0]] = 0
    if bounds[-1] - hit.r_en <= edge and read_len - hit.q_en <= edge:
        q_at[bounds[-1]] = read_len
    out = {}
    for j in range(len(bounds) - 1):
        a, b = q_at.get(bounds[j]), q_at.get(bounds[j + 1])
        if a is not None and b is not None and b > a:
            out[j] = (a, b)
    return out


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


def _longest_forward(hits):
    """The forward-strand hit with the longest aligned read span, or None. The reads were
    already put on the seed's strand, so a reverse hit is a spurious one."""
    best = None
    for hit in hits:
        if hit.strand == 1 and (best is None or (hit.q_en - hit.q_st) > (best.q_en - best.q_st)):
            best = hit
    return best


def window_consensus(oriented: list[str], origin: int = 0, window: int = _WINDOW,
                     edge: int = _EDGE, poa=poa_consensus) -> str:
    """abPOA consensus of the rotated reads, window by window along the seed (racon-style).

    ``oriented[0]`` is the seed, rotated as the reads were (:func:`orient_reads`); *origin*
    is where the seed's own start now sits in it. Each other read is aligned to it and cut
    where its alignment crosses the ends of each ~*window* bp window; abPOA builds each
    window's consensus from those pieces (the seed's own piece first), and the windows are
    joined. Memory stays bounded by the window, not the plasmid length. A window also ends at
    *origin*, so the joined consensus is turned back to start where the seed did, with no
    seam overlap. A window abPOA can't call keeps the seed's bases (refine and the size anchor
    check the draft after)."""
    import mappy

    seed = oriented[0]
    bounds = window_bounds(len(seed), window, origin)
    pieces = [[seed[bounds[j]:bounds[j + 1]]] for j in range(len(bounds) - 1)]
    aligner = mappy.Aligner(seq=seed, preset="map-ont")
    buf = mappy.ThreadBuffer()
    for s in oriented[1:]:
        best = _longest_forward(aligner.map(s, buf=buf))
        if best is None:
            continue
        for j, (a, b) in window_segments(best, len(s), bounds, edge).items():
            pieces[j].append(s[a:b])
    calls = [poa(w) or w[0] for w in pieces]
    turn = sum(len(c) for c in calls[:bounds.index(origin)])
    joined = "".join(calls)
    return joined[turn:] + joined[:turn]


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
    poa=window_consensus,
) -> ReadConsensusResult:
    """Build a full-length draft from the reads. Returns a status result (never raises)."""
    p = params or ReadConsensusParams()
    if not predicted:
        return ReadConsensusResult(barcode, None, None, False, 0, 0, "no_prediction")

    reads_path = Path(reads_path)
    if not reads_path.exists():
        return ReadConsensusResult(barcode, None, None, False, 0, 0, "no_reads")
    # two passes over the file instead of holding it: the lengths, then the reads nearest
    # the peak
    n_total, n_full_length, peak = full_length_peak(iter_records(reads_path), predicted, p)
    if not n_total:
        return ReadConsensusResult(barcode, None, None, False, 0, 0, "no_reads")
    if not should_attempt(n_full_length, n_total, p):
        return ReadConsensusResult(barcode, None, None, False, n_full_length, 0,
                                   "too_few_full_length")
    full_length = nearest_peak(iter_records(reads_path), predicted, peak, p)

    seed = pick_seed(full_length)
    if seed is None:
        return ReadConsensusResult(barcode, None, None, False, n_full_length, 0, "no_seed")

    offsets: list[int] = []
    anchor = unique_anchor(seed[1])
    oriented = orient(full_length, seed[1], p, offsets_out=offsets, anchor=anchor)
    if not oriented:
        return ReadConsensusResult(barcode, None, None, False, n_full_length, 0,
                                   "orient_failed")

    seq = poa(oriented, (len(seed[1]) - anchor) % len(seed[1]))
    if not seq:
        return ReadConsensusResult(barcode, None, None, False, n_full_length,
                                   len(oriented), "poa_failed")

    return ReadConsensusResult(barcode, seq, len(seq), reads_wrap(offsets, len(seq), p),
                               n_full_length, len(oriented), "ok")
