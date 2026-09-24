"""Shared read-to-consensus alignment (used by refine + support).

Both the read-anchored consensus (``refine``) and the base pileup (``support``) realign
**every** read to the doubled, circular consensus and walk the CIGAR of the single best
high-quality alignment. Mapping is the dominant cost of those stages, so we call
``aligner.map`` **once** per read instead of twice:

minimap2 already tries both strands, so a read's reverse-strand hit is the *same* alignment
as the forward hit of its reverse-complement. Mapping ``revcomp(read)`` separately (the old
code) therefore just repeated the alignment to recover a query colinear with the reference.
Instead we take the best hit from the single ``map(read)`` call and, for a reverse hit,
return ``revcomp(read)`` with the start index transposed (``qlen - q_en``) so the caller
walks the CIGAR against a colinear query. Identical result, half the alignment work; and
``revcomp`` is now computed only for the reverse reads that actually need it.
"""

from __future__ import annotations

from .reorient import revcomp


def best_alignment(aligner, q0, qlen, *, min_mapq, min_identity, min_read_frac, buf=None):
    """Pick the best accepted alignment of read *q0* to *aligner*'s (doubled) reference.

    Returns ``(hit, query, r_start, q_start)`` or ``None``. *query* is colinear with the
    reference (``q0`` for a forward hit, ``revcomp(q0)`` for a reverse hit); the caller walks
    ``hit.cigar`` from ``(r_start, q_start)`` indexing *query*. Acceptance mirrors the old
    per-orientation gate: mapping quality >= *min_mapq*, identity (mlen/blen) >= *min_identity*,
    and >= *min_read_frac* of the read aligned. The best hit is the longest aligned span.
    """
    return pick_best(aligner.map(q0, buf=buf), q0, qlen, min_mapq=min_mapq,
                     min_identity=min_identity, min_read_frac=min_read_frac)


def pick_best(hits, q0, qlen, *, min_mapq, min_identity, min_read_frac):
    """:func:`best_alignment` over hits already mapped, for a caller that also needs the raw
    hits (the mixed-sample check places every read, accepted or not, from one map call)."""
    best = None
    for h in hits:
        if h.mapq < min_mapq:
            continue
        if (h.mlen / h.blen if h.blen else 0.0) < min_identity:
            continue
        if (h.q_en - h.q_st) / qlen < min_read_frac:
            continue
        if best is None or (h.q_en - h.q_st) > (best.q_en - best.q_st):
            best = h
    if best is None:
        return None
    if best.strand == 1:
        return best, q0, best.r_st, best.q_st
    # reverse hit: the same alignment as revcomp(q0)'s forward hit -> colinear query is
    # revcomp(q0), and the aligned region starts at index (qlen - q_en) within it.
    return best, revcomp(q0), best.r_st, qlen - best.q_en
