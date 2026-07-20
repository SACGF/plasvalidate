"""Unit tests for the shared single-map alignment helper (speed refactor).

refine + support used to map every read twice (q0 and its reverse-complement) and keep the
forward-strand hit. best_alignment maps ONCE and, for a reverse hit, returns the reverse-
complemented query with a transposed start index. These tests prove that walking the CIGAR
against the returned (query, r_start, q_start) reconstructs the exact reference bases for
forward, reverse, and soft-clipped reverse reads — i.e. the pileup is unchanged — using a
fake aligner (no mappy needed).

Run:  python -m unittest tests.test_align -v
"""

from __future__ import annotations

import random
import unittest

from validation_engine.steps._align import best_alignment
from validation_engine.steps.reorient import revcomp

RND = random.Random(3)
REF = "".join(RND.choice("ACGT") for _ in range(400))    # the (single) reference


class FakeHit:
    def __init__(self, strand, r_st, q_st, q_en, cigar, mapq=60, mlen=None, blen=None):
        self.strand, self.r_st, self.q_st, self.q_en = strand, r_st, q_st, q_en
        self.cigar = cigar
        self.mapq = mapq
        span = q_en - q_st
        self.mlen = span if mlen is None else mlen
        self.blen = span if blen is None else blen


class FakeAligner:
    def __init__(self, hits):
        self._hits = hits

    def map(self, seq, buf=None):
        return list(self._hits)


def walk_matches(query, r, qi, cigar, L):
    """Reproduce the refine/support M-op walk: return {ref_pos: base_voted}."""
    votes = {}
    for length, op in cigar:
        if op == 0:
            for i in range(length):
                votes[(r + i) % L] = query[qi + i]
            r += length
            qi += length
        elif op == 1:
            qi += length
        elif op in (2, 3):
            r += length
    return votes


class TestBestAlignment(unittest.TestCase):
    def _assert_reconstructs(self, q0, hit, ref_lo, ref_hi):
        picked = best_alignment(FakeAligner([hit]), q0, len(q0),
                                min_mapq=0, min_identity=0.9, min_read_frac=0.8)
        self.assertIsNotNone(picked)
        _hit, q, r, qi = picked
        votes = walk_matches(q, r, qi, hit.cigar, len(REF))
        # every walked position must vote the reference's own base
        for pos, base in votes.items():
            self.assertEqual(base, REF[pos], f"pos {pos}")
        self.assertEqual(set(votes), set(range(ref_lo, ref_hi)))

    def test_forward_read_reconstructs(self):
        q0 = REF[10:50]                                  # a forward read
        hit = FakeHit(strand=1, r_st=10, q_st=0, q_en=40, cigar=[[40, 0]])
        self._assert_reconstructs(q0, hit, 10, 50)

    def test_reverse_read_reconstructs(self):
        q0 = revcomp(REF[60:120])                        # a reverse-strand read
        hit = FakeHit(strand=-1, r_st=60, q_st=0, q_en=60, cigar=[[60, 0]])
        self._assert_reconstructs(q0, hit, 60, 120)

    def test_reverse_read_leading_softclip(self):
        # 3 unaligned bases at the FRONT of the original read (aligned region is q0[3:])
        q0 = "GGG" + revcomp(REF[60:120])
        hit = FakeHit(strand=-1, r_st=60, q_st=3, q_en=63, cigar=[[60, 0]])
        self._assert_reconstructs(q0, hit, 60, 120)

    def test_reverse_read_trailing_softclip(self):
        # 3 unaligned bases at the END of the original read (aligned region is q0[:60])
        q0 = revcomp(REF[60:120]) + "GGG"
        hit = FakeHit(strand=-1, r_st=60, q_st=0, q_en=60, cigar=[[60, 0]])
        self._assert_reconstructs(q0, hit, 60, 120)

    def test_best_hit_is_longest_span(self):
        q0 = REF[10:60]
        short = FakeHit(strand=1, r_st=10, q_st=0, q_en=20, cigar=[[20, 0]])
        long = FakeHit(strand=1, r_st=10, q_st=0, q_en=50, cigar=[[50, 0]])
        _hit, q, r, qi = best_alignment(FakeAligner([short, long]), q0, len(q0),
                                        min_mapq=0, min_identity=0.9, min_read_frac=0.8)
        self.assertEqual(_hit.q_en, 50)                  # the longer span wins

    def test_filters_reject_low_quality(self):
        q0 = REF[10:50]
        low_ident = FakeHit(strand=1, r_st=10, q_st=0, q_en=40, cigar=[[40, 0]], mlen=30, blen=40)
        self.assertIsNone(best_alignment(FakeAligner([low_ident]), q0, len(q0),
                                         min_mapq=0, min_identity=0.9, min_read_frac=0.8))
        low_mapq = FakeHit(strand=1, r_st=10, q_st=0, q_en=40, cigar=[[40, 0]], mapq=5)
        self.assertIsNone(best_alignment(FakeAligner([low_mapq]), q0, len(q0),
                                         min_mapq=20, min_identity=0.9, min_read_frac=0.8))
        partial = FakeHit(strand=1, r_st=10, q_st=0, q_en=20, cigar=[[20, 0]])   # 20/40 = 50%
        self.assertIsNone(best_alignment(FakeAligner([partial]), q0, len(q0),
                                         min_mapq=0, min_identity=0.9, min_read_frac=0.8))


if __name__ == "__main__":
    unittest.main(verbosity=2)
