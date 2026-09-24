"""The strict design scorer behind the published "correct vs design" numbers.

``benchmark.exact_match`` decides whether an assembly IS its design: circularly (any rotation,
either strand), base for base, same length. Nothing tested it with a same-length sequence
that differs only by indels, so a scorer that counted substitutions alone would have passed
every test while scoring such assemblies as exact. These pin each way an assembly can differ
from its design, and each way it may legitimately look different while being the same.

Run:  python -m unittest tests.test_wse_scorer -v
"""

from __future__ import annotations

import random
import unittest

from validation_engine.benchmark import compare_detail, exact_match
from validation_engine.steps.reorient import revcomp

from tests._support import requires_mappy

RND = random.Random(384)
DESIGN = "".join(RND.choice("ACGT") for _ in range(4000))


def _sub(seq: str, pos: int) -> str:
    return seq[:pos] + {"A": "C", "C": "G", "G": "T", "T": "A"}[seq[pos]] + seq[pos + 1:]


@requires_mappy
class TestSameMolecule(unittest.TestCase):
    """Legitimately different strings that are the same circular molecule."""

    def test_identical(self):
        self.assertTrue(exact_match(DESIGN, DESIGN))

    def test_any_rotation(self):
        for k in (1, 1234, 3999):
            self.assertTrue(exact_match(DESIGN[k:] + DESIGN[:k], DESIGN), k)

    def test_reverse_complement_and_rotated_reverse_complement(self):
        self.assertTrue(exact_match(revcomp(DESIGN), DESIGN))
        rot = DESIGN[2500:] + DESIGN[:2500]
        self.assertTrue(exact_match(revcomp(rot), DESIGN))

    def test_case_does_not_matter(self):
        self.assertTrue(exact_match(DESIGN.lower(), DESIGN))


@requires_mappy
class TestDifferentMolecule(unittest.TestCase):
    """Every kind of difference must score as not exact."""

    def test_one_substitution(self):
        self.assertFalse(exact_match(_sub(DESIGN, 2000), DESIGN))

    def test_same_length_indel_pair(self):
        # delete one base, insert one elsewhere: same length, no substitution at all
        pair = DESIGN[:1000] + DESIGN[1001:3000] + "T" + DESIGN[3000:]
        self.assertEqual(len(pair), len(DESIGN))
        d = compare_detail(pair, DESIGN, want_msa=False)
        self.assertEqual(d["snps"], 0, "the difference must be carried by indels alone")
        self.assertGreater(d["indel_bp"], 0)
        self.assertFalse(exact_match(pair, DESIGN))

    def test_same_length_indel_pair_across_the_seam(self):
        pair = DESIGN[1:] + "G"            # first base lost, one extra base at the end
        if pair == DESIGN[1:] + DESIGN[0]:
            pair = DESIGN[1:] + "A" if DESIGN[0] != "A" else DESIGN[1:] + "C"
        self.assertFalse(exact_match(pair, DESIGN))

    def test_one_bp_truncation(self):
        self.assertFalse(exact_match(DESIGN[:-1], DESIGN))
        self.assertFalse(exact_match(DESIGN[1:], DESIGN))

    def test_redundant_seam(self):
        # a circle written with its first 25 bp repeated at the end: not the design length
        self.assertFalse(exact_match(DESIGN + DESIGN[:25], DESIGN))

    def test_adjacent_swap(self):
        swapped = DESIGN[:500] + DESIGN[501] + DESIGN[500] + DESIGN[502:]
        if swapped != DESIGN:
            self.assertFalse(exact_match(swapped, DESIGN))

    def test_inverted_segment(self):
        inv = DESIGN[:1000] + revcomp(DESIGN[1000:2200]) + DESIGN[2200:]
        self.assertFalse(exact_match(inv, DESIGN))

    def test_empty_or_missing(self):
        self.assertFalse(exact_match("", DESIGN))
        self.assertFalse(exact_match(DESIGN, ""))
        self.assertFalse(exact_match(None, DESIGN))


if __name__ == "__main__":
    unittest.main()
