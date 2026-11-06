"""A long insertion against the design is described as one, wherever it falls (#4).

The plasmid is compared with its design as a line cut at the design's base 1. A change near
that cut that leaves more than SEAM_GAP_MAX of the design unaligned was not called: a 1 kb
insertion there read as "assembly does not cover the whole reference" or as the design
covering only part of the plasmid (8 of 24 planted 1 kb insertions), where the same insertion
further in was "N extra bases here that the reference lacks" at its base. compare() now cuts
both circles again in the middle of the aligned stretch and takes that comparison when it
covers both whole. The verdict was FAIL and stays FAIL; only the description changes. The
planted-difference runs themselves (24 clones on plasmid_2025.04) are not rerun here: these
are constructed plasmids, compared as the variants step and the portal compare them.

Run:  python -m unittest tests.test_insertion_at_the_cut -v
"""

from __future__ import annotations

import random
import unittest
from unittest import mock

from tests._support import requires_mappy


def _rnd(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _revcomp(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


DESIGN = _rnd(6000, 1)


def _clone(pos: int, extra: str, rot: int, minus: bool = False) -> tuple[str, int]:
    """The design with *extra* inserted after its base *pos*, cut at *rot* (and turned round
    with *minus*); and the 1-based base of the plasmid where the inserted bases start, read on
    the plasmid's own strand as the differences give it (so turned round, the last of them on
    the delivered strand)."""
    clone = DESIGN[:pos] + extra + DESIGN[pos:]
    L = len(clone)
    rot %= L
    clone = clone[rot:] + clone[:rot]
    start = (pos - rot) % L + 1
    if minus:
        clone = _revcomp(clone)
        start = L - start + 1
    return clone, start


@requires_mappy
class InsertionTest(unittest.TestCase):
    def _check(self, pos, size=1000, rot=0, minus=False, seed=2):
        from validation_engine.reference_validation import reference_verdict
        extra = _rnd(size, seed)
        clone, start = _clone(pos, extra, rot, minus)
        r = reference_verdict(clone, DESIGN)
        why = f"{size} bp after design base {pos}, cut at {rot}{', minus' if minus else ''}"
        self.assertEqual(r.verdict, "FAIL", why)
        self.assertEqual(len(r.differences), 1, (why, r.failures))
        (d,) = r.differences
        self.assertEqual(d["kind"], "INS", why)
        self.assertEqual(d["bases"], size, why)
        # where: the design's base before it (left-aligned, so a base or two before when the
        # inserted bases begin as the design goes on), and the plasmid's first inserted base
        self.assertLessEqual(abs(d["ref_pos"] - pos), 3, why)
        self.assertLessEqual(abs(d["plasmid_pos"] - start), 3, why)
        reason = r.failures[0]
        self.assertTrue(reason.startswith("differs from the reference at 1 position"), reason)
        self.assertIn(f"base {d['plasmid_pos']:,}: {size:,} extra bases here that the "
                      "reference lacks", reason)
        for wrong in ("does not cover the whole reference", "covers only"):
            self.assertNotIn(wrong, " ".join(r.failures), why)
        return r

    def test_near_the_design_s_base_1(self):
        for pos in (5, 50, 200, 400):
            self._check(pos)

    def test_near_the_design_s_end(self):
        for pos in (5600, 5800, 5950, 5995):
            self._check(pos)

    def test_further_in_as_before(self):
        for pos in (1500, 3000, 4500):
            self._check(pos)

    def test_whatever_the_plasmid_s_own_start_and_strand(self):
        for pos, rot, minus in ((50, 2000, False), (5950, 6500, False), (50, 0, True),
                                (5800, 3333, True)):
            self._check(pos, rot=rot, minus=minus)

    def test_other_long_insertions(self):
        for size, seed in ((600, 3), (1300, 4), (2000, 5)):
            self._check(60, size=size, seed=seed)
            self._check(5900, size=size, seed=seed)

    def test_a_design_on_a_larger_plasmid(self):
        # 1 kb is under SEAM_GAP_MAX of a 21 kb design: the seam calls find it as before
        from validation_engine.reference_validation import reference_verdict
        big = _rnd(21000, 9)
        extra = _rnd(1000, 10)
        r = reference_verdict(big[:100] + extra + big[100:], big)
        self.assertEqual([(d["kind"], d["bases"]) for d in r.differences], [("INS", 1000)])


@requires_mappy
class OtherChangesTest(unittest.TestCase):
    """The other planted classes are compared as before: one cut, no second comparison."""

    def _one_cut(self, clone):
        from validation_engine.reference_validation import reference_verdict
        from validation_engine.steps import variants
        with mock.patch.object(variants, "compare", wraps=variants.compare) as spy:
            r = reference_verdict(clone, DESIGN)
        self.assertEqual(spy.call_count, 1)
        return r

    def _sub(self, p):
        return DESIGN[:p] + ("A" if DESIGN[p] != "A" else "C") + DESIGN[p + 1:]

    def test_snp_indel_homopolymer_deletion_and_short_insertion(self):
        hp = DESIGN.find("AAAA")
        cases = {
            "snp": [self._sub(p) for p in (3, 3000, 5996)],
            "1 bp insertion": [DESIGN[:p] + "G" + DESIGN[p:] for p in (2, 3000, 5998)],
            "1 bp deletion": [DESIGN[:p] + DESIGN[p + 1:] for p in (2, 3000, 5998)],
            "homopolymer +1": [DESIGN[:hp] + "A" + DESIGN[hp:]],
            "homopolymer -1": [DESIGN[:hp] + DESIGN[hp + 1:]],
            "10 bp deletion": [DESIGN[:p] + DESIGN[p + 10:] for p in (5, 3000, 5985)],
            "100 bp insertion": [DESIGN[:p] + _rnd(100, 6) + DESIGN[p:] for p in (20, 3000, 5980)],
        }
        for name, clones in cases.items():
            for clone in clones:
                r = self._one_cut(clone)
                self.assertEqual((r.verdict, len(r.differences)), ("FAIL", 1), name)

    def test_the_design_itself(self):
        r = self._one_cut(DESIGN[2500:] + DESIGN[:2500])
        self.assertEqual((r.verdict, r.differences), ("PASS", []))


if __name__ == "__main__":
    unittest.main()
