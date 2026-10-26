"""1.2 #35: with a backbone and a library of inserts, the clone's insert is chosen over the bare
backbone it went into, and the backbone is recorded.

Run:  python -m unittest tests.test_backbone_insert -v
"""

from __future__ import annotations

import random
import unittest

from validation_engine import reference_match as RM
from validation_engine.reference_validation import summary_chosen

try:
    import mappy  # noqa: F401
    _HAVE_MAPPY = True
except ImportError:
    _HAVE_MAPPY = False

rng = random.Random(35)
rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))    # noqa: E731
BB, INS_A, INS_B = rnd(3000), rnd(1500), rnd(1400)
PLASMID = BB[:1000] + INS_A + BB[1000:]


@unittest.skipUnless(_HAVE_MAPPY, "needs mappy")
class BackboneInsert(unittest.TestCase):
    def test_the_insert_is_chosen_and_the_backbone_named(self):
        ranked = RM.rank(PLASMID, [("pBB", BB), ("insA", INS_A), ("insB", INS_B)])
        best = ranked[0]
        self.assertEqual(best.name, "insA")
        self.assertEqual(best.backbone, "pBB")
        self.assertEqual(best.backbone_differences, 0)

    def test_a_whole_design_that_matches_still_wins(self):
        ranked = RM.rank(PLASMID, [("pBB", BB), ("insA", INS_A), ("pBB_insA", PLASMID)])
        self.assertEqual((ranked[0].name, ranked[0].backbone), ("pBB_insA", ""))

    def test_an_insert_that_does_not_match_is_not_chosen(self):
        other = BB[:1000] + rnd(1500) + BB[1000:]          # an insert not in the library
        ranked = RM.rank(other, [("pBB", BB), ("insA", INS_A), ("insB", INS_B)])
        self.assertEqual(ranked[0].name, "pBB")

    def test_the_summary_says_where_the_insert_is(self):
        self.assertEqual(summary_chosen({"mode": "closest", "n_references": 3, "backbone": "pBB"}),
                         "closest of 3; insert in pBB")


class Ordering(unittest.TestCase):
    def test_nothing_changes_without_inserts(self):
        a = RM.Candidate("a", 100, False, aligned=True, ref_covered=1.0, differences=50,
                         unaligned_bp=50)
        self.assertEqual(RM._backbone_insert("ACGT" * 25, {"a": "ACGT" * 25}, [a]), [a])

    @unittest.skipUnless(_HAVE_MAPPY, "needs mappy")
    def test_a_backbone_with_its_own_change_keeps_the_count(self):
        mutated = PLASMID[:200] + ("A" if PLASMID[200] != "A" else "C") + PLASMID[201:]
        best = RM.rank(mutated, [("pBB", BB), ("insA", INS_A)])[0]
        self.assertEqual((best.name, best.backbone, best.backbone_differences), ("insA", "pBB", 1))
