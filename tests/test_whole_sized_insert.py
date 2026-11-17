"""A reference marked as an insert but about the plasmid's own length is the whole design.

It used to be checked as a region whatever its length, so an exact clone WARNed "the
reference covers the whole plasmid, checked as an insert". Within WHOLE_FRACTION of the
plasmid's length it is now compared as the whole plasmid: an exact clone PASSes, and extra
plasmid sequence FAILs as it would unmarked. Shorter inserts are still checked as regions.

Run:  python -m unittest tests.test_whole_sized_insert -v
"""

from __future__ import annotations

import random
import unittest

from tests._support import requires_mappy
from validation_engine.reference_validation import reference_verdict
from validation_engine.steps.variants import checks_region


def _dna(n: int, seed: int = 5) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


class TestChecksRegion(unittest.TestCase):
    def test_under_half_is_a_region_marked_or_not(self):
        self.assertTrue(checks_region(2000, 6000))
        self.assertTrue(checks_region(2000, 6000, insert=True))

    def test_marked_and_about_the_plasmids_length_is_whole(self):
        for reflen in (6000, 5800, 6250):
            self.assertFalse(checks_region(reflen, 6000, insert=True), reflen)

    def test_marked_and_well_short_of_it_is_a_region(self):
        self.assertTrue(checks_region(5000, 6000, insert=True))

    def test_unmarked_whole_sized_is_whole(self):
        self.assertFalse(checks_region(6000, 6000))

    def test_no_plasmid_length_follows_the_mark(self):
        self.assertTrue(checks_region(6000, None, insert=True))
        self.assertFalse(checks_region(6000, None))


@requires_mappy
class TestVerdict(unittest.TestCase):
    def setUp(self):
        self.plasmid = _dna(6000)

    def test_an_exact_clone_passes_against_its_whole_design_marked_as_an_insert(self):
        check = reference_verdict(self.plasmid, self.plasmid, insert=True)
        self.assertEqual(check.verdict, "PASS", check.failures + check.warnings)
        self.assertFalse(any("checked as an insert" in w for w in check.warnings))

    def test_a_marked_insert_short_of_the_plasmid_is_still_a_region(self):
        check = reference_verdict(self.plasmid, self.plasmid[1000:5000], insert=True)
        self.assertEqual(check.verdict, "WARN")
        self.assertTrue(any("was not checked" in w for w in check.warnings), check.warnings)

    def test_extra_plasmid_sequence_fails_as_unmarked(self):
        grown = self.plasmid[:3000] + _dna(200, seed=9) + self.plasmid[3000:]
        marked = reference_verdict(grown, self.plasmid, insert=True)
        unmarked = reference_verdict(grown, self.plasmid)
        self.assertEqual(marked.verdict, "FAIL")
        self.assertEqual((marked.verdict, marked.failures), (unmarked.verdict, unmarked.failures))


if __name__ == "__main__":
    unittest.main()
