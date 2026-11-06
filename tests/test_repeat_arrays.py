"""1.2 #7: tandem repeat arrays found in the delivered sequence, their copy number read by read,
and a WARN when the reads don't back it.

Run:  python -m unittest tests.test_repeat_arrays -v
"""

from __future__ import annotations

import random
import unittest
from collections import Counter

from validation_engine import qc
from validation_engine import repeats as R


def _plasmid(unit_len=240, copies=8, seed=7, vary=0.02):
    rng = random.Random(seed)
    rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    unit = rnd(unit_len)
    units = []
    for _ in range(copies):
        u = list(unit)
        for i in range(len(u)):
            if rng.random() < vary:
                u[i] = rng.choice("ACGT")
        units.append("".join(u))
    return rnd(2000) + "".join(units) + rnd(1500)


class FindArrays(unittest.TestCase):
    def test_an_elp_like_array_is_found(self):
        arrays = R.find_arrays(_plasmid())
        self.assertEqual(len(arrays), 1, arrays)
        a = arrays[0]
        self.assertEqual(a.period, 240)
        self.assertAlmostEqual(a.copies, 8, delta=0.5)
        self.assertLess(abs(a.start - 2000), 60)

    def test_a_random_plasmid_has_none(self):
        rng = random.Random(1)
        self.assertEqual(R.find_arrays("".join(rng.choice("ACGT") for _ in range(6000))), [])

    def test_two_copies_are_not_an_array(self):
        self.assertEqual(R.find_arrays(_plasmid(copies=2)), [])


class CopyNumber(unittest.TestCase):
    a = R.Array(2000, 2000 + 8 * 240 - 1, 240)

    def test_reads_that_agree(self):
        c = R.check(self.a, Counter({1920: 30, 1915: 10, 1926: 5}))
        self.assertIsNone(c.problem())

    def test_most_reads_carry_one_unit_fewer(self):
        c = R.check(self.a, Counter({1680: 30, 1920: 4}))
        self.assertEqual(c.modal_diff, -1)
        self.assertIn("1 fewer copy than the sequence", c.problem())
        self.assertNotIn(";", c.problem())          # QC joins reasons with "; "

    def test_the_warn_says_the_number_the_reads_support(self):
        # #10: the copy number most whole reads carry, and their share, beside the WARN
        c = R.check(self.a, Counter({1680: 30, 1920: 4}))
        self.assertEqual(c.supported_copies, 7)
        self.assertEqual(c.problem(),
                         "repeat array at bases 2,001-3,920 (8 copies of ~240 bp): most reads "
                         "(88% of the 34 whole reads across it) carry 1 fewer copy than the "
                         "sequence, 7 copies (only 12% carry its number)")
        two_more = R.check(self.a, Counter({2400: 20, 2160: 5, 1920: 2}))
        self.assertEqual(two_more.supported_copies, 10)
        self.assertIn("carry 2 more copies than the sequence, 10 copies (only 7% carry its "
                      "number)", two_more.problem())

    def test_an_elp_one_unit_over_its_design(self):
        # ELP p10: one 240 bp unit more than its design, and none of the reads at that number
        a = R.Array(100, 100 + 21 * 240 - 1, 240)
        c = R.check(a, Counter({20 * 240: 41, 19 * 240: 6, 21 * 240 + 3: 0}))
        self.assertEqual((c.modal_diff, c.supported_copies), (-1, 20))
        self.assertIn("(21 copies of ~240 bp): most reads (87% of the 47 whole reads across "
                      "it) carry 1 fewer copy than the sequence, 20 copies (only 0% carry its "
                      "number)", c.problem())

    def test_long_array_reads_running_short_are_not_a_problem(self):
        # an exact 76-copy ELP (p12): 34% of reads one copy short, 24% at its number
        c = R.check(self.a, Counter({1680: 17, 1920: 12, 1440: 9, 2160: 1}))
        self.assertEqual(c.modal_diff, -1)
        self.assertIsNone(c.problem())

    def test_too_few_reads(self):
        self.assertIn("too few to check", R.check(self.a, Counter({1920: 4})).problem())

    def test_qc_reads_the_table(self):
        rows = [{"start": "2001", "end": str(2000 + 1920), "period": "240", "copies": "8.0",
                 "reads": "35", "lengths": "2160:32;1920:3"}]
        (p,) = qc.repeat_problems(rows)
        self.assertIn("1 more copy", p)
