"""1.2 #24: a second plasmid is called only when the low end of its share's 95% interval is above
10%, at every read count (read flat from 50 reads, a clean clone's 8.5% crossed the line about one draw
in seven).

Run:  python -m unittest tests.test_second_plasmid_interval -v
"""

from __future__ import annotations

import unittest

from validation_engine import qc

class IntervalAtEveryCount(unittest.TestCase):
    def test_a_share_just_over_the_line_is_not_called_on_hundreds_of_reads(self):
        self.assertFalse(qc._second_species_called(0.13, 375))

    def test_a_clear_mixture_is_called(self):
        self.assertTrue(qc._second_species_called(0.30, 375))
        self.assertTrue(qc._second_species_called(0.30, 5000))

    def test_too_few_reads_are_never_called(self):
        self.assertFalse(qc._second_species_called(0.9, 20))

    def test_the_bound_handles_deep_samples(self):
        self.assertAlmostEqual(qc._lower_bound(1500, 5000), 0.287, places=2)
