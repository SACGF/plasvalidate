"""Unit tests for polish._trim_self_overlap's exact terminal scan.

A clean circular consensus often starts and ends with the same few bases purely by
chance. The exact scan used to trim matches down to 1 bp, which cut real bases off the
seam; it now shares reconcile's k >= 20 floor. The alignment-based tolerant pass needs
mappy, so it is stubbed to "no hit" here and the suite stays tool-free.

Run:  python -m unittest tests.test_polish_trim -v
"""

from __future__ import annotations

import random
import unittest

from validation_engine.steps import polish as P


def _random_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _with_ends(core: str, head: str) -> str:
    """Force the sequence to start with *head* and end with *head* (a k-bp exact match)."""
    return head + core + head


class TestExactSeamScan(unittest.TestCase):
    def setUp(self):
        self._orig = P._tolerant_terminal_overlap
        P._tolerant_terminal_overlap = lambda seq, cap, min_identity: 0

    def tearDown(self):
        P._tolerant_terminal_overlap = self._orig

    def _no_chance_match(self, seq: str) -> str:
        # make sure the random core itself doesn't carry a longer coincidental match
        self.assertNotEqual(seq[0], seq[-1])
        return seq

    def test_chance_1_to_4bp_match_is_kept(self):
        # e.g. a 7221 bp circle beginning 'GA' and ending 'GA' is NOT redundant
        for k in (1, 2, 3, 4):
            core = self._no_chance_match("C" + _random_seq(3000, k) + "T")
            seq = _with_ends(core, "GATC"[:k])
            out, cut = P._trim_self_overlap(seq, max_overlap=1000)
            self.assertEqual(cut, 0, f"{k} bp chance match was trimmed")
            self.assertEqual(out, seq)

    def test_19bp_kept_20bp_trimmed(self):
        core = self._no_chance_match("C" + _random_seq(3000, 7) + "T")
        head = _random_seq(20, 99)
        out19, cut19 = P._trim_self_overlap(_with_ends(core, head[:19]), max_overlap=1000)
        self.assertEqual(cut19, 0)
        seq20 = _with_ends(core, head)
        out20, cut20 = P._trim_self_overlap(seq20, max_overlap=1000)
        self.assertEqual(cut20, 20)
        self.assertEqual(out20, seq20[:-20])

    def test_genuine_wraparound_overlap_trimmed(self):
        unit = self._no_chance_match("C" + _random_seq(4000, 3) + "T")
        seq = unit + unit[:150]                       # linearised with a 150 bp over-read
        out, cut = P._trim_self_overlap(seq, max_overlap=1000)
        self.assertEqual(cut, 150)
        self.assertEqual(out, unit)

    def test_overlap_beyond_max_overlap_is_not_trimmed(self):
        unit = self._no_chance_match("C" + _random_seq(4000, 5) + "T")
        seq = unit + unit[:300]
        out, cut = P._trim_self_overlap(seq, max_overlap=100)
        self.assertEqual(cut, 0)

    def test_disabled_and_tiny_inputs(self):
        self.assertEqual(P._trim_self_overlap("ACGTACGT", max_overlap=0), ("ACGTACGT", 0))
        self.assertEqual(P._trim_self_overlap("ACG", max_overlap=1000), ("ACG", 0))


if __name__ == "__main__":
    unittest.main()
