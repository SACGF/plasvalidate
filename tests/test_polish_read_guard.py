"""Medaka substitutions that contradict the reads are reverted.

Across the 384-barcode benchmark Medaka made 6 substitutions: 3 agreed with the read
majority, 1 was too shallow to judge, and 2 contradicted >=90% of >=20 reads - and those 2
were exactly the clones where the published design (and EPI2ME) had the other base. Indel
corrections, where Medaka earns its keep, are never touched by this.

Needs mappy for the alignment. Run:  python -m unittest tests.test_polish_read_guard -v
"""
from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from validation_engine.steps import polish as P
from validation_engine.steps.refine import CALLS_SUFFIX


def _seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _sub(s, i, b):
    return s[:i] + b + s[i + 1:]


def _other(b):
    return "A" if b != "A" else "C"


class TestGuard(unittest.TestCase):
    def setUp(self):
        try:
            import mappy  # noqa: F401
        except ImportError:
            self.skipTest("mappy not installed")
        self.draft = _seq(4000, 11)
        self.calls = {i: (500.0, 0.99) for i in range(4000)}

    def test_reverts_a_substitution_the_reads_contradict(self):
        pol = _sub(self.draft, 1500, _other(self.draft[1500]))
        out, n = P._guard_medaka_substitutions(self.draft, pol, self.calls)
        self.assertEqual(n, 1)
        self.assertEqual(out, self.draft)

    def test_keeps_it_where_the_reads_were_split(self):
        self.calls[1500] = (500.0, 0.55)
        pol = _sub(self.draft, 1500, _other(self.draft[1500]))
        out, n = P._guard_medaka_substitutions(self.draft, pol, self.calls)
        self.assertEqual((n, out), (0, pol))

    def test_keeps_it_where_depth_was_too_low(self):
        self.calls[1500] = (5.0, 0.99)
        pol = _sub(self.draft, 1500, _other(self.draft[1500]))
        self.assertEqual(P._guard_medaka_substitutions(self.draft, pol, self.calls)[1], 0)

    def test_indels_are_never_touched(self):
        pol = self.draft[:2000] + "T" + self.draft[2000:]      # Medaka inserted a base
        out, n = P._guard_medaka_substitutions(self.draft, pol, self.calls)
        self.assertEqual((n, out), (0, pol))
        pol = self.draft[:2000] + self.draft[2001:]            # ... or deleted one
        out, n = P._guard_medaka_substitutions(self.draft, pol, self.calls)
        self.assertEqual((n, out), (0, pol))

    def test_rotated_polish_still_maps(self):
        rot = self.draft[1234:] + self.draft[:1234]
        pol = _sub(rot, 10, _other(rot[10]))
        out, n = P._guard_medaka_substitutions(self.draft, pol, self.calls)
        self.assertEqual(n, 1)
        self.assertEqual(out, rot)

    def test_no_calls_file_means_no_guard(self):
        pol = _sub(self.draft, 1500, _other(self.draft[1500]))
        self.assertEqual(P._guard_medaka_substitutions(self.draft, pol, {}), (pol, 0))

    def test_calls_are_read_from_next_to_the_draft(self):
        d = Path(tempfile.mkdtemp())
        (d / "bc.fasta").write_text(">bc\nACGT\n")
        (d / f"bc.{CALLS_SUFFIX}").write_text("pos\tdepth\tagreement\n0\t120\t0.98\n1\t120\t\n")
        calls = P._read_base_calls(d / "bc.fasta")
        self.assertEqual(calls, {0: (120.0, 0.98)})            # blank agreement skipped
        self.assertEqual(P._read_base_calls(d / "missing.fasta"), {})
