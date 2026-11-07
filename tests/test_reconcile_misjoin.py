"""A misjoined assembly is not chosen as the draft for being the right length.

Reconcile chooses its representative by length (a monomer nearest the cluster's median). On
FBC24981 barcode34 (hac) one of three on-size assemblies began with 305 bp of the plasmid's
other strand from elsewhere, at the right length, and was chosen; polishing left 2 bp wrong.
reconcile.avoid_misjoin passes it over for the member the others agree with. Uses mappy.

Run:  python -m unittest tests.test_reconcile_misjoin -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from validation_engine import adaptive
from validation_engine.config import PipelineConfig
from validation_engine.steps import reconcile
from validation_engine.steps.reconcile import SubAssembly

_COMP = str.maketrans("ACGT", "TGCA")


def _plasmid(n: int = 4000, seed: int = 7) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _with_errors(seq: str, n: int, seed: int) -> str:
    rng = random.Random(seed)
    s = list(seq)
    for i in rng.sample(range(len(s)), n):
        s[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[s[i]]
    return "".join(s)


def _misjoined(seq: str, n: int = 300) -> str:
    """The first *n* bases swapped for the other strand of *n* bases from elsewhere."""
    other = seq[2000:2000 + n].translate(_COMP)[::-1]
    return other + seq[n:]


class TestAvoidMisjoin(unittest.TestCase):
    def setUp(self):
        self.dir = Path(tempfile.mkdtemp())
        self.seq = _plasmid()

    def _member(self, name: str, seq: str) -> SubAssembly:
        (self.dir / name).mkdir()
        (self.dir / name / "assembly.fasta").write_text(f">{name}\n{seq}\n")
        return SubAssembly(name, len(seq), True, 1, "miniasm")

    def test_a_misjoined_pick_gives_way_to_the_clean_one(self):
        good = self._member("bc.sub1", self.seq)
        noisy = self._member("bc.sub2", _with_errors(self.seq, 40, 1))
        bad = self._member("bc.sub3", _misjoined(self.seq))
        self.assertIs(reconcile.avoid_misjoin(bad, [good, noisy, bad], 0.02, self.dir), good)

    def test_a_clean_pick_stands(self):
        good = self._member("bc.sub1", self.seq)
        noisy = self._member("bc.sub2", _with_errors(self.seq, 40, 1))
        bad = self._member("bc.sub3", _misjoined(self.seq))
        self.assertIs(reconcile.avoid_misjoin(noisy, [good, noisy, bad], 0.02, self.dir), noisy)

    def test_two_members_cannot_say_which_is_wrong(self):
        good = self._member("bc.sub1", self.seq)
        bad = self._member("bc.sub3", _misjoined(self.seq))
        self.assertIs(reconcile.avoid_misjoin(bad, [good, bad], 0.02, self.dir), bad)

    def test_the_draft_written_is_the_clean_one(self):
        # bad sits on the cluster's median length, so the length rules choose it
        good = self._member("bc.sub1", self.seq + "A")
        noisy = self._member("bc.sub2", _with_errors(self.seq, 40, 1)[:-1])
        bad = self._member("bc.sub3", _misjoined(self.seq))
        out = self.dir / "reconcile"
        out.mkdir()
        rec = adaptive._reconcile("bc", [good, noisy, bad], PipelineConfig(), self.dir, out,
                                  predicted=len(self.seq))
        self.assertEqual(rec.output.read_text().split("\n")[1], self.seq + "A")
        self.assertEqual(rec.consensus_length, len(self.seq) + 1)


if __name__ == "__main__":
    unittest.main()
