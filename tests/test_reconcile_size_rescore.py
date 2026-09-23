"""The emitted size verdict is scored on the sequence we ACTUALLY ship.

choose_consensus scores size_ok on its own pick's pre-trim length. The orientation swap can
then hand back a DIFFERENT member (different length), and the seam trim can shorten it again,
so the verdict has to be re-scored on the emitted length - otherwise a correct molecule can
ship flagged size_conflict, or an off-size one as ok.

Tool-free: the adaptive reconcile step is driven with crafted subassemblies and stubbed
collaborators. Run:  python -m unittest tests.test_reconcile_size_rescore -v
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from validation_engine import adaptive
from validation_engine.config import PipelineConfig
from validation_engine.steps.reconcile import SubAssembly


class TestSizeVerdictRescored(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.dec = self.tmp / "deconcat"
        self.rec = self.tmp / "reconcile"
        self.dec.mkdir(); self.rec.mkdir()
        self._orig = adaptive.reconcile_step.reorient_representative

    def tearDown(self):
        adaptive.reconcile_step.reorient_representative = self._orig

    def _member(self, name, length):
        d = self.dec / name
        d.mkdir(parents=True, exist_ok=True)
        (d / "assembly.fasta").write_text(f">{name}\n" + "A" * length + "\n")
        return SubAssembly(name, length, True, 1)

    def _run(self, subs, swap_to=None, predicted=5000):
        if swap_to is not None:
            adaptive.reconcile_step.reorient_representative = lambda rep, *a, **k: swap_to
        return adaptive._reconcile("bc", subs, PipelineConfig(), self.dec, self.rec,
                                   predicted=predicted, expected=None)

    def test_swap_to_an_off_size_member_is_flagged(self):
        on_size = self._member("sub1", 5000)
        off_size = self._member("sub2", 3000)          # 40% off the 5000 bp anchor
        res = self._run([on_size, on_size, off_size], swap_to=off_size)
        self.assertEqual(res.consensus_length, 3000)
        self.assertEqual(res.status, "size_conflict")   # re-scored on what we emit

    def test_swap_to_an_on_size_member_stays_ok(self):
        a = self._member("sub1", 5000)
        b = self._member("sub2", 5010)
        res = self._run([a, b, a], swap_to=b)
        self.assertEqual(res.consensus_length, 5010)
        self.assertEqual(res.status, "ok")

    def test_no_anchor_means_no_size_conflict(self):
        a = self._member("sub1", 5000)
        res = self._run([a, a, a], predicted=None)
        self.assertEqual(res.status, "ok")
