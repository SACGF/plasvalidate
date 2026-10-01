"""The emitted size verdict is scored on the sequence we ACTUALLY ship.

choose_consensus scores size_ok on its own pick's pre-trim length, and the seam trim can
shorten it, so the verdict is re-scored on the emitted length - otherwise a correct molecule
could ship flagged size_conflict, or an off-size one as ok.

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

    def _member(self, name, length):
        d = self.dec / name
        d.mkdir(parents=True, exist_ok=True)
        (d / "assembly.fasta").write_text(f">{name}\n" + "A" * length + "\n")
        return SubAssembly(name, length, True, 1)

    def _run(self, subs, predicted=5000):
        return adaptive._reconcile("bc", subs, PipelineConfig(), self.dec, self.rec,
                                   predicted=predicted, expected=None)

    def test_no_anchor_means_no_size_conflict(self):
        a = self._member("sub1", 5000)
        res = self._run([a, a, a], predicted=None)
        self.assertEqual(res.status, "ok")
