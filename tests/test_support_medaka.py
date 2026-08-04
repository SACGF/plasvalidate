"""The base-support step's Medaka-change flag: `_medaka_changed` marks final positions whose
base differs from the pre-Medaka draft. The alignment (mappy) is faked, so this stays in the
tool-free suite and exercises the CIGAR walk + base comparison directly."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import validation_engine.steps.support as sup


class _Best:
    def __init__(self, cigar):
        self.cigar = cigar


class TestMedakaChanged(unittest.TestCase):
    def _run(self, final, draft_aligned, cigar):
        d = Path(tempfile.mkdtemp()) / "draft.fasta"
        d.write_text(">d\n" + draft_aligned + "\n")
        orig = sup.best_alignment
        sup.best_alignment = lambda aligner, q, ql, **k: (_Best(cigar), draft_aligned, 0, 0)
        try:
            return sup._medaka_changed(None, final, len(final), d,
                                       min_mapq=0, min_identity=0, min_read_frac=0, buf=None)
        finally:
            sup.best_alignment = orig

    def test_flags_only_the_substituted_position(self):
        # final G at pos 2, draft A -> Medaka changed that base; everything else agrees.
        md = self._run("ACGTACGT", "ACATACGT", [(8, 0)])
        self.assertEqual(md, [0, 0, 1, 0, 0, 0, 0, 0])

    def test_identical_draft_flags_nothing(self):
        md = self._run("ACGTACGT", "ACGTACGT", [(8, 0)])
        self.assertEqual(md, [0] * 8)

    def test_indels_do_not_flag_bases(self):
        # An insertion in the draft (op 1) consumes query but no final slot; a deletion (op 2)
        # advances the final ref with no comparison. Neither should raise or mis-flag.
        md = self._run("ACGT", "ACXGT", [(2, 0), (1, 1), (2, 0)])   # I between the M blocks
        self.assertEqual(md, [0, 0, 0, 0])

    def test_missing_draft_returns_all_zero(self):
        orig = sup.best_alignment
        sup.best_alignment = lambda *a, **k: (_ for _ in ()).throw(AssertionError("unreached"))
        try:
            md = sup._medaka_changed(None, "ACGT", 4, Path("/no/such/draft.fasta"),
                                     min_mapq=0, min_identity=0, min_read_frac=0, buf=None)
        finally:
            sup.best_alignment = orig
        self.assertEqual(md, [0, 0, 0, 0])


if __name__ == "__main__":
    unittest.main()
