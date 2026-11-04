"""validation_engine/limits.py: the declared limits of detection, and the reports that say them.

The ranges are the measured ones (the 1.3.0 rerun's LoD95 table in
scripts/benchmark/lod/tables/), every report's methods carries the sentence once a sequence
was assembled, says instead that no minority was looked for when the mixture checks were off,
and the validation report carries it too.

Run:  python -m unittest tests.test_limits -v
"""

from __future__ import annotations

import importlib
import sys
import unittest
from pathlib import Path

from plasvalidate.refreport import build_ref_report
from plasvalidate.report import generate_report as gr
from validation_engine import limits

ROOT = Path(__file__).resolve().parents[1]
LOD = ROOT / "scripts" / "benchmark" / "lod"
if str(LOD) not in sys.path:
    sys.path.insert(0, str(LOD))
score_lod = importlib.import_module("score_lod")


def _methods(**kw):
    base = dict(cfg={}, asm_key="miniasm", asm_label="miniasm", n_attempted=4,
                assembly_ran=True, polish={}, reorient_status="", repolished=False,
                annotated=False, has_reference=False, provenance={})
    base.update(kw)
    return gr._methods(**base)["text"]


class LimitsTest(unittest.TestCase):

    def test_the_ranges_are_the_measured_ones(self):
        table = LOD / "tables" / limits.ENGINE_COMMIT / "lod95.tsv"
        rows = score_lod.read_tsv(table)
        self.assertEqual(limits.SECOND_PLASMID_LOD,
                         score_lod.lod_range(rows, score_lod.SECOND_PLASMID_KINDS))
        self.assertEqual(limits.SECOND_VERSION_LOD,
                         score_lod.lod_range(rows, score_lod.SECOND_VERSION_KINDS))
        self.assertEqual(limits.STATED_SECOND_VERSION_LOD,
                         score_lod.lod_range(rows, limits.STATED_KINDS))
        self.assertEqual(set(limits.STATED_KINDS) | {"mixed3"},
                         set(score_lod.SECOND_VERSION_KINDS))
        self.assertEqual(limits.ONE_BASE_LOD, score_lod.lod_range(rows, ("snp",)))

    def test_the_sentence(self):
        s = limits.lod_sentence()
        lo, hi = limits.SECOND_PLASMID_LOD
        self.assertIn(f"A second plasmid in fewer than about {lo}-{hi}% of the molecules", s)
        lo, hi = limits.STATED_SECOND_VERSION_LOD
        self.assertIn(f"a second version of this plasmid in fewer than about {lo}-{hi}%", s)
        lo, hi = limits.ONE_BASE_LOD
        self.assertIn(f"a single-base difference needs about {lo}-{hi}%", s)
        self.assertIn("may not be detected", s)
        self.assertIn("real nanopore reads at 100x to 2,000x", s)
        self.assertNotIn("—", s)
        off = limits.lod_sentence(mixture_checks=False)
        self.assertIn("switched off", off)
        self.assertIn("no second plasmid or second version", off)

    def test_the_report_methods_carry_it_when_a_sequence_was_assembled(self):
        self.assertIn(limits.lod_sentence(), _methods())
        self.assertIn(limits.lod_sentence(), _methods(has_reference=True))
        self.assertNotIn("may not be detected", _methods(assembly_ran=False))
        off = _methods(cfg={"qc_settings": {"het_enabled": False}})
        self.assertIn(limits.lod_sentence(mixture_checks=False), off)
        self.assertNotIn("may not be detected", off)

    def test_the_validation_report_carries_it(self):
        html = build_ref_report({"sample_alias": "s1", "reference_name": "pTest",
                                 "verdict": "PASS", "assembly_len": 5000,
                                 "check": {"verdict": "PASS", "status": "ok",
                                           "identity": 100.0, "n_differences": 0}})
        self.assertIn(limits.lod_sentence(), html)


if __name__ == "__main__":
    unittest.main()
