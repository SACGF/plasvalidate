"""Feature 08 - rotate-then-repolish (2nd Medaka pass after rotation).

Tool-free: Medaka is never invoked. These lock the wiring that Feature 08 depends on:
the new 10b_polish stage is registered and ordered after reorient, the final-sequence
selection prefers repolish > reorient > polish, the deliverable/summary layout includes
it, and the config/CLI toggle round-trips. The seam-repair itself needs the real Medaka
stack and is covered by the WSL acceptance run noted in the roadmap.

Run:  python -m unittest tests.test_repolish_stage -v
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from validation_engine import pipeline
from validation_engine.config import PipelineConfig


class TestStageRegistration(unittest.TestCase):
    def test_repolish_is_ordered_right_after_reorient(self):
        s = pipeline.STAGES
        self.assertIn("repolish", s)
        self.assertEqual(s.index("repolish"), s.index("reorient") + 1)
        # must run before the downstream consumers of the final sequence
        self.assertLess(s.index("repolish"), s.index("annotate"))
        self.assertLess(s.index("repolish"), s.index("support"))

    def test_auto_stages_mirrors_pipeline_stages(self):
        from validation_engine.cli import AUTO_STAGES
        self.assertEqual(AUTO_STAGES, pipeline.STAGES)

    def test_repolish_dir_and_publish_registration(self):
        self.assertEqual(pipeline._DIRS["repolish"], "10b_polish")
        # summary merged by publish, and the FASTA copied up as a deliverable
        self.assertIn(("10b_polish", "polish_summary.tsv"), pipeline._SUMMARY_FILES)
        self.assertIn("10b_polish", pipeline._ARTIFACT_DIRS)


class TestFinalSelectionPreference(unittest.TestCase):
    """The 'most-processed sequence' selector must prefer repolish > reorient > polish."""

    @staticmethod
    def _select(root: Path):
        # Mirror pipeline.run_barcode's selector exactly.
        def d(name):
            return root / pipeline._DIRS[name]
        return next(
            (d(s) for s in ("repolish", "reorient", "polish")
             if d(s).is_dir() and any(d(s).glob("*.fasta"))),
            d("polish"),
        )

    def _mk(self, root, stage):
        p = root / pipeline._DIRS[stage]
        p.mkdir(parents=True, exist_ok=True)
        (p / "bc01.fasta").write_text(">bc01\nACGT\n")

    def test_prefers_repolish_when_present(self):
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            for stage in ("polish", "reorient", "repolish"):
                self._mk(root, stage)
            self.assertEqual(self._select(root).name, "10b_polish")

    def test_falls_back_to_reorient_then_polish(self):
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            self._mk(root, "polish")
            self._mk(root, "reorient")
            self.assertEqual(self._select(root).name, "10_reorient")   # no repolish
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            self._mk(root, "polish")
            self.assertEqual(self._select(root).name, "09_polish")     # neither ran


class TestConfigToggle(unittest.TestCase):
    def test_repolish_defaults_on(self):
        self.assertTrue(PipelineConfig().repolish)

    def test_no_repolish_flag_disables(self):
        import argparse
        ns = _min_ns()
        ns.no_repolish = True
        self.assertFalse(PipelineConfig.from_args(ns).repolish)

    def test_absent_flag_leaves_it_on(self):
        self.assertTrue(PipelineConfig.from_args(_min_ns()).repolish)


def _min_ns():
    import argparse
    return argparse.Namespace(
        min_length=0, max_length=0, min_quality=9.0, hist_bin=100,
        host_min_coverage=0.5, min_size=500, min_plasmid_size=1000,
        target_coverage=60.0, min_coverage_frac=0.8, subsamples=4, max_subsamples=12,
        seed=0, read_window_low=0.0, read_window_high=0.0, threads=1,
        no_deconcat_reads=False, deconcat_read_copy_tol=0.15, deconcat_tolerance=0.2,
        reconcile_tolerance=0.02, medaka_model=None, medaka_cmd="medaka_consensus",
        polish_max_overlap=1000, reorient_min_coverage=0.5,
    )


if __name__ == "__main__":
    unittest.main(verbosity=2)
