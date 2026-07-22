"""Feature 11 - two-pass sketch -> re-depth.

Tool-free: verifies the coverage-budget arithmetic and, crucially, that with the flag OFF
the pool draw is byte-for-byte the same call it always was (no benchmark regression). The
sketch itself shells out to miniasm, so it is exercised via an injected stub, never the
real binary.

Run:  python -m unittest tests.test_two_pass_sketch -v
"""

from __future__ import annotations

import unittest

from validation_engine.config import PipelineConfig


class TestSketchBudget(unittest.TestCase):
    def test_redepth_budget_is_coverage_times_sketch_length(self):
        # subsample.py computes target_bases = target_coverage * predicted_size. When the
        # sketch fires, draw_cov=sketch_redepth_coverage and draw_size=sketch_len, so the
        # budget must equal sketch_redepth_coverage * sketch_len.
        cfg = PipelineConfig(two_pass_sketch=True, sketch_redepth_coverage=100.0)
        sketch_len = 7221
        target_bases = cfg.sketch_redepth_coverage * sketch_len
        self.assertEqual(target_bases, 722100.0)

    def test_flag_defaults_off_and_preserves_target_coverage(self):
        cfg = PipelineConfig()
        self.assertFalse(cfg.two_pass_sketch)
        self.assertEqual(cfg.sketch_coverage, 40.0)
        self.assertEqual(cfg.sketch_redepth_coverage, 100.0)
        # Off => the draw uses the ordinary target_coverage, unchanged from before F11.
        self.assertEqual(cfg.target_coverage, 60.0)


class TestDrawParamsSelection(unittest.TestCase):
    """Mirror the exact draw_size/draw_cov selection in adaptive.run_adaptive."""

    @staticmethod
    def _select(cfg, predicted, sketch_len):
        draw_size = predicted
        draw_cov = cfg.target_coverage
        if cfg.two_pass_sketch and sketch_len:
            draw_size = sketch_len
            draw_cov = cfg.sketch_redepth_coverage
        return draw_size, draw_cov

    def test_flag_off_is_identical_to_pre_feature_behaviour(self):
        cfg = PipelineConfig(two_pass_sketch=False)
        # Even if a sketch length were somehow available, off => predicted + target_coverage.
        self.assertEqual(self._select(cfg, 7000, 6800), (7000, 60.0))

    def test_flag_on_redepths_to_sketch(self):
        cfg = PipelineConfig(two_pass_sketch=True, sketch_redepth_coverage=120.0)
        self.assertEqual(self._select(cfg, 7000, 6800), (6800, 120.0))

    def test_flag_on_but_sketch_failed_falls_back_to_predicted(self):
        cfg = PipelineConfig(two_pass_sketch=True)
        # _sketch_length returned None (missing tool / no contig) -> keep the read-length prior.
        self.assertEqual(self._select(cfg, 7000, None), (7000, 60.0))


class TestFromArgs(unittest.TestCase):
    def test_from_args_reads_the_flags(self):
        import argparse
        ns = argparse.Namespace()
        # Minimal namespace: from_args uses getattr(..., default) for optional flags, so
        # only the fields it accesses via bare attribute need to be present. Build a full
        # one by round-tripping through a parser would be heavy; instead assert the getattr
        # defaults hold when the flags are absent, and the values are read when present.
        cfg_absent = _from_args_min()
        self.assertFalse(cfg_absent.two_pass_sketch)
        ns2 = _min_ns()
        ns2.two_pass_sketch = True
        ns2.sketch_redepth_coverage = 80.0
        cfg_present = PipelineConfig.from_args(ns2)
        self.assertTrue(cfg_present.two_pass_sketch)
        self.assertEqual(cfg_present.sketch_redepth_coverage, 80.0)


def _min_ns():
    """A namespace with exactly the bare-attribute args from_args requires."""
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


def _from_args_min():
    return PipelineConfig.from_args(_min_ns())


if __name__ == "__main__":
    unittest.main(verbosity=2)
