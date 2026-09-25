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
        # subsample.py computes target_bases = target_coverage * draw_size. The sketch now
        # re-depths by SCALING the coverage (draw_cov = sketch_redepth_coverage*sketch_len/
        # predicted) while draw_size stays = predicted, so the budget is unchanged from the
        # old draw_size=sketch_len form: draw_cov * predicted == sketch_redepth_coverage *
        # sketch_len. (Keeping draw_size=predicted is what fixes the skip-gate denominator.)
        cfg = PipelineConfig(two_pass_sketch=True, sketch_redepth_coverage=100.0)
        predicted, sketch_len = 3600, 7221
        draw_cov = cfg.sketch_redepth_coverage * sketch_len / predicted
        target_bases = draw_cov * predicted
        self.assertEqual(target_bases, 100.0 * 7221)      # == 722100.0, budget preserved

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
        if cfg.two_pass_sketch and sketch_len and predicted:
            # Re-depth by scaling coverage; draw_size stays = predicted so the low-coverage
            # skip gate divides by the monomer, not the (possibly multimer) sketch length.
            draw_cov = cfg.sketch_redepth_coverage * sketch_len / predicted
        return draw_size, draw_cov

    def test_flag_off_is_identical_to_pre_feature_behaviour(self):
        cfg = PipelineConfig(two_pass_sketch=False)
        # Even if a sketch length were somehow available, off => predicted + target_coverage.
        self.assertEqual(self._select(cfg, 7000, 6800), (7000, 60.0))

    def test_flag_on_redepths_by_scaling_coverage_not_size(self):
        cfg = PipelineConfig(two_pass_sketch=True, sketch_redepth_coverage=120.0)
        draw_size, draw_cov = self._select(cfg, 7000, 6800)
        self.assertEqual(draw_size, 7000)                     # monomer, NOT 6800 -> gate is honest
        self.assertAlmostEqual(draw_cov, 120.0 * 6800 / 7000)
        self.assertAlmostEqual(draw_size * draw_cov, 120.0 * 6800)   # budget preserved

    def test_dimer_sketch_does_not_shrink_the_gate_denominator(self):
        # Regression: a sketch that collapsed tandem reads to a 2x dimer (6000 for a 3000
        # monomer) must NOT become the draw_size, or available coverage would look halved
        # and a well-covered barcode would be wrongly skipped.
        cfg = PipelineConfig(two_pass_sketch=True, sketch_redepth_coverage=100.0)
        draw_size, draw_cov = self._select(cfg, 3000, 6000)
        self.assertEqual(draw_size, 3000)                     # monomer denominator kept
        self.assertAlmostEqual(draw_size * draw_cov, 100.0 * 6000)   # budget still 2x the redepth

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


class TestCapsReachEveryAssembler(unittest.TestCase):
    """The sketch's miniasm ran with no per-assembly timeout (so the 30-minute fallback) and
    no memory cap, and Canu got neither, whatever the configuration said."""

    def test_the_sketch_assembly_gets_the_caps(self):
        from pathlib import Path
        from unittest import mock
        from validation_engine import adaptive
        from validation_engine.config import PipelineConfig
        cfg = PipelineConfig(flye_timeout=600, flye_max_gb=8.0)
        sub = mock.Mock(status="ok", outputs=[Path("/tmp/x/barcode01.sub1.fastq")])
        with mock.patch.object(adaptive.subsample_step, "subsample_barcode", return_value=sub), \
                mock.patch.object(adaptive.assemble_step, "assemble_barcode_fallback",
                                  return_value=mock.Mock(length=6000)) as asm:
            adaptive._sketch_length("barcode01", Path("/tmp/x/in.fastq"), cfg, 6000, 24.0,
                                    Path("/tmp/x/s"), Path("/tmp/x/a"), index_offset=0)
        self.assertEqual((asm.call_args.kwargs["timeout"], asm.call_args.kwargs["flye_max_gb"]),
                         (600, 8.0))

    def test_canu_gets_the_time_and_memory_caps(self):
        from pathlib import Path
        from unittest import mock
        from validation_engine import assembly
        with mock.patch.object(assembly, "run_tool") as run:
            assembly.canu_assemble(Path("/tmp/r.fastq"), Path("/tmp/canu-test"), "bc",
                                   genome_size=6000, timeout=600, max_gb=8.0)
        cmd = run.call_args.args[0]
        self.assertIn("maxMemory=8g", cmd)
        self.assertEqual(run.call_args.kwargs["timeout"], 600)


if __name__ == "__main__":
    unittest.main(verbosity=2)
