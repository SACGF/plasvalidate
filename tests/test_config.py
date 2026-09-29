"""PipelineConfig - defaults, the assembly_needed property, and from_args wiring.

Tool-free: PipelineConfig is a plain dataclass of primitives and from_args reads an
argparse namespace, so no bio tool (mappy/Flye/Medaka/...) is ever touched. These lock
the ~nine boolean inversions in from_args (compress/deconcat_reads/medaka_bacteria/
het_enabled/canonical_rotation/refine_use_all_reads/hard_retry/read_consensus_enabled/
structural_enabled) plus the getattr(...) defaults for absent optional flags, the
assembly_needed OR-of-three property, and the AttributeError raised when a REQUIRED
bare-attribute field is missing. The repolish and two_pass_sketch inversions are covered
by test_repolish_stage / test_two_pass_sketch respectively.

Run:  python -m unittest tests.test_config -v
"""

from __future__ import annotations

import argparse
import unittest

from validation_engine.config import PipelineConfig


def _min_ns() -> argparse.Namespace:
    """A namespace with exactly the bare-attribute (non-getattr) args from_args requires.

    Every field here is read as ``args.<name>`` in from_args (no getattr guard), so all
    must be present or from_args raises AttributeError. Optional flags are deliberately
    omitted so their getattr defaults apply.
    """
    return argparse.Namespace(
        min_length=0, max_length=0, min_quality=9.0, hist_bin=100,
        host_min_coverage=0.5, min_size=500, min_plasmid_size=1000,
        target_coverage=60.0, min_coverage_frac=0.8, subsamples=4, max_subsamples=12,
        seed=0, read_window_low=0.0, read_window_high=0.0, threads=1,
        no_deconcat_reads=False, deconcat_read_copy_tol=0.15, deconcat_tolerance=0.2,
        reconcile_tolerance=0.02, medaka_model=None, medaka_cmd="medaka_consensus",
        polish_max_overlap=1000, reorient_min_coverage=0.5,
    )


class TestDefaults(unittest.TestCase):
    """PipelineConfig() dataclass defaults (case 1)."""

    def test_boolean_defaults(self):
        cfg = PipelineConfig()
        self.assertEqual(cfg.compress, "auto")      # resolved per barcode by run_barcode
        self.assertIs(cfg.medaka_bacteria, True)
        self.assertIs(cfg.canonical_rotation, True)
        self.assertIs(cfg.hard_retry, True)
        self.assertIs(cfg.het_enabled, True)
        self.assertIs(cfg.structural_enabled, True)
        self.assertIs(cfg.read_consensus_enabled, True)
        self.assertIs(cfg.refine_use_all_reads, True)
        self.assertIs(cfg.ensemble, False)
        self.assertIs(cfg.two_pass_sketch, False)

    def test_scalar_defaults(self):
        cfg = PipelineConfig()
        self.assertEqual(cfg.fallback_assembler, "flye")
        self.assertEqual(cfg.flye_timeout, 600)
        self.assertEqual(cfg.flye_max_gb, 0.0)


class TestAssemblyNeeded(unittest.TestCase):
    """assembly_needed == report_assembly OR report_annotation OR report_base_support."""

    def test_true_when_only_assembly_selected(self):
        # Isolates the report_assembly term (the most important — it gates whether
        # assembly runs): dropping it from the disjunction must fail here.
        cfg = PipelineConfig(
            report_assembly=True, report_annotation=False, report_base_support=False
        )
        self.assertIs(cfg.assembly_needed, True)

    def test_true_when_only_base_support_selected(self):
        cfg = PipelineConfig(
            report_assembly=False, report_annotation=False, report_base_support=True
        )
        self.assertIs(cfg.assembly_needed, True)

    def test_true_when_only_annotation_selected(self):
        cfg = PipelineConfig(
            report_assembly=False, report_annotation=True, report_base_support=False
        )
        self.assertIs(cfg.assembly_needed, True)

    def test_false_only_when_all_three_off_and_read_qc_does_not_force_it(self):
        # All three dependent sections off => no assembly, even though the (cheap,
        # always-produced) read-QC panel is on: it does NOT depend on the sequence.
        cfg = PipelineConfig(
            report_read_qc=True,
            report_assembly=False,
            report_annotation=False,
            report_base_support=False,
        )
        self.assertIs(cfg.assembly_needed, False)


class TestFromArgsInversions(unittest.TestCase):
    """The `not <flag>` inversions in from_args not covered by other test files.

    (repolish -> test_repolish_stage; two_pass_sketch -> test_two_pass_sketch.)
    """

    def test_uncompressed_inverts_compress(self):
        ns = _min_ns()
        ns.uncompressed = True
        self.assertEqual(PipelineConfig.from_args(ns).compress, "off")

    def test_no_deconcat_reads_inverts_deconcat_reads(self):
        ns = _min_ns()
        ns.no_deconcat_reads = True   # required bare attribute, flipped from _min_ns default
        self.assertIs(PipelineConfig.from_args(ns).deconcat_reads, False)

    def test_no_bacteria_inverts_medaka_bacteria(self):
        ns = _min_ns()
        ns.no_bacteria = True
        self.assertIs(PipelineConfig.from_args(ns).medaka_bacteria, False)

    def test_no_heterogeneity_inverts_het_enabled(self):
        ns = _min_ns()
        ns.no_heterogeneity = True
        self.assertIs(PipelineConfig.from_args(ns).het_enabled, False)

    def test_no_canonical_rotation_inverts_canonical_rotation(self):
        ns = _min_ns()
        ns.no_canonical_rotation = True
        self.assertIs(PipelineConfig.from_args(ns).canonical_rotation, False)

    def test_no_all_reads_inverts_refine_use_all_reads(self):
        ns = _min_ns()
        ns.no_all_reads = True
        self.assertIs(PipelineConfig.from_args(ns).refine_use_all_reads, False)

    def test_no_hard_retry_inverts_hard_retry(self):
        ns = _min_ns()
        ns.no_hard_retry = True
        self.assertIs(PipelineConfig.from_args(ns).hard_retry, False)

    def test_no_read_consensus_inverts_read_consensus_enabled(self):
        ns = _min_ns()
        ns.no_read_consensus = True
        self.assertIs(PipelineConfig.from_args(ns).read_consensus_enabled, False)

    def test_no_structural_inverts_structural_enabled(self):
        ns = _min_ns()
        ns.no_structural = True
        self.assertIs(PipelineConfig.from_args(ns).structural_enabled, False)


class TestFromArgsGetattrDefaults(unittest.TestCase):
    """When optional flags are ABSENT, from_args falls back to its getattr defaults."""

    def test_defaults_when_optional_flags_absent(self):
        cfg = PipelineConfig.from_args(_min_ns())
        # `not getattr(..., False)` inversions default True (flag absent => not False):
        self.assertIs(cfg.medaka_bacteria, True)
        self.assertIs(cfg.het_enabled, True)
        self.assertIs(cfg.canonical_rotation, True)
        self.assertIs(cfg.refine_use_all_reads, True)
        self.assertIs(cfg.hard_retry, True)
        self.assertIs(cfg.read_consensus_enabled, True)
        self.assertIs(cfg.structural_enabled, True)
        # plain getattr defaults:
        self.assertIs(cfg.ensemble, False)
        self.assertIs(cfg.two_pass_sketch, False)
        self.assertFalse(hasattr(cfg, "variants_backend"))   # Clair3 removed for 1.0
        self.assertEqual(cfg.flye_timeout, 600)
        self.assertEqual(cfg.flye_max_gb, 0.0)
        self.assertEqual(cfg.auto_length_bias, 2.0)


class TestFromArgsPresentValues(unittest.TestCase):
    """from_args reads supplied optional and required values through verbatim."""

    def test_reads_present_optional_values(self):
        ns = _min_ns()
        ns.auto_length_bias = 3.0
        ns.structural_min_len = 80
        ns.het_purity = 0.95
        ns.flye_timeout = 120
        ns.flye_max_gb = 8.0
        cfg = PipelineConfig.from_args(ns)
        self.assertEqual(cfg.auto_length_bias, 3.0)
        self.assertEqual(cfg.structural_min_len, 80)
        self.assertEqual(cfg.het_purity, 0.95)
        self.assertEqual(cfg.flye_timeout, 120)
        self.assertEqual(cfg.flye_max_gb, 8.0)

    def test_reads_required_bare_attribute_fields(self):
        ns = _min_ns()
        ns.min_length = 250
        ns.max_length = 9000
        ns.threads = 4
        ns.target_coverage = 80.0
        ns.reorient_min_coverage = 0.7
        ns.seed = 7
        cfg = PipelineConfig.from_args(ns)
        self.assertEqual(cfg.min_length, 250)
        self.assertEqual(cfg.max_length, 9000)
        self.assertEqual(cfg.threads, 4)
        self.assertEqual(cfg.target_coverage, 80.0)
        self.assertEqual(cfg.reorient_min_coverage, 0.7)
        self.assertEqual(cfg.seed, 7)


class TestFromArgsFailure(unittest.TestCase):
    """A missing REQUIRED bare-attribute field is NOT getattr-guarded -> AttributeError."""

    def test_missing_threads_raises_attribute_error(self):
        ns = _min_ns()
        delattr(ns, "threads")
        with self.assertRaises(AttributeError):
            PipelineConfig.from_args(ns)

    def test_missing_reorient_min_coverage_raises_attribute_error(self):
        ns = _min_ns()
        delattr(ns, "reorient_min_coverage")
        with self.assertRaises(AttributeError):
            PipelineConfig.from_args(ns)

    def test_missing_no_deconcat_reads_raises_attribute_error(self):
        # no_deconcat_reads is the ONE inversion read as a bare required attribute
        # (`deconcat_reads=not args.no_deconcat_reads`), not getattr(..., False).
        # Omitting it must raise, pinning it as required (not silently optional).
        ns = _min_ns()
        delattr(ns, "no_deconcat_reads")
        with self.assertRaises(AttributeError):
            PipelineConfig.from_args(ns)


if __name__ == "__main__":
    unittest.main(verbosity=2)


class TestRefineAndPolishFlags(unittest.TestCase):
    """The command line offers what the portal's configuration page does: the refine read
    choice, reads per strand and the hac second polish."""

    def test_the_flags_reach_the_config(self):
        from validation_engine import cli
        args = cli.build_parser().parse_args(
            ["auto", "reads", "-o", "out", "--refine-selection", "file",
             "--refine-strand-x", "300", "--no-hac-hybrid"])
        cfg = PipelineConfig.from_args(args)
        self.assertEqual((cfg.refine_selection, cfg.refine_strand_x, cfg.polish_hac_hybrid),
                         ("file", 300.0, False))

    def test_the_defaults_are_the_engines(self):
        from validation_engine import cli
        cfg = PipelineConfig.from_args(cli.build_parser().parse_args(["auto", "r", "-o", "o"]))
        self.assertEqual((cfg.refine_selection, cfg.refine_strand_x, cfg.polish_hac_hybrid),
                         ("v3", 600.0, True))
