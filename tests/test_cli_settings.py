"""Every engine setting a user may change is on the command line, held to the same ranges as
the portal's configuration page.

The QC thresholds (size window, agreeing columns, consensus depth floor, the tandem switch),
the consensus read filters (agreement floor, MAPQ, identity, read fraction, reads of any
length), the read-check filters and the annotation cache's age limit could be set in the
portal or not at all: the command line had no flag for them, so a CLI run could not match a
portal configuration. And the CLI took any number for a QC setting, a mixed-clone purity of
0 included, which can never call a mixed clone.

Run:  python -m unittest tests.test_cli_settings -v
"""

from __future__ import annotations

import contextlib
import io
import unittest
from dataclasses import fields

from validation_engine import cli
from validation_engine.config import (
    CLI_ONLY_SETTINGS, INTERNAL_SETTINGS, PORTAL_ONLY_SETTINGS, QC_SETTING_OFF,
    QC_SETTING_RANGES, PipelineConfig,
)

# flag, the value given, the field it sets, the value the field gets. One per setting a user
# may change from the command line.
FLAGS = [
    (["--compress", "on"], "compress", "on"),
    (["--reference-match", "closest"], "reference_match", "closest"),
    (["--insert-reference", "pX"], "reference_inserts", ("pX",)),
    (["--min-length", "200"], "min_length", 200),
    (["--max-length", "90000"], "max_length", 90000),
    (["--min-quality", "12"], "min_quality", 12.0),
    (["--hist-bin", "50"], "hist_bin", 50),
    (["--host-min-coverage", "0.7"], "host_min_coverage", 0.7),
    (["--min-size", "800"], "min_size", 800),
    (["--min-plasmid-size", "1500"], "min_plasmid_size", 1500),
    (["--target-coverage", "80"], "target_coverage", 80.0),
    (["--min-coverage-frac", "0.6"], "min_coverage_frac", 0.6),
    (["--subsamples", "6"], "subsamples", 6),
    (["--max-subsamples", "18"], "max_subsamples", 18),
    (["--seed", "7"], "seed", 7),
    (["--read-window-low", "0.5"], "read_window_low", 0.5),
    (["--read-window-high", "1.5"], "read_window_high", 1.5),
    (["--length-bias", "1"], "length_bias", 1.0),
    (["--auto-length-bias", "1.5"], "auto_length_bias", 1.5),
    (["--max-read-multiple", "6"], "max_read_multiple", 6.0),
    (["--two-pass-sketch"], "two_pass_sketch", True),
    (["--sketch-coverage", "30"], "sketch_coverage", 30.0),
    (["--sketch-redepth-coverage", "150"], "sketch_redepth_coverage", 150.0),
    (["--assembler", "flye"], "assembler", "flye"),
    (["--threads", "4"], "threads", 4),
    (["--no-deconcat-reads"], "deconcat_reads", False),
    (["--deconcat-read-copy-tol", "0.1"], "deconcat_read_copy_tol", 0.1),
    (["--flye-timeout", "300"], "flye_timeout", 300),
    (["--flye-max-gb", "8"], "flye_max_gb", 8.0),
    (["--deconcat-tolerance", "0.1"], "deconcat_tolerance", 0.1),
    (["--reconcile-tolerance", "0.03"], "reconcile_tolerance", 0.03),
    (["--size-anchor-tol", "0.05"], "size_anchor_tol", 0.05),
    (["--anchor-confirm", "4"], "anchor_confirm", 4),
    (["--no-hard-retry"], "hard_retry", False),
    (["--hard-retry-coverage", "2"], "hard_retry_coverage", 2.0),
    (["--fallback-assembler", "none"], "fallback_assembler", "none"),
    (["--ensemble"], "ensemble", True),
    (["--no-read-consensus"], "read_consensus_enabled", False),
    (["--read-consensus-min-reads", "20"], "read_consensus_min_reads", 20),
    (["--read-consensus-min-fraction", "0.2"], "read_consensus_min_fraction", 0.2),
    (["--medaka-model", "auto"], "medaka_model", "auto"),
    (["--medaka-cmd", "medaka2"], "medaka_cmd", "medaka2"),
    (["--polish-max-overlap", "500"], "polish_max_overlap", 500),
    (["--medaka-timeout", "300"], "medaka_timeout", 300),
    (["--no-bacteria"], "medaka_bacteria", False),
    (["--basecaller-model", "dna_r10.4.1_e8.2_400bps_sup@v4.3.0"], "basecaller_model",
     "dna_r10.4.1_e8.2_400bps_sup@v4.3.0"),
    (["--offline"], "offline", True),
    (["--medaka-max-depth", "200"], "medaka_max_depth", 200.0),
    (["--refine-min-agreement", "0.8"], "refine_min_agreement", 0.8),
    (["--align-min-mapq", "5"], "align_min_mapq", 5),
    (["--align-min-identity", "0.85"], "align_min_identity", 0.85),
    (["--align-min-read-frac", "0.7"], "align_min_read_frac", 0.7),
    (["--no-all-reads"], "refine_use_all_reads", False),
    (["--refine-max-coverage", "500"], "refine_max_coverage", 500.0),
    (["--refine-selection", "file"], "refine_selection", "file"),
    (["--refine-strand-x", "300"], "refine_strand_x", 300.0),
    (["--no-hac-hybrid"], "polish_hac_hybrid", False),
    (["--no-heterogeneity"], "het_enabled", False),
    (["--het-purity", "0.8"], "het_purity", 0.8),
    (["--het-min-variable", "5"], "het_min_variable", 5),
    (["--no-ecoli-split"], "ecoli_split", False),
    (["--support-max-depth", "1000"], "support_max_depth", 1000.0),
    (["--support-min-identity", "0.8"], "support_min_identity", 0.8),
    (["--support-min-read-frac", "0.5"], "support_min_read_frac", 0.5),
    (["--no-structural"], "structural_enabled", False),
    (["--no-second-plasmid"], "second_plasmid", False),
    (["--structural-min-len", "80"], "structural_min_len", 80),
    (["--structural-min-fraction", "0.2"], "structural_min_fraction", 0.2),
    (["--reorient-min-coverage", "0.6"], "reorient_min_coverage", 0.6),
    (["--no-canonical-rotation"], "canonical_rotation", False),
    (["--repolish"], "repolish", True),
    (["--no-annotate-cache"], "annotate_cache", False),
    (["--annotate-cache-dir", "/tmp/c"], "annotate_cache_dir", "/tmp/c"),
    (["--annotate-cache-gb", "4"], "annotate_cache_max_gb", 4.0),
    (["--annotate-cache-days", "30"], "annotate_cache_max_days", 30.0),
    (["--qc-predict-size-warn", "0.2"], "qc_predict_size_warn", 0.2),
    (["--qc-size-window-lo", "0.9"], "qc_size_window_lo", 0.9),
    (["--qc-size-window-hi", "1.2"], "qc_size_window_hi", 1.2),
    (["--qc-min-agree-columns", "0.95"], "qc_min_agree_columns", 0.95),
    (["--qc-disable-tandem-fail"], "qc_disable_tandem_fail", True),
    (["--qc-min-consensus-depth", "40"], "qc_min_consensus_depth", 40.0),
    (["--primer-mismatches", "1"], "primer_mismatches", 1),
    # 1.3.1: the Fast preset and the settings it sets that had no flag
    (["--preset", "fast"], "preset", "fast"),
    (["--annotate-fast"], "annotate_fast", True),
    (["--rfam"], "annotate_rfam", True),
    (["--no-coseg"], "het_coseg", False),
    (["--support-check-depth", "1000"], "support_check_depth", 1000.0),
    # 1.3.4: linearisation at a cut site (#43)
    (["--cut-site", "BsaI"], "cut_site", "BsaI"),
]


def _parse(*argv, command="auto"):
    err = io.StringIO()
    with contextlib.redirect_stderr(err):
        args = cli.build_parser().parse_args([command, "reads", "-o", "out", *argv]
                                             if command == "auto" else
                                             [command, "barcode01", "-o", "out", *argv])
    return args


class EverySettingHasAFlagTest(unittest.TestCase):
    def test_each_flag_reaches_its_setting(self):
        for command in ("auto", "run-barcode"):
            for argv, field, want in FLAGS:
                with self.subTest(command=command, flag=argv[0]):
                    cfg = PipelineConfig.from_args(_parse(*argv, command=command))
                    self.assertEqual(getattr(cfg, field), want)
                    self.assertNotEqual(getattr(PipelineConfig(), field), want)

    def test_every_setting_is_a_flag_or_listed_as_not_one(self):
        on_cli = {field for _, field, _ in FLAGS}
        everything = {f.name for f in fields(PipelineConfig)}
        not_on_cli = set(INTERNAL_SETTINGS) | set(PORTAL_ONLY_SETTINGS)
        self.assertEqual(sorted(everything - not_on_cli), sorted(on_cli))
        self.assertFalse(on_cli & not_on_cli)
        self.assertTrue(set(CLI_ONLY_SETTINGS) <= on_cli)

    def test_without_flags_the_defaults_are_the_engines(self):
        cfg = PipelineConfig.from_args(_parse())
        base = PipelineConfig()
        for _, field, _ in FLAGS:
            with self.subTest(field=field):
                self.assertEqual(getattr(cfg, field), getattr(base, field))


class MedakaModelGivenTest(unittest.TestCase):
    """1.3.1 (I3b): --medaka-model was silently ignored under the default --bacteria. Given, it
    is used: it sets the model and that it was given, which turns the bacterial model and the
    hac hybrid off for it; not given, the fields are 1.3.0's."""

    def test_given_sets_both(self):
        cfg = PipelineConfig.from_args(_parse("--medaka-model", "r1041_e82_400bps_sup_v5.0.0"))
        self.assertEqual(cfg.medaka_model, "r1041_e82_400bps_sup_v5.0.0")
        self.assertTrue(cfg.medaka_model_explicit)
        self.assertFalse(cfg.polish_bacteria())

    def test_not_given_is_as_before(self):
        cfg = PipelineConfig.from_args(_parse())
        self.assertEqual(cfg, PipelineConfig())
        self.assertFalse(cfg.medaka_model_explicit)
        self.assertTrue(cfg.polish_bacteria())
        self.assertFalse(PipelineConfig.from_args(_parse("--no-bacteria")).polish_bacteria())

    def test_the_offline_environment_flag(self):
        from unittest import mock
        import os
        with mock.patch.dict(os.environ, {"PLASVALIDATE_OFFLINE": "1"}):
            self.assertTrue(PipelineConfig.from_args(_parse()).offline)
        with mock.patch.dict(os.environ, {"PLASVALIDATE_OFFLINE": "0"}):
            self.assertFalse(PipelineConfig.from_args(_parse()).offline)


class QcSettingRangesTest(unittest.TestCase):
    """A QC setting outside its range is refused with the range named, as on the portal."""

    @staticmethod
    def _flag(key):
        return "--" + key.replace("_", "-")

    def _refused(self, key, value):
        err = io.StringIO()
        with contextlib.redirect_stderr(err), self.assertRaises(SystemExit):
            cli.build_parser().parse_args(["auto", "r", "-o", "o", self._flag(key), value])
        return err.getvalue()

    def test_values_that_switch_a_check_off_are_refused(self):
        for key, value in (("het_purity", "0"), ("het_purity", "0.5"), ("het_purity", "1"),
                           ("structural_min_fraction", "1"), ("qc_min_agree_columns", "0"),
                           ("qc_size_window_lo", "0"), ("qc_size_window_hi", "10"),
                           ("refine_min_agreement", "0"), ("target_coverage", "5"),
                           ("qc_min_consensus_depth", "1"), ("het_min_variable", "2"),
                           ("het_min_variable", "1000"), ("support_min_identity", "0"),
                           ("align_min_identity", "1"), ("structural_min_len", "0"),
                           ("refine_max_coverage", "10"), ("het_purity", "nan"),
                           ("structural_min_len", "50.5")):
            with self.subTest(key=key, value=value):
                self._refused(key, value)

    def test_the_message_names_the_range(self):
        self.assertIn("must be between 0.6 and 0.99", self._refused("het_purity", "0"))
        self.assertIn("must be 0 or between 20 and 10000",
                      self._refused("target_coverage", "5"))

    def test_each_end_and_the_off_value_are_accepted(self):
        for key, (lo, hi) in QC_SETTING_RANGES.items():
            values = [lo, hi] + ([QC_SETTING_OFF[key]] if key in QC_SETTING_OFF else [])
            for value in values:
                with self.subTest(key=key, value=value):
                    cfg = PipelineConfig.from_args(_parse(self._flag(key), f"{value:g}"))
                    self.assertEqual(getattr(cfg, key), value)

    def test_every_qc_range_has_a_flag(self):
        flags = {a for argv, _, _ in FLAGS for a in argv[:1]}
        for key in QC_SETTING_RANGES:
            self.assertIn(self._flag(key), flags)


if __name__ == "__main__":
    unittest.main()
