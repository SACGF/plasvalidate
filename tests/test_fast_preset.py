"""The Fast preset (1.3.1): a second built-in beside Default, quicker and less thorough.

Default must not change at all. Fast sets fewer subsamples, half the reads for refine, Medaka
and the read checks, pLannotate's fast mode, and skips the minority-clone test and the second
plasmid's own assembly. A Fast verdict never claims a check it didn't run: each skipped check
is named "not run (Fast)" in qc_summary.tsv (its own columns, written only for a preset run,
so a default run's table is as before), in qc.json, in the report's checklist (a grey row,
not counted among the checks) and beside the verdict; the report header and provenance.json
name the preset. The skipped checks are never verdict reasons: a Fast PASS stays a PASS.

Run:  python -m unittest tests.test_fast_preset -v
"""

from __future__ import annotations

import contextlib
import csv
import io
import json
import tempfile
import unittest
from dataclasses import fields
from pathlib import Path
from unittest import mock

from validation_engine import cli, pipeline, qc
from validation_engine.config import (
    PRESET_NOT_RUN, PRESETS, PipelineConfig, not_run_checks, preset_config, preset_values,
)


def _parse(*argv, command="auto"):
    head = [command, "reads", "-o", "out"] if command == "auto" else [command, "bc", "-o", "out"]
    with contextlib.redirect_stderr(io.StringIO()):
        return cli.parse_args([*head, *argv])


class PresetValuesTest(unittest.TestCase):
    def test_default_is_the_engine_as_it_was(self):
        self.assertEqual(PRESETS["default"], {})
        self.assertEqual(preset_config("default"), PipelineConfig())
        self.assertEqual(PipelineConfig().preset, "default")

    def test_fast_sets_only_real_settings_away_from_their_defaults(self):
        names = {f.name for f in fields(PipelineConfig)}
        base = PipelineConfig()
        for key, value in PRESETS["fast"].items():
            with self.subTest(key=key):
                self.assertIn(key, names)
                self.assertNotEqual(getattr(base, key), value)

    def test_fast_keeps_the_checks_that_decide_the_sequence(self):
        cfg = preset_config("fast")
        for keep in ("het_enabled", "structural_enabled", "hard_retry", "read_consensus_enabled",
                     "canonical_rotation", "ecoli_split", "polish_hac_hybrid",
                     "medaka_bacteria"):
            with self.subTest(setting=keep):
                self.assertTrue(getattr(cfg, keep))
        self.assertEqual((cfg.target_coverage, cfg.qc_min_consensus_depth,
                          cfg.max_subsamples, cfg.min_coverage_frac), (60.0, 0.0, 12, 0.4))
        # Medaka at 200x turned a benchmark clone's 9 C into 10 C, so Fast keeps 400x
        self.assertEqual(cfg.medaka_max_depth, PipelineConfig().medaka_max_depth)

    def test_an_unknown_preset_is_refused(self):
        with self.assertRaises(ValueError):
            preset_values("quick")

    def test_the_checks_fast_does_not_run(self):
        fast = {k: getattr(preset_config("fast"), k) for k in ("het_coseg", "second_plasmid")}
        self.assertEqual(not_run_checks("fast", fast),
                         ["minority-clone test", "second-plasmid assembly"])
        # a check turned back on runs, so it isn't listed
        self.assertEqual(not_run_checks("fast", {**fast, "het_coseg": True}),
                         ["second-plasmid assembly"])
        # the default lists nothing, even with a check switched off
        self.assertEqual(not_run_checks("default", {"second_plasmid": False}), [])
        self.assertEqual({k for k, _ in PRESET_NOT_RUN["fast"]} - set(PRESETS["fast"]), set())


class CommandLineTest(unittest.TestCase):
    def test_no_preset_is_the_default(self):
        for command in ("auto", "run-barcode"):
            with self.subTest(command=command):
                self.assertEqual(PipelineConfig.from_args(_parse(command=command)),
                                 PipelineConfig())

    def test_preset_fast_on_both_commands(self):
        for command in ("auto", "run-barcode"):
            with self.subTest(command=command):
                cfg = PipelineConfig.from_args(_parse("--preset", "fast", command=command))
                self.assertEqual(cfg, preset_config("fast"))

    def test_a_flag_given_wins_over_the_preset(self):
        cfg = PipelineConfig.from_args(_parse(
            "--subsamples", "5", "--preset", "fast", "--coseg", "--second-plasmid",
            "--no-annotate-fast", "--compress", "on", "--support-check-depth", "2000"))
        self.assertEqual((cfg.preset, cfg.subsamples, cfg.het_coseg, cfg.second_plasmid,
                          cfg.annotate_fast, cfg.compress, cfg.support_check_depth),
                         ("fast", 5, True, True, False, "on", 2000.0))
        self.assertEqual(cfg.refine_strand_x, 300.0)      # the rest is still Fast's

    def test_fast_keeps_defaults_disk_rule(self):
        # Plain intermediates always cost about 21 GB a 96-sample flow cell; "auto" is plain
        # only while the disk is under half full, gzip above, as Default.
        self.assertNotIn("compress", preset_values("fast"))
        self.assertEqual(preset_config("fast").compress, "auto")

    def test_the_preset_is_refused_unless_known(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            cli.parse_args(["auto", "r", "-o", "o", "--preset", "quick"])

    def test_the_benchmark_has_it(self):
        import importlib.util
        path = Path(__file__).resolve().parents[1] / "scripts" / "benchmark" / "run_benchmark.py"
        spec = importlib.util.spec_from_file_location("run_benchmark", path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        self.assertEqual(mod.PRESETS["fast"], ["--preset", "fast"])
        self.assertEqual(mod.PRESETS["default"], [])


class PipelineRecordsTest(unittest.TestCase):
    def test_the_read_check_depth(self):
        self.assertEqual(pipeline.qc_pileup_depth(2000.0), 2000.0)       # as before
        self.assertEqual(pipeline.qc_pileup_depth(10.0), pipeline.QC_PILEUP_MIN_DEPTH)
        self.assertEqual(pipeline.qc_pileup_depth(1000.0, 1000.0), 1000.0)
        self.assertEqual(pipeline.qc_pileup_depth(3000.0, 1000.0), 3000.0)
        self.assertEqual(pipeline.qc_pileup_depth(0.0, 1000.0), 0.0)      # every read

    def test_qc_config_and_provenance_name_the_preset(self):
        with tempfile.TemporaryDirectory() as tmp:
            sub = Path(tmp)
            for name in ("default", "fast"):
                cfg = preset_config(name)
                pipeline._write_qc_config(sub, cfg)
                pipeline._write_provenance(sub, False, None, cfg, "bc")
                q = json.loads((sub / "qc_config.json").read_text())
                p = json.loads((sub / "provenance.json").read_text())
                with self.subTest(preset=name):
                    self.assertEqual((q["preset"], p["preset"], p["settings"]["preset"]),
                                     (name, name, name))
                    self.assertEqual(q["not_run"], [] if name == "default" else
                                     ["minority-clone test", "second-plasmid assembly"])
                    t = qc.QCThresholds.from_file(sub / "qc_config.json")
                    self.assertEqual((t.preset, list(t.not_run)), (name, q["not_run"]))

    def test_an_older_qc_config_reads_as_the_default(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "qc_config.json"
            path.write_text(json.dumps({"target_coverage": 60.0}))
            t = qc.QCThresholds.from_file(path)
            self.assertEqual((t.preset, t.not_run), ("default", ()))


class QcSummaryTest(unittest.TestCase):
    def _rec(self, preset="default", not_run=()):
        return qc.QCRecord(barcode="barcode01", assembled=True, length=6361, circular=True,
                           coverage=60.0, verdict="PASS", preset=preset, not_run=list(not_run))

    def _write(self, records):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "qc_summary.tsv"
            qc.write_tsv(path, records)
            text = path.read_text()
        return text, list(csv.DictReader(io.StringIO(text), delimiter="\t"))

    def test_a_default_run_writes_the_table_as_before(self):
        text, rows = self._write([self._rec()])
        self.assertEqual(text.splitlines()[0].split("\t"), qc._COLUMNS)
        self.assertNotIn("preset", rows[0])

    def test_a_fast_run_names_what_it_did_not_run(self):
        text, rows = self._write([self._rec("fast", ["minority-clone test",
                                                     "second-plasmid assembly"])])
        self.assertEqual(text.splitlines()[0].split("\t"), qc._COLUMNS + ["preset", "not_run"])
        self.assertEqual(rows[0]["preset"], "Fast")
        self.assertEqual(rows[0]["not_run"], "minority-clone test not run (Fast); "
                                             "second-plasmid assembly not run (Fast)")
        self.assertEqual((rows[0]["verdict"], rows[0]["reasons"]), ("PASS", ""))
        from plasvalidate import qc_json
        rec = qc_json.from_row(rows[0])
        self.assertEqual((rec["preset"], rec["not_run"]),
                         ("Fast", ["minority-clone test", "second-plasmid assembly"]))

    def test_qc_json_of_a_default_row_has_no_preset_keys(self):
        from plasvalidate import qc_json
        _text, rows = self._write([self._rec()])
        self.assertNotIn("preset", qc_json.from_row(rows[0]))

    def test_not_run_is_never_a_verdict_reason(self):
        rec = qc.evaluate(self._rec("fast", ["minority-clone test"]),
                          qc.QCThresholds(preset="fast", not_run=("minority-clone test",)))
        self.assertFalse(any("not run" in r for r in rec.reasons))


class AnnotateFastTest(unittest.TestCase):
    def test_the_option_and_the_cache_key(self):
        from validation_engine import annotate_cache as ac
        from validation_engine.steps import annotate
        self.assertEqual(annotate.plannotate_options(),
                         annotate.PLANNOTATE_OPTIONS + (annotate.NO_RFAM,))
        self.assertEqual(annotate.plannotate_options(True)[-1], "--fast")
        with tempfile.TemporaryDirectory() as tmp:
            fa = Path(tmp) / "a.fa"
            fa.write_text(">a\nACGTACGTAC\n")
            cache = ac.AnnotateCache(Path(tmp) / "c")
            with mock.patch.object(ac, "plannotate_identity", return_value="i"):
                full = ac.key_for(cache, fa, annotate.plannotate_options(False))
                fast = ac.key_for(cache, fa, annotate.plannotate_options(True))
            self.assertNotEqual(full, fast)

    def test_fast_mode_reaches_plannotate(self):
        from validation_engine.steps import annotate
        with tempfile.TemporaryDirectory() as tmp:
            fa = Path(tmp) / "bc.fasta"
            fa.write_text(">bc\nACGT\n")
            seen = []
            with mock.patch.object(annotate, "_run_plannotate",
                                   side_effect=lambda *a, **k: seen.append(a[3]) or "failed"):
                annotate.run(Path(tmp), Path(tmp) / "out", fast=True)
                annotate.run(Path(tmp), Path(tmp) / "out2")
            self.assertEqual(seen, [annotate.plannotate_options(True),
                                    annotate.plannotate_options()])


class ReportTest(unittest.TestCase):
    """The report: the header's preset, the grey "not run (Fast)" rows, the note."""

    FAST = {"preset": "fast", "not_run": ["minority-clone test", "second-plasmid assembly"]}

    def _extract(self, **kw):
        from tests.test_wsf_report_text import _extract
        return _extract(**kw)

    def test_a_fast_report_lists_each_skipped_check_as_not_run(self):
        d = self._extract(extra_config=self.FAST)
        self.assertEqual(d["preset"]["label"], "Fast")
        rows = {i[0]: i for i in d["checks"]["items"]}
        self.assertEqual(rows["Minority-clone test"][1:], ["not run (Fast)", "skip"])
        self.assertEqual(rows["Second-plasmid assembly"][1:], ["not run (Fast)", "skip"])
        note = d["verdict"]["settings_note"]
        self.assertTrue(note.startswith("Verdict computed with the Fast preset"), note)
        self.assertIn("Not run (Fast): minority-clone test; second-plasmid assembly.", note)

    def test_fasts_own_settings_are_not_listed_as_changes(self):
        from validation_engine.config import QC_SETTINGS
        cfg = preset_config("fast")
        d = self._extract(extra_config=self.FAST,
                          qc_settings={k: getattr(cfg, k) for k in QC_SETTINGS})
        self.assertNotIn("Settings changed", d["verdict"]["settings_note"])
        d = self._extract(extra_config=self.FAST, qc_settings={
            **{k: getattr(cfg, k) for k in QC_SETTINGS}, "het_coseg": True})
        self.assertIn("Settings changed from Fast's: Minority-clone test on (Fast off)",
                      d["verdict"]["settings_note"])

    def test_a_default_report_is_as_before(self):
        d = self._extract()
        self.assertIsNone(d["preset"])
        self.assertFalse(any(i[2] == "skip" for i in d["checks"]["items"]))
        self.assertEqual(d["verdict"].get("settings_note", ""), "")

    def test_the_methods_name_the_preset_and_the_annotation_mode(self):
        d = self._extract(extra_config=self.FAST, provenance={
            "schema_version": 1, "barcode": "barcode01", "preset": "fast",
            "settings": {"annotate_fast": True}})
        self.assertIn(["Preset", "Fast"], d["methods"]["rows"])
        self.assertIn("pLannotate in its fast mode", d["methods"]["text"])
        genes = {i[0]: i for i in d["checks"]["items"]}["Genes annotated"]
        self.assertIn("(pLannotate fast mode)", genes[1])


if __name__ == "__main__":
    unittest.main()
