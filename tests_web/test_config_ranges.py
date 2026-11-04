"""The configuration form refuses values that would break a run or switch a check off.

The form checked only that a number was a number: het_purity=5 (no sample could ever be
pure enough, so every one failed as mixed), structural_min_fraction=1.5 (no structural
variant could ever be called), subsamples=0 and max_subsamples=-3 (nothing to assemble),
min_plasmid_size=-1, and a Medaka model of '../../etc/passwd' (Medaka takes any existing
path as a model file) were all saved. Each numeric setting now has a range, the Medaka model
comes from the models installed on this server, and a bad value is a 400 naming the setting.
The consensus read choice and its reads per strand change what the depth and agreement checks
measure, so a report names them when they are not at their default.

Run:  python -m unittest tests_web.test_config_ranges -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import json

from fastapi.testclient import TestClient
from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, configs, models

BAD = {
    "het_purity": "5", "structural_min_fraction": "1.5", "subsamples": "0",
    "max_subsamples": "-3", "min_plasmid_size": "-1", "medaka_model": "../../etc/passwd",
}


class RangeTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.f = configs.FIELDS_BY_KEY
        self._patch(configs, "installed_medaka_models",
                    lambda: ("r1041_e82_400bps_hac_v5.0.0", "r1041_e82_400bps_sup_v5.0.0"))

    def test_every_numeric_setting_has_a_range_its_default_sits_in(self):
        defaults = configs.engine_defaults()
        for f in configs.FIELDS:
            if f.kind not in ("int", "float"):
                continue
            lo, hi = configs.value_range(f)
            self.assertIsNotNone(lo, f.key)
            self.assertIsNotNone(hi, f.key)
            self.assertTrue(lo <= defaults[f.key] <= hi or defaults[f.key] == f.off_value,
                            (f.key, lo, defaults[f.key], hi))
            configs.coerce(f, str(defaults[f.key]))          # the default itself saves

    def test_the_reported_bad_values_are_refused(self):
        for key, bad in BAD.items():
            with self.assertRaises(ValueError, msg=f"{key}={bad}") as cm:
                configs.coerce(self.f[key], bad)
            self.assertIn(self.f[key].label, str(cm.exception))
            self.assertNotIn("passwd", str(cm.exception))    # never echo a path back

    def test_shares_stay_inside_0_to_1(self):
        for f in configs.FIELDS:
            lo, hi = configs.value_range(f)
            if f.kind == "float" and hi is not None and hi <= 1:
                self.assertGreaterEqual(lo, 0, f.key)
        for key in ("het_purity", "structural_min_fraction", "support_min_identity",
                    "refine_min_agreement", "qc_min_agree_columns", "align_min_identity"):
            f = self.f[key]
            for bad in ("-0.01", "1.01"):
                with self.assertRaises(ValueError, msg=f"{key}={bad}"):
                    configs.coerce(f, bad)

    def test_values_that_switch_a_check_off_are_refused(self):
        # purity 0.5 or less: the minority is at most half the reads, so no mixed clone can be
        # called; 0 or 1 turned min_fraction into 1.0 or 0. A structural share above half
        # can't be a minority. Zero agreement passes every column; a window of 0 to 10 times
        # the expected size passes every length.
        for key, bad in (("het_purity", "0"), ("het_purity", "0.01"), ("het_purity", "0.5"),
                         ("het_purity", "1"), ("het_min_variable", "1000"),
                         ("structural_min_fraction", "1"), ("structural_min_fraction", "0"),
                         ("structural_min_fraction", "0.6"), ("structural_min_len", "0"),
                         ("structural_min_len", "100000"),
                         ("qc_min_agree_columns", "0"), ("qc_min_agree_columns", "1"),
                         ("qc_size_window_lo", "0"), ("qc_size_window_lo", "1"),
                         ("qc_size_window_hi", "10"), ("qc_size_window_hi", "1"),
                         ("qc_predict_size_warn", "0"), ("qc_predict_size_warn", "10"),
                         ("refine_min_agreement", "0"), ("refine_min_agreement", "1"),
                         ("support_min_identity", "0"), ("support_min_identity", "1"),
                         ("support_min_read_frac", "0"), ("support_min_read_frac", "1"),
                         ("align_min_identity", "0"), ("align_min_identity", "1"),
                         ("align_min_read_frac", "0"), ("align_min_read_frac", "1"),
                         ("target_coverage", "1"), ("qc_min_consensus_depth", "1"),
                         ("refine_max_coverage", "10"),
                         ("reconcile_tolerance", "1"), ("size_anchor_tol", "1"),
                         ("subsamples", "1"), ("max_subsamples", "1"),
                         ("read_consensus_min_reads", "1"), ("read_consensus_min_fraction", "1")):
            with self.subTest(key=key, value=bad), self.assertRaises(ValueError):
                configs.coerce(self.f[key], bad)

    def test_each_end_of_a_range_is_accepted(self):
        for f in configs.FIELDS:
            if f.kind not in ("int", "float"):
                continue
            for end in configs.value_range(f):
                with self.subTest(key=f.key, value=end):
                    self.assertEqual(configs.coerce(f, str(end)), end)

    def test_zero_keeps_its_meaning_where_it_has_one(self):
        # 0 = keep every read / the target coverage / no cap: not a threshold of 0
        for key in ("target_coverage", "qc_min_consensus_depth", "refine_max_coverage"):
            with self.subTest(key=key):
                self.assertEqual(configs.coerce(self.f[key], "0"), 0)
        with self.assertRaises(ValueError) as cm:
            configs.coerce(self.f["target_coverage"], "5")
        self.assertEqual(str(cm.exception),
                         "Target coverage (×): must be 0 or between 20 and 10,000.")

    def test_the_check_ranges_are_the_engines(self):
        from validation_engine.config import CLI_ONLY_SETTINGS, QC_SETTING_RANGES, QC_SETTINGS
        numeric = [k for k in QC_SETTINGS if k in self.f and self.f[k].kind in ("int", "float")]
        # a range for a setting the page doesn't offer (the Fast preset's read-check depth)
        # holds the command line only
        offered = {k: r for k, r in QC_SETTING_RANGES.items() if k not in CLI_ONLY_SETTINGS}
        self.assertEqual(sorted(numeric), sorted(offered))
        for key, (lo, hi) in offered.items():
            plo, phi = configs.value_range(self.f[key])
            self.assertTrue(lo <= plo <= phi <= hi, (key, (plo, phi), (lo, hi)))

    def test_counts_are_whole_and_at_least_their_floor(self):
        for key, floor in (("subsamples", 2), ("max_subsamples", 2),
                           ("read_consensus_min_reads", 3)):
            f = self.f[key]
            self.assertEqual(configs.coerce(f, str(floor)), floor)
            for bad in ("0", "-1", "2.5", str(floor - 1)):
                with self.assertRaises(ValueError, msg=f"{key}={bad}"):
                    configs.coerce(f, bad)

    def test_sizes_are_above_0(self):
        f = self.f["min_plasmid_size"]
        self.assertEqual(configs.coerce(f, "500"), 500)
        for bad in ("0", "-1", "99", "100000000"):
            with self.assertRaises(ValueError, msg=bad):
                configs.coerce(f, bad)

    def test_upper_bounds_hold(self):
        for key, bad in (("subsamples", "1000"), ("max_subsamples", "1000"),
                         ("min_quality", "100"), ("target_coverage", "1000000"),
                         ("align_min_mapq", "61"), ("qc_size_window_hi", "50"),
                         ("het_min_variable", "100000")):
            with self.assertRaises(ValueError, msg=f"{key}={bad}"):
                configs.coerce(self.f[key], bad)

    def test_a_cap_below_the_batch_is_saved(self):
        # the engine draws a pool of max_subsamples and assembles at most that many, even
        # when it is smaller than one batch (tests.test_adaptive_anchor_stop), so the form
        # takes it as asked
        from plasvalidate import app as webapp
        overrides, _ = webapp._config_form_values({"subsamples": "6", "max_subsamples": "4"})
        self.assertEqual((overrides["subsamples"], overrides["max_subsamples"]), (6, 4))
        overrides, _ = webapp._config_form_values({"max_subsamples": "3"})
        self.assertEqual(overrides["max_subsamples"], 3)
        pc = configs.merge_pipeline_config(models.Configuration(
            name="c", settings_json=json.dumps({"max_subsamples": 3})), threads=1)
        self.assertEqual((pc.subsamples, pc.max_subsamples), (4, 3))

    def test_the_message_says_the_range(self):
        with self.assertRaises(ValueError) as cm:
            configs.coerce(self.f["het_purity"], "5")
        self.assertEqual(str(cm.exception),
                         "Mixed-clone purity threshold: must be between 0.6 and 0.99.")
        with self.assertRaises(ValueError) as cm:
            configs.coerce(self.f["min_plasmid_size"], "-1")
        self.assertEqual(str(cm.exception),
                         "Min plasmid size (bp): must be between 100 and 100,000.")

    def test_the_medaka_model_is_one_installed_here_or_auto(self):
        f = self.f["medaka_model"]
        self.assertEqual(f.kind, "choice")
        self.assertEqual(configs.available_choices(f),
                         ("auto", "r1041_e82_400bps_hac_v5.0.0", "r1041_e82_400bps_sup_v5.0.0"))
        self.assertEqual(configs.coerce(f, "auto"), "auto")
        self.assertEqual(configs.coerce(f, "r1041_e82_400bps_hac_v5.0.0"),
                         "r1041_e82_400bps_hac_v5.0.0")
        for bad in ("../../etc/passwd", "/etc/passwd", "r941_min_hac_g507"):
            with self.assertRaises(ValueError, msg=bad):
                configs.coerce(f, bad)

    def test_a_stored_model_not_installed_here_runs_the_default(self):
        from validation_engine.config import PipelineConfig
        cfg = models.Configuration(name="x", settings_json=json.dumps(
            {"medaka_model": "../../etc/passwd"}))
        pc = configs.merge_pipeline_config(cfg, threads=1)
        self.assertEqual(pc.medaka_model, PipelineConfig().medaka_model)
        cfg.settings_json = json.dumps({"medaka_model": "r1041_e82_400bps_hac_v5.0.0"})
        self.assertEqual(configs.merge_pipeline_config(cfg, threads=1).medaka_model,
                         "r1041_e82_400bps_hac_v5.0.0")

    def test_a_stored_value_outside_its_range_runs_at_the_nearest_end(self):
        # saved before the ranges existed, or narrowed: the run is held to the range
        cfg = models.Configuration(name="old", settings_json=json.dumps({
            "het_purity": 0, "structural_min_fraction": 1.0, "subsamples": 0,
            "qc_size_window_hi": 10, "target_coverage": 5, "qc_min_consensus_depth": 0,
            "refine_min_agreement": 0, "het_min_variable": 1000}))
        with self.assertLogs("plasvalidate", "WARNING") as logs:
            pc = configs.merge_pipeline_config(cfg, threads=1)
        self.assertEqual(pc.het_purity, 0.6)
        self.assertEqual(pc.structural_min_fraction, 0.5)
        self.assertEqual(pc.subsamples, 2)
        self.assertIsInstance(pc.subsamples, int)
        self.assertEqual(pc.qc_size_window_hi, 2.0)
        self.assertEqual(pc.target_coverage, 20)
        self.assertEqual(pc.qc_min_consensus_depth, 0)        # 0 = the target coverage
        self.assertEqual(pc.refine_min_agreement, 0.5)
        self.assertEqual(pc.het_min_variable, 20)
        text = "\n".join(logs.output)
        self.assertIn("het_purity=0 is outside 0.6-0.99", text)
        self.assertIn("'old'", text)
        self.assertNotIn("qc_min_consensus_depth", text)

    def test_a_stored_value_inside_its_range_is_unchanged(self):
        cfg = models.Configuration(name="ok", settings_json=json.dumps(
            {"het_purity": 0.8, "subsamples": 6, "target_coverage": 0}))
        pc = configs.merge_pipeline_config(cfg, threads=1)
        self.assertEqual((pc.het_purity, pc.subsamples, pc.target_coverage), (0.8, 6, 0))

    def test_a_stored_value_that_is_not_a_number_runs_the_default(self):
        from validation_engine.config import PipelineConfig
        cfg = models.Configuration(name="odd", settings_json=json.dumps(
            {"het_purity": "abc", "subsamples": True, "target_coverage": None}))
        with self.assertLogs("plasvalidate", "WARNING"):
            pc = configs.merge_pipeline_config(cfg, threads=1)
        self.assertEqual(pc.het_purity, PipelineConfig().het_purity)
        self.assertEqual(pc.subsamples, PipelineConfig().subsamples)

    def test_the_default_approx_size_is_above_0(self):
        for bad in ("0", "-5"):
            with self.assertRaises(ValueError, msg=bad):
                webapp._config_form_values({"default_approx_size": bad})
        self.assertEqual(webapp._config_form_values({"default_approx_size": "6000"})[1], 6000)


class InstalledModelsTest(PortalTest):
    def test_only_models_with_files_in_a_store_are_listed(self):
        import tempfile
        from pathlib import Path
        package, home = Path(tempfile.mkdtemp()), Path(tempfile.mkdtemp())
        (package / "r1041_e82_400bps_hac_v5.0.0_model_pt.tar.gz").write_bytes(b"")
        (package / "not_a_medaka_model_model_pt.tar.gz").write_bytes(b"")
        (home / "r1041_e82_400bps_sup_v5.0.0_model_pt.tar.gz").write_bytes(b"")
        (home / "r1041_e82_400bps_sup_variant_v5.0.0_model_pt.tar.gz").write_bytes(b"")
        names = ("r941_min_hac_g507", "r1041_e82_400bps_hac_v5.0.0",
                 "r1041_e82_400bps_sup_v5.0.0", "r1041_e82_400bps_sup_variant_v5.0.0")
        self._patch(configs, "_medaka_catalogue",
                    lambda: (names, (str(package), str(home / "missing"), str(home))))
        self.assertEqual(configs.installed_medaka_models(),
                         ("r1041_e82_400bps_hac_v5.0.0", "r1041_e82_400bps_sup_v5.0.0"))

    def test_without_medaka_only_the_default_is_offered(self):
        from validation_engine.config import PipelineConfig
        self._patch(configs, "_medaka_catalogue", lambda: ((), ()))
        self.assertEqual(configs.installed_medaka_models(), (PipelineConfig().medaka_model,))

    def test_the_list_is_what_medaka_has_on_disk(self):
        import shutil
        if not shutil.which("medaka"):
            self.skipTest("medaka is not installed in this environment")
        from validation_engine.config import PipelineConfig
        got = configs.installed_medaka_models()
        self.assertIn(PipelineConfig().medaka_model, got)       # the default is installed
        # and so is the bacterial model every sup polish uses: the list came from Medaka
        self.assertIn("r1041_e82_400bps_bacterial_methylation", got)
        self.assertTrue(all("/" not in m for m in got), got)


class FormTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.user = models.User(email="cfg@t.test", password_hash="x")
        self.db.add(self.user)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def test_each_bad_value_is_a_400_and_is_not_saved(self):
        cfg = configs.create_config(self.db, self.user.id, "c", {}, None, None)
        for key, bad in BAD.items():
            r = self.client.post(f"/configurations/{cfg.id}", data={"name": "c", key: bad})
            self.assertEqual(r.status_code, 400, (key, bad))
            self.assertIn(configs.FIELDS_BY_KEY[key].label, r.text)
            self.db.expire_all()
            self.assertNotIn(key, configs.overrides_of(self.db.get(models.Configuration,
                                                                   cfg.id)))
        r = self.client.post("/configurations", data={"name": "new", "het_purity": "5"})
        self.assertEqual(r.status_code, 400)

    def test_the_medaka_model_is_a_menu(self):
        html = self.client.get("/configurations/new").text
        self.assertIn('<select name="medaka_model">', html)

    def test_each_number_says_its_range(self):
        html = self.client.get("/configurations/new").text
        self.assertIn("Allowed: between 0.6 and 0.99.", html)             # mixed-clone purity
        self.assertIn("Allowed: 0 or between 20 and 10,000.", html)       # target coverage
        self.assertIn("Structural-variant min length (bp)", html)


class SettingsNoteTest(PortalTest):
    """The consensus read choice and reads per strand are QC settings: the report names them."""

    def test_both_are_qc_settings(self):
        from validation_engine.config import QC_SETTINGS
        self.assertIn("refine_selection", QC_SETTINGS)
        self.assertIn("refine_strand_x", QC_SETTINGS)

    def test_the_report_names_them_when_changed(self):
        import tempfile
        from pathlib import Path
        from validation_engine.config import PipelineConfig, QC_SETTINGS
        from plasvalidate.report import generate_report as gr
        d = Path(tempfile.mkdtemp())
        qs = {k: getattr(PipelineConfig(), k) for k in QC_SETTINGS}
        qs.update(refine_selection="file", refine_strand_x=300.0)
        (d / "qc_config.json").write_text(json.dumps({"qc_settings": qs}))
        self.assertEqual(
            gr._settings_note(d, "barcode01"),
            "Verdict computed with non-default QC settings: Consensus read choice First reads "
            "in the file (default Whole-plasmid reads first, both strands); Consensus reads "
            "per strand (×) 300 (default 600)")
