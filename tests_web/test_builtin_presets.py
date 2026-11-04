"""Built-in configurations: Default, and Fast (1.3.1); the old 3-subsample preset is retired.

The portal offers two built-in configurations. Default is the engine's defaults, unchanged.
Fast is the engine's Fast preset (validation_engine.config.PRESETS): offered to every user,
read-only, and always run with the engine's values. Before 1.3.1 the name "Fast" resolved to
Default; a sample sheet naming it now gets the new Fast. The 3-subsample preset the portal
used to seed as "Fast" is legacy (the benchmark's fast_legacy) and is no longer offered: an
unedited, unused seeded copy is removed when the user's configurations are next listed, and
one the user edited or assigned to samples is kept, renamed "Fast (legacy)" so it can't be
mistaken for the built-in.

Run (web env, repo root):  python -m unittest tests_web.test_builtin_presets -v
"""
from __future__ import annotations

import json

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports
from tests_web.harness import PortalTest

from fastapi.testclient import TestClient

from plasvalidate import app as webapp, auth, configs, models, services
from validation_engine.config import PRESETS, PipelineConfig

LEGACY_FAST = {"subsamples": 3, "max_subsamples": 3}


class BuiltinPresetsTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.user = models.User(email="op@t.test", password_hash="x")
        self.db.add(self.user)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)

    def _names(self):
        self.db.expire_all()
        return [c.name for c in configs.list_configs(self.db, self.user.id)]

    def _fast(self):
        return configs.builtin_config(self.db, "fast")

    def _old_seed(self, overrides=None):
        """A 'Fast' row as the portal used to seed it (create_config refuses the name now)."""
        cfg = models.Configuration(owner_id=self.user.id, name="Fast")
        self.db.add(cfg)
        self.db.commit()
        configs.update_config(self.db, cfg.id, name=None, overrides=overrides or LEGACY_FAST,
                              default_approx_size=None, notes="Quicker: 3 subsamples")
        return cfg.id

    # -- Default -------------------------------------------------------------
    def test_the_default_is_called_default_and_runs_the_engine_defaults(self):
        self.assertEqual(configs.DEFAULT_NAME, "Default")
        merged = configs.merge_pipeline_config(None, threads=1)
        self.assertEqual((merged.subsamples, merged.max_subsamples, merged.min_coverage_frac),
                         (4, 12, 0.4))
        self.assertEqual(merged.preset, "default")
        for name in ("Default", "default", ""):
            with self.subTest(name=name):
                self.assertIsNone(configs.get_by_name(self.db, name, self.user.id))

    def test_default_and_fast_are_reserved_names(self):
        for name in ("Default", "fast", "FAST"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                configs.create_config(self.db, self.user.id, name, {}, None, None)

    # -- Fast, the built-in --------------------------------------------------
    def test_fast_is_one_row_owned_by_no_one(self):
        a, b = self._fast(), self._fast()
        self.assertEqual(a.id, b.id)
        self.assertEqual((a.name, a.builtin, a.owner_id), ("Fast", "fast", None))
        self.assertEqual(self.db.query(models.Configuration)
                         .filter(models.Configuration.builtin == "fast").count(), 1)

    def test_fast_runs_the_engines_fast_preset_whatever_its_row_holds(self):
        fast = self._fast()
        fast.settings_json = json.dumps({"subsamples": 9, "het_coseg": True})   # tampered
        self.db.commit()
        pc = configs.merge_pipeline_config(fast, threads=1)
        self.assertEqual(pc.preset, "fast")
        for key, value in PRESETS["fast"].items():
            with self.subTest(key=key):
                self.assertEqual(getattr(pc, key), value)
        # the portal's own safety caps still hold under it
        self.assertEqual((pc.medaka_timeout, pc.flye_max_gb), (600, 16.0))

    def test_a_sheet_naming_fast_now_gets_fast(self):
        for name in ("fast", "Fast", " FAST "):
            with self.subTest(name=name):
                self.assertEqual(configs.get_by_name(self.db, name, self.user.id).id,
                                 self._fast().id)
        run, [s] = self.make_run(1)
        services._apply_sheet_row(self.db, s, {"alias": "pA", "config": "Fast"}, run.owner_id,
                                  None)
        self.db.commit()
        self.assertEqual(self.reload(s).configuration.builtin, "fast")
        # and a downloaded sheet names it, so it goes round
        self.assertEqual(configs.config_name_for_sample(self.reload(s)), "Fast")

    def test_every_user_may_use_fast_and_no_one_may_change_it(self):
        fast = self._fast()
        boss = models.User(email="su@t.test", password_hash="x", is_superuser=True)
        self.db.add(boss)
        self.db.commit()
        for user in (self.user, boss):
            with self.subTest(user=user.email):
                self.assertTrue(configs.owns_config(self.db, fast.id, user))
                self.assertFalse(configs.owns_config(self.db, fast.id, user, manage=True))
        with self.assertRaises(ValueError):
            configs.update_config(self.db, fast.id, name="Mine", overrides={},
                                  default_approx_size=None, notes=None)
        with self.assertRaises(ValueError):
            configs.delete_config(self.db, fast.id)
        self.assertEqual(self.client.post(f"/configurations/{fast.id}",
                                          data={"name": "Mine"}).status_code, 404)
        self.assertEqual(self.client.post(f"/configurations/{fast.id}/delete").status_code, 404)
        webapp.app.dependency_overrides[auth.current_user] = lambda: boss
        self.assertEqual(self.client.post(f"/configurations/{fast.id}/lab",
                                          data={"lab_id": ""}).status_code, 403)
        self.db.expire_all()
        self.assertEqual(self.db.get(models.Configuration, fast.id).name, "Fast")

    def test_fast_is_not_one_of_the_users_own(self):
        self._fast()
        self.assertEqual(self._names(), [])
        boss = models.User(email="su2@t.test", password_hash="x", is_superuser=True)
        self.db.add(boss)
        self.db.commit()
        self.assertEqual(configs.list_configs(self.db, boss.id, all_users=True), [])

    def test_the_configurations_page_offers_both(self):
        page = self.client.get("/configurations").text
        self.assertIn(">Default<", page)
        self.assertIn(">Fast<", page)
        self.assertIn("built-in", page)

    def test_the_fast_page_shows_its_settings_and_what_it_gives_up(self):
        page = self.client.get(f"/configurations/{self._fast().id}").text
        self.assertIn("What Fast changes", page)
        self.assertIn("minority-clone test", page)
        self.assertIn("SwissProt", page)
        self.assertIn("not editable", page)
        self.assertIn("Consensus reads per strand", page)     # 600 -> 300
        self.assertNotIn('action="/configurations/', page)    # no form to save or delete it
        self.assertNotIn("_lab_choice", page)

    def test_the_run_page_offers_fast_in_each_picker(self):
        run, [s] = self.make_run(1)
        run.owner_id = self.user.id
        run.submitted = False
        self.db.commit()
        page = self.client.get(f"/runs/{run.id}").text
        fast = self._fast()
        self.assertIn(f'<option value="{fast.id}">Fast</option>', page)

    def test_the_run_page_marks_a_fast_sample(self):
        run, [s] = self.make_run(1, job_status=models.JOB_DONE)
        run.owner_id = self.user.id
        s.job.verdict, s.job.preset = "PASS", "fast"
        self.db.commit()
        page = self.client.get(f"/runs/{run.id}").text
        self.assertIn('class="fastflag"', page)
        self.assertIn("Not run (Fast): minority-clone test, second-plasmid assembly", page)
        s.job.preset = None
        self.db.commit()
        self.assertNotIn('class="fastflag"', self.client.get(f"/runs/{run.id}").text)

    def test_a_default_sample_has_no_preset_note(self):
        self.assertEqual(configs.preset_note(None), "")
        self.assertEqual(configs.preset_note("default"), "")
        self.assertIn("Fast", configs.preset_note("fast"))

    # -- the legacy seed ---------------------------------------------------------
    def test_no_legacy_preset_is_seeded(self):
        self.assertEqual(self.client.get("/configurations").status_code, 200)
        self.assertEqual(self._names(), [])

    def test_an_unedited_unused_old_seed_is_removed(self):
        self._old_seed()
        self.client.get("/configurations")
        self.assertEqual(self._names(), [])

    def test_an_edited_old_seed_is_kept_under_a_new_name(self):
        cfg_id = self._old_seed({"max_subsamples": 5})
        self.client.get("/configurations")
        self.assertEqual(self._names(), ["Fast (legacy)"])
        merged = configs.merge_pipeline_config(self.db.get(models.Configuration, cfg_id),
                                               threads=1)
        self.assertEqual((merged.max_subsamples, merged.preset), (5, "default"))
        # its old name now means the built-in
        self.assertEqual(configs.get_by_name(self.db, "Fast", self.user.id).builtin, "fast")
        self.assertEqual(configs.get_by_name(self.db, "Fast (legacy)", self.user.id).id,
                         cfg_id)

    def test_an_old_seed_in_use_is_kept_under_a_new_name(self):
        cfg_id = self._old_seed()
        _run, samples = self.make_run(1)
        samples[0].configuration_id = cfg_id
        self.db.commit()
        self.client.get("/configurations")
        self.assertEqual(self._names(), ["Fast (legacy)"])
        self.assertEqual(self.reload(samples[0]).configuration_id, cfg_id)

    def test_the_default_is_unchanged(self):
        self.assertEqual(configs.merge_pipeline_config(None, threads=1),
                         PipelineConfig(threads=1, **configs.PORTAL_DEFAULTS))


if __name__ == "__main__":
    import unittest
    unittest.main()
