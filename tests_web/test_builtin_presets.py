"""Built-in configurations: one, called Default, and the old 3-subsample preset is retired.

The portal offers a single built-in configuration, the engine's defaults. The Fast/Thorough
A/B found no setting worth a second preset: the one change that helped (assembling from 24x)
went into the default. "Fast", the default's name before release and the 3-subsample preset's
before that, still resolves to the default, so an older sample sheet naming it keeps working.
The 3-subsample preset the portal used to seed as "Fast" is legacy (the benchmark's
fast_legacy) and is no longer offered: an unedited, unused seeded copy is removed when the
user's configurations are next listed, and one the user edited or assigned to samples is kept,
renamed so it doesn't read as the default.

Run (web env, repo root):  python -m unittest tests_web.test_builtin_presets -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports
from tests_web.harness import PortalTest

from fastapi.testclient import TestClient

from plasvalidate import app as webapp, auth, configs, models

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

    def _old_seed(self, overrides=None):
        """A 'Fast' row as the portal used to seed it (create_config refuses the name now)."""
        cfg = models.Configuration(owner_id=self.user.id, name="Fast")
        self.db.add(cfg)
        self.db.commit()
        configs.update_config(self.db, cfg.id, name=None, overrides=overrides or LEGACY_FAST,
                              default_approx_size=None, notes="Quicker: 3 subsamples")
        return cfg.id

    def test_the_one_default_is_called_default_and_runs_the_engine_defaults(self):
        self.assertEqual(configs.DEFAULT_NAME, "Default")
        merged = configs.merge_pipeline_config(None, threads=1)
        self.assertEqual((merged.subsamples, merged.max_subsamples, merged.min_coverage_frac),
                         (4, 12, 0.4))
        for name in ("Default", "fast", ""):                 # all mean the built-in default
            with self.subTest(name=name):
                self.assertIsNone(configs.get_by_name(self.db, name, self.user.id))

    def test_the_configurations_page_names_it_default(self):
        page = self.client.get("/configurations").text
        self.assertIn("Default", page)
        self.assertNotIn(">Fast", page)
        self.assertNotIn("(built-in)", page)                 # just "Default"

    def test_no_legacy_preset_is_seeded(self):
        self.assertEqual(self.client.get("/configurations").status_code, 200)
        self.assertEqual(self._names(), [])

    def test_default_and_fast_are_reserved_names(self):
        for name in ("Default", "fast"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                configs.create_config(self.db, self.user.id, name, {}, None, None)

    def test_an_unedited_unused_old_seed_is_removed(self):
        self._old_seed()
        self.client.get("/configurations")
        self.assertEqual(self._names(), [])

    def test_an_edited_old_seed_is_kept_under_a_new_name(self):
        cfg_id = self._old_seed({"max_subsamples": 5})
        self.client.get("/configurations")
        self.assertEqual(self._names(), ["Fast (legacy)"])
        self.assertEqual(configs.merge_pipeline_config(
            self.db.get(models.Configuration, cfg_id), threads=1).max_subsamples, 5)

    def test_an_old_seed_in_use_is_kept_under_a_new_name(self):
        cfg_id = self._old_seed()
        _run, samples = self.make_run(1)
        samples[0].configuration_id = cfg_id
        self.db.commit()
        self.client.get("/configurations")
        self.assertEqual(self._names(), ["Fast (legacy)"])
