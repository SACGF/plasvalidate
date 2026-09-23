"""The built-in 'Fast' preset: seeded per user, editable, and merging to 3 subsamples while
the engine default (Thorough) stays at up to 12.

Run (web env, repo root):  python -m unittest tests_web.test_builtin_presets -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports
from tests_web.harness import PortalTest

from fastapi.testclient import TestClient

from plasvalidate import app as webapp, auth, configs, models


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

    def test_fast_is_seeded_once_and_is_three_subsamples(self):
        self.assertEqual(self._names(), [])
        self.assertEqual(self.client.get("/configurations").status_code, 200)
        self.assertEqual(self._names(), ["Fast"])
        self.client.get("/configurations")                     # idempotent
        self.assertEqual(self._names(), ["Fast"])
        fast = configs.get_by_name(self.db, "Fast", self.user.id)
        merged = configs.merge_pipeline_config(fast, threads=1)
        self.assertEqual((merged.subsamples, merged.max_subsamples), (3, 3))

    def test_engine_default_stays_thorough(self):
        merged = configs.merge_pipeline_config(None, threads=1)
        self.assertEqual((merged.subsamples, merged.max_subsamples), (4, 12))

    def test_edits_to_fast_are_kept(self):
        self.client.get("/configurations")
        fast = configs.get_by_name(self.db, "Fast", self.user.id)
        configs.update_config(self.db, fast.id, name="Fast", overrides={"max_subsamples": 5},
                              default_approx_size=None, notes=None)
        self.client.get("/configurations")                     # must not overwrite
        self.assertEqual(configs.merge_pipeline_config(
            configs.get_by_name(self.db, "Fast", self.user.id), threads=1).max_subsamples, 5)

    def test_other_users_get_their_own_copy(self):
        self.client.get("/configurations")
        other = models.User(email="two@t.test", password_hash="x")
        self.db.add(other)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: other
        self.client.get("/configurations")
        self.assertEqual([c.name for c in configs.list_configs(self.db, other.id)], ["Fast"])
        self.assertEqual(len(configs.list_configs(self.db, self.user.id)), 1)
