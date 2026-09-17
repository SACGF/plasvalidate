"""Renaming a configuration onto a name another of the owner's configs already uses must be
rejected. models.Configuration.name carries no unique constraint, so update_config's
IntegrityError handler can never fire on a collision - the pre-check is what actually
prevents the duplicate (and the non-deterministic get_by_name it would otherwise cause).
"""

from __future__ import annotations

import unittest

from tests_web import harness   # noqa: F401  (sets the temp-DB env, imports plasvalidate)

from plasvalidate import configs, db


class ConfigDuplicateNamePortalTest(unittest.TestCase):
    def setUp(self):
        import plasvalidate.models as models
        models.Base.metadata.drop_all(db.engine)
        db.init_db()
        self.db = db.SessionLocal()
        self.addCleanup(self.db.close)
        self.owner_id = 1

    def _mk(self, name: str):
        return configs.create_config(self.db, self.owner_id, name, {}, None, None)

    def test_rename_onto_existing_name_is_rejected(self):
        a = self._mk("7kb")
        b = self._mk("other")
        with self.assertRaises(ValueError):
            configs.update_config(self.db, b.id, name="7kb", overrides={},
                                  default_approx_size=None, notes=None)
        # b keeps its original name; no second '7kb' was created.
        self.db.refresh(b)
        self.assertEqual(b.name, "other")
        self.assertIsNotNone(configs.get_by_name(self.db, "7kb", self.owner_id))
        self.assertEqual(
            configs.get_by_name(self.db, "7kb", self.owner_id).id, a.id)

    def test_rename_onto_existing_name_is_case_insensitive(self):
        self._mk("7kb")
        b = self._mk("other")
        with self.assertRaises(ValueError):
            configs.update_config(self.db, b.id, name="7KB", overrides={},
                                  default_approx_size=None, notes=None)

    def test_renaming_a_config_to_its_own_name_still_works(self):
        b = self._mk("keeper")
        configs.update_config(self.db, b.id, name="keeper", overrides={},
                              default_approx_size=None, notes=None)
        self.db.refresh(b)
        self.assertEqual(b.name, "keeper")

    def test_a_different_owner_may_reuse_the_name(self):
        self._mk("shared")
        other = configs.create_config(self.db, 2, "spare", {}, None, None)
        configs.update_config(self.db, other.id, name="shared", overrides={},
                              default_approx_size=None, notes=None)
        self.db.refresh(other)
        self.assertEqual(other.name, "shared")


if __name__ == "__main__":
    unittest.main()
