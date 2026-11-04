"""Retention limits a superuser changes without a restart (1.3.1, D1, portal_settings.py).

The environment gives the defaults; a value saved on /admin/settings wins until it is reset.
Saving one that would delete runs or raw reads at the next clean-up is shown first and saved
only once "I understand" is ticked. Every change is in the audit trail. A choice an owner made
that is no longer offered falls to the longest one offered.

Run (web env, repo root):  python -m unittest tests_web.test_portal_settings -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import datetime as dt
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models, portal_settings, services

from tests_web.harness import PortalTest
from tests_web.test_login_throttle import _FakeRedis

PW = "Settings-Pw-123"


def _form(**over):
    base = {"results_days": "30", "input_hours": "168", "anon_results_days": "7",
            "anon_input_hours": "24", "choices": "7,30,90", "audit_days": "365"}
    base.update(over)
    return base


class SettingsTest(PortalTest):
    def setUp(self):
        super().setUp()
        p = mock.patch.object(auth, "_login_redis", _FakeRedis())
        p.start()
        self.addCleanup(p.stop)
        self.admin = models.User(email="root@t.test", password_hash=auth.hash_password(PW),
                                 is_superuser=True)
        self.db.add(self.admin)
        self.db.commit()
        self.c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.c.close)
        self.c.post("/login", data={"email": self.admin.email, "password": PW})

    def test_the_defaults_come_from_the_environment(self):
        pol = portal_settings.current()
        self.assertEqual((pol.results_days, pol.input_hours, pol.anon_results_days,
                          pol.anon_input_hours, pol.choices, pol.keep_until_deleted,
                          pol.audit_days), (30, 168, 7, 24, (7, 30, 90), False, 365))
        page = self.c.get("/admin/settings").text
        self.assertIn("default 30", page)

    def test_save_and_reset_are_recorded_and_take_effect(self):
        r = self.c.post("/admin/settings", data=_form(results_days="60", choices="30,60"))
        self.assertEqual(r.status_code, 303)
        pol = portal_settings.current()
        self.assertEqual((pol.results_days, pol.choices), (60, (30, 60)))
        self.db.expire_all()
        keys = sorted(e.detail for e in self.db.query(models.AuditEvent)
                      .filter_by(action="settings_changed"))
        self.assertEqual(len(keys), 2)
        self.assertIn("Reset to the default", self.c.get("/admin/settings").text)
        r = self.c.post("/admin/settings", data={**_form(results_days="60", choices="30,60"),
                                                 "reset": "results_days"})
        self.assertEqual(r.status_code, 303)
        self.assertEqual(portal_settings.current().results_days, 30)

    def test_out_of_range_is_refused(self):
        r = self.c.post("/admin/settings", data=_form(results_days="0"))
        self.assertEqual(r.status_code, 400)
        self.assertIn("give 1 to 3,650 days", r.text)
        r = self.c.post("/admin/settings", data=_form(choices="7,x"))
        self.assertEqual(r.status_code, 400)

    def test_a_shorter_limit_is_previewed_first(self):
        run, (s,) = self.make_run(1, job_status=models.JOB_DONE)
        run.submitted = True
        s.job.finished_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=20)
        self.db.commit()
        r = self.c.post("/admin/settings", data=_form(results_days="14", choices="7,14,90"))
        self.assertEqual(r.status_code, 200)
        self.assertIn("This deletes about 1 run", r.text)
        self.assertIn("I understand", r.text)
        self.assertEqual(portal_settings.current().results_days, 30)     # not saved yet
        r = self.c.post("/admin/settings", data={**_form(results_days="14", choices="7,14,90"),
                                                 "understood": "1"})
        self.assertEqual(r.status_code, 303)
        self.assertEqual(portal_settings.current().results_days, 14)

    def test_only_a_superuser(self):
        u = models.User(email="u@t.test", password_hash=auth.hash_password(PW))
        self.db.add(u)
        self.db.commit()
        c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(c.close)
        c.post("/login", data={"email": u.email, "password": PW})
        self.assertNotEqual(c.get("/admin/settings").status_code, 200)
        self.assertNotEqual(c.post("/admin/settings", data=_form()).status_code, 303)


class ClampTest(PortalTest):
    def test_a_choice_no_longer_offered_falls_to_the_longest(self):
        run, _ = self.make_run(1)
        run.keep_results_days = 90
        self.db.commit()
        self.assertEqual(services.result_retention_days(run), 90)
        portal_settings.save(self.db, "choices", "7,30", None)
        self.db.commit()
        self.assertEqual(services.result_retention_days(run), 30)

    def test_until_deleted_withdrawn_falls_to_the_longest(self):
        run, _ = self.make_run(1)
        run.keep_results_days = 0
        self.db.commit()
        self.assertEqual(services.result_retention_days(run), 90)
        portal_settings.save(self.db, "keep_until_deleted", True, None)
        self.db.commit()
        self.assertIsNone(services.result_retention_days(run))

    def test_reads_never_longer_than_the_limit(self):
        run, _ = self.make_run(1)
        run.keep_reads_hours = 10_000
        self.assertEqual(services.input_retention_hours(run), 168)
        run.keep_reads_hours = 0
        self.assertEqual(services.input_retention_hours(run), 0)

    def test_the_default_is_always_a_choice(self):
        portal_settings.save(self.db, "results_days", 45, None)
        self.db.commit()
        self.assertIn(45, portal_settings.current().choices)

    def test_a_bad_row_reads_as_the_default(self):
        self.db.add(models.PortalSetting(key="results_days", value="lots"))
        self.db.commit()
        portal_settings.clear_cache()
        self.assertEqual(portal_settings.current().results_days, 30)


if __name__ == "__main__":
    import unittest
    unittest.main()
