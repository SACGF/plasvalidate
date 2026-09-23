"""Admin Workers page: per-user counts come from grouped queries, not per-user loads.

It looped every user, loaded all their runs and samples, and walked their whole storage tree.

Run (web env, repo root):  python -m unittest tests_web.test_admin_stats -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports
from tests_web.harness import PortalTest

from fastapi.testclient import TestClient
from sqlalchemy import event

from plasvalidate import app as webapp, auth, db as dbmod, models


class AdminStatsTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.users = []
        for i in range(6):
            u = models.User(email=f"u{i}@t.test", password_hash="x")
            self.db.add(u)
            self.db.flush()
            self.users.append(u)
            for r in range(2):
                run, samples = self.make_run(3, job_status=models.JOB_DONE)
                run.owner_id = u.id
                run.submitted = True
                if r == 1:                      # one archived run, which shouldn't count
                    run.is_archived = True
        self.db.commit()

    def test_counts_are_right(self):
        stats = {s["email"]: s for s in webapp._user_stats(self.db)}
        me = stats["u0@t.test"]
        self.assertEqual(me["runs"], 1)          # archived run excluded
        self.assertEqual(me["samples"], 6)       # both runs' samples
        self.assertEqual(me["stored"], 6)

    def test_query_count_does_not_scale_with_users(self):
        n = [0]
        h = lambda *a, **k: n.__setitem__(0, n[0] + 1)          # noqa: E731
        event.listen(dbmod.engine, "before_cursor_execute", h)
        try:
            webapp._user_stats(self.db)
        finally:
            event.remove(dbmod.engine, "before_cursor_execute", h)
        self.assertLessEqual(n[0], 6, f"{n[0]} queries for 6 users looks per-user again")


class DemoReportCachingTest(PortalTest):
    def test_demo_report_is_conditional(self):
        client = TestClient(webapp.app)
        r = client.get("/demo/report")
        if r.status_code == 404:
            self.skipTest("example report not bundled")
        self.assertEqual(r.status_code, 200)
        etag = r.headers.get("etag")
        self.assertTrue(etag, "no ETag: repeat visitors re-download the whole report")
        again = client.get("/demo/report", headers={"If-None-Match": etag})
        self.assertEqual(again.status_code, 304)
