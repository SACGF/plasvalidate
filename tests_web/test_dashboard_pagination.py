"""Dashboard pagination: every run renders its whole sample table (collapsed runs are only
hidden with CSS), so an unpaginated console rendered thousands of rows per page load - and a
superuser rendered every user's.

Run (web env, repo root):  python -m unittest tests_web.test_dashboard_pagination -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports
from tests_web.harness import PortalTest

from fastapi.testclient import TestClient

from plasvalidate import app as webapp, auth, models


class DashboardPaginationTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.user = models.User(email="op@t.test", password_hash="x")
        self.db.add(self.user)
        self.db.commit()
        self.runs = []
        for i in range(25):
            run, [s] = self.make_run(1, job_status=models.JOB_DONE)
            run.owner_id = self.user.id
            run.submitted = True
            run.name = f"run-{i:02d}"
            self.runs.append(run)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)

    def _ids(self, text):
        import re
        return sorted(int(m) for m in re.findall(r'id="runsec-(\d+)"', text))

    def test_first_page_shows_a_page_of_runs_not_all(self):
        html = self.client.get("/dashboard").text
        shown = self._ids(html)
        self.assertEqual(len(shown), webapp.RUNS_PER_PAGE)
        self.assertIn("Page 1 of 3", html)
        self.assertIn("25 runs", html)
        self.assertIn("Older", html)
        self.assertNotIn("Newer", html)

    def test_later_pages_and_clamping(self):
        p2 = self.client.get("/dashboard?page=2").text
        self.assertIn("Page 2 of 3", p2)
        self.assertIn("Newer", p2)
        self.assertIn("Older", p2)
        self.assertEqual(len(self._ids(p2)), webapp.RUNS_PER_PAGE)
        last = self.client.get("/dashboard?page=99").text        # clamped, not empty/500
        self.assertIn("Page 3 of 3", last)
        self.assertEqual(len(self._ids(last)), 5)
        first = self.client.get("/dashboard?page=0").text
        self.assertIn("Page 1 of 3", first)

    def test_pages_do_not_overlap_and_cover_everything(self):
        seen = []
        for p in (1, 2, 3):
            seen += self._ids(self.client.get(f"/dashboard?page={p}").text)
        self.assertEqual(len(seen), 25)
        self.assertEqual(len(set(seen)), 25)

    def test_no_pager_when_everything_fits(self):
        for run in self.runs[webapp.RUNS_PER_PAGE - 1:]:
            self.db.delete(run)
        self.db.commit()
        html = self.client.get("/dashboard").text
        self.assertNotIn("Page 1 of", html)
