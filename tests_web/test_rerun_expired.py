"""Regression: re-running after the 24h raw-input window has passed must show a friendly
'the raw input has expired, upload again' message, NOT an internal server error.

The run-level rerun routes render run_detail.html on the raw-expiry guard; that render used to
crash with UndefinedError ('proc' missing from the error context), turning the guard's friendly
message into a 500. This pins the guard + the shared full error context (_run_detail_context).

Run (web env, repo root):  python -m unittest discover -s tests_web -v
"""
from __future__ import annotations

import tests_web  # noqa: F401  (first: forces the throwaway test environment before plasvalidate loads)

from fastapi.testclient import TestClient

from plasvalidate import app as app_mod, auth, models, services
from tests_web.harness import PortalTest


class RerunExpiredTest(PortalTest):
    def setUp(self):
        super().setUp()
        # A submitted run with a DONE sample whose raw_path no longer exists: the harness's
        # raw_path is a temp dir that was never created, i.e. exactly the post-expiry state.
        run, [s] = self.make_run(1, job_status=models.JOB_DONE)
        run.submitted = True
        self.db.commit()
        self.run, self.sample = run, s
        self.assertFalse(services.run_has_raw(run))          # precondition: raw is gone
        user = self.db.get(models.User, run.owner_id)
        app_mod.app.dependency_overrides[auth.current_user] = lambda: user
        self.addCleanup(app_mod.app.dependency_overrides.clear)
        self.client = TestClient(app_mod.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def test_run_route_shows_friendly_message_not_500(self):
        # raise_server_exceptions is on by default, so a regression (UndefinedError) would raise.
        r = self.client.post(f"/runs/{self.run.id}/run", data={"run_all": "1"})
        self.assertEqual(r.status_code, 400)
        self.assertIn("expired and been removed", r.text)

    def test_requeue_route_shows_friendly_message_not_500(self):
        r = self.client.post(f"/runs/{self.run.id}/requeue", data={"sample_ids": [self.sample.id]})
        self.assertEqual(r.status_code, 400)
        self.assertIn("expired and been removed", r.text)

    def test_sample_rerun_returns_friendly_json(self):
        r = self.client.post(f"/samples/{self.sample.id}/rerun-size/5000")
        self.assertEqual(r.status_code, 400)
        self.assertIn("expired and been removed", r.json()["error"])

    def test_healthy_run_page_still_renders(self):
        # guards the _run_detail_context refactor: the normal run view must still build.
        r = self.client.get(f"/runs/{self.run.id}")
        self.assertEqual(r.status_code, 200)
