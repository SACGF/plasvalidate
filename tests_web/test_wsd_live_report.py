"""The live report's data poll for a RUNNING job must carry its progress.

_report_data_payload used a `db` it was never given; the NameError was swallowed by the
extract's broad except, so every live report (the owner's and the /r/ share view a reviewer
watches) showed an empty progress list for the whole run."""

from __future__ import annotations

import datetime as dt

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as app_mod, auth, models
from plasvalidate.config import settings


class LiveReportDataTest(PortalTest):
    def setUp(self):
        super().setUp()
        orig = auth.SHARE_MAX_LOOKUPS
        auth.SHARE_MAX_LOOKUPS = 0                      # keep Redis out of the test
        self.addCleanup(lambda: setattr(auth, "SHARE_MAX_LOOKUPS", orig))
        self.client = TestClient(app_mod.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def _running_sample(self):
        run, [s] = self.make_run(1, job_status=models.JOB_RUNNING)
        sub = settings.scratch_dir / f"run{run.id}" / s.barcode
        sub.mkdir(parents=True, exist_ok=True)
        s.job.subtree_path = str(sub)
        s.job.started_at = dt.datetime.now(dt.timezone.utc)
        self.db.commit()
        return run, s

    def test_share_view_poll_carries_progress(self):
        _, s = self._running_sample()
        data = self.client.get(f"/r/{s.public_id}/report-data").json()
        self.assertTrue(data.get("progress"), "a running job's share-view poll has no progress")

    def test_owner_poll_carries_progress(self):
        run, s = self._running_sample()
        owner = self.db.get(models.User, run.owner_id)
        app_mod.app.dependency_overrides[auth.current_user] = lambda: owner
        self.addCleanup(app_mod.app.dependency_overrides.clear)
        data = self.client.get(f"/api/samples/{s.id}/report-data").json()
        self.assertTrue(data.get("progress"), "a running job's owner poll has no progress")
