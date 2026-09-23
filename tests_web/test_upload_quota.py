"""Regression test: the per-user persistent-storage quota is actually enforced on the upload
write path. ``create_upload_session`` must refuse a new upload (413) once a user is already
at/over their quota, and allow it while they still have headroom. Before the fix the quota was
defined and measured but never checked, so one user's persistent footprint was unbounded.
"""

from __future__ import annotations

import shutil
import unittest
from unittest import mock

from tests_web.harness import PortalTest  # noqa: F401  (sets the temp-DB env on import)

from plasvalidate import app as webapp
from plasvalidate import auth, config, db, models
from plasvalidate.config import settings


class UploadQuotaTest(unittest.TestCase):
    def setUp(self):
        from fastapi.testclient import TestClient

        models.Base.metadata.drop_all(db.engine)
        db.init_db()
        self.dbs = db.SessionLocal()
        self.addCleanup(self.dbs.close)

        self.user = models.User(email="quota@t.test", password_hash="x")
        self.dbs.add(self.user)
        self.dbs.commit()

        # The data dir survives across tests even though the DB is recreated, so wipe any stale
        # files from an earlier test that reused this uid, and clean up after ourselves.
        shutil.rmtree(settings.user_root(self.user.id), ignore_errors=True)
        self.addCleanup(shutil.rmtree, settings.user_root(self.user.id), ignore_errors=True)

        self.client = TestClient(webapp.app)
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.user
        self.addCleanup(webapp.app.dependency_overrides.clear)

        # Isolate the per-user quota from the global disk-ceiling guard (the CI/dev volume may
        # already be past _MAX_DISK_PCT); this test is only about the per-user quota.
        p = mock.patch.object(webapp, "_storage_full", lambda: False)
        p.start()
        self.addCleanup(p.stop)

    def test_new_session_allowed_when_under_quota(self):
        r = self.client.post("/runs/upload")
        self.assertEqual(r.status_code, 200)
        self.assertIn("token", r.json())

    def test_new_session_refused_when_over_quota(self):
        # Fill the user's persistent tree past a shrunk quota; the guard must reject with 413.
        settings.ensure_user_dirs(self.user.id)
        (settings.user_deliverables_dir(self.user.id) / "big.bin").write_bytes(b"x" * 4096)
        with mock.patch.object(config, "USER_QUOTA_BYTES", 1024):
            r = self.client.post("/runs/upload")
        self.assertEqual(r.status_code, 413)
        self.assertIn("quota", r.json()["detail"].lower())


if __name__ == "__main__":
    unittest.main()


class QuotaEnforcedPerWriteTest(PortalTest):
    """The 50 GB quota was only checked when an upload session was created, so a user at
    49 GB could still upload a further 20 GB (the per-run cap) on top."""

    def test_reserve_is_capped_by_the_remaining_quota(self):
        from pathlib import Path
        import tempfile
        session = Path(tempfile.mkdtemp())
        # plenty of run budget and disk, but only 5 MB of quota left
        granted = webapp._reserve_session_bytes(session, 100 * 1024**2,
                                                max_run_bytes=20 * 1024**3,
                                                quota_remaining=5 * 1024**2)
        self.assertEqual(granted, 5 * 1024**2)
        # and the next write gets nothing
        self.assertEqual(webapp._reserve_session_bytes(session, 1024**2,
                                                       max_run_bytes=20 * 1024**3,
                                                       quota_remaining=5 * 1024**2), 0)

    def test_no_quota_argument_keeps_the_old_behaviour(self):
        from pathlib import Path
        import tempfile
        session = Path(tempfile.mkdtemp())
        granted = webapp._reserve_session_bytes(session, 10 * 1024**2,
                                                max_run_bytes=20 * 1024**3)
        self.assertEqual(granted, 10 * 1024**2)
