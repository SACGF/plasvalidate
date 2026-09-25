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
    49 GB could still upload a further 20 GB (the per-run cap) on top.

    These are about the quota, so the disk ceiling is lifted to 100%: at the default 90% they
    failed whenever the machine running the tests was more than 90% full."""

    def test_reserve_is_capped_by_the_remaining_quota(self):
        from pathlib import Path
        import tempfile
        session = Path(tempfile.mkdtemp())
        # plenty of run budget and disk, but only 5 MB of quota left
        granted = webapp._reserve_session_bytes(session, 100 * 1024**2,
                                                max_run_bytes=20 * 1024**3, disk_pct=100,
                                                quota_remaining=5 * 1024**2)
        self.assertEqual(granted, 5 * 1024**2)
        # and the next write gets nothing
        self.assertEqual(webapp._reserve_session_bytes(session, 1024**2,
                                                       max_run_bytes=20 * 1024**3,
                                                       disk_pct=100,
                                                       quota_remaining=5 * 1024**2), 0)

    def test_no_quota_argument_keeps_the_old_behaviour(self):
        from pathlib import Path
        import tempfile
        session = Path(tempfile.mkdtemp())
        granted = webapp._reserve_session_bytes(session, 10 * 1024**2,
                                                max_run_bytes=20 * 1024**3, disk_pct=100)
        self.assertEqual(granted, 10 * 1024**2)


class QuotaCountsASessionOnceTest(UploadQuotaTest):
    """The quota walk already counts the session's own files, and the reserve subtracted the
    session's byte counter again, so a session got about half the quota it should. With a
    20 MiB quota and 6 MiB already kept, the third 3 MiB file was refused at 12 MiB."""

    def test_files_up_to_the_quota_are_accepted(self):
        from collections import namedtuple
        mib = 1024**2
        du = namedtuple("usage", "total used free")(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        p = mock.patch.object(shutil, "disk_usage", lambda _p: du)
        p.start()
        self.addCleanup(p.stop)
        settings.ensure_user_dirs(self.user.id)
        (settings.user_deliverables_dir(self.user.id) / "old.bin").write_bytes(b"x" * (6 * mib))
        body = b"@r\n" + b"A" * (3 * mib // 2) + b"\n+\n" + b"I" * (3 * mib // 2) + b"\n"
        with mock.patch.object(config, "USER_QUOTA_BYTES", 20 * mib):
            tok = self.client.post("/runs/upload").json()["token"]
            codes = [self.client.post(
                f"/runs/upload/{tok}/file", data={"relpath": f"barcode01/x{i}.fastq"},
                files={"file": (f"x{i}.fastq", body, "application/octet-stream")}).status_code
                for i in range(5)]
        self.assertEqual(codes[:4], [200, 200, 200, 200])     # 6 + 12 MiB fits in 20
        self.assertEqual(codes[4], 413)                       # 6 + 15 MiB does not


class UsageWalkTest(PortalTest):
    """user_usage_bytes runs on the upload path; it uses os.scandir (one syscall per entry)
    rather than rglob (a stat for is_file() and another for the size)."""

    def setUp(self):
        super().setUp()
        # Own data dir per test: settings.data_dir depends on import order across the suite,
        # and these tests write real files.
        import tempfile
        from pathlib import Path as _P
        self._orig_data_dir = settings.data_dir
        settings.data_dir = _P(tempfile.mkdtemp())
        self.addCleanup(setattr, settings, "data_dir", self._orig_data_dir)

    def test_counts_every_file_including_nested_and_ignores_dirs(self):
        from pathlib import Path
        root = settings.user_root(4242)
        (root / "uploads" / "session-a" / "fastq_pass" / "barcode01").mkdir(parents=True)
        (root / "deliverables" / "run1").mkdir(parents=True)
        (root / "uploads" / "session-a" / "fastq_pass" / "barcode01" / "r.fastq").write_bytes(b"x" * 500)
        (root / "deliverables" / "run1" / "report.html").write_bytes(b"y" * 250)
        (root / "top.txt").write_bytes(b"z" * 10)
        self.assertEqual(settings.user_usage_bytes(4242), 760)

    def test_missing_root_is_zero(self):
        self.assertEqual(settings.user_usage_bytes(999999), 0)

    def test_matches_a_plain_rglob_walk(self):
        from pathlib import Path
        root = settings.user_root(4243)
        for d in range(5):
            sub = root / f"d{d}"
            sub.mkdir(parents=True)
            for f in range(4):
                (sub / f"f{f}").write_bytes(b"x" * (d + f + 1))
        expected = sum(p.stat().st_size for p in Path(root).rglob("*") if p.is_file())
        self.assertEqual(settings.user_usage_bytes(4243), expected)
