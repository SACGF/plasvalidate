"""A redeploy doesn't cut off uploads in progress, and part files left by one are swept.

scripts/redeploy.sh drained the pipeline and stopped the service, so a file still arriving was
cut off part-way and had to be sent again from its start (a killed request also left its
".upload-<id>.part" behind, which nothing removed and which counted against the quota). Now,
after the drain, new uploads are refused for the restart (the routes that start an upload
answer 503; a Redis key that expires on its own) and the script waits for the uploads in
progress to go quiet. Part files are removed when a session is registered, and hourly from
any session once an hour old.

Run (web env, repo root):  python -m unittest tests_web.test_redeploy_uploads -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import io
import os
import shutil
import tempfile
import time
import unittest
from collections import namedtuple
from pathlib import Path

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, cli, jobs, models, queue_drain, services
from plasvalidate.config import settings

from tests_web.harness import PortalTest

_DU = namedtuple("usage", "total used free")
_FASTQ = b"@r\nACGT\n+\nIIII\n"


class _FakeRedis:
    def __init__(self):
        self.keys = {}

    def set(self, key, value, ex=None):
        self.keys[key] = (value, ex)

    def delete(self, key):
        self.keys.pop(key, None)

    def exists(self, key):
        return int(key in self.keys)


def _session(root: Path, uid: int, name: str, age: float) -> Path:
    s = root / "user" / str(uid) / "uploads" / f"session-{name}"
    (s / "fastq_pass" / "barcode01").mkdir(parents=True)
    f = s / "fastq_pass" / "barcode01" / "r.fastq"
    f.write_bytes(_FASTQ)
    then = time.time() - age
    for p in (f, f.parent, f.parent.parent, s):
        os.utime(p, (then, then))
    return s


class ActiveUploadsTest(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp(prefix="pv-test-"))
        self.addCleanup(shutil.rmtree, self.root, True)

    def test_only_sessions_written_to_lately_are_in_progress(self):
        busy = _session(self.root, 1, "busy", 10)
        _session(self.root, 1, "paused", 3600)
        deep = _session(self.root, 2, "deep", 3600)
        part = deep / "fastq_pass" / "barcode01" / ".upload-ab.part"   # a big file still arriving
        part.write_bytes(b"@r")
        self.assertEqual(queue_drain.active_uploads(self.root), [busy, deep])

    def test_the_wait_ends_when_they_go_quiet_or_at_the_timeout(self):
        _session(self.root, 1, "busy", 10)
        out = io.StringIO()
        t = [0.0]
        ok = queue_drain.wait_for_uploads(self.root, timeout=30, poll=10, out=out,
                                          clock=lambda: t[0],
                                          sleep=lambda s: t.__setitem__(0, t[0] + s))
        self.assertFalse(ok)
        self.assertIn("1 upload(s) still in progress after 30 s", out.getvalue())
        shutil.rmtree(self.root / "user")
        self.assertTrue(queue_drain.wait_for_uploads(self.root, timeout=0, out=out))

    def test_the_command(self):
        self.assertEqual(cli.main(["uploads", "wait", "--data-dir", str(self.root),
                                   "--timeout", "0"]), 0)
        _session(self.root, 1, "busy", 10)
        self.assertEqual(cli.main(["uploads", "wait", "--data-dir", str(self.root),
                                   "--timeout", "0"]), 1)

    def test_pause_expires_on_its_own_and_resume_ends_it(self):
        r = _FakeRedis()
        queue_drain.pause_uploads(r, 1800)
        self.assertEqual(r.keys[queue_drain.UPLOADS_PAUSED_KEY], ("1", 1800))
        queue_drain.resume_uploads(r)
        self.assertEqual(r.keys, {})


class RefusedDuringRedeployTest(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        orig = shutil.disk_usage
        shutil.disk_usage = lambda _p: _DU(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self.addCleanup(setattr, shutil, "disk_usage", orig)
        self.owner = models.User(email="redeploy@t.test", password_hash="x")
        self.db.add(self.owner)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def test_new_uploads_are_refused_and_those_started_carry_on(self):
        token = self.client.post("/runs/upload").json()["token"]
        fake = _FakeRedis()
        self._patch(jobs, "_redis", fake)
        queue_drain.pause_uploads(fake)
        for url in ("/runs/upload", "/demo/upload"):
            r = self.client.post(url)
            self.assertEqual(r.status_code, 503, url)
            self.assertIn("being updated", r.json()["detail"])
        r = self.client.post(f"/runs/upload/{token}/file",
                             data={"relpath": "fastq_pass/barcode01/r.fastq"},
                             files={"file": ("r.fastq", _FASTQ, "text/plain")})
        self.assertEqual(r.status_code, 200, r.text)
        queue_drain.resume_uploads(fake)
        self.assertEqual(self.client.post("/runs/upload").status_code, 200)

    def test_a_broken_redis_does_not_stop_uploads(self):
        class Broken:
            def exists(self, _k):
                raise ConnectionError("down")
        self._patch(jobs, "_redis", Broken())
        self.assertFalse(jobs.uploads_paused())

    def test_registering_removes_the_sessions_part_files(self):
        token = self.client.post("/runs/upload").json()["token"]
        self.client.post(f"/runs/upload/{token}/file",
                         data={"relpath": "fastq_pass/barcode01/r.fastq"},
                         files={"file": ("r.fastq", _FASTQ, "text/plain")})
        base = settings.user_uploads_dir(self.owner.id) / f"session-{token}"
        part = base / "fastq_pass" / "barcode01" / ".upload-dead.part"
        part.write_bytes(b"@r\nAC")
        r = self.client.post(f"/runs/upload/{token}/finalize", data={"name": "x"})
        self.assertEqual(r.status_code, 200, r.text)
        self.assertFalse(part.exists())


class StalePartSweepTest(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        self.addCleanup(setattr, services, "_last_part_sweep", 0.0)

    def test_old_parts_go_fresh_ones_stay(self):
        s = _session(settings.data_dir, 7, "x", 10)
        old = s / "fastq_pass" / "barcode01" / ".upload-old.part"
        new = s / "fastq_pass" / "barcode01" / ".upload-new.part"
        for p in (old, new):
            p.write_bytes(b"@")
        then = time.time() - 2 * services.STALE_PART_AGE
        os.utime(old, (then, then))
        self.assertEqual(services.sweep_stale_parts(force=True), 1)
        self.assertFalse(old.exists())
        self.assertTrue(new.exists())
        self.assertTrue((s / "fastq_pass" / "barcode01" / "r.fastq").exists())

    def test_at_most_hourly(self):
        services._last_part_sweep = time.time()
        s = _session(settings.data_dir, 7, "x", 10)
        old = s / ".upload-old.part"
        old.write_bytes(b"@")
        then = time.time() - 2 * services.STALE_PART_AGE
        os.utime(old, (then, then))
        self.assertEqual(services.sweep_stale_parts(), 0)
        self.assertTrue(old.exists())


if __name__ == "__main__":
    unittest.main()
