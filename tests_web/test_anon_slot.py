"""One no-login run in flight per IP: the slot frees once that run has nothing queued or
running, frees if starting the run fails, and a second upload meanwhile is told why (409 with
the link), up front, instead of being silently sent to the old run.

Run (web env, repo root):  python -m unittest tests_web.test_anon_slot -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports
from tests_web.harness import PortalTest

import shutil
from collections import namedtuple

from fastapi.testclient import TestClient

from plasvalidate import app as webapp, jobs, models, services

_DU = namedtuple("usage", "total used free")


class AnonSlotTest(PortalTest):
    def setUp(self):
        super().setUp()
        # Each test starts from a fresh DB (user ids restart at 1), so start from a fresh
        # data tree too: earlier tests' open no-login sessions would count against this
        # client's open-session cap.
        import shutil as _shutil
        from plasvalidate.config import settings as _settings
        _shutil.rmtree(_settings.data_dir / "user", ignore_errors=True)
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)
        self.slots: dict[str, str] = {}             # in-memory stand-in for the Redis keys

        def guard(ip):
            if ip in self.slots:
                v = self.slots[ip]
                return False, (v if v != "1" else None)
            self.slots[ip] = "1"
            return True, None

        self._patch(jobs, "sample_run_guard", guard)
        self._patch(jobs, "store_sample_run", lambda ip, v: self.slots.__setitem__(ip, v))
        self._patch(jobs, "peek_sample_run", lambda ip: (self.slots.get(ip) if self.slots.get(ip) != "1" else None))
        self._patch(jobs, "release_sample_run", lambda ip: self.slots.pop(ip, None))
        orig = shutil.disk_usage
        shutil.disk_usage = lambda _p: _DU(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self.addCleanup(setattr, shutil, "disk_usage", orig)

    def _upload(self):
        r = self.client.post("/demo/upload")
        if r.status_code != 200:
            return r
        token = r.json()["token"]
        self.client.post(f"/demo/upload/{token}/file", data={"relpath": "barcode01/r.fastq"},
                         files={"file": ("r.fastq", b"@r\nACGT\n+\nIIII\n", "text/plain")})
        return self.client.post(f"/demo/upload/{token}/finalize")

    def _finish_all(self):
        self.db.expire_all()
        for j in self.db.query(models.Job).all():
            j.status = models.JOB_DONE
        self.db.commit()

    def test_second_upload_while_running_is_refused_up_front_with_link(self):
        first = self._upload()
        self.assertEqual(first.status_code, 200)
        run_url = first.json()["report_url"]
        r = self.client.post("/demo/upload")              # refused before any bytes move
        self.assertEqual(r.status_code, 409)
        self.assertIn("in progress", r.json()["detail"])
        self.assertEqual(r.json()["run_url"], run_url)

    def test_slot_frees_when_the_run_finishes(self):
        first = self._upload()
        self.assertEqual(first.status_code, 200)
        self._finish_all()
        second = self._upload()
        self.assertEqual(second.status_code, 200)
        self.assertTrue(second.json()["report_url"].startswith("/r/run/"))
        self.assertNotEqual(second.json()["report_url"], first.json()["report_url"])   # a NEW run
        self.assertEqual(self.db.query(models.Run).count(), 2)

    def test_slot_released_when_starting_the_run_fails(self):
        orig = services.submit_run
        def boom(*a, **k):
            raise ValueError("simulated submit failure")
        services.submit_run = boom
        try:
            self.assertEqual(self._upload().status_code, 400)
        finally:
            services.submit_run = orig
        self.assertEqual(self.slots, {})                   # not left blocking this IP
        self.assertEqual(self._upload().status_code, 200)

    def test_finalize_race_still_refused(self):
        # both sessions started before either finalized: the second finalize is the one refused
        t1 = self.client.post("/demo/upload").json()["token"]
        t2 = self.client.post("/demo/upload").json()["token"]
        for t in (t1, t2):
            self.client.post(f"/demo/upload/{t}/file", data={"relpath": "barcode01/r.fastq"},
                             files={"file": ("r.fastq", b"@r\nACGT\n+\nIIII\n", "text/plain")})
        self.assertEqual(self.client.post(f"/demo/upload/{t1}/finalize").status_code, 200)
        self.assertEqual(self.client.post(f"/demo/upload/{t2}/finalize").status_code, 409)
