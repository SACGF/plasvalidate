"""One no-login run in flight per IP: the slot frees once that run has nothing queued or
running, frees if starting the run fails, and a second upload meanwhile is told why (409), up
front, instead of being silently sent to the old run. The refusal never names the running
run: the client key is an IP (or an IPv6 /64), which everyone behind one NAT shares, so its
link would hand a colleague's results to whoever tries next.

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

    def _share_id(self, response) -> str:
        return response.json()["report_url"].rstrip("/").rsplit("/", 1)[-1]

    def test_second_upload_while_running_is_refused_without_naming_the_run(self):
        first = self._upload()
        self.assertEqual(first.status_code, 200)
        r = self.client.post("/demo/upload")              # refused before any bytes move
        self.assertEqual(r.status_code, 409)
        self.assertIn("in progress", r.json()["detail"])
        self.assertNotIn(self._share_id(first), r.text)

    def test_the_sample_button_does_not_open_a_running_upload(self):
        first = self._upload()
        r = self.client.post("/demo/run", follow_redirects=False)
        self.assertEqual(r.status_code, 303)
        self.assertNotIn(self._share_id(first), r.headers["location"])
        self.assertIn("still in progress", self.client.get(r.headers["location"]).text)

    def test_a_second_sample_click_does_not_open_the_running_sample(self):
        # Visitors can attach design comparisons to a sample run, so it is no longer nobody's
        # data: a second click from the same network (a NAT colleague) must not be handed it.
        r1 = self.client.post("/demo/run", follow_redirects=False)
        r2 = self.client.post("/demo/run", follow_redirects=False)
        self.assertEqual(r1.status_code, 303)
        self.assertTrue(r1.headers["location"].startswith("/r/"), r1.headers["location"])
        self.assertEqual(r2.status_code, 303)
        self.assertEqual(r2.headers["location"], "/demo?busy=1")
        self.assertIn("still in progress", self.client.get(r2.headers["location"]).text)
        self.assertEqual(self.db.query(models.Run).count(), 1)     # one slot per network

    def test_each_visitor_gets_their_own_sample_run(self):
        r1 = self.client.post("/demo/run", follow_redirects=False)
        self._finish_all()
        r2 = self.client.post("/demo/run", follow_redirects=False)
        self.assertTrue(r2.headers["location"].startswith("/r/"), r2.headers["location"])
        self.assertNotEqual(r2.headers["location"], r1.headers["location"])
        self.assertEqual(self.db.query(models.Run).count(), 2)

    def test_a_sample_run_is_kept_as_long_as_a_no_login_run(self):
        from plasvalidate.config import ANON_RETENTION_DAYS
        self.client.post("/demo/run", follow_redirects=False)
        self.db.expire_all()
        run = self.db.query(models.Run).one()
        self.assertEqual(services.result_retention_days(run), ANON_RETENTION_DAYS)
        self.assertEqual(ANON_RETENTION_DAYS, 7)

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

    # -- the slot is never left holding a placeholder ------------------------------------
    def test_slot_released_when_setting_up_the_sample_run_fails(self):
        # a full disk while copying the sample reads (the sample run is exempt from the disk
        # pause) left the placeholder behind: the client's network was locked out for 2 h
        import errno
        from unittest import mock

        def enospc(*a, **k):
            raise OSError(errno.ENOSPC, "No space left on device")
        client = TestClient(webapp.app, raise_server_exceptions=False)
        self.addCleanup(client.close)
        with mock.patch.object(shutil, "copy", enospc):
            r = client.post("/demo/run", follow_redirects=False)
        self.assertEqual(r.status_code, 500)
        self.assertEqual(self.slots, {})
        self.assertEqual(self._upload().status_code, 200)

    def test_a_run_that_started_holds_the_slot_even_if_marking_it_fails(self):
        import errno
        import pathlib
        from unittest import mock
        orig = pathlib.Path.touch

        def touch(p, *a, **k):
            if p.name == webapp._FINALISED_FILE:
                raise OSError(errno.ENOSPC, "No space left on device")
            return orig(p, *a, **k)
        with mock.patch.object(pathlib.Path, "touch", touch):
            r = self._upload()
        self.assertEqual(r.status_code, 200)
        (held,) = self.slots.values()
        self.assertTrue(held.startswith("run/"), held)
