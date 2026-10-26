"""Housekeeping keeps going without Redis, reaped jobs give their scratch back, and
/health/ready tells a monitor how the portal is coping.

The watchdog (stall reaping, the orphan-upload sweep and the retention purges the privacy page
promises) ran only on the web worker that won a Redis lock, and a Redis error counted as not
winning, so with Redis down no worker ran it. A job it reaped kept its scratch tree, which is
RAM by default, until the run expired. /health said ok regardless.

Run (web env, repo root):  python -m unittest tests_web.test_housekeeping -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import asyncio
import datetime as dt
import os
import shutil
import time
from unittest import mock

from starlette.requests import Request

from plasvalidate import app as webapp
from plasvalidate import jobs, models
from plasvalidate.config import settings

from tests_web.harness import PortalTest


def _age(path, seconds):
    then = time.time() - seconds
    for p in [path, *path.rglob("*")]:
        os.utime(p, (then, then))


class FileLockTest(PortalTest):
    def setUp(self):
        super().setUp()
        (settings.data_dir / jobs.WATCHDOG_STAMP).unlink(missing_ok=True)

    def test_one_turn_per_interval(self):
        self.assertTrue(jobs.try_file_monitor_lock(55))
        self.assertFalse(jobs.try_file_monitor_lock(55))       # the next worker, same interval
        stamp = settings.data_dir / jobs.WATCHDOG_STAMP
        os.utime(stamp, (time.time() - 60, time.time() - 60))
        self.assertTrue(jobs.try_file_monitor_lock(55))

    def test_a_redis_error_is_not_a_lost_lock(self):
        class Down:
            def set(self, *a, **k):
                raise ConnectionError("down")
        self._patch(jobs, "_redis", Down())
        self.assertIsNone(jobs.try_monitor_lock(55))

    def _tick(self):
        calls = []
        names = ["purge_orphan_uploads", "sweep_stale_parts", "purge_expired_inputs",
                 "purge_expired_runs", "prune_annotate_cache"]
        with mock.patch.object(jobs, "try_monitor_lock", return_value=None), \
                mock.patch.object(jobs, "reap_stalled_jobs", side_effect=lambda: calls.append("reap")), \
                mock.patch.object(jobs, "sweep_idle_scratch", side_effect=lambda: calls.append("scratch")), \
                mock.patch.multiple(webapp.services, **{
                    n: mock.Mock(side_effect=lambda n=n: calls.append(n)) for n in names}):
            asyncio.run(webapp._watchdog_tick())
        return calls

    def test_with_redis_down_the_watchdog_still_runs_once_per_interval(self):
        self.assertEqual(self._tick(), ["reap", "purge_orphan_uploads", "sweep_stale_parts",
                                        "purge_expired_inputs", "purge_expired_runs",
                                        "prune_annotate_cache", "scratch"])
        self.assertEqual(self._tick(), [])
        self.assertLess(time.time() - jobs.last_watchdog_tick(), 5)


class ScratchTest(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.scratch_dir, ignore_errors=True)

    def tree(self, run, barcode, idle):
        t = settings.scratch_dir / f"run{run.id}" / barcode / "06_assemble"
        t.mkdir(parents=True, exist_ok=True)
        (t / "x.log").write_text("x")
        _age(t.parent, idle)
        return t.parent

    def test_a_reaped_job_gives_its_scratch_back(self):
        run, [s] = self.make_run(1, job_status=models.JOB_RUNNING)
        base = self.tree(run, s.barcode, jobs.STALL_TIMEOUT + 600)
        sib = self.tree(run, s.barcode + "__size5000", jobs.STALL_TIMEOUT + 600)
        s.job.subtree_path = str(base)
        s.job.started_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(
            seconds=jobs.STALL_TIMEOUT + 900)
        s.job.rq_id = "rq-live"
        self.active.add("rq-live")
        self.db.commit()
        self.assertEqual(jobs.reap_stalled_jobs(), 1)
        self.assertEqual(self.reload(s.job).status, models.JOB_ERROR)
        self.assertFalse(base.exists())
        self.assertFalse(sib.exists())

    def test_idle_scratch_without_a_live_job_is_swept(self):
        run, (done, live, fresh) = self.make_run(3, job_status=models.JOB_DONE)
        live.job.status = models.JOB_QUEUED
        self.db.commit()
        old_done = self.tree(run, done.barcode, 2 * jobs.IDLE_SCRATCH_SECONDS)
        old_cand = self.tree(run, done.barcode + "__size3000", 2 * jobs.IDLE_SCRATCH_SECONDS)
        old_live = self.tree(run, live.barcode, 2 * jobs.IDLE_SCRATCH_SECONDS)
        new_done = self.tree(run, fresh.barcode, 10)
        gone_run = settings.scratch_dir / "run99999" / "barcode01"   # its run was deleted
        gone_run.mkdir(parents=True)
        _age(gone_run, 2 * jobs.IDLE_SCRATCH_SECONDS)
        other = settings.scratch_dir / "not-a-run"
        other.mkdir()
        self.assertEqual(jobs.sweep_idle_scratch(), 3)
        self.assertEqual([p.exists() for p in (old_done, old_cand, old_live, new_done)],
                         [False, False, True, True])
        self.assertFalse(gone_run.parent.exists())
        self.assertTrue(other.exists())


def _request(host, headers=()):
    return Request({"type": "http", "method": "GET", "path": "/health/ready",
                    "headers": [(k.encode(), v.encode()) for k, v in headers],
                    "client": (host, 1234), "query_string": b""})


class HealthDetailsTest(PortalTest):
    def test_details_for_the_host_itself_or_with_the_token_only(self):
        allowed = webapp._health_details_allowed
        self.assertTrue(allowed(_request("127.0.0.1")))
        self.assertFalse(allowed(_request("127.0.0.1", [("x-forwarded-for", "8.8.8.8")])))  # private-ok
        self.assertFalse(allowed(_request("203.0.113.5")))
        with mock.patch.dict(os.environ, {"PLASVALIDATE_HEALTH_TOKEN": "s3cret"}):
            self.assertTrue(allowed(_request("203.0.113.5", [("x-health-token", "s3cret")])))
            self.assertFalse(allowed(_request("203.0.113.5", [("x-health-token", "nope")])))
        self.assertFalse(allowed(_request("203.0.113.5", [("x-health-token", "")])))

    def test_what_the_details_say(self):
        from collections import namedtuple
        du = namedtuple("usage", "total used free")
        orig = shutil.disk_usage
        shutil.disk_usage = lambda _p: du(1000, 500, 500)
        self.addCleanup(setattr, shutil, "disk_usage", orig)
        run, [s] = self.make_run(1, job_status=models.JOB_QUEUED)
        s.job.queued_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(hours=2)
        self.db.commit()
        (settings.data_dir / jobs.WATCHDOG_STAMP).unlink(missing_ok=True)
        with mock.patch("plasvalidate.queue_drain.worker_count", return_value=0):
            d = webapp._health_details()
        self.assertEqual(d["pipeline_workers"], 0)
        self.assertGreaterEqual(d["oldest_queued_seconds"], 7200)
        self.assertEqual(d["disk_used_pct"], 50.0)
        self.assertIsNone(d["watchdog_last_tick_seconds"])
        self.assertEqual(len(d["warnings"]), 3, d["warnings"])
        jobs.record_watchdog_tick()
        with mock.patch("plasvalidate.queue_drain.worker_count", return_value=4):
            d = webapp._health_details()
        self.assertEqual(d["warnings"], ["a barcode has waited in the queue over an hour"])

    def test_a_visitor_sees_no_details(self):
        from fastapi.testclient import TestClient
        c = TestClient(webapp.app)
        self.addCleanup(c.close)
        self.assertNotIn("details", c.get("/health/ready").json())


if __name__ == "__main__":
    import unittest
    unittest.main()
