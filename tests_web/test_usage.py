"""Usage statistics that outlive the purge (usage.py, C10).

Runs, samples and jobs are deleted after their retention, so the server could not say how
many samples it had processed, with what verdicts, errors or waiting times. Each event now
writes a UsageEvent naming no one (the day only; no account, run, address, file or sequence),
kept when runs and accounts are deleted, and read back by /admin/usage, its CSV and
`plasvalidate usage`.

Run (web env, repo root):  python -m unittest tests_web.test_usage -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import contextlib
import datetime as dt
import io
from unittest import mock

from fastapi.testclient import TestClient
from sqlalchemy import select

from plasvalidate import app as webapp
from plasvalidate import auth, cli, jobs, models, services, usage

from tests_web.harness import PortalTest
from tests_web import test_wsd_worker
from tests_web.test_login_throttle import _FakeRedis



def _events(db, kind=None):
    db.expire_all()
    q = select(models.UsageEvent).order_by(models.UsageEvent.id)
    if kind:
        q = q.where(models.UsageEvent.event == kind)
    return db.scalars(q).all()


class WhatIsKeptTest(PortalTest):
    def test_an_event_names_no_one(self):
        cols = {c.name for c in models.UsageEvent.__table__.columns}
        self.assertEqual(cols, {"id", "day", "event", "signed_in", "n_samples", "verdict",
                                "error_class", "queue_wait_s", "run_s", "size_kb", "version"})
        self.assertFalse(models.UsageEvent.__table__.foreign_keys)

    def test_events_outlive_the_run_and_the_account(self):
        run, (s,) = self.make_run(1, job_status=models.JOB_DONE)
        s.job.verdict, s.job.length = "PASS", 4690
        self.db.commit()
        before = usage._today()
        usage.record_sample(self.db, s, s.job)
        days = {before, usage._today()}           # the day, even when UTC midnight falls between
        owner = run.owner_id
        services.delete_run(self.db, run.id)
        services.delete_user(self.db, owner)
        (ev,) = _events(self.db)
        self.assertIn(ev.day, days)
        self.assertEqual((ev.event, ev.verdict, ev.size_kb, ev.signed_in),
                         (usage.SAMPLE_DONE, "PASS", 5, True))

    def test_a_failure_to_record_is_dropped_not_raised(self):
        with mock.patch.object(models, "UsageEvent", side_effect=RuntimeError("disk")):
            usage.record(self.db, usage.RUN_SUBMITTED)
        self.assertEqual(_events(self.db), [])


class WhereItIsRecordedTest(PortalTest):
    def test_submitting_a_run(self):
        run, _ = self.make_run(3)
        self.assertEqual(services.submit_run(self.db, run.id), 3)
        (ev,) = _events(self.db)
        self.assertEqual((ev.event, ev.n_samples, ev.signed_in), (usage.RUN_SUBMITTED, 3, True))

    def test_a_force_kill(self):
        run, (s,) = self.make_run(1, job_status=models.JOB_RUNNING)
        s.job.rq_id = "rq-k"
        s.job.started_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(minutes=3)
        self.db.commit()
        services.force_kill_sample(self.db, s.id)
        (ev,) = _events(self.db)
        self.assertEqual(ev.event, usage.SAMPLE_ERROR)
        self.assertTrue(ev.error_class)
        self.assertGreaterEqual(ev.run_s, 170)

    def test_the_watchdog_reaping_a_lost_job(self):
        run, (s,) = self.make_run(1, job_status=models.JOB_RUNNING)
        s.job.rq_id = "rq-gone"
        s.job.started_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(seconds=200)
        self.db.commit()
        self.assertEqual(jobs.reap_stalled_jobs(), 1)
        (ev,) = _events(self.db)
        self.assertEqual(ev.event, usage.SAMPLE_ERROR)
        self.assertGreaterEqual(ev.run_s, 190)

    def test_a_validation(self):
        run, (s,) = self.make_run(1, job_status=models.JOB_DONE)
        v = models.RefValidation(sample_id=s.id, status=models.JOB_DONE, verdict="FAIL")
        e = models.RefValidation(sample_id=s.id, status=models.JOB_ERROR, error="Boom: x")
        self.db.add_all([v, e])
        self.db.commit()
        usage.record_validation(self.db, v)
        usage.record_validation(self.db, e)
        self.assertEqual([(x.event, x.verdict) for x in _events(self.db)],
                         [(usage.VALIDATION_DONE, "FAIL"), (usage.VALIDATION_ERROR, None)])

    def test_a_new_account_and_a_cancelled_upload(self):
        c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(c.close)
        p = mock.patch.object(auth, "_login_redis", _FakeRedis())   # the sign-up throttle's
        p.start()
        self.addCleanup(p.stop)
        r = c.post("/register", data={"email": "new@t.test", "password": "Right-Pw-123",
                                      "confirm": "Right-Pw-123"})
        self.assertEqual(r.status_code, 302, r.text[:300])
        self.assertEqual([e.event for e in _events(self.db)], [usage.ACCOUNT_CREATED])
        user = self.db.scalar(select(models.User).where(models.User.email == "new@t.test"))
        base = webapp._upload_session_dir(user.id, "a" * 32)
        (base / "fastq_pass").mkdir(parents=True)
        self.assertEqual(c.post(f"/runs/upload/{'a' * 32}/cancel").status_code, 200)
        self.assertEqual(_events(self.db, usage.UPLOAD_CANCELLED)[0].signed_in, True)


class TheWorkerTest(test_wsd_worker.FakePipelineTest):
    def test_a_finished_sample(self):
        self.sample.job.queued_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(minutes=5)
        self.db.commit()
        self.assertEqual(self._work(), "done")
        (ev,) = _events(self.db)
        self.assertEqual((ev.event, ev.size_kb), (usage.SAMPLE_DONE, 5))
        self.assertGreaterEqual(ev.queue_wait_s, 290)
        self.assertIsNotNone(ev.run_s)

    def test_a_failed_sample(self):
        from validation_engine import pipeline
        with mock.patch.object(pipeline, "run_barcode", side_effect=MemoryError("flye")):
            self.assertEqual(self._work(), "error")
        (ev,) = _events(self.db)
        self.assertEqual(ev.event, usage.SAMPLE_ERROR)
        self.assertEqual(ev.error_class, jobs.explain_error("MemoryError: flye")["headline"])


def _add(db, day, event, **kw):
    db.add(models.UsageEvent(day=day, event=event, **kw))


class ReadingItBackTest(PortalTest):
    def setUp(self):
        super().setUp()
        _add(self.db, "2026-10-01", usage.RUN_SUBMITTED, signed_in=True, n_samples=2)
        _add(self.db, "2026-10-01", usage.RUN_SUBMITTED, signed_in=False, n_samples=1)
        _add(self.db, "2026-10-01", usage.SAMPLE_DONE, verdict="PASS", queue_wait_s=60,
             run_s=600, size_kb=4)
        _add(self.db, "2026-10-01", usage.SAMPLE_DONE, verdict="FAIL", queue_wait_s=180,
             run_s=1200, size_kb=22)
        _add(self.db, "2026-10-01", usage.SAMPLE_ERROR, error_class="Out of memory",
             queue_wait_s=120, run_s=300)
        _add(self.db, "2026-10-03", usage.UPLOAD_CANCELLED, signed_in=True)
        _add(self.db, "2026-10-03", usage.ACCOUNT_CREATED, signed_in=True)
        self.db.commit()

    def test_per_day_and_the_summary(self):
        d1, d3 = usage.daily(self.db)
        self.assertEqual((d1["day"], d1["runs"], d1["runs_no_login"], d1["samples_submitted"],
                          d1["samples_done"], d1["pass"], d1["fail"], d1["samples_error"]),
                         ("2026-10-01", 2, 1, 3, 2, 1, 1, 1))
        self.assertEqual((d1["median_wait_min"], d1["median_run_min"]), (2.0, 10.0))
        self.assertEqual((d3["uploads_cancelled"], d3["accounts"]), (1, 1))
        self.assertEqual([r["day"] for r in usage.daily(self.db, since="2026-10-02")],
                         ["2026-10-03"])
        s = usage.summary(self.db)
        self.assertEqual(s["totals"]["day"], "2026-10-01 to 2026-10-03")
        self.assertEqual(s["errors"], [("Out of memory", 1)])
        self.assertEqual(s["sizes"], [("under 5 kb", 1), ("20 kb or more", 1)])

    def test_the_admin_page_and_csv(self):
        root = models.User(email="root@t.test", password_hash="x", is_superuser=True)
        self.db.add(root)
        self.db.commit()
        c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(c.close)
        self.assertNotEqual(c.get("/admin/usage").status_code, 200)         # not signed in
        webapp.app.dependency_overrides[auth.require_superuser] = lambda: root
        webapp.app.dependency_overrides[auth.current_user] = lambda: root
        self.addCleanup(webapp.app.dependency_overrides.clear)
        page = c.get("/admin/usage").text
        self.assertIn("2026-10-01 to 2026-10-03", page)
        self.assertIn("Out of memory", page)
        self.assertIn('href="/admin/usage"', c.get("/logs").text)
        r = c.get("/admin/usage.csv?since=2026-10-01&until=2026-10-01")
        self.assertEqual(r.headers["content-type"].split(";")[0], "text/csv")
        lines = r.text.strip().splitlines()
        self.assertEqual(lines[0].split(",")[:3], ["day", "accounts", "runs"])
        self.assertEqual(len(lines), 2)
        self.assertEqual(c.get("/admin/usage?since=yesterday").status_code, 400)

    def test_the_command(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(cli.main(["usage", "--since", "2026-10-01", "--csv"]), 0)
        self.assertEqual(len(out.getvalue().strip().splitlines()), 3)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(cli.main(["usage"]), 0)
        self.assertIn("total", out.getvalue())
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(cli.main(["usage", "--since", "01/10/2026"]), 2)

    def test_the_privacy_page_says_so(self):
        c = TestClient(webapp.app)
        self.addCleanup(c.close)
        self.assertIn("Usage counts.", c.get("/privacy").text)


if __name__ == "__main__":
    import unittest
    unittest.main()
