"""Two-tier retention: signed-in runs keep raw reads 7 days and results 30 days; anonymous
(no-login) runs keep raw reads 24 hours and results 7 days. Drives the real reapers
(purge_expired_inputs / purge_expired_runs) against the temp DB with back-dated jobs.

Run (web env, repo root):  python -m unittest tests_web.test_retention -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports
from tests_web.harness import PortalTest

import datetime as dt

from plasvalidate import models, services
from plasvalidate.config import ANON_OWNER_EMAIL, settings


class RetentionTest(PortalTest):
    def _run(self, *, anon: bool, finished_ago: dt.timedelta):
        run, [s] = self.make_run(1, job_status=models.JOB_DONE)
        if anon:
            owner = self.db.query(models.User).filter_by(email=ANON_OWNER_EMAIL).one_or_none()
            if owner is None:
                owner = models.User(email=ANON_OWNER_EMAIL, password_hash="x")
                self.db.add(owner)
                self.db.flush()
            run.owner_id = owner.id
        run.submitted = True
        # raw reads inside the owner's upload session, so the input reaper may delete them
        raw = settings.user_uploads_dir(run.owner_id) / f"session-{run.id}" / "fastq_pass"
        (raw / "barcode01").mkdir(parents=True, exist_ok=True)
        (raw / "barcode01" / "r.fastq").write_text("@r\nACGT\n+\nIIII\n")
        run.raw_path = str(raw)
        s.job.finished_at = dt.datetime.now(dt.timezone.utc) - finished_ago
        self.db.commit()
        return run

    def _exists(self, run_id: int) -> bool:
        self.db.expire_all()
        return self.db.get(models.Run, run_id) is not None

    def test_policy_values(self):
        signed = self._run(anon=False, finished_ago=dt.timedelta(0))
        anon = self._run(anon=True, finished_ago=dt.timedelta(0))
        self.assertFalse(services.is_anonymous_run(signed))
        self.assertTrue(services.is_anonymous_run(anon))
        self.assertEqual(services.input_retention_hours(signed), 7 * 24)
        self.assertEqual(services.result_retention_days(signed), 30)
        self.assertEqual(services.input_retention_hours(anon), 24)
        self.assertEqual(services.result_retention_days(anon), 7)

    def test_raw_reads_24h_anon_7d_signed_in(self):
        anon = self._run(anon=True, finished_ago=dt.timedelta(hours=30))
        signed = self._run(anon=False, finished_ago=dt.timedelta(hours=30))
        signed_old = self._run(anon=False, finished_ago=dt.timedelta(days=8))
        self.assertEqual(services.purge_expired_inputs(), 2)
        self.assertFalse(services.run_has_raw(anon))          # past 24 h -> reaped
        self.assertTrue(services.run_has_raw(signed))         # within 7 days -> kept
        self.assertFalse(services.run_has_raw(signed_old))    # past 7 days -> reaped

    def test_results_7d_anon_30d_signed_in(self):
        anon = self._run(anon=True, finished_ago=dt.timedelta(days=8)).id
        signed = self._run(anon=False, finished_ago=dt.timedelta(days=8)).id
        signed_old = self._run(anon=False, finished_ago=dt.timedelta(days=31)).id
        services.purge_expired_runs()
        self.assertFalse(self._exists(anon))                  # past 7 days -> deleted
        self.assertTrue(self._exists(signed))                 # within 30 days -> kept
        self.assertFalse(self._exists(signed_old))            # past 30 days -> deleted

    def test_explicit_override_applies_to_every_run(self):
        signed = self._run(anon=False, finished_ago=dt.timedelta(days=2)).id
        services.purge_expired_runs(retention_days=1)
        self.assertFalse(self._exists(signed))


class RetentionSweepCostTest(PortalTest):
    """The sweeps ran on every 60 s watchdog tick and walked every run and every sample to
    delete nothing: ~9,700 queries and 1.7 s each at 100 runs / 9,600 samples."""

    def setUp(self):
        super().setUp()
        self.user = models.User(email="sweep@t.test", password_hash="x")
        self.db.add(self.user)
        self.db.commit()
        now = dt.datetime.now(dt.timezone.utc)
        for _ in range(20):                       # all fresh: nothing is due
            run, samples = self.make_run(5, job_status=models.JOB_DONE)
            run.owner_id = self.user.id
            run.submitted = True
            run.created_at = now - dt.timedelta(days=1)
            for s in samples:
                s.job.finished_at = now - dt.timedelta(hours=1)
        self.db.commit()

    def _count(self, fn):
        from sqlalchemy import event
        from plasvalidate import db as dbmod
        n = [0]
        h = lambda *a, **k: n.__setitem__(0, n[0] + 1)          # noqa: E731
        event.listen(dbmod.engine, "before_cursor_execute", h)
        try:
            removed = fn()
        finally:
            event.remove(dbmod.engine, "before_cursor_execute", h)
        return removed, n[0]

    def test_sweeps_are_a_query_or_two_when_nothing_is_due(self):
        for fn in (services.purge_expired_runs, services.purge_expired_inputs):
            removed, queries = self._count(fn)
            self.assertEqual(removed, 0)
            self.assertLessEqual(queries, 5, f"{fn.__name__} ran {queries} queries")

    def test_due_runs_are_still_found(self):
        run, samples = self.make_run(1, job_status=models.JOB_DONE)
        run.owner_id = self.user.id
        run.submitted = True
        samples[0].job.finished_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=40)
        self.db.commit()
        old_id = run.id
        services.purge_expired_runs()
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.Run, old_id))
