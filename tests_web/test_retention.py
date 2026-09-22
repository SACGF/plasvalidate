"""Two-tier retention: signed-in runs keep raw reads 7 days and results 30 days; anonymous
(no-login) runs keep raw reads 24 hours and results 7 days. Drives the real reapers
(purge_expired_inputs / purge_expired_runs) against the temp DB with back-dated jobs.

Run (web env, repo root):  python -m unittest tests_web.test_retention -v
"""
from __future__ import annotations

import datetime as dt

from plasvalidate import models, services
from plasvalidate.config import ANON_OWNER_EMAIL, settings
from tests_web.harness import PortalTest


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
