"""Retention choices and "Delete raw reads now" (1.3.1, D1).

An owner chooses how long a run's results are kept (7, 30 or 90 days, and "Until I delete
them" only where the server allows it), and can delete its raw reads at once, or have them go
as soon as every sample has finished. The reads are refused while a sample, the cross-check or
a validation report still needs them, and never touched when they are a server folder.

Run (web env, repo root):  python -m unittest tests_web.test_reads_delete -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import datetime as dt
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models, portal_settings, services
from plasvalidate.config import settings

from tests_web.harness import PortalTest, confirmed_post
from tests_web.test_login_throttle import _FakeRedis

PW = "Reads-Pw-123"


class _Reads(PortalTest):
    def setUp(self):
        super().setUp()
        p = mock.patch.object(auth, "_login_redis", _FakeRedis())
        p.start()
        self.addCleanup(p.stop)
        self.run, (self.s,) = self.make_run(1, job_status=models.JOB_DONE)
        self.run.submitted, self.run.crosscheck = True, False
        self.owner = self.run.owner
        self.owner.password_hash = auth.hash_password(PW)
        raw = settings.user_uploads_dir(self.owner.id) / f"session-r{self.run.id}" / "fastq_pass"
        (raw / "barcode01").mkdir(parents=True, exist_ok=True)
        (raw / "barcode01" / "r.fastq").write_text("@r\nACGT\n+\nIIII\n" * 50)
        self.raw = raw
        self.run.raw_path = str(raw)
        self.s.job.finished_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(hours=1)
        self.db.commit()
        self.c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.c.close)
        self.c.post("/login", data={"email": self.owner.email, "password": PW})

    def reload_run(self):
        self.db.expire_all()
        return self.db.get(models.Run, self.run.id)

    def events(self, action):
        self.db.expire_all()
        return self.db.query(models.AuditEvent).filter_by(action=action).all()


class DeleteReadsNowTest(_Reads):
    def test_reads_go_and_the_results_stay(self):
        r = self.c.post(f"/runs/{self.run.id}/reads/delete")
        self.assertEqual(r.status_code, 200)
        self.assertIn("Delete the raw reads now?", r.text)
        self.assertTrue(self.raw.exists())                     # asked, nothing deleted yet
        r = confirmed_post(self.c, f"/runs/{self.run.id}/reads/delete")
        self.assertEqual(r.status_code, 303)
        self.assertFalse(self.raw.exists())
        run = self.reload_run()
        self.assertIsNotNone(run.reads_deleted_at)
        self.assertEqual(run.samples[0].job.status, models.JOB_DONE)
        (ev,) = self.events("reads_deleted")
        self.assertEqual((ev.actor_kind, ev.actor_id, ev.run_id), ("user", self.owner.id, run.id))
        self.assertGreater(ev.n_bytes, 0)
        # and a re-run says why it can't
        page = self.c.post(f"/runs/{self.run.id}/requeue", data={"sample_ids": [self.s.id]})
        self.assertIn("The raw reads for this run were deleted on", page.text)

    def test_refused_while_a_sample_is_running(self):
        self.s.job.status = models.JOB_RUNNING
        self.db.commit()
        r = self.c.post(f"/runs/{self.run.id}/reads/delete")
        self.assertEqual(r.status_code, 409)
        self.assertIn("Wait until its samples have finished.", r.text)
        self.assertTrue(self.raw.exists())

    def test_refused_while_a_validation_is_queued(self):
        self.db.add(models.RefValidation(sample_id=self.s.id, status=models.JOB_QUEUED))
        self.db.commit()
        self.assertEqual(self.c.post(f"/runs/{self.run.id}/reads/delete").status_code, 409)
        self.assertTrue(self.raw.exists())

    def test_a_server_folder_is_never_deleted(self):
        folder = settings.data_dir / "server_reads" / "fastq_pass"
        (folder / "barcode01").mkdir(parents=True, exist_ok=True)
        (folder / "barcode01" / "r.fastq").write_text("@r\nACGT\n+\nIIII\n")
        self.run.raw_path = str(folder)
        self.db.commit()
        r = self.c.post(f"/runs/{self.run.id}/reads/delete")
        self.assertEqual(r.status_code, 409)
        self.assertIn("PlasValidate never deletes them", r.text)
        self.assertTrue(folder.exists())
        with self.assertRaises(ValueError):
            services.delete_raw_reads(self.db, self.reload_run(), actor=self.owner)

    def test_archives_share_the_reads_and_their_date(self):
        archive = services.archive_run(self.db, self.reload_run())
        confirmed_post(self.c, f"/runs/{self.run.id}/reads/delete")
        self.db.expire_all()
        self.assertIsNotNone(self.db.get(models.Run, archive.id).reads_deleted_at)

    def test_the_run_page_offers_it(self):
        page = self.c.get(f"/runs/{self.run.id}").text
        self.assertIn('action="/runs/%d/reads/delete"' % self.run.id, page)
        self.assertIn("Keep the results", page)


class RetentionChoiceTest(_Reads):
    def test_choose_90_days_and_it_is_recorded(self):
        r = self.c.post(f"/runs/{self.run.id}/retention", data={"keep_results": "90"})
        self.assertEqual(r.status_code, 303)
        run = self.reload_run()
        self.assertEqual(run.keep_results_days, 90)
        self.assertEqual(services.result_retention_days(run), 90)
        (ev,) = self.events("retention_changed")
        self.assertIn('"results_to": 90', ev.detail)
        # choosing the default again stores no choice
        self.c.post(f"/runs/{self.run.id}/retention", data={"keep_results": "30"})
        self.assertIsNone(self.reload_run().keep_results_days)

    def test_until_deleted_only_where_allowed(self):
        r = self.c.post(f"/runs/{self.run.id}/retention", data={"keep_results": "until"})
        self.assertEqual(r.status_code, 400)
        self.assertNotIn("Until I delete them", self.c.get(f"/runs/{self.run.id}").text)
        portal_settings.save(self.db, "keep_until_deleted", True, None)
        self.db.commit()
        self.assertIn("Until I delete them", self.c.get(f"/runs/{self.run.id}").text)
        self.assertEqual(self.c.post(f"/runs/{self.run.id}/retention",
                                     data={"keep_results": "until"}).status_code, 303)
        run = self.reload_run()
        self.assertEqual(run.keep_results_days, 0)
        self.assertIsNone(services.result_retention_days(run))
        self.assertIsNone(webapp._run_expiry_iso(run))        # no clock

    def test_a_choice_that_would_delete_now_is_refused(self):
        self.s.job.finished_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=10)
        self.db.commit()
        r = self.c.post(f"/runs/{self.run.id}/retention", data={"keep_results": "7"})
        self.assertEqual(r.status_code, 400)
        self.assertIn("That would delete the results now. Delete the run instead.", r.text)
        self.assertIsNone(self.reload_run().keep_results_days)

    def test_only_the_owner_chooses(self):
        other = models.User(email="lab@t.test", password_hash=auth.hash_password(PW))
        self.db.add(other)
        self.db.commit()
        c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(c.close)
        c.post("/login", data={"email": other.email, "password": PW})
        self.assertEqual(c.post(f"/runs/{self.run.id}/retention",
                                data={"keep_results": "90"}).status_code, 404)

    def test_a_later_expiry_reminds_again(self):
        run = self.reload_run()
        run.reminded_at = dt.datetime.now(dt.timezone.utc)
        self.db.commit()
        services.set_retention(self.db, run, results_days=90, actor=self.owner)
        self.assertIsNone(self.reload_run().reminded_at)

    def test_reads_as_soon_as_finished_at_submit(self):
        draft, (ds,) = self.make_run(1)
        draft.owner_id = self.owner.id
        self.db.commit()
        with mock.patch.object(services, "submit_run", lambda db, rid, **k: 1):
            r = self.c.post(f"/runs/{draft.id}/submit",
                            data={"keep_results": "7", "reads_asap": "1"})
        self.assertEqual(r.status_code, 302)
        self.db.expire_all()
        d = self.db.get(models.Run, draft.id)
        self.assertEqual((d.keep_results_days, d.keep_reads_hours), (7, 0))
        self.assertEqual(services.input_retention_hours(d), 0)
        self.assertEqual(self.events("retention_changed"), [])   # a draft isn't recorded


class ReadsAsapPurgeTest(_Reads):
    def test_keep_zero_reads_go_at_the_next_clean_up(self):
        run = self.reload_run()
        run.keep_reads_hours = 0
        self.s.job.finished_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(minutes=2)
        self.db.commit()
        self.assertEqual(services.purge_expired_inputs(), 1)
        self.assertFalse(self.raw.exists())
        (ev,) = self.events("reads_expired")
        self.assertEqual(ev.actor_kind, "system")

    def test_but_not_while_the_cross_check_is_due(self):
        run = self.reload_run()
        run.keep_reads_hours, run.crosscheck = 0, True
        self.s.job.finished_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(seconds=30)
        self.db.commit()
        self.assertEqual(services.purge_expired_inputs(), 0)
        self.assertTrue(self.raw.exists())


if __name__ == "__main__":
    import unittest
    unittest.main()
