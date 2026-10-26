"""Optional email when a run finishes and before its results are deleted (mail.py, C9).

Nothing told anyone a multi-hour run had finished, or that its results were about to go. With
an SMTP server configured, "Email me" (configure screen, run page) or an address on the
no-login page gets one message when the last sample finishes and one 3 days before the results
are deleted, with no sequence in either. Without one, the pages offer a browser notification.

Run (web env, repo root):  python -m unittest tests_web.test_mail -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import datetime as dt
import os
from pathlib import Path
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, jobs, mail, models, services
from plasvalidate.config import settings

from tests_web.harness import PortalTest

PKG = Path(webapp.__file__).parent
ENV = {"PLASVALIDATE_SMTP_URL": "smtp://pv:s3cret@mail.test:587",
       "PLASVALIDATE_MAIL_FROM": "PlasValidate <noreply@plasvalidate.com>"}


class _FakeSMTP:
    sent: list = []
    fail = False

    def __init__(self, host, port, timeout=None):
        self.host, self.port = host, port

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def starttls(self):
        pass

    def login(self, user, password):
        self.user = user

    def send_message(self, msg):
        if _FakeSMTP.fail:
            raise OSError("connection refused")
        _FakeSMTP.sent.append(msg)


class _Mail(PortalTest):
    def setUp(self):
        super().setUp()
        _FakeSMTP.sent, _FakeSMTP.fail = [], False
        mail._sent.clear()
        for p in (mock.patch.dict(os.environ, ENV), mock.patch.object(mail.smtplib, "SMTP", _FakeSMTP),
                  mock.patch.object(settings, "base_url", "https://pv.test")):
            p.start()
            self.addCleanup(p.stop)

    def finished_run(self, verdicts=("PASS", "FAIL"), days_ago=0, email="me@t.test"):
        run, samples = self.make_run(len(verdicts), job_status=models.JOB_DONE)
        when = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=days_ago)
        for s, v in zip(samples, verdicts):
            s.job.verdict, s.job.finished_at = v, when
        run.submitted, run.notify_email, run.name = True, email, "Plate 7"
        self.db.commit()
        return run, samples


class FinishedTest(_Mail):
    def test_one_message_when_the_last_sample_finishes(self):
        run, _ = self.finished_run()
        self.assertTrue(mail.run_finished(self.db, run.id))
        self.assertFalse(mail.run_finished(self.db, run.id))           # once
        (msg,) = _FakeSMTP.sent
        self.assertEqual(msg["To"], "me@t.test")
        self.assertIn('"Plate 7" finished', msg["Subject"])
        body = msg.get_content()
        self.assertIn("1 PASS", body)
        self.assertIn("1 FAIL", body)
        self.assertIn(f"https://pv.test/runs/{run.id}", body)
        self.assertNotIn("ACGT", body)

    def test_nothing_until_every_sample_has_finished_or_unasked(self):
        run, (a, b) = self.finished_run()
        b.job.status = models.JOB_RUNNING
        self.db.commit()
        self.assertFalse(mail.run_finished(self.db, run.id))
        other, _ = self.finished_run(email=None)
        self.assertFalse(mail.run_finished(self.db, other.id))
        self.assertEqual(_FakeSMTP.sent, [])

    def test_the_worker_sends_it_and_a_requeue_asks_again(self):
        run, (s, _t) = self.finished_run()
        jobs._after_sample(self.db, run.id)
        self.assertEqual(len(_FakeSMTP.sent), 1)
        s.job.status = models.JOB_ERROR
        self.db.commit()
        services.run_samples(self.db, run.id, [s.id])
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.Run, run.id).notified_done_at)

    def test_a_failure_is_tried_again(self):
        run, _ = self.finished_run()
        _FakeSMTP.fail = True
        self.assertFalse(mail.run_finished(self.db, run.id))
        _FakeSMTP.fail = False
        self.assertEqual(mail.sweep(), 1)
        self.assertEqual(len(_FakeSMTP.sent), 1)

    def test_no_login_runs_link_to_their_share_page(self):
        su = webapp._sample_user(self.db)
        run, _ = self.finished_run(email="anon@lab.test")
        run.owner_id = su.id
        self.db.commit()
        mail.run_finished(self.db, run.id)
        self.assertIn(f"https://pv.test/r/run/{run.share_id}", _FakeSMTP.sent[0].get_content())

    def test_at_most_so_many_an_hour_per_address(self):
        for _ in range(mail.MAX_PER_HOUR):
            self.assertTrue(mail.send("a@t.test", "s", "b"))
        self.assertFalse(mail.send("A@t.test", "s", "b"))
        self.assertTrue(mail.send("b@t.test", "s", "b"))


class ReminderTest(_Mail):
    def test_three_days_before_the_results_go(self):
        days = services.RETENTION_DAYS
        due, _ = self.finished_run(days_ago=days - 2)
        early, _ = self.finished_run(days_ago=1)
        due.notified_done_at = early.notified_done_at = dt.datetime.now(dt.timezone.utc)
        self.db.commit()
        self.assertEqual(mail.sweep(), 1)
        self.assertEqual(mail.sweep(), 0)                               # once
        (msg,) = _FakeSMTP.sent
        self.assertIn("deleted in 3 days", msg["Subject"])
        self.assertIn(f"https://pv.test/runs/{due.id}/export", msg.get_content())


class OffTest(PortalTest):
    def test_without_smtp_nothing_is_sent_or_offered(self):
        with mock.patch.dict(os.environ, {}, clear=False):
            os.environ.pop("PLASVALIDATE_SMTP_URL", None)
            self.assertFalse(mail.enabled())
            self.assertEqual(mail.sweep(), 0)
            run, (s,) = self.make_run(1, job_status=models.JOB_DONE)
            run.notify_email = "me@t.test"
            self.db.commit()
            self.assertFalse(mail.run_finished(self.db, run.id))


class PagesTest(_Mail):
    def setUp(self):
        super().setUp()
        self.user = models.User(email="op@t.test", password_hash="x")
        self.db.add(self.user)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.c.close)

    def test_email_me_on_submit_and_on_the_run_page(self):
        run, _ = self.make_run(1)
        run.owner_id = self.user.id
        self.db.commit()
        self.assertIn('name="notify"', self.c.get(f"/runs/{run.id}").text)
        self.c.post(f"/runs/{run.id}/submit", data={"notify": "1"})
        self.db.expire_all()
        self.assertEqual(self.db.get(models.Run, run.id).notify_email, "op@t.test")
        self.c.post(f"/runs/{run.id}/notify", data={})
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.Run, run.id).notify_email)
        self.assertIn('action="/runs/%d/notify"' % run.id, self.c.get(f"/runs/{run.id}").text)

    def test_the_no_login_address_is_checked(self):
        with mock.patch.object(jobs, "queue_available", return_value=True):
            r = self.c.post(f"/demo/upload/{'a' * 32}/finalize", data={"email": "not an email"})
        self.assertEqual(r.status_code, 400)
        self.assertIn("doesn't look right", r.text)
        with mock.patch.object(webapp, "_anon_uploads_paused", return_value=False):
            self.assertIn('id="anon-email"', self.c.get("/demo").text)

    def test_the_privacy_page_and_settings_say_so(self):
        self.assertIn("An email address for a run", self.c.get("/privacy").text)
        doc = (PKG.parent / "docs" / "configuration.md").read_text()
        self.assertIn("PLASVALIDATE_SMTP_URL", doc)


class BrowserNotificationTest(PortalTest):
    def test_offered_without_mail(self):
        os.environ.pop("PLASVALIDATE_SMTP_URL", None)
        user = models.User(email="n@t.test", password_hash="x")
        self.db.add(user)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        run, _ = self.make_run(1, job_status=models.JOB_RUNNING)
        run.owner_id, run.submitted = user.id, True
        self.db.commit()
        c = TestClient(webapp.app)
        self.addCleanup(c.close)
        page = c.get(f"/runs/{run.id}").text
        self.assertIn('id="notify-btn"', page)
        self.assertIn("/static/notify.js", page)
        self.assertNotIn(f'action="/runs/{run.id}/notify"', page)
        share = c.get(f"/r/run/{run.share_id}").text
        self.assertIn('id="notify-btn"', share)
        js = (PKG / "static" / "notify.js").read_text()
        self.assertIn("Notification.requestPermission", js)
        self.assertIn("pvNotify.done('run'", (PKG / "static" / "console.js").read_text())


if __name__ == "__main__":
    import unittest
    unittest.main()
