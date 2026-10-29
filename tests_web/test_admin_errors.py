"""The admin error log (errorlog.py, /admin/errors) and the Redeploy button (redeploy.py).

The error log copies every ERROR record into the database without ever failing the code that
logged; the Redeploy button only leaves a request file for a root-owned systemd unit, and
shows what that unit reports."""

from __future__ import annotations

import datetime as dt
import json
import logging
import os
import shutil
import tempfile
from pathlib import Path
from unittest import mock

from fastapi.testclient import TestClient
from sqlalchemy import select

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, errorlog, models, redeploy


def _boom():
    raise ValueError("it broke")


class ErrorLogHandlerTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.handler = errorlog.DatabaseHandler("web")
        self.log = logging.getLogger("plasvalidate.test_errorlog")
        self.log.addHandler(self.handler)
        self.log.propagate = False
        self.addCleanup(self.log.removeHandler, self.handler)

    def rows(self):
        self.db.expire_all()
        return self.db.scalars(select(models.ErrorEvent).order_by(models.ErrorEvent.id)).all()

    def test_an_error_is_kept_with_its_traceback_and_secrets_masked(self):
        try:
            _boom()
        except ValueError:
            self.log.exception("mail to smtps://me%40x.org:hunter2@mail.x.org:465 failed, password=hunter2")   # private-ok: a made-up address
        [e] = self.rows()
        self.assertEqual(e.level, "ERROR")
        self.assertEqual(e.logger, "plasvalidate.test_errorlog")
        self.assertTrue(e.process.startswith("web "))
        self.assertIn("test_an_error_is_kept", e.origin)
        self.assertNotIn("hunter2", e.message)
        self.assertIn("smtps://me%40x.org:***@mail.x.org", e.message)
        self.assertIn("ValueError: it broke", e.traceback)
        self.assertIn("_boom", e.traceback)

    def test_warnings_are_not_kept(self):
        self.log.warning("just a warning")
        self.assertEqual(self.rows(), [])

    def test_a_record_reaching_the_handler_by_two_loggers_is_kept_once(self):
        child = logging.getLogger("plasvalidate.test_errorlog.child")
        child.addHandler(self.handler)
        self.addCleanup(child.removeHandler, self.handler)
        child.error("once")
        self.assertEqual([e.message for e in self.rows()], ["once"])

    def test_a_flood_is_capped_and_the_next_one_says_how_many_were_left_out(self):
        t = [1_000_000.0]
        with mock.patch.object(errorlog, "PER_MINUTE", 2), \
                mock.patch.object(errorlog.time, "time", lambda: t[0]):
            for i in range(5):
                self.log.error("flood %d", i)
            t[0] += 60
            self.log.error("next minute")
        msgs = [e.message for e in self.rows()]
        self.assertEqual(msgs[:2], ["flood 0", "flood 1"])
        self.assertEqual(len(msgs), 3)
        self.assertIn("next minute", msgs[2])
        self.assertIn("3 more errors", msgs[2])

    def test_a_failure_to_store_never_reaches_the_caller(self):
        def broken():
            raise RuntimeError("database gone")
        with mock.patch.object(errorlog, "_store_engine", broken):
            self.log.error("lost")             # must not raise
            self.log.error("also lost")        # paused for a minute: not even tried
        self.assertEqual(self.rows(), [])
        self.assertGreater(self.handler._paused_until, 0)

    def test_old_and_surplus_errors_are_pruned(self):
        now = dt.datetime.now(dt.timezone.utc)
        for i, days in enumerate((40, 1, 0, 0)):
            self.db.add(models.ErrorEvent(at=now - dt.timedelta(days=days), level="ERROR",
                                          process="web 1", logger="x", origin="m:f:1",
                                          message=f"e{i}"))
        self.db.commit()
        self.assertEqual(errorlog.prune(self.db, max_rows=2), 2)   # e0 (old), then e1 (surplus)
        self.assertEqual([e.message for e in self.rows()], ["e2", "e3"])

    def test_install_keeps_warnings_printing_to_stderr(self):
        root = logging.getLogger()
        saved, saved_handler = root.handlers[:], errorlog._handler
        root.handlers[:] = []
        errorlog._handler = None
        try:
            h = errorlog.install("worker")
            self.assertIs(errorlog.install("worker"), h)            # once per process
            kinds = [type(x) for x in root.handlers]
            self.assertEqual(kinds, [errorlog._Stderr, errorlog.DatabaseHandler])
            self.assertIn(h, logging.getLogger("uvicorn.error").handlers)
        finally:
            for name in errorlog._SERVER_LOGGERS:
                logging.getLogger(name).removeHandler(errorlog._handler)
            root.handlers[:] = saved
            errorlog._handler = saved_handler


class AdminPagesTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.root = models.User(email="root@t.test", password_hash="x", is_superuser=True)
        self.db.add(self.root)
        self.db.commit()
        self.c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.c.close)
        self.state = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.state, True)
        p = mock.patch.dict(os.environ, {"PLASVALIDATE_REDEPLOY_STATE": str(self.state)})
        p.start()
        self.addCleanup(p.stop)
        shutil.rmtree(redeploy.request_dir(), ignore_errors=True)
        self.addCleanup(shutil.rmtree, redeploy.request_dir(), True)

    def sign_in(self):
        webapp.app.dependency_overrides[auth.require_superuser] = lambda: self.root
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.root
        self.addCleanup(webapp.app.dependency_overrides.clear)

    def test_only_an_admin_gets_the_pages_and_the_button(self):
        for path in ("/admin/errors", "/api/redeploy"):
            self.assertNotEqual(self.c.get(path).status_code, 200, path)
        self.c.post("/admin/redeploy")
        self.assertFalse((redeploy.request_dir() / redeploy.REQUEST_NAME).exists())

    def test_the_errors_page_lists_app_errors_and_failed_samples(self):
        run, [s] = self.make_run(1, job_status=models.JOB_ERROR)
        s.job.error = "Flye found no assembly"
        s.job.finished_at = dt.datetime.now(dt.timezone.utc)
        self.db.add(models.ErrorEvent(level="ERROR", process="worker 7", logger="plasvalidate.jobs",
                                      origin="jobs:run_sample_job:10", message="disk full",
                                      traceback="Traceback ...\nOSError: disk full"))
        self.db.commit()
        self.sign_in()
        page = self.c.get("/admin/errors").text
        self.assertIn("disk full", page)
        self.assertIn("jobs:run_sample_job:10", page)
        self.assertIn("Flye found no assembly", page)
        self.assertIn(f'href="/runs/{run.id}"', page)
        only_app = self.c.get("/admin/errors?show=app").text
        self.assertIn("disk full", only_app)
        self.assertNotIn("Flye found no assembly", only_app)
        self.assertNotIn("disk full", self.c.get("/admin/errors?show=samples").text)
        workers = self.c.get("/logs").text
        self.assertIn('href="/admin/errors"', workers)
        self.assertIn('<span class="banbadge">2</span>', workers)       # 1 error + 1 sample, 24 h

    def test_redeploy_leaves_one_request_and_the_page_follows_it(self):
        self.sign_in()
        self.assertIn("No redeploy has been run", self.c.get("/logs").text)
        self.assertEqual(self.c.post("/admin/redeploy").status_code, 302)
        req = redeploy.request_dir() / redeploy.REQUEST_NAME
        self.assertEqual(json.loads(req.read_text())["by"], "root@t.test")
        first = req.read_text()
        self.c.post("/admin/redeploy")                                   # one is waiting: no-op
        self.assertEqual(req.read_text(), first)
        page = self.c.get("/logs").text
        self.assertIn("Requested by root@t.test", page)
        self.assertIn("disabled>Redeploy", page)
        self.assertNotIn("Nothing has picked", page)
        self.assertEqual(self.c.get("/api/redeploy").json()["state"], "requested")

        old = (dt.datetime.now(dt.timezone.utc) - dt.timedelta(minutes=5)).isoformat()
        req.write_text(json.dumps({"by": "root@t.test", "at": old}))
        self.assertIn("Nothing has picked the request up", self.c.get("/logs").text)
        self.c.post("/admin/redeploy/cancel")
        self.assertFalse(req.exists())

    def test_the_page_shows_what_the_server_reports(self):
        self.sign_in()
        now = dt.datetime.now(dt.timezone.utc)

        def report(**st):
            (self.state / "status.json").write_text(json.dumps(st))

        redeploy.request("root@t.test")
        redeploy.cancel()                     # the unit took it (it deletes the request)
        report(state="running", started=now.isoformat(), finished="", exit=None,
               before="abc1234", after="")
        (self.state / "redeploy.log").write_text("draining\nREDIS_URL=redis://:sekret@127.0.0.1/0\n")
        page = self.c.get("/logs").text
        self.assertIn("Redeploying since", page)
        self.assertIn("disabled>Redeploy", page)
        self.assertIn("draining", page)
        self.assertNotIn("sekret", page)
        self.assertFalse(redeploy.request("root@t.test"))                # busy

        report(state="done", started=now.isoformat(), finished=now.isoformat(), exit=0,
               before="abc1234", after="def5678")
        page = self.c.get("/logs").text
        self.assertIn("finished", page)
        self.assertIn("def5678", page)
        self.assertIn("(was <span class=\"mono\">abc1234</span>)", page)
        self.assertNotIn("disabled>Redeploy", page)

        report(state="failed", started=now.isoformat(), finished=now.isoformat(), exit=1,
               before="abc1234", after="abc1234")
        page = self.c.get("/logs").text
        self.assertIn("stopped", page)
        self.assertIn("the service was left running the code it had", page)   # an older status

        # how far it got (#32): before the stop the old code runs; after the pull it doesn't
        report(state="failed", started=now.isoformat(), finished=now.isoformat(), exit=1,
               before="abc1234", after="abc1234", stopped=False, pulled=False, answered=None)
        self.assertIn("the service was left running the code it had", self.c.get("/logs").text)
        report(state="failed", started=now.isoformat(), finished=now.isoformat(), exit=1,
               before="abc1234", after="8251d75", stopped=True, pulled=True, answered=False)
        page = " ".join(self.c.get("/logs").text.split())
        self.assertIn('It stopped after the pull: the checkout is on '
                      '<span class="mono">8251d75</span> and the site didn\'t start. '
                      'The log below says why.', page)
        self.assertNotIn("left running the code it had", page)
        report(state="failed", started=now.isoformat(), finished=now.isoformat(), exit=1,
               before="abc1234", after="abc1234", stopped=True, pulled=False, answered=None)
        page = " ".join(self.c.get("/logs").text.split())
        self.assertIn('before the pull: the checkout is still on <span class="mono">abc1234</span> '
                      "and the site isn't running", page)
        report(state="failed", started=now.isoformat(), finished=now.isoformat(), exit=1,
               before="abc1234", after="8251d75", stopped=True, pulled=True, answered=True)
        page = " ".join(self.c.get("/logs").text.split())
        self.assertIn("the site answered, but the rest didn't finish", page)

        long_ago = (now - dt.timedelta(hours=5)).isoformat()
        report(state="running", started=long_ago, finished="", exit=None, before="abc1234", after="")
        self.assertIn("didn't finish", self.c.get("/logs").text)
        self.assertTrue(redeploy.request("root@t.test"))                 # stale: may ask again

    def test_the_log_shows_plain_text_and_the_disabled_button_says_why(self):
        # redeploy.sh colours its headings for a terminal; the card showed the codes as text
        # ("[1;36m==> ...[0m") and a disabled button that looked like an active one (#30)
        self.sign_in()
        now = dt.datetime.now(dt.timezone.utc).isoformat()
        (self.state / "status.json").write_text(json.dumps(
            {"state": "running", "started": now, "finished": "", "exit": None,
             "before": "abc1234", "after": ""}))
        (self.state / "redeploy.log").write_text(
            "\n\x1b[1;36m==> Checking the checkout can be updated\x1b[0m\n"
            "\x1b[1;33m    1 barcode still running\x1b[0m\n\x1b]0;title\x07done\n")
        self.assertEqual(redeploy.status()["log"],
                         "\n==> Checking the checkout can be updated\n"
                         "    1 barcode still running\ndone")
        page = self.c.get("/logs").text
        self.assertIn("==&gt; Checking the checkout can be updated", page)
        self.assertNotIn("[1;36m", page)
        self.assertNotIn("\x1b", page)
        self.assertIn('title="A redeploy is already running" disabled>Redeploy', page)
        (self.state / "status.json").write_text(json.dumps(
            {"state": "done", "started": now, "finished": now, "exit": 0,
             "before": "abc1234", "after": "def5678"}))
        self.assertTrue(redeploy.request("root@t.test"))
        self.assertIn('title="A redeploy has already been asked for and is waiting to start" '
                      'disabled>Redeploy', self.c.get("/logs").text)
        css = (Path(webapp.__file__).parent / "static" / "app.css").read_text()
        self.assertIn("button:disabled,button:disabled:hover{", css)

    def test_another_site_cannot_press_the_button(self):
        self.sign_in()
        r = self.c.post("/admin/redeploy", headers={"Origin": "https://evil.example"})
        self.assertEqual(r.status_code, 403)
        self.assertFalse((redeploy.request_dir() / redeploy.REQUEST_NAME).exists())

    def test_the_deployed_commit_is_read_without_git(self):
        if not (redeploy.REPO / ".git").is_dir():
            self.skipTest("not a plain git checkout")
        import subprocess
        want = subprocess.run(["git", "-C", str(redeploy.REPO), "rev-parse", "HEAD"],
                              capture_output=True, text=True).stdout.strip()[:7]
        self.assertEqual(redeploy.deployed_commit(), want)

    def test_the_privacy_page_mentions_error_records(self):
        self.assertIn("Error records.", self.c.get("/privacy").text)


if __name__ == "__main__":
    import unittest
    unittest.main()
