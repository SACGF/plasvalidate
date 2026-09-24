"""The operator CLI: serve supervises its children, createuser keeps passwords off the command
line, and --version says what is installed.

- serve kept looping while ANY child was alive, then returned 0: with the web tier dead the
  site was down while systemd reported the service active, and Restart=on-failure never fired.
- createuser --password put the password in `ps` output and the shell history."""

from __future__ import annotations

import io
from contextlib import redirect_stderr, redirect_stdout
from unittest import mock

from tests_web.harness import PortalTest

from plasvalidate import __version__, auth, cli, db as dbmod, jobs, models


class _FakeProc:
    """A child process that exits with *code* after *lives* polls (None = runs until stopped)."""

    def __init__(self, cmd, lives=None, code=1):
        self.cmd, self.lives, self.code = cmd, lives, code
        self.returncode = None
        self.terminated = False

    def poll(self):
        if self.returncode is None and self.lives is not None:
            self.lives -= 1
            if self.lives < 0:
                self.returncode = self.code
        return self.returncode

    def terminate(self):
        self.terminated = True
        if self.returncode is None:
            self.returncode = -15

    def wait(self, timeout=None):
        return self.returncode


class ServeSupervisionTest(PortalTest):
    def _serve(self, make):
        spawned = []

        def popen(cmd, *a, **k):
            p = make(cmd, len([s for s in spawned if "worker" in s.cmd]))
            spawned.append(p)
            return p

        args = cli.build_parser().parse_args(
            ["serve", "--cores", "3", "--web-workers", "1", "--pipeline-workers", "2"])
        with mock.patch.object(cli.subprocess, "Popen", popen), \
                mock.patch.object(jobs, "ensure_redis", lambda: True), \
                mock.patch.object(dbmod, "init_db", lambda: None), \
                mock.patch.object(cli.time, "sleep", lambda s: None), \
                mock.patch.object(cli.signal, "signal", lambda *a: None), \
                redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            rc = cli.cmd_serve(args)
        return rc, spawned

    def test_a_dead_web_tier_stops_the_service_with_a_failure(self):
        def make(cmd, n_workers):
            if "gunicorn" in cmd:
                return _FakeProc(cmd, lives=3, code=3)
            return _FakeProc(cmd)
        rc, spawned = self._serve(make)
        self.assertNotEqual(rc, 0)
        self.assertTrue(all(p.terminated or p.returncode is not None for p in spawned))

    def test_a_crashed_pipeline_worker_is_replaced(self):
        def make(cmd, n_workers):
            if "gunicorn" in cmd:
                return _FakeProc(cmd, lives=20, code=0)    # ends the test run eventually
            if n_workers == 0:
                return _FakeProc(cmd, lives=2, code=1)     # the first worker crashes
            return _FakeProc(cmd)
        rc, spawned = self._serve(make)
        workers = [p for p in spawned if "worker" in p.cmd]
        self.assertEqual(len(workers), 3)                   # 2 started + 1 replacement

    def test_workers_that_keep_crashing_fail_the_service(self):
        def make(cmd, n_workers):
            if "gunicorn" in cmd:
                return _FakeProc(cmd)
            return _FakeProc(cmd, lives=0, code=1)         # every worker dies at once
        rc, spawned = self._serve(make)
        self.assertNotEqual(rc, 0)
        self.assertLess(len([p for p in spawned if "worker" in p.cmd]), 20)


class CreateUserPasswordTest(PortalTest):
    def test_a_password_on_the_command_line_is_refused(self):
        err = io.StringIO()
        with redirect_stderr(err):
            rc = cli.main(["createuser", "--email", "cli@t.test", "--password", "hunter2"])
        self.assertEqual(rc, 2)
        self.assertIn("--password-stdin", err.getvalue())
        self.assertEqual(self.db.query(models.User).filter_by(email="cli@t.test").count(), 0)

    def test_password_from_stdin(self):
        with mock.patch("sys.stdin", io.StringIO("S3cret-pw-9\n")), redirect_stdout(io.StringIO()):
            rc = cli.main(["createuser", "--email", "cli@t.test", "--password-stdin"])
        self.assertEqual(rc, 0)
        self.assertIsNotNone(auth.authenticate(self.db, "cli@t.test", "S3cret-pw-9"))

    def test_password_from_the_prompt(self):
        with mock.patch("getpass.getpass", side_effect=["Pr0mpt-pw", "Pr0mpt-pw"]), \
                redirect_stdout(io.StringIO()):
            rc = cli.main(["createuser", "--email", "cli@t.test"])
        self.assertEqual(rc, 0)
        self.assertIsNotNone(auth.authenticate(self.db, "cli@t.test", "Pr0mpt-pw"))

    def test_mismatched_prompt_entries_create_nothing(self):
        with mock.patch("getpass.getpass", side_effect=["one", "two"]), \
                redirect_stderr(io.StringIO()):
            rc = cli.main(["createuser", "--email", "cli@t.test"])
        self.assertEqual(rc, 1)
        self.assertEqual(self.db.query(models.User).filter_by(email="cli@t.test").count(), 0)


class PrivateRedisWarningTest(PortalTest):
    def test_starting_a_private_broker_warns_that_it_keeps_nothing(self):
        up = iter([False, True])
        with mock.patch.object(jobs, "queue_available", lambda: next(up)), \
                mock.patch.object(jobs.shutil, "which", lambda name: "/usr/bin/redis-server"), \
                mock.patch.object(jobs.subprocess, "Popen", lambda *a, **k: None), \
                self.assertLogs("plasvalidate.jobs", level="WARNING") as logs:
            self.assertTrue(jobs.ensure_redis())
        self.assertIn("WITHOUT persistence", "\n".join(logs.output))


class VersionTest(PortalTest):
    def test_version_flag(self):
        out = io.StringIO()
        with redirect_stdout(out), self.assertRaises(SystemExit) as ctx:
            cli.main(["--version"])
        self.assertEqual(ctx.exception.code, 0)
        self.assertIn(__version__, out.getvalue())
