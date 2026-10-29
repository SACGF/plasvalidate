"""scripts/redeploy.sh drains the queue before it stops anything, and resumes only a live site.

The script is run with stand-ins for systemctl, sudo, git, curl, journalctl, pkill/pgrep, sleep
and the service's plasvalidate command, each recording its call, so the order of what it does
is checked without touching a real service:

- a normal redeploy drains, stops, pulls, starts, checks the site answers, then resumes;
- a drain that times out, or finds no workers (the wrong Redis), stops nothing;
- a checkout that can't fast-forward is refused before anything is drained or stopped;
- a site that doesn't answer after the restart keeps the workers suspended, and says how to
  resume them;
- --now skips the drain, and a stopped service has nothing to drain;
- the drain talks to the Redis the service uses, read from its unit;
- a SQLite database is snapshotted after the service stops and before the code updates;
- after the drain, new uploads are refused and those in progress waited for; uploads are
  allowed again once the site answers, or however the script ends;
- after the pull, the service's user must be able to read the checkout: read access is given
  back if not, and the service isn't started if that isn't enough.

Run (web env, repo root):  python -m unittest tests_web.test_redeploy_script -v
"""
from __future__ import annotations

import os
import shutil
import stat
import subprocess
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "redeploy.sh"

_SHIMS = {
    "systemctl": r'''
echo "systemctl $*" >> "$LOG"
case "$1" in
  list-unit-files)
    echo "plasvalidate.service enabled enabled"
    # a real machine lists hundreds of units after it: more than a pipe holds
    if [ -n "${FAKE_LONG_UNIT_LIST:-}" ]; then
      for i in $(seq 1 20000); do echo "zz-other-unit-$i.service enabled enabled"; done
    fi ;;
  is-active) exit "${FAKE_ACTIVE:-0}" ;;
  show)
    case "$3" in
      Environment) echo "PATH=/opt/conda/envs/plasvalidate/bin:/usr/bin REDIS_URL=${FAKE_SERVICE_REDIS:-redis://127.0.0.1:6379/0}" ;;
      ExecStart) echo "{ path=$FAKE_PV ; argv[]=$FAKE_PV serve ; ignore_errors=no }" ;;
      User) echo "${FAKE_SERVICE_USER:-}" ;;
      *) echo "" ;;
    esac ;;
esac
exit 0''',
    # sudo -u <the service's user> find: as another user would, by the files' bits for others
    "sudo": r'''
if [ "$1" = "-u" ] && [ -n "${FAKE_SERVICE_USER:-}" ] && [ "$2" = "$FAKE_SERVICE_USER" ] && [ "$3" = find ]; then
  echo "sudo $*" >> "$LOG"
  shift 3; args=()
  for a in "$@"; do
    case "$a" in -readable) args+=(-perm -o+r) ;; -executable) args+=(-perm -o+x) ;; *) args+=("$a") ;; esac
  done
  exec find "${args[@]}"
fi
[ "$1" = "-u" ] && shift 2; exec "$@"''',
    "sqlite3": r'''echo "sqlite3 $*" >> "$LOG"; exit 0''',
    "journalctl": r'''exit 0''',
    "pkill": r'''exit 0''',
    "pgrep": r'''exit 1''',
    "sleep": r'''exit 0''',
    "curl": r'''echo "curl $*" >> "$LOG"; exit "${FAKE_CURL:-0}"''',
    "git": r'''
echo "git $*" >> "$LOG"
case "$1" in
  status) printf '%s' "${FAKE_DIRTY:-}" ;;
  merge-base) exit "${FAKE_FF:-0}" ;;
  log) echo "abc1234 the new release" ;;
  worktree) [ "$2" = add ] && mkdir -p "$5" ;;
esac
exit 0''',
    "plasvalidate": r'''
echo "plasvalidate $* REDIS_URL=${REDIS_URL:-}" >> "$LOG"
case "$1 ${2:-}" in
  drain*) exit "${FAKE_DRAIN_RC:-0}" ;;
  "uploads wait") exit "${FAKE_UPLOADS_WAIT_RC:-0}" ;;
esac
exit 0''',
}


class RedeployScriptTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.bin = self.tmp / "bin"
        self.bin.mkdir()
        for name, body in _SHIMS.items():
            path = self.bin / name
            path.write_text("#!/usr/bin/env bash\n" + body.strip() + "\n")
            path.chmod(path.stat().st_mode | stat.S_IXUSR)
        self.repo = self.tmp / "repo"
        self.repo.mkdir()
        self.log = self.tmp / "calls.log"
        self.log.write_text("")

    def _run(self, *args, **fake):
        env = {
            "PATH": f"{self.bin}:/usr/bin:/bin",
            "HOME": str(self.tmp),
            "LOG": str(self.log),
            "FAKE_PV": str(self.bin / "plasvalidate"),
            "PLASVALIDATE_REPO_DIR": str(self.repo),
        }
        env.update({k: str(v) for k, v in fake.items()})
        proc = subprocess.run(["bash", str(SCRIPT), *args], env=env, capture_output=True,
                              text=True, timeout=60)
        calls = self.log.read_text().splitlines()
        return proc, calls

    def _with_python(self, rc=0):
        """A python beside the plasvalidate command, as in a conda environment: the regression
        panel runs (it logs and exits with *rc*)."""
        py = self.bin / "python"
        py.write_text(f'#!/usr/bin/env bash\necho "python $* DATA=${{PLASVALIDATE_REGRESSION_DATA:-}}" >> "$LOG"\nexit {rc}\n')
        py.chmod(py.stat().st_mode | stat.S_IXUSR)

    def test_the_regression_panel_runs_on_the_incoming_code_before_anything_stops(self):
        self._with_python()
        proc, calls = self._run(PLASVALIDATE_REGRESSION_DATA="/data/plasmid_2025.04")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        order = [self._index(calls, p) for p in (
            "git fetch", "git worktree add", "python scripts/regression/run_regression.py",
            "git worktree remove", "plasvalidate drain", "systemctl stop", "git pull")]
        self.assertNotIn(None, order, calls)
        self.assertEqual(order, sorted(order), calls)
        run = calls[order[2]]
        self.assertIn("--data /data/plasmid_2025.04", run)
        self.assertIn("@{u}", calls[order[1]])

    def test_a_changed_result_stops_the_redeploy_untouched(self):
        self._with_python(rc=1)
        proc, calls = self._run()
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("nothing was", proc.stdout + proc.stderr)
        for step in ("plasvalidate drain", "systemctl stop", "git pull"):
            self.assertIsNone(self._index(calls, step), calls)
        self.assertIsNotNone(self._index(calls, "git worktree remove"), calls)

    def test_the_regression_panel_can_be_skipped(self):
        self._with_python(rc=1)
        proc, calls = self._run(PLASVALIDATE_REGRESSION="0")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIsNone(self._index(calls, "python "), calls)

    @staticmethod
    def _index(calls, prefix):
        return next((i for i, c in enumerate(calls) if c.startswith(prefix)), None)

    def test_a_normal_redeploy_drains_stops_pulls_starts_checks_and_resumes(self):
        proc, calls = self._run()
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        order = [self._index(calls, p) for p in (
            "plasvalidate drain", "systemctl stop", "git pull", "systemctl start", "curl",
            "plasvalidate resume")]
        self.assertNotIn(None, order, calls)
        self.assertEqual(order, sorted(order), calls)

    def test_uploads_are_paused_and_waited_for_after_the_drain_then_allowed_again(self):
        proc, calls = self._run()
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        order = [self._index(calls, p) for p in (
            "plasvalidate drain", "plasvalidate uploads pause", "plasvalidate uploads wait",
            "systemctl stop", "curl", "plasvalidate uploads resume", "plasvalidate resume")]
        self.assertNotIn(None, order, calls)
        self.assertEqual(order, sorted(order), calls)
        self.assertIn("--data-dir /var/lib/plasvalidate", calls[order[2]])

    def test_an_upload_still_going_does_not_hold_the_redeploy(self):
        proc, calls = self._run(FAKE_UPLOADS_WAIT_RC=1)
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIn("offers Resume", proc.stdout + proc.stderr)
        self.assertIsNotNone(self._index(calls, "systemctl stop"), calls)

    def test_uploads_are_allowed_again_when_the_site_does_not_answer(self):
        proc, calls = self._run(FAKE_CURL=7)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIsNotNone(self._index(calls, "plasvalidate uploads resume"), calls)
        self.assertIsNone(self._index(calls, "plasvalidate resume "), calls)

    def test_now_and_a_failed_drain_leave_uploads_alone(self):
        for args, fake in (((), {"FAKE_DRAIN_RC": 1}), (("--now",), {})):
            self.log.write_text("")
            _proc, calls = self._run(*args, **fake)
            self.assertIsNone(self._index(calls, "plasvalidate uploads"), (args, fake, calls))

    def test_the_service_is_found_among_many_units(self):
        # grep -q left systemctl writing to a closed pipe: it died of SIGPIPE, pipefail made
        # the check fail, and a running service was stopped without being drained
        proc, calls = self._run(FAKE_LONG_UNIT_LIST=1)
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIsNotNone(self._index(calls, "plasvalidate drain"), calls)

    def test_a_drain_that_times_out_stops_nothing(self):
        proc, calls = self._run(FAKE_DRAIN_RC=1)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIsNone(self._index(calls, "systemctl stop"), calls)
        self.assertIsNone(self._index(calls, "git pull"), calls)

    def test_no_workers_in_that_redis_stops_nothing(self):
        proc, calls = self._run(FAKE_DRAIN_RC=3)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIsNone(self._index(calls, "systemctl stop"), calls)

    def test_a_checkout_that_cannot_fast_forward_is_refused_before_draining(self):
        proc, calls = self._run(FAKE_FF=1)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIsNone(self._index(calls, "plasvalidate drain"), calls)
        self.assertIsNone(self._index(calls, "systemctl stop"), calls)

    def test_local_changes_are_refused_before_draining(self):
        proc, calls = self._run(FAKE_DIRTY=" M plasvalidate/app.py\n")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIsNone(self._index(calls, "plasvalidate drain"), calls)

    def test_a_site_that_does_not_answer_keeps_the_queue_suspended(self):
        proc, calls = self._run(FAKE_CURL=7)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIsNone(self._index(calls, "plasvalidate resume"), calls)
        self.assertIn("resume", proc.stdout + proc.stderr)

    def test_now_skips_the_drain(self):
        proc, calls = self._run("--now")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIsNone(self._index(calls, "plasvalidate drain"), calls)
        self.assertIsNotNone(self._index(calls, "systemctl stop"), calls)
        self.assertIsNotNone(self._index(calls, "plasvalidate resume"), calls)

    def test_a_stopped_service_has_nothing_to_drain(self):
        proc, calls = self._run(FAKE_ACTIVE=3)
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIsNone(self._index(calls, "plasvalidate drain"), calls)
        self.assertIsNotNone(self._index(calls, "plasvalidate resume"), calls)

    def test_the_drain_uses_the_services_redis(self):
        proc, calls = self._run(FAKE_SERVICE_REDIS="redis://10.0.0.5:6390/2")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        drain = calls[self._index(calls, "plasvalidate drain")]
        self.assertIn("REDIS_URL=redis://10.0.0.5:6390/2", drain)

    def test_code_the_services_user_cannot_read_is_made_readable_before_the_start(self):
        # the first Redeploy from the Workers page pulled under umask 027: the portal's user
        # couldn't read the new code and the site didn't start (#32)
        (self.repo / "pkg").mkdir()
        (self.repo / "pkg" / "__init__.py").write_text("")
        (self.repo / "pkg" / "__init__.py").chmod(0o640)
        (self.repo / ".git").mkdir()
        (self.repo / ".git" / "config").write_text("")
        (self.repo / ".git" / "config").chmod(0o600)
        proc, calls = self._run(FAKE_SERVICE_USER="plasvalidate")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        order = [self._index(calls, p) for p in ("git pull", "sudo -u plasvalidate find",
                                                 "systemctl start")]
        self.assertNotIn(None, order, calls)
        self.assertEqual(order, sorted(order), calls)
        self.assertIn("can't read", proc.stdout)
        self.assertIn("chmod -R o+rX", proc.stdout)
        self.assertEqual((self.repo / "pkg" / "__init__.py").stat().st_mode & 0o777, 0o644)
        self.assertIn("the checkout is now on", proc.stdout)

    def test_code_that_stays_unreadable_is_not_started(self):
        (self.repo / "secret.py").write_text("")
        (self.repo / "secret.py").chmod(0o600)
        chmod = self.bin / "chmod"                      # a chmod that can't change it
        chmod.write_text('#!/usr/bin/env bash\necho "chmod $*" >> "$LOG"\nexit 1\n')
        chmod.chmod(0o755)
        proc, calls = self._run(FAKE_SERVICE_USER="plasvalidate")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("NOT starting the service", proc.stdout)
        self.assertIsNotNone(self._index(calls, "chmod -R o+rX"), calls)
        self.assertIsNone(self._index(calls, "systemctl start"), calls)

    def test_readable_code_is_left_as_it_is(self):
        self.repo.chmod(0o755)
        (self.repo / "ok.py").write_text("")
        (self.repo / "ok.py").chmod(0o644)
        proc, calls = self._run(FAKE_SERVICE_USER="plasvalidate")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertNotIn("can't read", proc.stdout)
        self.assertIsNotNone(self._index(calls, "sudo -u plasvalidate find"), calls)


if __name__ == "__main__":
    unittest.main()


class SnapshotTest(RedeployScriptTest):
    def test_the_database_is_snapshotted_between_the_stop_and_the_pull(self):
        dbfile = self.tmp / "pv.db"
        dbfile.write_text("")
        proc, calls = self._run(DATABASE_URL=f"sqlite:///{dbfile}")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        order = [self._index(calls, p) for p in ("systemctl stop", "sqlite3", "git pull")]
        self.assertNotIn(None, order, calls)
        self.assertEqual(order, sorted(order), calls)
        self.assertIn("db-pre-", calls[order[1]])

    def test_a_non_sqlite_database_is_said_not_snapshotted(self):
        proc, calls = self._run(DATABASE_URL="postgresql://u@h/db")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIn("isn't SQLite", proc.stdout)
        self.assertIsNone(self._index(calls, "sqlite3"))

