"""scripts/redeploy_requested.sh: what the root service runs when an admin presses Redeploy.

Run here with a stand-in runuser (the real one needs root) and a stand-in redeploy.sh, in a
copy of the scripts folder inside a throwaway git checkout."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "redeploy_requested.sh"

# What git exports to a hook. With these set, `git -C <folder>` still acts on the repository being
# committed to: run from the pre-commit hook, this test's `git init` and `git commit` once put empty
# commits on the branch being committed and set core.bare in the repository's own configuration.
GIT_REPO_ENV = ("GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE", "GIT_COMMON_DIR", "GIT_OBJECT_DIRECTORY",
                "GIT_ALTERNATE_OBJECT_DIRECTORIES", "GIT_PREFIX")


@unittest.skipUnless(shutil.which("bash") and shutil.which("git") and shutil.which("getent"),
                     "needs bash, git and getent")
class RedeployRequestedTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)
        env = mock.patch.dict(os.environ)       # restored when the test ends
        env.start()
        self.addCleanup(env.stop)
        for name in GIT_REPO_ENV:
            os.environ.pop(name, None)
        self.repo = self.tmp / "checkout"
        (self.repo / "scripts").mkdir(parents=True)
        shutil.copy2(SCRIPT, self.repo / "scripts" / SCRIPT.name)
        git = ["git", "-C", str(self.repo), "-c", "user.name=t", "-c", "user.email=t@t"]
        subprocess.run(git[:3] + ["init", "-q"], check=True)
        subprocess.run(git + ["commit", "-q", "--allow-empty", "-m", "x"], check=True)
        self.commit = subprocess.run(git[:3] + ["rev-parse", "--short", "HEAD"],
                                     capture_output=True, text=True).stdout.strip()
        bin_dir = self.tmp / "bin"
        bin_dir.mkdir()
        runuser = bin_dir / "runuser"           # runuser -u USER -- CMD...: run CMD as is
        runuser.write_text('#!/bin/bash\n[ "$1" = -u ] && shift 2\n[ "$1" = -- ] && shift\nexec "$@"\n')
        runuser.chmod(0o755)
        self.env = dict(os.environ, PATH=f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
        self.data = self.tmp / "data" / "deploy"
        self.data.mkdir(parents=True)
        self.request = self.data / "redeploy.request"
        self.state = self.tmp / "state"

    def redeploy_does(self, body: str, umask: int | None = None) -> subprocess.CompletedProcess:
        (self.repo / "scripts" / "redeploy.sh").write_text("#!/bin/bash\n" + body + "\n")
        return subprocess.run(["bash", str(self.repo / "scripts" / SCRIPT.name),
                               str(self.request), str(self.state)],
                              env=self.env, capture_output=True, text=True, timeout=60,
                              preexec_fn=None if umask is None else (lambda: os.umask(umask)))

    def status(self) -> dict:
        return json.loads((self.state / "status.json").read_text())

    def test_a_good_redeploy_is_reported_done_and_the_request_is_gone(self):
        self.request.write_text('{"by": "root@t.test"}')
        r = self.redeploy_does('echo "pulled the code"; echo "$PWD" > "$(dirname "$0")/../cwd"')
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertFalse(self.request.exists())
        st = self.status()
        self.assertEqual((st["state"], st["exit"], st["before"], st["after"]),
                         ("done", 0, self.commit, self.commit))
        self.assertTrue(st["started"].endswith("Z") and st["finished"].endswith("Z"))
        log = (self.state / "redeploy.log").read_text()
        self.assertIn("pulled the code", log)
        self.assertIn("exited 0", log)
        self.assertEqual((self.repo / "cwd").read_text().strip(), str(self.repo))

    def test_a_stopped_redeploy_is_reported_failed_with_its_exit_code(self):
        self.request.write_text("{}")
        r = self.redeploy_does('echo "regression panel changed" >&2; exit 3')
        self.assertEqual(r.returncode, 3)
        st = self.status()
        self.assertEqual((st["state"], st["exit"]), ("failed", 3))
        self.assertIn("regression panel changed", (self.state / "redeploy.log").read_text())
        # nothing was stopped or pulled: the card says the old code is still running
        self.assertEqual((st["stopped"], st["pulled"], st["answered"]), (False, False, None))

    def test_the_status_says_how_far_a_failed_redeploy_got(self):
        # the first real Redeploy stopped after the pull with the site down, and the card said
        # the service was left running the code it had (#32)
        self.request.write_text("{}")
        self.redeploy_does(
            'printf "\\n\\033[1;36m==> Stopping systemd service (plasvalidate)\\033[0m\\n"; '
            'echo "    the checkout is now on abc1234"; '
            'echo "==> Waiting for http://127.0.0.1:8000/health/ready to answer"; '
            'echo "    the site is not answering, so the pipeline workers stay suspended"; exit 1')
        st = self.status()
        self.assertEqual((st["state"], st["stopped"], st["pulled"], st["answered"]),
                         ("failed", True, True, False))
        # stopped, and the pull failed: the old code, not running
        self.redeploy_does('echo "==> Stopping systemd service (plasvalidate)"; '
                           'echo "git pull --ff-only failed"; exit 1')
        st = self.status()
        self.assertEqual((st["stopped"], st["pulled"], st["answered"]), (True, False, None))
        # a good one answered
        self.redeploy_does('echo "==> Stopping systemd service (plasvalidate)"; '
                           'echo "    the checkout is now on abc1234"; '
                           'echo "==> Waiting for x to answer"')
        st = self.status()
        self.assertEqual((st["state"], st["stopped"], st["pulled"], st["answered"]),
                         ("done", True, True, True))

    def test_redeploy_runs_under_umask_022_whatever_the_unit_says(self):
        # under the unit's UMask=0027 the pull wrote code the portal's user couldn't read, and
        # the site didn't start (#32)
        self.request.write_text("{}")
        r = self.redeploy_does('echo new > "$(dirname "$0")/../pulled.py"', umask=0o027)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual((self.repo / "pulled.py").stat().st_mode & 0o777, 0o644)

    def test_a_request_that_is_a_symlink_is_removed_not_followed(self):
        target = self.tmp / "precious"
        target.write_text("keep me")
        self.request.symlink_to(target)
        self.redeploy_does("true")
        self.assertFalse(self.request.is_symlink())
        self.assertEqual(target.read_text(), "keep me")
        self.assertEqual(list(self.data.iterdir()), [])        # nothing written beside it


class UnderAGitHookTest(RedeployRequestedTest):
    """The same tests with the environment git gives a hook, pointed at a stand-in repository."""

    def setUp(self):
        self.outer = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.outer, True)
        subprocess.run(["git", "init", "-q", str(self.outer)], check=True)
        hook = mock.patch.dict(os.environ, {"GIT_DIR": str(self.outer / ".git"),
                                            "GIT_INDEX_FILE": str(self.outer / ".git" / "index")})
        hook.start()
        self.addCleanup(hook.stop)
        super().setUp()

    def test_the_throwaway_checkout_is_its_own_repository(self):
        got = subprocess.run(["git", "-C", str(self.repo), "rev-parse", "--absolute-git-dir"],
                             capture_output=True, text=True).stdout.strip()
        self.assertEqual(Path(got).resolve(), (self.repo / ".git").resolve())
        outer = subprocess.run(["git", "--git-dir", str(self.outer / ".git"), "rev-list", "--all", "--count"],
                               capture_output=True, text=True).stdout.strip()
        self.assertEqual(outer, "0")             # nothing was committed to the hook's repository


if __name__ == "__main__":
    unittest.main()
