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

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "redeploy_requested.sh"


@unittest.skipUnless(shutil.which("bash") and shutil.which("git") and shutil.which("getent"),
                     "needs bash, git and getent")
class RedeployRequestedTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)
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

    def redeploy_does(self, body: str) -> subprocess.CompletedProcess:
        (self.repo / "scripts" / "redeploy.sh").write_text("#!/bin/bash\n" + body + "\n")
        return subprocess.run(["bash", str(self.repo / "scripts" / SCRIPT.name),
                               str(self.request), str(self.state)],
                              env=self.env, capture_output=True, text=True, timeout=60)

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
        self.assertEqual((self.status()["state"], self.status()["exit"]), ("failed", 3))
        self.assertIn("regression panel changed", (self.state / "redeploy.log").read_text())

    def test_a_request_that_is_a_symlink_is_removed_not_followed(self):
        target = self.tmp / "precious"
        target.write_text("keep me")
        self.request.symlink_to(target)
        self.redeploy_does("true")
        self.assertFalse(self.request.is_symlink())
        self.assertEqual(target.read_text(), "keep me")
        self.assertEqual(list(self.data.iterdir()), [])        # nothing written beside it


if __name__ == "__main__":
    unittest.main()
