"""Nothing in the repository names a person or a machine (scripts/check_private.py).

A handoff note naming clients' IP addresses sat untracked in docs/, one `git add` away from a
public repository. Handoff notes are now git-ignored, and a check run by the pre-commit hook
(on what is staged) and by CI (on everything tracked) fails on public IP addresses, personal
email addresses and home-folder paths. It found nothing in the tracked files on 26 Oct 2026.

Run:  python -m unittest tests.test_check_private -v
"""

from __future__ import annotations

import subprocess
import sys
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import check_private  # noqa: E402


def _found(text):
    return [f.split(": ", 1)[1] for f in check_private.findings("f", text)]


class CheckPrivateTest(unittest.TestCase):
    def test_what_it_catches(self):
        self.assertEqual(_found("upload from 8.8.4.4 failed"),            # private-ok
                         ["an IP address (8.8.4.4)"])                      # private-ok
        self.assertEqual(_found("ask jane.doe@uni.edu.au"),                       # private-ok
                         ["an email address (jane.doe@uni.edu.au)"])              # private-ok
        self.assertEqual(_found("SRC = '/home/jane/runs/x'"),                     # private-ok
                         ["a home folder path (/home/jane/)"])                    # private-ok

    def test_what_it_leaves(self):
        for text in ("203.0.113.5 and 192.168.1.2 and 10.0.0.1", "version 1.0.3.4.5",
                     "you@lab.org", "noreply@github.com", "contact@plasvalidate.com",
                     "x@plasvalidate.internal", "a@b.test", "model r10.4.1_e8.2_400bps_sup@v5.0.0",
                     "redis://:secret@127.0.0.1:6379", "https://site/home/about/",
                     '<path d="M0 1.23.82.72"/>', "8.8.4.4 # private-ok"):
            self.assertEqual(_found(text), [], text)

    def test_the_tracked_files_are_clean(self):
        r = subprocess.run([sys.executable, str(REPO / "scripts" / "check_private.py")],
                           cwd=REPO, capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

    def test_the_hook_and_ci_run_it(self):
        hook = (REPO / ".githooks" / "pre-commit").read_text()
        self.assertIn("scripts/check_private.py --staged", hook)
        ci = (REPO / ".github" / "workflows" / "ci.yml").read_text()
        self.assertIn("run: python scripts/check_private.py", ci)

    def test_handoff_notes_are_ignored(self):
        r = subprocess.run(["git", "check-ignore", "docs/upload-reliability-handoff.md"],
                           cwd=REPO, capture_output=True, text=True)
        self.assertEqual(r.returncode, 0)


if __name__ == "__main__":
    unittest.main()
