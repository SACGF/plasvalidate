"""The engine suite leaves nothing behind in the system temp directory.

Temporary files, the tests' own and those of the tools they start, go under one session
directory that is removed when the test process exits (see tests/__init__.py). Importing
the package here is also what sets that up under ``discover -s tests``, where the test
modules are imported as top-level names rather than through the package.

Run:  python -m unittest tests.test_temp_cleanup -v
"""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import tests

REPO = Path(__file__).resolve().parent.parent


class TestSessionTempDir(unittest.TestCase):
    def test_mkdtemp_lands_in_the_session_directory(self):
        made = Path(tempfile.mkdtemp())
        self.assertTrue(made.is_relative_to(tests.SESSION_TMP), made)

    def test_child_processes_inherit_it(self):
        out = subprocess.run(
            [sys.executable, "-c", "import tempfile; print(tempfile.gettempdir())"],
            capture_output=True, text=True, check=True).stdout.strip()
        self.assertTrue(Path(out).is_relative_to(tests.SESSION_TMP), out)

    def test_the_session_directory_is_removed_at_exit(self):
        code = ("import pathlib, tempfile, tests\n"
                "pathlib.Path(tempfile.mkdtemp(), 'reads.fastq').write_text('@r\\nACGT\\n+\\n!!!!\\n')\n"
                "print(tests.SESSION_TMP)\n")
        env = dict(os.environ, PYTHONPATH=str(REPO))
        root = subprocess.run([sys.executable, "-c", code], cwd=REPO, env=env,
                              capture_output=True, text=True, check=True).stdout.strip()
        self.assertTrue(root)
        self.assertFalse(Path(root).exists(), root)


if __name__ == "__main__":
    unittest.main()
