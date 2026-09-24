"""The portal suite's temporary files go in its throwaway directory, not /tmp.

tests_web/__init__.py points ``tempfile`` and ``TMPDIR`` into the directory it removes at
exit, so a test that calls ``tempfile.mkdtemp()`` and never cleans up leaves nothing behind.

Run:  python -m unittest tests_web.test_temp_cleanup -v
"""
from __future__ import annotations

from tests_web import harness   # noqa: F401  (sets the temp-DB env, imports plasvalidate)

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import tests_web


class TestTempFiles(unittest.TestCase):
    def test_mkdtemp_lands_in_the_suite_directory(self):
        made = Path(tempfile.mkdtemp())
        self.assertTrue(made.is_relative_to(tests_web.TEMP_FILES), made)

    def test_child_processes_inherit_it(self):
        out = subprocess.run(
            [sys.executable, "-c", "import tempfile; print(tempfile.gettempdir())"],
            capture_output=True, text=True, check=True).stdout.strip()
        self.assertTrue(Path(out).is_relative_to(tests_web.TEMP_FILES), out)


if __name__ == "__main__":
    unittest.main()
