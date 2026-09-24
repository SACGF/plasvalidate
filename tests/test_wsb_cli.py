"""Command-line behaviour a user relies on: clear errors, honest exit codes, true help text.

Run:  python -m unittest tests.test_wsb_cli -v
"""

from __future__ import annotations

import contextlib
import io
import shutil
import tempfile
import unittest
from pathlib import Path

from validation_engine import cli


def _main(argv) -> tuple[int, str]:
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        try:
            rc = cli.main(argv)
        except SystemExit as exc:                     # argparse errors
            rc = exc.code
    return rc, out.getvalue()


class _Tmp(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)


class TestMissingRun(_Tmp):
    def test_qc_on_a_missing_run_is_a_clear_error(self):
        rc, text = _main(["qc", "--run", str(self.tmp / "nope")])
        self.assertEqual(rc, 1)
        self.assertIn(str(self.tmp / "nope"), text)

    def test_qc_on_a_folder_with_no_pipeline_output_says_so(self):
        (self.tmp / "empty").mkdir()
        rc, text = _main(["qc", "--run", str(self.tmp / "empty")])
        self.assertEqual(rc, 1)
        self.assertIn("no pipeline output", text)

    def test_export_on_a_missing_run_fails_and_creates_nothing(self):
        dest = self.tmp / "exported"
        rc, _ = _main(["export", "--run", str(self.tmp / "nope"), "-o", str(dest)])
        self.assertEqual(rc, 1)
        self.assertFalse(dest.exists())


if __name__ == "__main__":
    unittest.main()
