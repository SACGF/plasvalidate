"""`auto` must fail loudly when a barcode errored.

It printed the errored barcodes and then returned 0, so a script or a benchmark harness
checking the exit status saw success; two corrupt barcodes gave exit 0 and no QC table.

Run:  python -m unittest tests.test_wsb_auto_exit -v
"""

from __future__ import annotations

import contextlib
import io
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from validation_engine import cli
from validation_engine.pipeline import BarcodeResult


class TestAutoExitStatus(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.root, ignore_errors=True)
        for bc in ("barcode01", "barcode02", "barcode03"):
            (self.root / "in" / bc).mkdir(parents=True)

    def _auto(self, failing: set[str]) -> tuple[int, str]:
        def fake_task(task):
            bc, subtree = task[0], task[2]
            if bc in failing:
                return BarcodeResult(bc, subtree, status="error", error="BadGzipFile: chunk 3")
            return BarcodeResult(bc, subtree, produced=True, length=4000, circular=True)

        out = io.StringIO()
        with mock.patch.object(cli.pipeline_mod, "_run_barcode_task", fake_task), \
                mock.patch.object(cli.pipeline_mod, "publish", lambda o: None), \
                mock.patch.object(cli.qc_mod, "run", lambda *a, **k: []), \
                contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            rc = cli.main(["auto", str(self.root / "in"), "-o", str(self.root / "out"),
                           "--no-progress"])
        return rc, out.getvalue()

    def test_all_barcodes_ok_exits_zero(self):
        rc, _ = self._auto(set())
        self.assertEqual(rc, 0)

    def test_an_errored_barcode_exits_non_zero_and_is_named(self):
        rc, text = self._auto({"barcode02"})
        self.assertNotEqual(rc, 0)
        self.assertIn("barcode02", text.splitlines()[-1])


if __name__ == "__main__":
    unittest.main()
