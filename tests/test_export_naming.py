"""Deliverable filenames are built from sanitised names only.

The alias was sanitised but the BARCODE (a directory name from the uploaded run) was used
raw when a sample had no alias, so a crafted barcode could steer a deliverable path (E8).

Run:  python -m unittest tests.test_export_naming -v
"""
from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from validation_engine.export import export_barcode


class TestExportNaming(unittest.TestCase):
    def _run_dir(self, barcode: str) -> Path:
        d = Path(tempfile.mkdtemp())
        (d / "10b_polish").mkdir(parents=True)
        (d / "10b_polish" / f"{barcode}.fasta").write_text(f">{barcode}\n" + "ACGT" * 100 + "\n")
        return d

    def test_barcode_with_separators_cannot_escape_the_output_dir(self):
        bad = "../../etc/passwd"
        run = self._run_dir("barcode01")
        # the FASTA is found by barcode; name the OUTPUT stem from the crafted barcode
        (run / "10b_polish" / "barcode01.fasta").rename(run / "10b_polish" / "bc.fasta")
        out = Path(tempfile.mkdtemp()) / "deliverables"
        out.mkdir()
        res = export_barcode(run, "bc", bad, out)
        for f in res.files:
            self.assertEqual((out / f).resolve().parent, out.resolve())
        self.assertFalse(any(".." in f for f in res.files))

    def test_plain_barcode_is_used_as_the_stem_when_there_is_no_alias(self):
        run = self._run_dir("barcode07")
        out = Path(tempfile.mkdtemp()) / "d"; out.mkdir(parents=True)
        res = export_barcode(run, "barcode07", "", out)
        self.assertTrue((out / "barcode07.final.fasta").exists())
        self.assertEqual(res.status, "ok")


class TestVariantsEmptyInput(unittest.TestCase):
    """A barcode with no assembly is a QC FAIL, not a pipeline error (E14)."""

    def test_empty_input_dir_writes_an_empty_summary(self):
        from validation_engine.steps import variants
        d = Path(tempfile.mkdtemp())
        (d / "in").mkdir(); out = d / "out"
        res = variants.run(d / "in", out, references=d / "refs")
        self.assertEqual(res, [])
        summary = out / variants.SUMMARY_FILENAME
        self.assertTrue(summary.exists())
        self.assertEqual(len(summary.read_text().splitlines()), 1)    # header only
