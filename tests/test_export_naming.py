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

    def test_crafted_barcode_with_no_alias_cannot_escape_the_output_dir(self):
        # no alias -> the stem comes from the BARCODE, which is a directory name from the
        # uploaded run. Stub the assembly lookup so the crafted barcode reaches the naming.
        from validation_engine import export as E
        run = self._run_dir("barcode01")
        fasta = run / "10b_polish" / "barcode01.fasta"
        out = Path(tempfile.mkdtemp()) / "deliverables"
        out.mkdir(parents=True)
        orig = E._final_fasta
        E._final_fasta = lambda *_a, **_k: fasta
        try:
            res = export_barcode(run, "../../escape", "", out)
        finally:
            E._final_fasta = orig
        self.assertTrue(res.files)
        for f in res.files:
            self.assertNotIn("/", f)
            self.assertNotIn("..", f)
            self.assertTrue((out / f).exists())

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
