"""Sample sheets as labs actually export them.

A sheet whose barcodes differed from the folder names only by case or zero-padding
(Barcode01, barcode1) matched nothing, so QC silently returned 0 records, wrote no
qc_summary.tsv and ignored every expected size. Semicolon- or tab-delimited sheets (European
Excel) parsed as empty; a cp1252 sheet crashed with UnicodeDecodeError; a duplicated barcode
row silently let the last size win; and "4690,0" (a decimal comma) became 46,900 bp.

Run:  python -m unittest tests.test_wsb_samplesheet -v
"""

from __future__ import annotations

import contextlib
import csv
import io
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from validation_engine import cli
from validation_engine import samplesheet as S
from validation_engine.pipeline import BarcodeResult


class _Tmp(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def sheet(self, text: str | bytes, name="sheet.csv") -> Path:
        p = self.tmp / name
        if isinstance(text, bytes):
            p.write_bytes(text)
        else:
            p.write_text(text, encoding="utf-8", newline="")
        return p

    def load(self, text, **kw):
        return [(e.barcode, e.alias, e.approx_size) for e in S.load_sample_sheet(self.sheet(text), **kw)]


class TestBarcodeNames(_Tmp):
    def test_barcode_key(self):
        for name in ("barcode01", "Barcode01", "BARCODE1", " barcode001 "):
            self.assertEqual(S.barcode_key(name), "barcode01", name)
        self.assertEqual(S.barcode_key("barcode100"), "barcode100")
        self.assertEqual(S.barcode_key("Unclassified"), "unclassified")

    def test_names_map_onto_the_folder_names_when_given(self):
        text = "barcode,alias,approx_size\nBarcode01,s1,6361\nbarcode2,s2,3000\n"
        self.assertEqual(self.load(text, barcodes=["barcode01", "barcode02"]),
                         [("barcode01", "s1", 6361), ("barcode02", "s2", 3000)])

    def test_non_standard_folder_names_are_matched_too(self):
        text = "barcode,alias,approx_size\nbarcode01,s1,6361\n"
        self.assertEqual(self.load(text, barcodes=["barcode1"]), [("barcode1", "s1", 6361)])

    def test_without_folder_names_the_sheet_is_read_as_written(self):
        # the portal reads the sheets it wrote itself, keyed by its own folder names
        text = "barcode,alias,approx_size\nbarcode1,s1,6361\n"
        self.assertEqual(self.load(text), [("barcode1", "s1", 6361)])

    def test_a_duplicated_barcode_is_an_error(self):
        with self.assertRaisesRegex(ValueError, "barcode01"):
            self.load("barcode,alias,approx_size\nbarcode01,a,6361\nbarcode01,b,3000\n")

    def test_duplicates_that_differ_only_in_padding_are_an_error(self):
        with self.assertRaisesRegex(ValueError, "barcode01"):
            self.load("barcode,alias,approx_size\nbarcode1,a,6361\nBarcode01,b,3000\n")


class TestBenchmarkWrapper(_Tmp):
    def test_benchmark_rows_can_be_matched_to_the_folders(self):
        from validation_engine import benchmark
        p = self.sheet("barcode;alias;approx_size\nBarcode01;s1;6361\n")
        self.assertEqual(benchmark.load_sample_sheet(p), [("Barcode01", "s1", 6361)])
        self.assertEqual(benchmark.load_sample_sheet(p, ["barcode01"]),
                         [("barcode01", "s1", 6361)])


class TestFileFormats(_Tmp):
    def test_semicolon_delimited(self):
        self.assertEqual(self.load("barcode;alias;approx_size\nbarcode01;s1;6361\n"),
                         [("barcode01", "s1", 6361)])

    def test_tab_delimited(self):
        self.assertEqual(self.load("barcode\talias\tapprox_size\nbarcode01\ts1\t6361\n"),
                         [("barcode01", "s1", 6361)])

    def test_cp1252_bytes_do_not_crash(self):
        raw = "barcode,alias,approx_size\nbarcode01,souche_é,6361\n".encode("cp1252")
        self.assertEqual(self.load(raw), [("barcode01", "souche_é", 6361)])

    def test_bom_capitalised_headers_blank_lines_and_extra_columns(self):
        text = ("﻿Barcode, Alias ,Approx_Size ,notes\r\nbarcode01,my sample,\"3,000\",x\r\n"
                "\r\nbarcode02,s2,3000.0,\r\n")
        self.assertEqual(self.load(text),
                         [("barcode01", "my sample", 3000), ("barcode02", "s2", 3000)])


class TestSizes(unittest.TestCase):
    def test_sizes(self):
        cases = {
            "6361": 6361, "3,000": 3000, "12,345": 12345, "3000.0": 3000,
            "4690,0": 4690, "4690,00": 4690,          # decimal comma (semicolon sheets)
            "3,5": None, "6.4kb": None, "inf": None, "nan": None, "1e400": None,
            "-500": None, "": None, "30.5": None,
        }
        for raw, want in cases.items():
            self.assertEqual(S._parse_approx(raw), want, raw)


class TestAutoChecksTheSheet(_Tmp):
    def setUp(self):
        super().setUp()
        for bc in ("barcode01", "barcode02"):
            (self.tmp / "in" / bc).mkdir(parents=True)
        self.tasks = []
        self.qc_sheets = []

    def _auto(self, sheet: Path):
        def fake_task(task):
            self.tasks.append(task)
            return BarcodeResult(task[0], task[2], produced=True, length=4000, circular=True)

        def fake_qc(run, sample_sheet=None):
            self.qc_sheets.append(sample_sheet)
            return []

        out = io.StringIO()
        with mock.patch.object(cli.pipeline_mod, "_run_barcode_task", fake_task), \
                mock.patch.object(cli.pipeline_mod, "publish", lambda o: None), \
                mock.patch.object(cli.qc_mod, "run", fake_qc), \
                contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            rc = cli.main(["auto", str(self.tmp / "in"), "-o", str(self.tmp / "out"),
                           "--no-progress", "--sample-sheet", str(sheet)])
        return rc, out.getvalue()

    def test_a_sheet_matching_no_folder_fails_before_running(self):
        rc, text = self._auto(self.sheet("barcode,alias,approx_size\nBC01,s1,6361\n"))
        self.assertEqual(rc, 1)
        self.assertEqual(self.tasks, [])
        self.assertIn("BC01", text)

    def test_case_and_padding_differences_reach_the_run_and_qc(self):
        rc, _ = self._auto(self.sheet(
            "barcode,alias,approx_size\nBarcode01,s1,6361\nbarcode2,s2,3000\n"))
        self.assertEqual(rc, 0)
        sizes = {t[0]: t[6] for t in self.tasks}
        self.assertEqual(sizes, {"barcode01": 6361, "barcode02": 3000})
        used = self.qc_sheets[0]
        with open(used, encoding="utf-8") as fh:
            self.assertEqual([r["barcode"] for r in csv.DictReader(fh)], ["barcode01", "barcode02"])


if __name__ == "__main__":
    unittest.main()
