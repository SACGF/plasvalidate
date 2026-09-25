"""Unit tests for EPI2ME-style sample sheet parsing.

samplesheet.py maps each barcode to a filename-safe alias and the submitter's
expected plasmid size (``approx_size``). These tests exercise the pure string
normaliser ``sanitize_alias`` directly and drive ``load_sample_sheet`` /
``read_approx_sizes`` against small CSV files written to a temp directory
(including a UTF-8-BOM variant). No bio tools or subprocesses are involved.

Run:  python -m unittest tests.test_samplesheet -v
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from validation_engine.samplesheet import (
    SampleEntry,
    load_sample_sheet,
    read_approx_sizes,
    sanitize_alias,
)


class TestSanitizeAlias(unittest.TestCase):
    def test_space_becomes_underscore(self):
        # EPI2ME replaces spaces with underscores for filename safety.
        self.assertEqual(sanitize_alias("AA 1"), "AA_1")

    def test_both_path_separators_neutralised(self):
        # Forward and backslash path separators both collapse to underscores.
        self.assertEqual(sanitize_alias("a/b\\c"), "a_b_c")

    def test_nul_byte_neutralised(self):
        # NUL is not stripped as whitespace; it is replaced explicitly.
        self.assertEqual(sanitize_alias("a\x00b"), "a_b")

    def test_path_escape_defence(self):
        # A crafted '..' alias must not survive as anything that could escape a dir.
        out = sanitize_alias("../secret")
        self.assertNotIn("/", out)
        self.assertNotIn("\\", out)
        self.assertNotIn("\x00", out)
        self.assertNotIn("..", out)
        # Exact result of the source's transform chain.
        self.assertEqual(out, "__secret")

    def test_strips_surrounding_whitespace(self):
        self.assertEqual(sanitize_alias("  x  "), "x")

    def test_empty_and_whitespace_only_yield_empty_string(self):
        # Inputs that reduce to nothing return "" (no placeholder is substituted).
        # This alias feeds downstream filename construction, so the empty result
        # is a meaningful boundary worth pinning.
        self.assertEqual(sanitize_alias(""), "")
        self.assertEqual(sanitize_alias("   "), "")


class _CsvTempMixin(unittest.TestCase):
    def setUp(self):
        self._dir = tempfile.TemporaryDirectory()
        self.addCleanup(self._dir.cleanup)

    def _write(self, text: str, *, encoding: str = "utf-8") -> Path:
        path = Path(self._dir.name) / "sheet.csv"
        path.write_text(text, encoding=encoding)
        return path


class TestLoadSampleSheet(_CsvTempMixin):
    def test_happy_path(self):
        csv_text = (
            "barcode,alias,approx_size\n"
            "barcode01,Sample A,3000\n"
            "barcode02,Sample B,\n"
        )
        entries = load_sample_sheet(self._write(csv_text))
        self.assertEqual(len(entries), 2)
        self.assertEqual(entries[0], SampleEntry("barcode01", "Sample A", 3000))
        self.assertEqual(entries[1], SampleEntry("barcode02", "Sample B", None))
        self.assertIsNone(entries[1].approx_size)

    def test_header_matching_is_case_and_whitespace_insensitive(self):
        # Regression: capitalised / space-padded headers (spreadsheet exports) must still
        # match -- a 'Barcode' header previously dropped the whole sheet.
        csv_text = (
            " Barcode , Alias , Approx_Size \n"
            "barcode01,Sample A,3000\n"
        )
        entries = load_sample_sheet(self._write(csv_text))
        self.assertEqual(entries, [SampleEntry("barcode01", "Sample A", 3000)])

    def test_blank_barcode_rows_dropped(self):
        csv_text = (
            "barcode,alias,approx_size\n"
            "barcode01,Sample A,3000\n"
            ",Ghost,1000\n"
        )
        entries = load_sample_sheet(self._write(csv_text))
        self.assertEqual(len(entries), 1)
        self.assertEqual(entries[0].barcode, "barcode01")

    def test_header_only_yields_empty(self):
        entries = load_sample_sheet(self._write("barcode,alias,approx_size\n"))
        self.assertEqual(entries, [])

    def test_approx_size_only_digit_strings_become_ints(self):
        csv_text = (
            "barcode,alias,approx_size\n"
            "b1,float,30.5\n"
            "b2,negative,-5\n"
            "b3,alpha,abc\n"
            "b4,clean,3000\n"
        )
        entries = load_sample_sheet(self._write(csv_text))
        sizes = {e.barcode: e.approx_size for e in entries}
        self.assertEqual(
            sizes,
            {"b1": None, "b2": None, "b3": None, "b4": 3000},
        )

    def test_integer_valued_floats_and_thousands_separators_are_accepted(self):
        # Regression: '3000.0' (spreadsheet export) and '3,000' were dropped by the old
        # isdigit() gate, so a real expected size never reached the size-window QC.
        csv_text = (
            "barcode,alias,approx_size\n"
            "b1,export,3000.0\n"
            "b2,commas,\"3,000\"\n"
            "b3,padded, 4200 \n"
            "b4,fractional,30.5\n"
        )
        entries = load_sample_sheet(self._write(csv_text))
        sizes = {e.barcode: e.approx_size for e in entries}
        self.assertEqual(sizes, {"b1": 3000, "b2": 3000, "b3": 4200, "b4": None})
        self.assertIsInstance(sizes["b1"], int)

    def test_non_finite_values_are_rejected_not_crashing(self):
        # Regression: float('nan')/float('inf') parse, but int(nan)/int(inf) raise -- the
        # graceful no-size path must catch them (isfinite guard), not blow up the sheet.
        csv_text = (
            "barcode,alias,approx_size\n"
            "b1,nan,nan\n" "b2,inf,inf\n" "b3,neginf,-inf\n" "b4,good,2500\n"
        )
        entries = load_sample_sheet(self._write(csv_text))
        sizes = {e.barcode: e.approx_size for e in entries}
        self.assertEqual(sizes, {"b1": None, "b2": None, "b3": None, "b4": 2500})

    def test_zero_size_becomes_int_zero_not_none(self):
        # "0".isdigit() is True, so approx_size must be int 0, not None. This is the
        # single boundary that distinguishes int(raw) if raw.isdigit() from a naive
        # try/except that might treat the value differently, and it also guards the
        # `is not None` filter in read_approx_sizes (see the read-side test).
        csv_text = (
            "barcode,alias,approx_size\n"
            "b0,zero,0\n"
        )
        entries = load_sample_sheet(self._write(csv_text))
        self.assertEqual(len(entries), 1)
        self.assertIsNotNone(entries[0].approx_size)
        self.assertEqual(entries[0].approx_size, 0)
        self.assertEqual(entries[0], SampleEntry("b0", "zero", 0))

    def test_old_mac_line_endings(self):
        # a sheet saved with CR alone between lines crashed the csv reader
        path = self._write("")
        path.write_bytes(b"barcode,alias,approx_size\rbarcode01,Sample A,3000\rbarcode02,B,\r")
        entries = load_sample_sheet(path)
        self.assertEqual(entries, [SampleEntry("barcode01", "Sample A", 3000),
                                   SampleEntry("barcode02", "B", None)])

    def test_header_order_independent_with_extra_columns_and_bom(self):
        # Reordered header, an extra column, and a UTF-8 BOM must all be tolerated.
        csv_text = (
            "alias,extra,approx_size,barcode\n"
            "Sample A,junk,3000,barcode01\n"
        )
        path = self._write(csv_text, encoding="utf-8-sig")
        # The BOM is really present on disk.
        self.assertEqual(path.read_bytes()[:3], b"\xef\xbb\xbf")
        entries = load_sample_sheet(path)
        self.assertEqual(len(entries), 1)
        self.assertEqual(entries[0], SampleEntry("barcode01", "Sample A", 3000))


class TestReadApproxSizes(_CsvTempMixin):
    def test_only_sized_entries_included(self):
        csv_text = (
            "barcode,alias,approx_size\n"
            "barcode01,Sample A,3000\n"
            "barcode02,Sample B,\n"
        )
        sizes = read_approx_sizes(self._write(csv_text))
        self.assertEqual(sizes, {"barcode01": 3000})
        self.assertNotIn("barcode02", sizes)

    def test_zero_size_entry_is_included(self):
        # read_approx_sizes filters with `if e.approx_size is not None`, so a
        # barcode with approx_size 0 MUST survive. A truthiness guard (`if
        # e.approx_size`) would silently drop it; this row is what catches that.
        csv_text = (
            "barcode,alias,approx_size\n"
            "barcode01,Sample A,3000\n"
            "b0,zero,0\n"
            "barcode02,Sample B,\n"
        )
        sizes = read_approx_sizes(self._write(csv_text))
        self.assertEqual(sizes, {"barcode01": 3000, "b0": 0})
        self.assertIn("b0", sizes)
        self.assertEqual(sizes["b0"], 0)
        self.assertNotIn("barcode02", sizes)


if __name__ == "__main__":
    unittest.main(verbosity=2)
