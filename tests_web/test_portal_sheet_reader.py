"""The portal reads a sample sheet the way the engine does.

The portal registered runs with its own reader: comma only, exact barcode names, UTF-8 only,
and the last of two rows for one barcode silently won. The engine, which the live report
uses on the same uploaded sheet, matches case and zero-padding, reads semicolon and tab
sheets and cp1252 (Excel on Windows), and refuses a barcode listed twice. So:
  - a sheet naming barcode1 and barcode2 against folders barcode01, barcode02 registered
    neither, with no warning;
  - a semicolon or tab sheet was ignored: no aliases or sizes, while the live report showed
    the expected size and a size FAIL the final report and verdict lacked;
  - a cp1252 sheet was a 400 carrying a raw UnicodeDecodeError;
  - a duplicated barcode was accepted, and every live report in the run was left empty.
"""

from __future__ import annotations

import tempfile
from pathlib import Path

from tests_web.harness import PortalTest

from plasvalidate import models, services

_READS = b"@r\nACGT\n+\nIIII\n"


class PortalSheetReaderTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.user = models.User(email="sheet@t.test", password_hash="x")
        self.db.add(self.user)
        self.db.commit()
        self.dir = Path(tempfile.mkdtemp())
        for bc in ("barcode01", "barcode02", "barcode03"):
            (self.dir / "fastq_pass" / bc).mkdir(parents=True)
            (self.dir / "fastq_pass" / bc / "r.fastq").write_bytes(_READS)

    def _register(self, text: str | bytes):
        sheet = self.dir / "sheet.csv"
        if isinstance(text, str):
            sheet.write_text(text, encoding="utf-8")
        else:
            sheet.write_bytes(text)
        run, n = services.register_run(self.db, name="r", raw_path=str(self.dir),
                                       sample_sheet=str(sheet), owner=self.user)
        return {s.barcode: (s.alias, s.approx_size) for s in run.samples}

    def test_names_match_whatever_their_case_and_padding(self):
        got = self._register("barcode,alias,approx_size\nbarcode1,A,3000\nBarcode02,B,4000\n")
        self.assertEqual(got, {"barcode01": ("A", 3000), "barcode02": ("B", 4000)})

    def test_a_semicolon_sheet(self):
        got = self._register("barcode;alias;approx_size\nbarcode01;A;4690\nbarcode03;C;\n")
        self.assertEqual(got, {"barcode01": ("A", 4690), "barcode03": ("C", None)})

    def test_a_tab_sheet_with_client_and_config(self):
        got = self._register("barcode\talias\tapprox_size\tclient\nbarcode02\tB\t5000\tLab X\n")
        self.assertEqual(got, {"barcode02": ("B", 5000)})

    def test_a_cp1252_sheet(self):
        got = self._register("barcode,alias,approx_size\nbarcode01,Café,3000\n".encode("cp1252"))
        self.assertEqual(got, {"barcode01": ("Café", 3000)})

    def test_a_barcode_listed_twice_is_refused(self):
        with self.assertRaises(ValueError) as ctx:
            self._register("barcode,alias,approx_size\nbarcode01,A,3000\nbarcode1,B,4000\n")
        self.assertIn("barcode01", str(ctx.exception))
        self.assertEqual(self.db.query(models.Run).count(), 0)
