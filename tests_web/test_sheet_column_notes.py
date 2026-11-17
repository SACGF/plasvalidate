"""1.3.1 (I5a): the configure screen names an EPI2ME sheet's columns the portal doesn't use.

The portal never reads a path from a sample sheet (the engine's per-sample sheet holds only
barcode, alias, approx_size and client), so a sheet's full_reference and insert_reference
columns were dropped without a word. The configure screen now says so, and names
host_reference and regions_bedfile as not used. cut_site is read since 1.3.4 (#43:
tests_web.test_linearisation_portal), so it is no longer named.

Run (web env, repo root):  python -m unittest tests_web.test_sheet_column_notes -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import shutil
import tempfile
from pathlib import Path

from fastapi.testclient import TestClient

from plasvalidate import app as webapp, auth, models, services

from tests_web.harness import PortalTest

EPI2ME = ("alias,barcode,approx_size,insert_reference,full_reference,host_reference,cut_site\n"
          "s1,barcode01,6361,/wf/ins/s1.fasta,/wf/full/s1.fasta,,EcoRI\n"
          "s2,barcode02,6361,/wf/ins/s2.fasta,/wf/full/s2.fasta,/wf/host.fa,\n")


class SheetColumnNotesTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.run_, _ = self.make_run(2)
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def _sheet(self, text):
        p = self.tmp / "sheet.csv"
        p.write_text(text)
        self.run_.sample_sheet_path = str(p)
        self.db.commit()

    def test_an_epi2me_sheet_is_named(self):
        self._sheet(EPI2ME)
        self.assertEqual(services.sheet_column_notes(self.run_), [
            "The sample sheet's full_reference column names files on another computer, which "
            "this site can't open, so it isn't used (2 samples). Add the designs to the run on "
            "this page: each sample is checked against the closest, or the one its reference "
            "column names",
            "The sample sheet's insert_reference column names files on another computer, which "
            "this site can't open, so it isn't used (2 samples). Add the designs to the run on "
            "this page: each sample is checked against the closest, or the one its reference "
            "column names",
            "The sample sheet's host_reference column is not used by PlasValidate",
        ])

    def test_nothing_for_a_sheet_without_them(self):
        self._sheet("barcode,alias,approx_size\nbarcode01,s1,6361\n")
        self.assertEqual(services.sheet_column_notes(self.run_), [])
        self.run_.sample_sheet_path = None
        self.assertEqual(services.sheet_column_notes(self.run_), [])

    def test_the_configure_screen_shows_them(self):
        self._sheet(EPI2ME)
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.run_.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        client = TestClient(webapp.app)
        self.addCleanup(client.close)
        page = client.get(f"/runs/{self.run_.id}").text
        self.assertIn("full_reference column names files on another computer", page)
        self.assertIn("host_reference column is not used by PlasValidate.", page)


if __name__ == "__main__":
    import unittest
    unittest.main()
