"""Report polish: one match row, "Differences", the date, client and version, and printing.

The checks table showed a green "Identity >= 99%" beside "Matches the reference: FAIL", the
contradiction the validation report had already dropped; the reference summary said
"Mutations" where everything else says differences; the header had no date, client or
version; and a printed report carried the buttons and was cut mid-table. (The header and the
print button were checked in headless Chrome, 26 Oct 2026.)

Run (web env, repo root):  python -m unittest tests_web.test_report_polish -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import os
import tempfile
import time
from pathlib import Path

from plasvalidate.report import generate_report

from tests_web.harness import PortalTest

SRC = Path(generate_report.__file__).parent / "src"


class ReportTextTest(PortalTest):
    def js(self):
        return (SRC / "report.js").read_text(encoding="utf-8")

    def test_differences_not_mutations(self):
        js = self.js()
        self.assertIn('<div class="k">Differences</div>', js)
        self.assertNotIn('<div class="k">Mutations</div>', js)
        self.assertIn("' likely read error'", js)

    def test_the_header_has_the_date_client_and_version(self):
        js = self.js()
        for k in ("Client", "Finished", "PlasValidate"):
            self.assertIn(f'<div class="k">{k}</div>', js)
        self.assertIn('onclick="window.print()"', js)

    def test_print_styles(self):
        css = (SRC / "report.css").read_text(encoding="utf-8")
        self.assertIn(".printbtn,.rs-go,.rs-form", css)
        self.assertIn("thead{display:table-header-group}", css)

    def test_the_finished_date(self):
        d = Path(tempfile.mkdtemp(prefix="pv-test-"))
        self.assertIsNone(generate_report._finished_date(d, "bc"))
        (d / "_timings.json").write_text("{}")
        t = time.mktime((2026, 10, 26, 12, 0, 0, 0, 0, -1))
        os.utime(d / "_timings.json", (t, t))
        self.assertEqual(generate_report._finished_date(d, "bc"), "26 Oct 2026")


if __name__ == "__main__":
    import unittest
    unittest.main()
