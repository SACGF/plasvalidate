"""Product copy states what the data shows and never tells the user what to do in the lab.

The only advice PlasValidate gives is about PlasValidate itself (for example, run again with the
expected size given). Ashi, 29 Sep 2026.

Run:  python -m unittest tests.test_no_lab_advice -v
"""

from __future__ import annotations

import re
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
COPY = [
    REPO / "validation_engine" / "qc.py",
    REPO / "plasvalidate" / "report" / "src" / "report.js",
    REPO / "plasvalidate" / "templates" / "guide.html",
    REPO / "plasvalidate" / "templates" / "privacy.html",
    REPO / "README.md",
    *sorted((REPO / "docs").glob("*.md")),
]
LAB = re.compile(r"re-?streak|single colony|confirm (it |this )?by sanger|re-?transform|"
                 r"colony pcr|new (mini)?prep|re-?extract|re-?purif", re.I)


class TestNoLabAdvice(unittest.TestCase):
    def test_no_lab_advice_in_product_copy(self):
        hits = [f"{p.relative_to(REPO)}:{i}: {line.strip()}"
                for p in COPY
                for i, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1)
                if LAB.search(line)]
        self.assertEqual(hits, [])

    def test_the_phrases_are_caught(self):
        for s in ("Re-streak and pick a single colony.", "confirm by Sanger", "a new miniprep"):
            self.assertRegex(s, LAB)


if __name__ == "__main__":
    unittest.main()
