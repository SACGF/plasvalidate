"""Product copy states what the data shows and never tells the user what to do in the lab.

The only advice PlasValidate gives is about PlasValidate itself (for example, run again with the
expected size given).

Run:  python -m unittest tests.test_no_lab_advice -v
"""

from __future__ import annotations

import re
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
COPY = [
    REPO / "validation_engine" / "qc.py",
    REPO / "validation_engine" / "consequence.py",
    REPO / "validation_engine" / "confirm.py",
    REPO / "validation_engine" / "crosscheck.py",
    REPO / "validation_engine" / "reference_support.py",
    REPO / "validation_engine" / "inserts.py",
    REPO / "validation_engine" / "steps" / "inserts.py",
    REPO / "validation_engine" / "lineup.py",
    REPO / "validation_engine" / "dotplot.py",
    REPO / "plasvalidate" / "compare.py",
    REPO / "plasvalidate" / "lineups.py",
    REPO / "plasvalidate" / "static" / "console.js",
    REPO / "plasvalidate" / "report" / "src" / "report.js",
    *sorted((REPO / "plasvalidate" / "templates").glob("*.html")),
    REPO / "README.md",
    *sorted((REPO / "docs").glob("*.md")),
]
LAB = re.compile(r"re-?streak|single colony|confirm (it |this )?by sanger|re-?transform|"
                 r"colony pcr|new (mini)?prep|re-?extract|re-?purif|pick(ing)? another|"
                 r"before acting|before you rely", re.I)


class TestNoLabAdvice(unittest.TestCase):
    def test_no_lab_advice_in_product_copy(self):
        hits = [f"{p.relative_to(REPO)}:{i}: {line.strip()}"
                for p in COPY
                for i, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1)
                if LAB.search(line)]
        self.assertEqual(hits, [])

    def test_the_phrases_are_caught(self):
        for s in ("Re-streak and pick a single colony.", "confirm by Sanger", "a new miniprep",
                  "picking another avoids it", "before acting on it"):
            self.assertRegex(s, LAB)


if __name__ == "__main__":
    unittest.main()
