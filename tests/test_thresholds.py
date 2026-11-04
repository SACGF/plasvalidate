"""scripts/benchmark/lod/thresholds.tsv: the QC thresholds as the code has them (K2).

No threshold moves without its row changing in the same commit, and every row names the
CHANGELOG release whose entry gives the reason (docs/accuracy.md, "Changing a threshold").

Run:  python -m unittest tests.test_thresholds -v
"""

from __future__ import annotations

import csv
import importlib
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "scripts" / "benchmark" / "lod" / "thresholds.tsv"


def rows() -> list[dict]:
    lines = [ln for ln in TABLE.read_text(encoding="utf-8").splitlines()
             if ln.strip() and not ln.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def value_of(where: str):
    module, attr = where.split(":")
    obj = importlib.import_module(module)
    for part in attr.split("."):
        obj = getattr(obj, part)
    return obj


class ThresholdsTest(unittest.TestCase):

    def test_every_threshold_has_the_value_in_the_table(self):
        table = rows()
        self.assertGreaterEqual(len(table), 15)
        self.assertEqual(len({r["name"] for r in table}), len(table))
        for r in table:
            with self.subTest(threshold=r["name"]):
                self.assertEqual(float(value_of(r["where"])), float(r["value"]))
                self.assertTrue(r["what it decides"].strip())

    def test_each_row_names_a_changelog_release(self):
        headings = set(re.findall(r"^## (\S+)", (ROOT / "CHANGELOG.md").read_text(encoding="utf-8"),
                                  re.M))
        for r in rows():
            with self.subTest(threshold=r["name"]):
                self.assertIn(r["changelog"], headings)

    def test_the_settings_that_feed_the_checks_are_listed(self):
        names = {r["name"] for r in rows()}
        for name in ("het_minor_lo", "het_minor_hi", "het_min_fraction", "het_min_variable",
                     "SPLIT_MIN_FRACTION", "MOST_READS", "SECOND_SPECIES_FAIL", "MIN_CALL_READS",
                     "coseg_alpha", "coseg_min_sites", "coseg_min_fraction",
                     "structural_min_fraction", "CONFIDENT_FRACTION",
                     "DEFAULT_MIN_CONSENSUS_DEPTH", "MIN_COVERAGE_WARN"):
            self.assertIn(name, names)


if __name__ == "__main__":
    unittest.main()
