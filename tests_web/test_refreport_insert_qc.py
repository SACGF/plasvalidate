"""Insert QC must use a reduced checklist.

The insert comparison aligns the WHOLE polished assembly against a small insert reference,
so the backbone outside the insert is unaligned/redundant by construction. Reusing the
full-construct 5-row checklist therefore renders 'Length concordant' and 'Full-length
coverage' as permanent failures, reporting a perfect insert as only '3 / 5 checks passed'.
A base-for-base insert match must be able to pass every insert check.
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: forces the throwaway test environment before plasvalidate loads)

import unittest

from plasvalidate.refreport import build_ref_report


def _insert_section(html: str) -> str:
    """Slice out just the Insert QC section (up to the next section heading)."""
    start = html.index("Insert QC")
    end = html.index("Insert variants", start)
    return html[start:end]


class InsertQcChecklistTest(unittest.TestCase):
    def _ctx(self):
        # A perfect insert: 100% identity, 0 SNP, 0 indel, but a sub-region of a larger
        # assembly, so unaligned/redundancy are large (the whole backbone).
        insert = {"identity": 1.0, "our_len": 5000, "ref_len": 1000, "snps": 0,
                  "indel_bp": 0, "unaligned_bp": 4000, "redundancy_bp": 4000,
                  "variants": [], "msa": None}
        full = {"identity": 1.0, "our_len": 5000, "ref_len": 5000, "snps": 0,
                "indel_bp": 0, "unaligned_bp": 0, "redundancy_bp": 0,
                "variants": [], "msa": None}
        return {"sample_alias": "s1", "reference_name": "pTest", "verdict": "PASS",
                "full": full, "insert": insert, "insert_name": "GFP"}

    def test_perfect_insert_passes_every_insert_check(self):
        html = build_ref_report(self._ctx())
        sect = _insert_section(html)
        # Three meaningful rows only, and a perfect insert passes all of them.
        self.assertIn("3 / 3 checks passed", sect)
        # The two whole-assembly rows must NOT appear in the insert section.
        self.assertNotIn("Length concordant", sect)
        self.assertNotIn("Full-length coverage", sect)
        # And no failing rows in the insert section.
        self.assertNotIn('class="chk no"', sect)

    def test_full_construct_checklist_is_unchanged(self):
        html = build_ref_report(self._ctx())
        # The full construct still uses all five rows.
        self.assertIn("5 / 5 checks passed", html)
        self.assertIn("Length concordant", html)
        self.assertIn("Full-length coverage", html)


if __name__ == "__main__":
    unittest.main()
