"""A long run's length the reads don't settle is a warning, not a difference from the design.

Any difference from the reference FAILed, even an extra or missing base in a 24-A tail whose
reads spread over 22 to 28: in a 4 plasmids x 12 clones run every clone that came out 23 or 25
failed "Identical? No" while a fifth of its reads showed the design's length. Now an insertion
or deletion in a run of 8 or more of one base where at least 15% of the reads
(homopolymers.RANGE_SHARE) show the reference's length is a warning, "run length unresolved,
consistent with the reference". A clone whose reads mostly show another length (barcode19:
97% one base shorter) still differs, and so does a short run.

Run:  python -m unittest tests.test_unresolved_run -v
"""

from __future__ import annotations

import unittest

from validation_engine.reference_support import (UNRESOLVED_RUN_MIN, describe_differences,
                                                 unresolved_run)
from validation_engine.reference_validation import reference_reasons
from tests._support import temp_dir
from tests.test_reference_support import _run

# a 24-A tail at positions 202-225
SEQ = "ACGTTGCAAC" * 20 + "G" + "A" * 24 + "C" + "TGCATGCAAC" * 20
START, END = 202, 225


def _one_missing(test, lengths: str, context="in a run of 25 A"):
    """The plasmid has 24 A where the reference has 25; *lengths* is what the reads show."""
    run = _run(temp_dir(test), SEQ, [f"500\t{START - 1}\tDEL\tGA\tG\t{context}\tyes\t\t"], {})
    (run / "13_support" / "bc.indel_runs.tsv").write_text(
        f"start\tend\treads\tlengths\n{START}\t{END}\t1000\t{lengths}\n")
    (d,) = describe_differences(run, "bc")
    return d


def _reasons(diffs, n=None):
    return reference_reasons(status="ok", identity=99.98,
                             n_differences=len(diffs) if n is None else n, ref_len=5025,
                             plasmid_len=5024, plasmid_covered=1.0, ref_covered=1.0,
                             differences=diffs)


class UnresolvedRunTest(unittest.TestCase):
    def test_reads_spread_over_the_length_warn(self):
        d = _one_missing(self, "22:100;23:150;24:300;25:250;26:150;27:50")
        self.assertAlmostEqual(d["reference_share"], 0.25)
        self.assertTrue(unresolved_run(d))
        fail, warn = _reasons([d])
        self.assertEqual(fail, [])
        (w,) = warn
        self.assertTrue(w.startswith("run length unresolved, consistent with the reference: "
                                     "base 201: a run of A whose length the reads don't settle "
                                     "(24 here, 25 in the reference; 25% of reads"), w)

    def test_reads_that_mostly_show_another_length_still_differ(self):
        d = _one_missing(self, "23:20;24:970;25:10")          # barcode19's pattern
        self.assertFalse(unresolved_run(d))
        fail, _warn = _reasons([d])
        self.assertTrue(fail and fail[0].startswith("differs from the reference at 1 position"))

    def test_the_share_floor_is_range_share(self):
        self.assertTrue(unresolved_run(_one_missing(self, "24:850;25:150")))
        self.assertFalse(unresolved_run(_one_missing(self, "24:860;25:140")))

    def test_a_short_run_still_differs(self):
        d = {"kind": "DEL", "run_base": "A", "run_here": UNRESOLVED_RUN_MIN - 2,
             "run_reference": UNRESOLVED_RUN_MIN - 1, "reference_share": 0.4}
        self.assertFalse(unresolved_run(d))
        d["run_reference"] = UNRESOLVED_RUN_MIN
        self.assertTrue(unresolved_run(d))
        self.assertFalse(unresolved_run({"kind": "SNP", "reference_share": 0.5}))

    def test_a_real_difference_beside_it_still_fails_alone(self):
        d = _one_missing(self, "23:150;24:500;25:350")
        snp = {"kind": "SNP", "plasmid_pos": 15, "ref_pos": 15, "change": "T here, G in the "
               "reference", "plasmid_share": 0.99, "reference_share": 0.01}
        fail, warn = _reasons([snp, d])
        (f,) = fail
        self.assertIn("differs from the reference at 1 position", f)
        self.assertIn("base 15: T here", f)
        self.assertNotIn("base 201", f)
        self.assertTrue(any(w.startswith("run length unresolved") for w in warn))

    def test_without_described_differences_nothing_changes(self):
        fail, _warn = reference_reasons(status="ok", identity=99.98, n_differences=1,
                                        ref_len=5025, plasmid_len=5024, plasmid_covered=1.0,
                                        ref_covered=1.0, difference_texts=["base 201: x"])
        self.assertTrue(fail)


if __name__ == "__main__":
    unittest.main()
