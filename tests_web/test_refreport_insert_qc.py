"""The validation report says what it checked, from the engine's own check.

Its old "Full construct QC" checklist used its own rules (identity of 99%, a length
tolerance) beside a verdict made by the engine's (any difference FAILs): a FAIL showed green
ticks for "Identity >= 99%" and "Length concordant", a clone missing 1,500 bp of the design
passed "Full-length coverage", and a perfect insert scored 3 of 5. The numbers now come from
the engine's check alone, an insert is checked by the engine as a region, and a FAIL with no
listable difference says why instead of "matches the reference base for base".

Run (web env, repo root):  python -m unittest tests_web.test_refreport_insert_qc -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: forces the throwaway test environment before plasvalidate loads)

import unittest

from plasvalidate.refreport import build_ref_report


def _ctx(check, **kw):
    ctx = {"sample_alias": "s1", "reference_name": "pTest", "verdict": check.get("verdict"),
           "check": check, "assembly_len": 5000}
    ctx.update(kw)
    return ctx


class NumbersFromTheEngineTest(unittest.TestCase):
    def test_no_checklist_of_its_own(self):
        html = build_ref_report(_ctx({"verdict": "FAIL", "status": "ok", "identity": 99.94,
                                      "ref_len": 5000, "plasmid_len": 5001,
                                      "ref_covered": 1.0, "plasmid_covered": 1.0,
                                      "differences": [{"plasmid_pos": 10, "kind": "INS",
                                                       "plasmid": "A", "design": "",
                                                       "impact": "between features"}],
                                      "failures": ["differs from the reference at 1 position"],
                                      "warnings": []}))
        self.assertNotIn("Length concordant", html)
        self.assertNotIn("≥ 99% target", html)
        self.assertIn("Inserted bases", html)
        self.assertIn("+1 bp", html)

    def test_a_truncated_clone_says_how_much_of_the_reference_it_holds(self):
        html = build_ref_report(_ctx({"verdict": "FAIL", "status": "partial", "identity": 100.0,
                                      "ref_len": 5000, "plasmid_len": 3500, "ref_covered": 0.7,
                                      "plasmid_covered": 1.0, "differences": [],
                                      "failures": ["assembly does not cover the whole reference"],
                                      "warnings": []}))
        self.assertIn("70.0%", html)
        self.assertIn("doesn&#x27;t hold the whole reference", html)
        self.assertNotIn("matches the reference base for base", html)

    def test_a_plasmid_that_doesnt_align_isnt_called_a_match(self):
        html = build_ref_report(_ctx({"verdict": "FAIL", "status": "no_alignment",
                                      "identity": None, "differences": [],
                                      "failures": ["assembly does not align to the supplied "
                                                   "reference"], "warnings": []}))
        self.assertIn("it is not this design", html)
        self.assertNotIn("Identical to the reference", html)

    def test_a_pass_says_identical(self):
        html = build_ref_report(_ctx({"verdict": "PASS", "status": "identical",
                                      "identity": 100.0, "differences": [], "failures": [],
                                      "warnings": []}))
        self.assertIn("Identical to the reference across its full length.", html)

    def test_an_insert_is_the_engines_region_check(self):
        insert = {"verdict": "WARN", "identity": 100.0, "differences": [],
                  "summary": ""}
        html = build_ref_report(_ctx({"verdict": "PASS", "status": "identical",
                                      "identity": 100.0, "differences": [], "failures": [],
                                      "warnings": []},
                                     insert={"name": "GFP insert", "length": 720,
                                             "check": insert}))
        self.assertIn("GFP insert (720 bp), checked as a region of the plasmid", html)
        self.assertNotIn("checks passed", html)


if __name__ == "__main__":
    unittest.main()
