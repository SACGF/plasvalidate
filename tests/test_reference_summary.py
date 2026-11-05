"""One sample's check against its reference, as the report's summary by QC shows it.

Users asked for "identical to the reference: yes or no" up front. The report now shows,
beside the QC verdict, which design the sample was checked against (the closest of several,
or its own, with the runner-up when it was close), the identity, whether it differs, the
design's length against the plasmid's and the reference verdict. The run page's batch table
and the command line read the same summary (reference_validation.run_summary).

Run:  python -m unittest tests.test_reference_summary -v
"""

from __future__ import annotations

import json
import unittest

from plasvalidate.report import generate_report as gr
from validation_engine.reference_validation import run_summary

from tests.test_reference_report import _DIFFS, _with_reference

_SUMMARY = ("barcode\tref_len\tasm_len\tn_snp\tn_ins\tn_del\ttotal\tlikely_artifact\t"
            "identity_pct\tstatus\tref_covered_pct\tplasmid_covered_pct\tref_name\tinsert\t"
            "plasmid_span\n")


def _match(run, chosen="pMut", mode="closest", cands=None):
    (run / "10a_reference").mkdir(exist_ok=True)
    cands = cands or [
        {"name": "pMut", "length": 5000, "insert": False, "aligned": True, "identity": 0.9998,
         "differences": 1, "snps": 1, "indel_bp": 0, "unaligned_bp": 0, "ref_covered": 1.0,
         "tier": 0},
        {"name": "pParent", "length": 5000, "insert": False, "aligned": True,
         "identity": 0.9996, "differences": 2, "snps": 2, "indel_bp": 0, "unaligned_bp": 0,
         "ref_covered": 1.0, "tier": 0},
    ]
    (run / "10a_reference" / "barcode01.match.json").write_text(json.dumps(
        {"barcode": "barcode01", "mode": mode, "chosen": chosen, "insert": False,
         "length": 5000, "n_references": len(cands), "candidates": cands}))


class RunSummaryTest(unittest.TestCase):
    def test_the_closest_design_with_its_runner_up(self):
        run, seq = _with_reference("barcode01\t5000\t5000\t1\t0\t0\t1\t0\t99.980\tok\t100.0\t"
                                   "100.0", [])
        (run / "12_variants" / "variant_summary.tsv").write_text(
            _SUMMARY + "barcode01\t5000\t5000\t1\t0\t0\t1\t0\t99.980\tok\t100.0\t100.0\t"
                       "pMut\tno\t1-5000\n")
        other = next(x for x in "ACGT" if x != seq[1385])
        (run / "12_variants" / "barcode01.differences.tsv").write_text(
            _DIFFS + f"1386\t1386\tSNP\t{other}\t{seq[1385]}\t\tno\tAmpR\t\n")
        _match(run)
        r = run_summary(run, "barcode01")
        self.assertEqual((r["name"], r["mode"], r["n_references"]), ("pMut", "closest", 2))
        self.assertEqual((r["n_differences"], r["snps"], r["indels"]), (1, 1, 0))
        self.assertEqual((r["insertions"], r["deletions"]), (0, 0))
        self.assertEqual(r["verdict"], "FAIL")
        self.assertEqual(r["runner_up"], {"name": "pParent", "differences": 2, "aligned": True,
                                          "tier": 0, "more": 1})
        self.assertEqual(r["plasmid_span"], [1, 5000])
        self.assertFalse(r["insert"])
        # and the report carries it for the summary by the QC verdict
        self.assertEqual(gr.extract(run, "barcode01")["reference"]["name"], "pMut")

    def test_identical_to_its_own_design(self):
        run, _ = _with_reference("barcode01\t5000\t5000\t0\t0\t0\t0\t0\t100.000\tidentical\t"
                                 "100.0\t100.0", [])
        r = run_summary(run, "barcode01")
        self.assertEqual((r["n_differences"], r["verdict"], r["mode"]), (0, "PASS", "name"))
        self.assertIsNone(r["runner_up"])

    def test_an_insert_says_how_much_it_covers(self):
        run, _ = _with_reference("barcode01\t1000\t5000\t0\t0\t0\t0\t0\t100.000\tregion\t"
                                 "100.0\t20.0", [])
        r = run_summary(run, "barcode01")
        self.assertTrue(r["insert"])
        self.assertAlmostEqual(r["plasmid_covered"], 0.2)
        self.assertEqual(r["verdict"], "WARN")

    def test_a_reference_that_matched_nothing(self):
        run, _ = _with_reference("barcode01\t\t5000\t0\t0\t0\t0\t0\t0.000\treference_not_found"
                                 "\t\t", [])
        r = run_summary(run, "barcode01")
        self.assertEqual((r["status"], r["verdict"]), ("reference_not_found", "WARN"))

    def test_a_plasmid_matching_none_of_the_designs(self):
        run, _ = _with_reference("barcode01\t5000\t5000\t0\t0\t0\t0\t0\t0.000\tno_alignment"
                                 "\t\t", [])
        r = run_summary(run, "barcode01")
        self.assertEqual((r["aligned"], r["verdict"]), (False, "FAIL"))

    def test_no_reference_no_summary(self):
        run, _ = _with_reference("barcode01\t\t5000\t0\t0\t0\t0\t0\t0.000\tno_reference\t\t",
                                 [])
        self.assertIsNone(run_summary(run, "barcode01"))
        self.assertIsNone(gr.extract(run, "barcode01")["reference"])


if __name__ == "__main__":
    unittest.main()
