"""QC and Validation apart (1.3.5): the QC verdict no longer counts the design, and how the
plasmid compares with its design is the Validation (reference_validation.validation)."""

import unittest

from validation_engine import qc
from validation_engine.reference_support import possible_read_error
from validation_engine.reference_validation import (
    check_validation, validation, validation_text)


def _rr(**kw):
    base = {"name": "pUC19-GFP", "status": "ok", "aligned": True, "identity": 100.0,
            "n_differences": 0, "real_differences": 0, "possible_read_errors": 0,
            "unresolved_runs": 0, "ref_len": 6361, "plasmid_len": 6361,
            "plasmid_covered": 1.0, "ref_covered": 1.0, "differences": []}
    base.update(kw)
    return base


class TestValidationStates(unittest.TestCase):
    def test_identical_is_a_match(self):
        v = validation(_rr())
        self.assertEqual(v["state"], "MATCH")
        self.assertEqual(v["label"], "MATCH")
        self.assertFalse(v["insert"])
        self.assertEqual(v["notes"], [])

    def test_a_difference_the_reads_back_differs(self):
        v = validation(_rr(identity=99.98, n_differences=1, real_differences=1,
                           differences=["GFP Ala72Val (C→T, 98.0%)"]))
        self.assertEqual(v["state"], "DIFFERS")
        self.assertIn("1 difference from pUC19-GFP", v["reason"])
        self.assertIn("Ala72Val", v["reason"])

    def test_a_difference_as_a_popover_row(self):
        from validation_engine.reference_support import table_row
        row = table_row({"kind": "SNP", "plasmid_pos": 2115, "ref_pos": 2115, "design": "C",
                         "plasmid": "T", "feature": "GFP", "frame": "missense Ala72Val",
                         "plasmid_share": 0.984, "depth": 184, "likely_artifact": False})
        self.assertEqual(row, {"pos": 2115, "change": "C→T", "where": "GFP: missense Ala72Val",
                               "reads": "98% of 184 reads", "doubt": ""})
        row = table_row({"kind": "SNP", "plasmid_pos": 40, "design": "G", "plasmid": "A",
                         "plasmid_share": 0.4, "likely_artifact": True})
        self.assertEqual((row["reads"], row["doubt"]), ("40% of reads", "read_error"))
        row = table_row({"kind": "DEL", "plasmid_pos": 900, "design": "ACGTACGT",
                         "removes": [{"name": "lacZα", "bases": 8, "length": 300}]})
        self.assertEqual((row["change"], row["where"]), ("−8 bp", "removes lacZα"))

    def test_the_reason_lists_only_the_differences_the_reads_back(self):
        rr = _rr(identity=99.97, n_differences=3, real_differences=2, unresolved_runs=1,
                 differences=["Ala72Val", "T→G at 353", "−A at 4,175 in a run of 11 A"],
                 backed_differences=["Ala72Val", "T→G at 353"])
        v = validation(rr)
        self.assertEqual(v["reason"], "2 differences from pUC19-GFP: Ala72Val; T→G at 353")
        self.assertEqual(v["notes"], ["1 run length unresolved"])
        # stored before the list was kept: the full list only when it is all of them
        rr.pop("backed_differences")
        self.assertEqual(validation(rr)["reason"], "2 differences from pUC19-GFP")

    def test_only_possible_read_errors_is_a_match_with_a_note(self):
        v = validation(_rr(identity=99.98, n_differences=1, real_differences=0,
                           possible_read_errors=1))
        self.assertEqual(v["state"], "MATCH")
        self.assertEqual(v["notes"], ["1 possible read error"])

    def test_only_unresolved_run_lengths_is_a_match_with_a_note(self):
        v = validation(_rr(identity=99.98, n_differences=2, real_differences=0,
                           unresolved_runs=2))
        self.assertEqual(v["state"], "MATCH")
        self.assertEqual(v["notes"], ["2 run lengths unresolved"])

    def test_named_for_another_design_is_no_match(self):
        # a swapped tube can align perfectly to the wrong design
        v = validation(_rr(name="pGEX-GST", intended="pUC19-GFP"))
        self.assertEqual(v["state"], "NO_MATCH")
        self.assertEqual(v["label"], "NO MATCH")
        self.assertEqual(v["reason"], "named for pUC19-GFP, but closest to pGEX-GST")

    def test_no_alignment_is_no_match(self):
        v = validation(_rr(status="no_alignment", aligned=False, identity=None))
        self.assertEqual(v["state"], "NO_MATCH")

    def test_low_identity_is_no_match(self):
        self.assertEqual(validation(_rr(identity=90.0))["state"], "NO_MATCH")

    def test_plasmid_covering_part_of_the_design_is_partial(self):
        v = validation(_rr(status="partial", ref_len=3434, plasmid_len=1820,
                           ref_covered=0.53, plasmid_covered=1.0))
        self.assertEqual(v["state"], "PARTIAL")
        self.assertIn("53% of pUC19-GFP (1,820/3,434 bp)", v["reason"])

    def test_design_covering_part_of_the_plasmid_is_partial(self):
        # the whole design is there, but part of the plasmid is not in it
        v = validation(_rr(status="ok", ref_len=4000, plasmid_len=6600,
                           ref_covered=1.0, plasmid_covered=0.6))
        self.assertEqual(v["state"], "PARTIAL")
        self.assertIn("covers 60% of the plasmid", v["reason"])

    def test_an_insert_matches_over_the_insert(self):
        v = validation(_rr(status="region", ref_len=1200, plasmid_len=6361,
                           plasmid_covered=0.19, ref_covered=1.0))
        self.assertEqual(v["state"], "MATCH")
        self.assertTrue(v["insert"])
        self.assertEqual(v["notes"], ["insert: 1,200 bp, 19% of the plasmid"])
        self.assertTrue(validation_text(v).startswith("MATCH (insert): the insert matches"))

    def test_an_insert_that_differs(self):
        v = validation(_rr(status="region", ref_len=1200, plasmid_covered=0.19,
                           n_differences=1, real_differences=1))
        self.assertEqual(v["state"], "DIFFERS")
        self.assertTrue(v["insert"])

    def test_no_design_matched_is_not_compared(self):
        v = validation({"status": "reference_not_found"})
        self.assertEqual(v["state"], "NOT_COMPARED")
        self.assertEqual(v["label"], "NOT COMPARED")
        self.assertEqual(validation(None)["state"], "NOT_COMPARED")

    def test_a_check_stored_before_1_3_5(self):
        # only the totals: every difference a likely read error makes them read errors
        old = _rr(identity=99.98, n_differences=1, likely_artifacts=1)
        for k in ("real_differences", "possible_read_errors"):
            old.pop(k)
        self.assertEqual(validation(old)["state"], "MATCH")
        old.update(n_differences=2, likely_artifacts=1)
        self.assertEqual(validation(old)["state"], "DIFFERS")


class TestPossibleReadError(unittest.TestCase):
    def test_in_a_run_without_read_support(self):
        d = {"kind": "DEL", "plasmid": "", "design": "A", "likely_artifact": True,
             "plasmid_share": 0.55, "context": "in a run of 6 A"}
        self.assertTrue(possible_read_error(d))

    def test_reads_back_it(self):
        d = {"kind": "DEL", "plasmid": "", "design": "A", "likely_artifact": True,
             "plasmid_share": 0.97, "context": "in a run of 6 A"}
        self.assertFalse(possible_read_error(d))

    def test_not_where_reads_go_wrong(self):
        d = {"kind": "SNP", "plasmid": "T", "design": "C", "likely_artifact": False,
             "plasmid_share": 0.5}
        self.assertFalse(possible_read_error(d))

    def test_a_long_change_is_never_a_read_error(self):
        d = {"kind": "DEL", "plasmid": "", "design": "ACGTA", "likely_artifact": True,
             "plasmid_share": None}
        self.assertFalse(possible_read_error(d))


class TestCheckValidation(unittest.TestCase):
    def test_from_a_stored_reference_check(self):
        check = {"status": "ok", "identity": 99.98, "ref_len": 5000, "plasmid_len": 5000,
                 "ref_covered": 1.0, "plasmid_covered": 1.0,
                 "differences": [{"kind": "SNP", "plasmid": "T", "design": "C",
                                  "likely_artifact": False, "plasmid_share": 0.99,
                                  "plasmid_pos": 10, "ref_pos": 10}]}
        self.assertEqual(check_validation(check, "pA")["state"], "DIFFERS")
        check["differences"] = []
        check["identity"] = 100.0
        self.assertEqual(check_validation(check, "pA")["state"], "MATCH")
        self.assertIsNone(check_validation(None))


class TestQcSteps(unittest.TestCase):
    def test_every_step_passes_without_reasons(self):
        steps = qc.qc_steps([], [])
        self.assertEqual([s["key"] for s in steps],
                         ["reads", "assembly", "consensus", "sample", "annotation"])
        self.assertTrue(all(s["state"] == "pass" for s in steps))

    def test_reasons_go_to_their_steps_at_their_severity(self):
        steps = {s["key"]: s for s in qc.qc_steps(
            ["mixed clone: two versions of the plasmid are in the reads (mixed) and the "
             "consensus averages them"],
            ["homopolymer length uncertain at 2,115 (9 A); nanopore reads often miscount "
             "runs this long",
             "low depth 20x (min 30x)",
             "annotation failed - pLannotate did not complete"])}
        self.assertEqual(steps["sample"]["state"], "fail")
        self.assertEqual(steps["consensus"]["state"], "warn")
        self.assertEqual(steps["reads"]["state"], "warn")
        self.assertEqual(steps["annotation"]["state"], "warn")
        self.assertEqual(steps["assembly"]["state"], "pass")
        self.assertNotIn("other", steps)

    def test_a_reason_no_step_knows_goes_to_other(self):
        steps = qc.qc_steps([], ["something new"])
        self.assertEqual(steps[-1]["key"], "other")
        self.assertEqual(steps[-1]["state"], "warn")

    def test_a_fail_outranks_a_warn_in_one_step(self):
        steps = {s["key"]: s for s in qc.qc_steps(
            ["assembly 9,000 bp is outside the expected 6,000 bp window [5,700-6,300 bp]"],
            ["assembly not circularised"])}
        self.assertEqual(steps["assembly"]["state"], "fail")
        self.assertEqual(len(steps["assembly"]["reasons"]), 2)


class TestQcVerdictWithoutTheDesign(unittest.TestCase):
    def _record(self, **kw):
        rec = qc.QCRecord(barcode="barcode01", expected_size=None, assembled=True,
                          length=5000, circular=True)
        for k, v in kw.items():
            setattr(rec, k, v)
        return rec

    def test_a_difference_from_the_design_no_longer_fails_qc(self):
        rec = self._record(ref_status="ok", ref_identity=99.98, ref_variants=1, ref_len=5000,
                           ref_plasmid_covered=1.0, ref_covered=1.0,
                           ref_differences=["C→T at 10"])
        out = qc.evaluate(rec)
        self.assertFalse(any("reference" in r for r in out.reasons), out.reasons)

    def test_no_design_matched_no_longer_warns_in_qc(self):
        rec = self._record(ref_status="reference_not_found")
        out = qc.evaluate(rec)
        self.assertFalse(any("reference" in r for r in out.reasons), out.reasons)



_STEPS = qc.qc_steps([], ["homopolymer length uncertain at base 1,545: the sequence has 20 A"])
_SNP = {"kind": "SNP", "plasmid_pos": 3251, "ref_pos": 3251, "design": "C", "plasmid": "T",
        "feature": "SmR", "frame": "missense Arg238Trp", "plasmid_share": 0.98, "depth": 537,
        "likely_artifact": False}
_CHECK = {"verdict": "FAIL", "status": "ok", "identity": 99.97, "ref_len": 3667,
          "plasmid_len": 3667, "ref_covered": 1.0, "plasmid_covered": 1.0,
          "differences": [_SNP, {"kind": "SNP", "plasmid_pos": 1084, "design": "C",
                                 "plasmid": "T", "plasmid_share": 0.6, "depth": 400,
                                 "likely_artifact": True}]}


class TestValidateCommandText(unittest.TestCase):
    def _text(self, **kw):
        from pathlib import Path
        from validation_engine.cli import validate_text
        args = dict(bc="barcode04", alias="BatchA_4", run_name="r1", qc_verdict="WARN",
                    steps=_STEPS, check=_CHECK, name="pA4", n_designs=1, ref_len=3667,
                    insert=False, plasmid_len=3667, written=[Path("/o/barcode04.validation.html")])
        args.update(kw)
        return validate_text(**args)

    def test_qc_by_step_then_the_validation_and_its_statistics(self):
        t = self._text()
        self.assertIn("barcode04 (BatchA_4), run r1", t)
        self.assertIn("QC: WARN  (the sample itself, apart from the design)", t)
        self.assertRegex(t, r"\n  Reads +PASS\n")
        self.assertRegex(t, r"\n  Consensus +WARN  homopolymer length uncertain at base 1,545")
        self.assertIn("Validation: DIFFERS against pA4 (the design)", t)
        self.assertIn("1 difference from pA4: SmR missense Arg238Trp (C→T, 98.0%)", t)
        self.assertIn("Identity     99.97%", t)
        self.assertIn("100.0% of the design (3,667 of 3,667 bp)", t)
        self.assertIn("2: 1 counted, 1 possible read error, 0 run lengths unresolved", t)
        self.assertRegex(t, r"3,251 +C→T +SmR: missense Arg238Trp +98% of 537 reads")
        self.assertRegex(t, r"1,084 +C→T +- +60% of 400 reads  \(possible read error\)")
        self.assertTrue(t.endswith("Wrote /o/barcode04.validation.html"))

    def test_without_the_steps_the_reasons_stand_alone(self):
        t = self._text(steps=None, qc_verdict="FAIL", qc_reasons="low coverage; mixed clone")
        self.assertIn("QC: FAIL", t)
        self.assertIn("\n  low coverage\n  mixed clone\n", t)

    def test_a_match_says_none(self):
        t = self._text(check=dict(_CHECK, identity=100.0, differences=[]), n_designs=3)
        self.assertIn("Validation: MATCH against pA4 (the closest of 3 designs)", t)
        self.assertIn("Differences  none", t)

    def test_a_change_the_reads_back_is_not_called_a_read_error(self):
        from validation_engine.reference_support import brief
        backed = dict(_CHECK["differences"][1], plasmid_share=0.995)
        self.assertNotIn("may be a read error", brief(backed))
        self.assertIn("may be a read error", brief(_CHECK["differences"][1]))

    def test_the_html_report_gives_qc_by_step(self):
        try:
            from plasvalidate import refreport
        except ImportError:
            self.skipTest("needs the plasvalidate package")
        ctx = {"check": _CHECK, "reference_name": "pA4",
               "sample_result": {"verdict": "WARN", "qc_steps": _STEPS}}
        html = refreport._in_short(ctx, _CHECK)
        self.assertIn('class="qcsteps"', html)
        self.assertIn("<b>Consensus</b>", html)


if __name__ == "__main__":
    unittest.main()
