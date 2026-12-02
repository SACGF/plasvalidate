"""The run's batch summary against its designs, and the report's link to the validation report.

For 4 plasmids x 12 clones the run page says how many samples are identical to their design,
how many differ and how many match no reference, and gives every sample's check as a CSV. The
report's reference summary links, quietly, to the sample's validation report (what each
difference does), or makes one in one click; never a second copy.

Run (web env, repo root):  python -m unittest tests_web.test_run_reference_summary -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import csv
import io
import json
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models, references, services

from tests_web.harness import PortalTest


def _result(name="pA", identity=100.0, n=0, snps=0, indels=0, verdict="PASS",
            status="identical", aligned=True, mode="closest", n_refs=3):
    return json.dumps({"name": name, "mode": mode, "n_references": n_refs, "status": status,
                       "aligned": aligned, "identity": identity if aligned else None,
                       "n_differences": n if aligned else None, "snps": snps, "indels": indels,
                       "likely_artifacts": 0, "ref_len": 5000, "plasmid_len": 5000 + indels,
                       "insert": False, "verdict": verdict, "runner_up": None})


class _Run(PortalTest):
    def setUp(self):
        super().setUp()
        self.run_, self.samples = self.make_run(4, job_status=models.JOB_DONE)
        rs = references.create_set(self.db, self.run_.owner_id, "designs", None,
                                   ">pA\nACGT\n>pB\nTTGA\n")
        self.run_.ref_set_id = rs.id
        s1, s2, s3, s4 = self.samples
        s1.job.reference_result = _result()
        s1.job.verdict = "PASS"
        s2.job.reference_result = _result("pB", 99.98, 1, snps=1, verdict="FAIL")
        s3.job.reference_result = _result("pA", status="no_alignment", aligned=False,
                                          verdict="FAIL")
        s4.job.status = models.JOB_RUNNING
        s2.alias = "=HYPERLINK(1)"
        self.db.commit()
        owner = self.db.get(models.User, self.run_.owner_id)
        webapp.app.dependency_overrides[auth.current_user] = lambda: owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)


class BatchSummaryTest(_Run):
    def test_the_tally(self):
        t = services.reference_tally(self.run_)
        self.assertEqual({k: v for k, v in t.items() if v},
                         {"match": 1, "differs": 1, "no_match": 1, "waiting": 1})
        self.assertEqual(webapp._ref_tally_text(t),
                         '<span class="ok">1 matches its design</span> · <span class="info">1 '
                         'differs</span> · <span class="bad">1 no match</span> · 1 to come')

    def test_the_csv(self):
        rows = list(csv.reader(io.StringIO(services.reference_summary_csv(self.run_))))
        self.assertEqual(rows[0], services.REFERENCE_SUMMARY_COLUMNS)
        by_bc = {r[0]: r for r in rows[1:]}
        self.assertEqual(by_bc["barcode01"][2:8], ["pA", "closest of 3", "100.000", "0", "0", "0"])
        self.assertEqual(by_bc["barcode02"][1], "'=HYPERLINK(1)")     # never a formula
        self.assertEqual(by_bc["barcode02"][14:], ["FAIL", "", "DIFFERS: 1 difference from pB"])
        self.assertEqual(by_bc["barcode01"][16], "MATCH: matches pA")
        self.assertEqual(by_bc["barcode03"][4:6], ["", ""])          # didn't align: no identity
        self.assertEqual(by_bc["barcode04"][2], "")                  # still running

    def test_the_run_page_and_its_csv_route(self):
        self.run_.submitted = True
        self.db.commit()
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn("<b>Validation:</b>", page)
        self.assertIn("1 no match", page)
        self.assertIn(">Validation</th>", page)
        self.assertIn(">QC</th>", page)
        self.assertIn('<button type="button" class="pl vpill info" data-rank="1"', page)
        self.assertIn(">pB<", page)
        self.assertIn("1 difference", page)
        r = self.client.get(f"/runs/{self.run_.id}/reference-summary.csv")
        self.assertEqual(r.status_code, 200)
        self.assertIn("text/csv", r.headers["content-type"])
        r = self.client.get(f"/r/run/{self.run_.share_id}/reference-summary.csv")
        self.assertEqual(r.status_code, 200)

    def test_the_console_poll_carries_it(self):
        rows = {r["barcode"]: r for r in self.client.get("/api/jobs").json()["rows"]}
        self.assertEqual(rows["barcode02"]["ref"]["n_differences"], 1)
        self.assertEqual(rows["barcode02"]["ref_mode"], "closest")


class DifferencesInWordsTest(_Run):
    """Each sample's differences on the run page, to pick a clone without opening its report,
    and the keys Group alike sorts by."""

    def setUp(self):
        super().setUp()
        s1, s2, s3, _ = self.samples
        words = ["MYB nonsense Tyr10*", "+A at 4,175 in a run of 25 A"]
        s2.job.reference_result = json.dumps({**json.loads(s2.job.reference_result),
                                              "n_differences": 2, "differences": words,
                                              "difference_key": "1093:SNP:T>G;4174:INS:>A"})
        self.run_.submitted = True
        self.db.commit()

    def test_the_most_serious_shows_and_the_rest_on_hover(self):
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn(">MYB nonsense Tyr10*</span>", page)
        self.assertIn(">+1 more</span>", page)
        self.assertIn('title="MYB nonsense Tyr10*\n+A at 4,175 in a run of 25 A"', page)

    def test_the_kinds_show_beside_the_identity(self):
        s2 = self.samples[1]
        s2.job.reference_result = json.dumps({**json.loads(s2.job.reference_result),
                                              "snps": 1, "insertions": 1, "deletions": 0})
        self.db.commit()
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn('">1 ins · 1 sub · 0 del</span> · <span class="mut yes dwords"', page)
        rows = {r["barcode"]: r for r in self.client.get("/api/jobs").json()["rows"]}
        self.assertEqual((rows["barcode02"]["ref"]["insertions"],
                          rows["barcode02"]["ref"]["deletions"]), (1, 0))

    def test_the_kinds_need_differences_and_a_split(self):
        base = json.loads(_result("pB", 99.98, 2, snps=1, indels=1, verdict="FAIL"))
        self.assertIsNone(webapp._edit_counts(base))                     # stored before the split
        self.assertEqual(webapp._edit_counts({**base, "insertions": 0, "deletions": 1}),
                         "0 ins · 1 sub · 1 del")
        self.assertIsNone(webapp._edit_counts(json.loads(_result())))     # no differences
        self.assertIsNone(webapp._edit_counts({**base, "aligned": False}))

    def test_a_check_from_before_says_how_many(self):
        rr = json.loads(_result("pB", 99.98, 3, verdict="FAIL"))
        self.assertEqual(str(webapp._diff_brief(rr)), '<span class="mut yes">3 differences</span>')
        self.assertEqual(webapp._diff_key(rr), "?")

    def test_the_rows_carry_their_group_keys(self):
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn('data-ref="pA" data-dkey=""', page)                       # matches pA
        self.assertIn('data-ref="pB" data-dkey="1093:SNP:T&gt;G;4174:INS:&gt;A"', page)
        self.assertIn('data-ref="pA" data-dkey="?"', page)                      # didn't align
        self.assertIn('class="groupbtn"', page)

    def test_the_poll_carries_the_words(self):
        rows = {r["barcode"]: r for r in self.client.get("/api/jobs").json()["rows"]}
        self.assertEqual(rows["barcode02"]["ref"]["differences"][0], "MYB nonsense Tyr10*")

    def test_both_csvs_carry_the_words(self):
        """#35: the words in a column, so a 96-sample run can be filtered in a spreadsheet."""
        for url, col in ((f"/runs/{self.run_.id}/reference-summary.csv", "what_differs"),
                         (f"/runs/{self.run_.id}/results.csv", "what_differs")):
            rows = list(csv.DictReader(io.StringIO(self.client.get(url).text)))
            by_bc = {r["barcode"]: r for r in rows}
            self.assertEqual(by_bc["barcode02"][col],
                             "MYB nonsense Tyr10*; +A at 4,175 in a run of 25 A")
            self.assertEqual(by_bc["barcode01"][col], "")

    def test_the_words_are_never_a_formula(self):
        s2 = self.samples[1]
        s2.job.reference_result = json.dumps({**json.loads(s2.job.reference_result),
                                              "differences": ["-3 bp at 1,200"]})
        self.db.commit()
        rows = list(csv.DictReader(io.StringIO(services.reference_summary_csv(self.run_))))
        self.assertEqual(rows[1]["what_differs"], "'-3 bp at 1,200")

    def test_the_deliverables_keep_two_in_the_row(self):
        page = self.client.get(f"/runs/{self.run_.id}").text
        s = self.samples[0]
        row = page[page.index(f'id="deliv-{s.id}"'):]
        row = row[:row.index("</td>")]
        before_menu = row[:row.index('<details class="dlmore">')]
        for word in ("Report", "FASTA"):
            self.assertIn(f">{word}</a>", before_menu)
        menu = row[row.index('<span class="dlmenu">'):]
        for word in ("GenBank (GBK)", "Export (zip)", "Validate against a design", "Copy link"):
            self.assertIn(f">{word}</a>", menu)
        self.assertNotIn("rk-clock", row)          # the results' time left is the run's
        self.assertIn(f'id="rclock-{self.run_.id}"', page)
        self.assertIn(f'id="rinclk-{self.run_.id}"', page)  # and the raw reads', once too
        self.assertNotIn('id="inpclk-', page)


class ValidationLinkTest(_Run):
    def test_a_finished_sample_offers_one(self):
        s1 = self.samples[0]
        self.assertEqual(webapp._validation_info(s1, None),
                         {"state": "none",
                          "make_url": f"/samples/{s1.id}/validate-run-reference"})

    def test_a_signed_in_runs_share_link_offers_none(self):
        self.assertIsNone(webapp._validation_info(self.samples[0], "token"))

    def test_none_while_running_and_a_compare_link_for_a_sample_set_to_none(self):
        s1, s4 = self.samples[0], self.samples[3]
        self.assertIsNone(webapp._validation_info(s4, None))
        s1.reference_mode = models.REF_NONE          # (1.2: test_no_reference_report)
        self.assertEqual(webapp._validation_info(s1, None),
                         {"state": "compare", "url": f"/samples/{s1.id}/validate"})

    def test_one_click_makes_it_then_links_to_it(self):
        s1 = self.samples[0]
        made = models.RefValidation(sample_id=s1.id, set_id=self.run_.ref_set_id,
                                    reference_id=self.run_.ref_set.references[0].id,
                                    status=models.JOB_QUEUED)

        def start(db, sample_id, set_id, **kw):
            db.add(made)
            db.commit()
            return made
        with mock.patch.object(references, "start_set_validation", side_effect=start) as st, \
                mock.patch.object(references, "assembly_path", return_value="x"):
            r = self.client.post(f"/samples/{s1.id}/validate-run-reference")
            self.assertEqual(r.status_code, 303)
            self.assertEqual(r.headers["location"],
                             f"/samples/{s1.id}/reference-validation/{made.id}/report")
            # a second click goes to the same one
            r = self.client.post(f"/samples/{s1.id}/validate-run-reference")
        self.assertEqual(st.call_count, 1)
        self.db.expire_all()
        self.assertEqual(webapp._validation_info(s1, None)["state"], "running")

    def test_a_chosen_design_is_validated_alone(self):
        s1 = self.samples[0]
        s1.reference_mode, s1.reference_id = "chosen", self.run_.ref_set.references[1].id
        self.db.commit()
        with mock.patch.object(references, "start_reference_validation") as st, \
                mock.patch.object(references, "assembly_path", return_value="x"):
            st.return_value = models.RefValidation(id=99)
            self.client.post(f"/samples/{s1.id}/validate-run-reference")
        self.assertEqual(st.call_args.args[2], self.run_.ref_set.references[1].id)

    def test_the_served_report_carries_the_link(self):
        from plasvalidate import reporting
        html = reporting.with_validation("<html><head></head><body></body></html>",
                                         {"state": "none", "make_url": "/x"})
        self.assertIn('window.PV_VALIDATION={"state": "none", "make_url": "/x"}', html)
        self.assertEqual(reporting.with_validation("<p>", None), "<p>")


class NoLoginValidationTest(_Run):
    def setUp(self):
        super().setUp()
        su = webapp._sample_user(self.db)
        self.run_.owner_id = su.id
        self.db.commit()

    def test_the_share_link_offers_one_through_the_no_login_route(self):
        s1 = self.samples[0]
        self.assertEqual(webapp._validation_info(s1, s1.public_id)["make_url"],
                         f"/demo/validate/{s1.public_id}")

    def test_the_run_share_page_shows_the_reference_column(self):
        page = self.client.get(f"/r/run/{self.run_.share_id}").text
        self.assertIn("<b>Validation:</b>", page)
        self.assertIn(">Validation</th>", page)
        rows = {r["barcode"]: r for r in webapp._run_share_rows(self.run_)}
        self.assertEqual(rows["barcode02"]["ref"]["name"], "pB")
        self.assertEqual(rows["barcode02"]["validation"]["state"], "DIFFERS")
        self.assertIsNone(rows["barcode01"]["validation_url"])
        done = models.RefValidation(sample_id=self.samples[0].id, set_id=self.run_.ref_set_id,
                                    reference_id=self.run_.ref_set.references[0].id,
                                    status=models.JOB_DONE)
        self.db.add(done)
        self.db.commit()
        rows = {r["barcode"]: r for r in webapp._run_share_rows(self.run_)}
        self.assertEqual(rows["barcode01"]["validation_url"],
                         f"/r/{self.samples[0].public_id}/reference-validation/{done.id}")

    def test_one_click_from_a_no_login_report(self):
        s1 = self.samples[0]
        made = models.RefValidation(sample_id=s1.id, set_id=self.run_.ref_set_id,
                                    reference_id=self.run_.ref_set.references[0].id,
                                    status=models.JOB_QUEUED)

        def start(db, sample_id, set_id, **kw):
            self.assertTrue(kw["low_priority"])
            db.add(made)
            db.commit()
            return made
        with mock.patch.object(references, "start_set_validation", side_effect=start), \
                mock.patch.object(references, "assembly_path", return_value="x"):
            r = self.client.post(f"/demo/validate/{s1.public_id}")
        self.assertEqual(r.status_code, 303)
        self.assertEqual(r.headers["location"],
                         f"/r/{s1.public_id}/reference-validation/{made.id}")


if __name__ == "__main__":
    import unittest
    unittest.main()


class ReverseComplementDownloadTest(_Run):
    """The deliverables turned round as they download (free SnapGene can't flip them)."""

    def setUp(self):
        super().setUp()
        from plasvalidate.config import settings
        s = self.samples[0]
        self.deliv = (settings.user_deliverables_dir(self.run_.owner_id)
                      / f"run{self.run_.id}" / s.barcode)
        self.deliv.mkdir(parents=True, exist_ok=True)
        s.job.deliverables_path = str(self.deliv)
        self.db.commit()
        (self.deliv / "s1.final.fasta").write_text(">s1\nAACCGGTTTA\n")
        (self.deliv / "s1.annotations.csv").write_text(
            "sseqid,start location,end location,strand,Feature\nx,0,4,1,X\n")

    def test_the_fasta_and_table_turned_round(self):
        s = self.samples[0]
        r = self.client.get(f"/samples/{s.id}/download/fasta_rc")
        self.assertEqual(r.status_code, 200)
        self.assertEqual(r.text, ">s1 reverse complement\nTAAACCGGTT\n")
        self.assertIn("s1.final.revcomp.fasta", r.headers["content-disposition"])
        r = self.client.get(f"/samples/{s.id}/download/csv_rc")
        self.assertEqual(r.text.splitlines()[1], "x,6,10,-1,X")
        # and through the report's own share link
        r = self.client.get(f"/r/{s.public_id}/download/fasta_rc")
        self.assertEqual(r.status_code, 200)

    def test_a_missing_file_is_a_404(self):
        r = self.client.get(f"/samples/{self.samples[0].id}/download/gbk_rc")
        self.assertEqual(r.status_code, 404)

    def test_the_run_page_gives_the_length_alone(self):
        # the sizes a long run's reads allow are the homopolymer check's, not the size column's
        s = self.samples[0]
        s.job.length, s.job.length_range = 6512, "6509-6515"
        self.run_.submitted = True
        self.db.commit()
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn("6,512 bp", page)
        self.assertNotIn("±3", page)
        self.assertNotIn("lrange", page)
        rows = list(csv.reader(io.StringIO(services.reference_summary_csv(self.run_))))
        self.assertEqual(rows[1][rows[0].index("plasmid_bp_range")], "6509-6515")
