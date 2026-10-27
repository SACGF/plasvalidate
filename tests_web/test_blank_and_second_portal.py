"""Blank wells and assembled second plasmids on the portal (1.2 #42).

What must hold. A blank well (the sheet's EPI2ME ``type`` column, or the configure screen's box)
reaches the pipeline as a role, is not run again at other sizes, and is not judged until every
sample of the run has finished; the run-level check then judges it against the run's typical
sample, sets its verdict, and shows what its reads match instead of a MIX. A second plasmid
assembled from the reads a sample's own plasmid leaves is kept as a download, named against the
run's delivered plasmids, and shown in the report and on the run pages, with a link that works
from a share link too.

Run:  python -m unittest tests_web.test_blank_and_second_portal -v
"""

from __future__ import annotations

import json
from pathlib import Path
from unittest import mock

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

from fastapi.testclient import TestClient
from tests_web.harness import PortalTest
from tests_web.test_crosscheck_portal import PLASMIDS, CrosscheckPortalTest, _reads_of
from tests_web.test_wsd_worker import FakePipelineTest

from plasvalidate import app as appmod
from plasvalidate import auth, jobs, models, services
from validation_engine import crosscheck as X
from validation_engine.steps import second_plasmid


class SheetAndConfigureTest(PortalTest):
    def test_the_sheet_type_column_marks_a_blank(self):
        sheet = Path(self.make_run(1)[0].raw_path).parent / "s.csv"
        sheet.parent.mkdir(parents=True, exist_ok=True)
        sheet.write_text("barcode,alias,type\nbarcode01,pA,test_sample\n"
                         "barcode02,water,no_template_control\n")
        rows = services._read_sheet(sheet)
        self.assertEqual((rows["barcode01"]["role"], rows["barcode02"]["role"]),
                         ("", models.ROLE_NEGATIVE))
        s = models.Sample(run_id=1, barcode="barcode02")
        services._apply_sheet_row(self.db, s, rows["barcode02"], 1, None)
        self.assertEqual(s.role, models.ROLE_NEGATIVE)

    def test_the_configure_screen_box(self):
        run, [s] = self.make_run(1)
        run.submitted = False
        self.db.commit()
        client = TestClient(appmod.app)
        self.addCleanup(client.close)
        appmod.app.dependency_overrides[auth.current_user] = lambda: run.owner
        self.addCleanup(appmod.app.dependency_overrides.clear)
        self.assertIn('class="rowctl"', client.get(f"/runs/{run.id}").text)
        r = client.post(f"/samples/{s.id}/set-role", data={"blank": "1"})
        self.assertEqual(r.json(), {"ok": True, "blank": True})
        self.assertEqual(self.reload(s).role, models.ROLE_NEGATIVE)
        client.post(f"/samples/{s.id}/set-role", data={})
        self.assertEqual(self.reload(s).role, "")

    def test_a_submitted_run_keeps_its_blanks(self):
        run, [s] = self.make_run(1)
        run.submitted = True
        self.db.commit()
        client = TestClient(appmod.app)
        self.addCleanup(client.close)
        appmod.app.dependency_overrides[auth.current_user] = lambda: run.owner
        self.addCleanup(appmod.app.dependency_overrides.clear)
        r = client.post(f"/samples/{s.id}/set-role", data={"blank": "1"})
        self.assertNotEqual(r.status_code, 200)
        self.assertEqual(self.reload(s).role, "")


class BlankJobTest(FakePipelineTest):
    def setUp(self):
        super().setUp()
        from validation_engine import pipeline

        def fake_blank(barcode, raw_dir, subtree, config, **kw):
            self.seen["role"] = kw.get("role")
            return pipeline.BarcodeResult(barcode=barcode, subtree=subtree, status="ok",
                                          control=True)

        p = mock.patch.object(pipeline, "run_barcode", fake_blank)
        p.start()
        self.addCleanup(p.stop)
        self.sample.role = models.ROLE_NEGATIVE
        self.db.commit()

    def test_a_blank_reaches_the_pipeline_and_waits_for_the_run(self):
        with mock.patch.object(jobs, "_candidate_sizes", lambda sub, bc: [4690, 2345]):
            self.assertEqual(self._work(), "done")
        self.assertEqual(self.seen["role"], models.ROLE_NEGATIVE)
        self.assertEqual(self.reruns, [])                  # never assembled at other sizes
        job = self.reload(self.sample).job
        self.assertEqual((job.verdict, job.verdict_reason), ("WARN", jobs.CONTROL_WAITING))

    def test_with_the_cross_check_off_it_says_it_is_not_judged(self):
        self.run.crosscheck = False
        self.db.commit()
        self._work()
        self.assertEqual(self.reload(self.sample).job.verdict_reason, jobs.CONTROL_UNCHECKED)


class BlankRunCheckTest(CrosscheckPortalTest):
    """barcode03 is a blank: 40 reads of barcode02's plasmid, or none."""

    def _blank(self, reads):
        s = self.samples[2]
        s.role = models.ROLE_NEGATIVE
        deliv = Path(s.job.deliverables_path)
        for f in deliv.glob("*.final.fasta"):
            f.unlink()
        X.write_sample(deliv / "support", s.barcode, reads, unexplained=len(reads),
                       informative=len(reads), control=True)
        s.job.verdict, s.job.verdict_reason = "WARN", jobs.CONTROL_WAITING
        self.run.submitted = True
        self.db.commit()

    def test_a_contaminated_blank_fails_and_names_the_plasmid(self):
        self._blank(_reads_of(PLASMIDS[1], 40, 7))
        self.assertTrue(jobs.run_crosscheck(self.db, self.run.id))
        s = self.reload(self.samples[2])
        want = ("negative control: 40 reads of 1 kb or more are barcode02's plasmid (pUC-GFP), "
                "equal to 20% of a typical sample's plasmid-length reads, so the blank is "
                "contaminated")
        self.assertEqual((s.job.verdict, s.job.verdict_reason), ("FAIL", want))
        xc = json.loads(s.crosscheck)
        self.assertEqual(xc["lines"], [{"text": want[:1].upper() + want[1:], "level": "control"}])
        self.assertEqual((xc["control_text"], xc["control_verdict"]), (want, "FAIL"))
        self.assertIsNone(xc["second_plasmid"])            # its reads are its verdict, not a MIX
        row = appmod._job_row(s)
        self.assertTrue(row["control"])
        self.assertEqual(row["control_text"], want)

    def test_a_clean_blank_passes(self):
        self._blank([])
        jobs.run_crosscheck(self.db, self.run.id)
        s = self.reload(self.samples[2])
        self.assertEqual((s.job.verdict, s.job.verdict_reason), ("PASS", None))
        self.assertEqual(json.loads(s.crosscheck)["control_text"],
                         "negative control: clean (0 reads of 1 kb or more, 0 of them from the "
                         "run's plasmids)")

    def test_a_renamed_sample_is_named_as_it_is_now(self):
        self._blank(_reads_of(PLASMIDS[1], 40, 7))
        jobs.run_crosscheck(self.db, self.run.id)
        s1 = self.reload(self.samples[1])
        s1.alias = "pUC-RFP"
        self.db.commit()
        row = appmod._job_row(self.reload(self.samples[2]))
        self.assertIn("barcode02's plasmid (pUC-RFP)", row["control_text"])

    def test_the_run_pages_show_the_blank(self):
        self._blank(_reads_of(PLASMIDS[1], 40, 7))
        jobs.run_crosscheck(self.db, self.run.id)
        client = TestClient(appmod.app, follow_redirects=False)
        self.addCleanup(client.close)
        appmod.app.dependency_overrides[auth.current_user] = lambda: self.run.owner
        self.addCleanup(appmod.app.dependency_overrides.clear)
        owner = client.get(f"/runs/{self.run.id}").text
        self.assertIn("Blank wells", owner)
        self.assertIn('class="ctlflag"', owner)
        self.assertNotIn(f'href="/samples/{self.samples[2].id}/download/fasta"', owner)
        orig = auth.SHARE_MAX_LOOKUPS
        auth.SHARE_MAX_LOOKUPS = 0
        self.addCleanup(lambda: setattr(auth, "SHARE_MAX_LOOKUPS", orig))
        share = client.get(f"/r/run/{self.reload(self.run).share_id}").text
        self.assertIn("Blank wells", share)
        self.assertIn('class="ctlflag"', share)


class SecondPlasmidTest(CrosscheckPortalTest):
    """barcode01's leftover reads assemble into barcode02's plasmid, one base different."""

    def setUp(self):
        super().setUp()
        s0 = self.samples[0]
        deliv = Path(s0.job.deliverables_path)
        seq = list(PLASMIDS[1])
        seq[1000] = "A" if seq[1000] != "A" else "C"
        (deliv / f"{s0.alias}{jobs.SECOND_SUFFIX}").write_text(">barcode01_2\n"
                                                              + "".join(seq) + "\n")
        res = second_plasmid.SecondResult("barcode01", status="assembled", length=len(seq),
                                          circular=True, verdict="PASS")
        second_plasmid.write_summary(deliv / "support" / second_plasmid.SUMMARY_FILENAME, [res])
        jobs.run_crosscheck(self.db, self.run.id)
        self.s0 = self.reload(s0)

    def test_it_is_named_against_the_run(self):
        xc = json.loads(self.s0.crosscheck)
        want = ("the reads this sequence leaves assemble into a 5,200 bp plasmid, barcode02 "
                "(pUC-GFP)'s plasmid with 1 base different")
        self.assertEqual(xc["second_text"], want)
        line = xc["lines"][-1]
        self.assertEqual((line["level"], line["text"]), ("second", want[:1].upper() + want[1:]))
        self.assertEqual(line["url"], f"/samples/{self.s0.id}/download/second")
        self.assertEqual(line["file"], f"{self.s0.alias}{jobs.SECOND_SUFFIX}")

    def test_it_downloads_from_the_owner_and_the_share_routes(self):
        client = TestClient(appmod.app, follow_redirects=False)
        self.addCleanup(client.close)
        orig = auth.SHARE_MAX_LOOKUPS
        auth.SHARE_MAX_LOOKUPS = 0
        self.addCleanup(lambda: setattr(auth, "SHARE_MAX_LOOKUPS", orig))
        r = client.get(f"/r/{self.s0.public_id}/download/second")
        self.assertEqual(r.status_code, 200)
        self.assertTrue(r.text.startswith(">barcode01_2"))
        appmod.app.dependency_overrides[auth.current_user] = lambda: self.run.owner
        self.addCleanup(appmod.app.dependency_overrides.clear)
        self.assertEqual(client.get(f"/samples/{self.s0.id}/download/second").status_code, 200)

    def test_the_report_links_it_and_a_shared_report_links_the_share_route(self):
        html = appmod._render_report(self.s0).body.decode()
        self.assertIn(f"/samples/{self.s0.id}/download/second", html)
        shared = appmod._render_report(self.s0, public_id=self.s0.public_id).body.decode()
        self.assertIn(f"/r/{self.s0.public_id}/download/second", shared)
        self.assertNotIn(f"/samples/{self.s0.id}/download/second", shared)
        from plasvalidate.report import generate_report as gr
        tpl = (Path(gr.__file__).parent / "report_template.html").read_text(encoding="utf-8")
        self.assertIn("PV_BUNDLE?l.file:l.url", tpl)

    def test_the_run_pages_show_it(self):
        row = appmod._job_row(self.s0)
        self.assertTrue(row["second_text"].startswith("the reads this sequence leaves"))
        self.assertEqual(row["second_url"], f"/samples/{self.s0.id}/download/second")
        share = {r["barcode"]: r for r in appmod._run_share_rows(self.s0.run)}
        self.assertEqual(share["barcode01"]["second_url"],
                         f"/r/{self.s0.public_id}/download/second")
        client = TestClient(appmod.app, follow_redirects=False)
        self.addCleanup(client.close)
        appmod.app.dependency_overrides[auth.current_user] = lambda: self.run.owner
        self.addCleanup(appmod.app.dependency_overrides.clear)
        self.assertIn("Second plasmids, assembled", client.get(f"/runs/{self.run.id}").text)

    def test_the_deliverables_keep_it_and_drop_an_earlier_one(self):
        sub = Path(self.run.raw_path).parent / "sub9"
        (sub / "16_second").mkdir(parents=True, exist_ok=True)
        (sub / "16_second" / "barcode01_2.fasta").write_text(">barcode01_2\nACGT\n")
        out = Path(self.run.raw_path).parent / "deliv9"
        out.mkdir(parents=True, exist_ok=True)
        (out / f"old{jobs.SECOND_SUFFIX}").write_text(">old\nA\n")
        jobs._keep_second(sub, self.s0, out)
        self.assertEqual(sorted(p.name for p in out.glob(f"*{jobs.SECOND_SUFFIX}")),
                         [f"{self.s0.alias}{jobs.SECOND_SUFFIX}"])


class BlankReportTest(PortalTest):
    def test_the_report_knows_a_blank_and_follows_its_run_verdict(self):
        import tempfile

        from plasvalidate import reporting
        from validation_engine.steps import control
        sub = Path(tempfile.mkdtemp())
        self.addCleanup(__import__("shutil").rmtree, sub, True)
        reads = sub / "03_trim" / "barcode05.fastq"
        reads.parent.mkdir(parents=True)
        reads.write_text("".join(f"@r{i}\n{'ACGT' * 300}\n+\n{'I' * 1200}\n" for i in range(3)))
        control.run("barcode05", reads, sub / "14_heterogeneity")
        (sub / "_timings.json").write_text("{}")             # the barcode has finished
        data = reporting.extract(sub, "barcode05", None)
        self.assertTrue(data["verdict"]["control"])
        self.assertEqual(data["verdict"]["status"], "WARN")         # not judged on its own
        self.assertIn("not judged", data["verdict"]["note"])
        from plasvalidate.report import generate_report as gr
        tpl = (Path(gr.__file__).parent / "report_template.html").read_text(encoding="utf-8")
        self.assertIn("xcv.control_verdict", tpl)
        self.assertIn("A blank well: its reads are matched", tpl)


class ReportABugTest(PortalTest):
    def test_the_guide_contact_page_and_footer_say_how(self):
        client = TestClient(appmod.app)
        self.addCleanup(client.close)
        guide = client.get("/guide").text
        self.assertIn('id="bugs"', guide)
        self.assertIn("issues/new?template=bug_report.md", guide)
        self.assertIn("SECURITY.md", guide)
        self.assertIn('href="/guide#bugs"', guide)               # the footer, on every page
        contact = client.get("/contact").text
        self.assertIn("Found a bug?", contact)
        self.assertIn("subject=Bug%20report", contact)
