"""1.3.4 (#43): linearisation at a cut site on the portal.

A configuration's "Linearisation: cut site or enzyme" field (empty by default) and a sample
sheet's cut_site column (EPI2ME's, winning for its sample) turn the measure on. The run page
has a % linearised column for a run with a sample measured, and the results CSV the share and
its interval. Information only: a run without a cut site shows and downloads as before.

Run (web env, repo root):  python -m unittest tests_web.test_linearisation_portal -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import csv
import io
import json
import shutil
import tempfile
from pathlib import Path

from fastapi.testclient import TestClient

from plasvalidate import app as webapp, auth, configs, jobs, models, services
from validation_engine import linearisation as lin

from tests_web.harness import PortalTest


def _record(cut_site="EcoRI", ends=(30, 20), through=35):
    """A measured sample's record: *ends* = (reads with one end at the site, with both), so
    70 read ends by default: 35 cut molecules to 35 uncut, 50%."""
    t = lin.Tally(1000, lin.Site(500, 6, "both"))
    t.add([(100, 1, [(403, 0)])] * ends[0] + [(503, 1, [(1000, 0)])] * ends[1]
          + [(300, 1, [(400, 0)])] * through)
    res = lin.Result("barcode01", lin.parse_cut_site(cut_site), sites=[t.site], length=1000,
                     tally=t)
    return lin.record(lin.finish(res).as_row())


class ConfigurationFieldTest(PortalTest):
    def test_the_field_takes_an_enzyme_or_a_site_and_nothing_else(self):
        f = configs.FIELDS_BY_KEY["cut_site"]
        self.assertEqual((f.label, f.section, f.kind), ("Linearisation: cut site or enzyme",
                                                       "Report", "str"))
        self.assertEqual(configs.coerce(f, "BsaI"), "BsaI")
        self.assertEqual(configs.coerce(f, " ggtctc "), "ggtctc")
        self.assertIsNone(configs.coerce(f, ""))
        with self.assertRaises(ValueError) as cm:
            configs.coerce(f, "GGTC")
        self.assertTrue(str(cm.exception).startswith("Linearisation: cut site or enzyme: "))
        self.assertEqual(configs.engine_defaults()["cut_site"], "")

    def test_a_saved_configuration_runs_with_it(self):
        cfg = models.Configuration(name="ivt", settings_json=json.dumps({"cut_site": "EcoRI"}))
        self.assertEqual(configs.merge_pipeline_config(cfg, threads=1).cut_site, "EcoRI")
        self.assertEqual(configs.merge_pipeline_config(None, threads=1).cut_site, "")

    def test_the_form_shows_it_empty(self):
        run, _ = self.make_run(1)
        webapp.app.dependency_overrides[auth.current_user] = lambda: run.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        client = TestClient(webapp.app)
        self.addCleanup(client.close)
        page = client.get("/configurations/new").text
        self.assertIn("Linearisation: cut site or enzyme", page)
        self.assertIn('name="cut_site" value="" placeholder="none (e.g. BsaI or GGTCTC)"', page)


class SampleSheetTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def test_the_column_is_read_and_checked(self):
        p = self.tmp / "s.csv"
        p.write_text("barcode,alias,cut_site\nbarcode01,a,EcoRI\nbarcode02,b,\n")
        rows = services._read_sheet(p)
        self.assertEqual((rows["barcode01"]["cut_site"], rows["barcode02"]["cut_site"]),
                         ("EcoRI", ""))
        p.write_text("barcode,cut_site\nbarcode01,GGTC\n")
        with self.assertRaises(ValueError) as cm:
            services._read_sheet(p)
        self.assertIn("barcode01's cut site 'GGTC' is neither", str(cm.exception))
        p.write_text("barcode,alias\nbarcode01,a\n")
        self.assertEqual(services._read_sheet(p)["barcode01"]["cut_site"], "")

    def test_a_sample_takes_it_and_the_sheet_gives_it_back(self):
        run, (s1, s2) = self.make_run(2)
        services._apply_sheet_row(self.db, s1, {"alias": "a", "cut_site": "EcoRI"}, run.owner_id,
                                  None)
        services._apply_sheet_row(self.db, s2, {"alias": "b"}, run.owner_id, None)
        self.db.commit()
        self.assertEqual((s1.cut_site, s2.cut_site), ("EcoRI", ""))
        rows = list(csv.reader(io.StringIO(services.samplesheet_csv(run))))
        self.assertEqual(rows[0][-1], "cut_site")
        self.assertEqual([r[-1] for r in rows[1:]], ["EcoRI", ""])
        s1.cut_site = ""
        self.db.commit()
        rows = list(csv.reader(io.StringIO(services.samplesheet_csv(run))))
        self.assertEqual(rows[0], services.SHEET_COLUMNS)          # as before without one


class RunPageTest(PortalTest):
    def _client(self, run):
        webapp.app.dependency_overrides[auth.current_user] = lambda: run.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        client = TestClient(webapp.app)
        self.addCleanup(client.close)
        return client

    def _done(self, run, sample, rec):
        run.submitted = True
        sample.job.status = models.JOB_DONE
        sample.job.verdict, sample.job.length = "PASS", 1000
        sample.job.linearisation = json.dumps(rec) if rec else None
        self.db.commit()

    def test_the_column_and_the_csv_with_a_sample_measured(self):
        run, (s1, s2) = self.make_run(2)
        self._done(run, s1, _record())
        self._done(run, s2, None)
        row = webapp._job_row(s1)["linearised"]
        lo, hi = lin.wilson(35, 70)
        self.assertEqual((row["pct"], row["text"], row["sub"]),
                         (50.0, "50%", f"95% CI {lo * 100:.0f}-{hi * 100:.0f}%"))
        self.assertIn("70 read ends at the site", row["title"])
        self.assertIsNone(webapp._job_row(s2)["linearised"])
        page = self._client(run).get(f"/runs/{run.id}").text
        self.assertIn("% linearised</th>", page)
        self.assertIn(f'id="lin-{s1.id}"><span title="', page)
        self.assertIn(f'id="lin-{s2.id}"></td>', page)
        rows = list(csv.reader(io.StringIO(webapp._run_results_csv(run))))
        self.assertEqual(rows[0][-5:], webapp.LINEARISATION_COLUMNS)
        self.assertEqual(rows[1][-5:], ["EcoRI", "50.0", f"{lo * 100:.1f}", f"{hi * 100:.1f}",
                                        "measured"])
        self.assertEqual(rows[2][-5:], [""] * 5)

    def test_a_site_not_found_says_so(self):
        run, (s1,) = self.make_run(1)
        rec = lin.record(lin.measure("barcode01", "ACGT" * 300, lin.parse_cut_site("EcoRI"),
                                     design_seq="GAATTC" + "ACGT" * 300).as_row())
        self._done(run, s1, rec)
        cell = webapp._linearised(s1.job)
        self.assertEqual((cell["pct"], cell["text"]), (None, "site not found"))
        self.assertIn("The site is in the design (once) but not in the delivered sequence",
                      cell["title"])
        rows = list(csv.reader(io.StringIO(webapp._run_results_csv(run))))
        self.assertEqual(rows[1][-5:], ["EcoRI", "", "", "",
                                        "the site is not in the delivered sequence"])

    def test_no_column_and_the_same_csv_without_a_cut_site(self):
        run, (s1,) = self.make_run(1)
        self._done(run, s1, None)
        page = self._client(run).get(f"/runs/{run.id}").text
        self.assertNotIn("% linearised", page)
        self.assertEqual(next(csv.reader(io.StringIO(webapp._run_results_csv(run)))),
                         webapp.RESULTS_COLUMNS)

    def test_the_column_waits_for_a_sample_with_a_cut_site(self):
        run, (s1,) = self.make_run(1)
        s1.cut_site = "EcoRI"
        self.db.commit()
        self.assertTrue(webapp._show_linearised(run))
        s1.cut_site = ""
        s1.configuration = models.Configuration(name="ivt", owner_id=run.owner_id,
                                                settings_json=json.dumps({"cut_site": "BsaI"}))
        self.db.commit()
        self.assertTrue(webapp._show_linearised(run))


class JobResultTest(PortalTest):
    def test_the_job_keeps_the_record(self):
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        self.assertIsNone(jobs._linearisation(tmp, "barcode01"))
        (tmp / "13_support").mkdir()
        t = lin.Tally(1000, lin.Site(500, 6, "both"))
        t.add([(503, 1, [(1000, 0)])])
        lin.write(lin.path_for(tmp / "13_support", "barcode01"),
                  lin.Result("barcode01", lin.parse_cut_site("EcoRI"), sites=[t.site],
                             length=1000, tally=t))
        rec = json.loads(jobs._linearisation(tmp, "barcode01"))
        self.assertEqual((rec["cut_site"], rec["linearised"]), ("EcoRI", 1.0))


if __name__ == "__main__":
    import unittest
    unittest.main()
