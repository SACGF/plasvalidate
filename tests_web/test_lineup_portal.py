"""Line-ups on the run page (lineups.py): a run's inserts with no insert reference, or its
plasmids with no design, side by side where they differ; worked out when opened, kept, and
its FASTA and TSV downloadable; only for those who may see the run.

Run (web env, repo root):  python -m unittest tests_web.test_lineup_portal -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import datetime as dt
import json
import random
import shutil
import unittest
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, lineups, models
from plasvalidate.config import settings
from validation_engine import lineup as engine
from validation_engine.confirm import revcomp

from tests_web.harness import PortalTest
from tests._support import has_module

F, R = "CAGGAAACAGCTATGAC", "TGTAAAACGACGGCCAGT"


def _rnd(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _sub(s, i):
    return s[:i] + ("G" if s[i] != "G" else "C") + s[i + 1:]


@unittest.skipUnless(has_module("mappy") and has_module("pyabpoa"), "needs mappy and pyabpoa")
class LineupPortalTest(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        self.run_, self.samples = self.make_run(4)
        self.run_.submitted = True
        self.owner = self.db.get(models.User, self.run_.owner_id)
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        self.insert = F + _rnd(900, 1) + revcomp(R)
        self.backbone = _rnd(3000, 2)
        variants = [self.insert, _sub(self.insert, 400), self.insert, None]
        for s, ins in zip(self.samples, variants):
            self._finish(s, ins)
        self.db.commit()

    def _finish(self, s, ins):
        d = settings.user_deliverables_dir(self.run_.owner_id) / f"run{self.run_.id}" / s.barcode
        d.mkdir(parents=True)
        plasmid = self.backbone[:1000] + (ins or "") + self.backbone[1000:]
        (d / f"{s.alias}.final.fasta").write_text(f">{s.alias}\n{plasmid}\n")
        head = "barcode\talias\tprimers\tstatus\tcandidate\tstart\tend\tlength\tstrand\tinsert_reference\n"
        if ins:
            (d / f"{s.alias}.insert.fasta").write_text(
                f">{s.alias} primers=m13 1001-{1000 + len(ins)} strand=+ length={len(ins)}\n{ins}\n")
            row = f"{s.barcode}\t{s.alias}\tm13\tfound\t1\t1001\t{1000 + len(ins)}\t{len(ins)}\t+\t\n"
        else:
            row = f"{s.barcode}\t{s.alias}\tm13\tnot_found\t\t\t\t\t\t\n"
        (d / "inserts.tsv").write_text(head + row)
        s.job.status, s.job.deliverables_path = models.JOB_DONE, str(d)
        s.job.verdict, s.job.length = "PASS", len(plasmid)
        s.job.finished_at = dt.datetime(2026, 11, 4, tzinfo=dt.timezone.utc)

    def test_the_run_page_offers_them(self):
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn(f'href="/runs/{self.run_.id}/lineup?kind=insert&amp;set=m13"', page)
        self.assertIn("Inserts (m13)", page)
        self.assertIn("Plasmids without a design", page)

    def test_the_insert_page(self):
        r = self.client.get(f"/runs/{self.run_.id}/lineup?kind=insert&set=m13")
        self.assertEqual(r.status_code, 200)
        self.assertIn("Line-up: inserts (m13)", r.text)
        self.assertIn("401 · " + self.insert[400] + " in 2 of 3; " + _sub(self.insert, 400)[400]
                      + " in s2", r.text)
        # the carrier's chip opens its report at the base on its own plasmid
        self.assertIn(f'href="/samples/{self.samples[1].id}/report#pos=1401"', r.text)
        self.assertIn("isn't a QC verdict", r.text)

    def test_kept_and_reused_until_a_member_changes(self):
        url = f"/runs/{self.run_.id}/lineup?kind=insert&set=m13"
        self.client.get(url)
        with mock.patch.object(engine, "line_up_all", side_effect=AssertionError("recomputed")):
            self.assertEqual(self.client.get(url).status_code, 200)
        self.samples[0].job.finished_at = dt.datetime(2026, 11, 5, tzinfo=dt.timezone.utc)
        self.db.commit()
        with mock.patch.object(engine, "line_up_all", wraps=engine.line_up_all) as again:
            self.client.get(url)
        again.assert_called_once()

    def test_downloads(self):
        fa = self.client.get(f"/runs/{self.run_.id}/lineup.fasta?kind=insert&set=m13&group=1")
        self.assertEqual(fa.status_code, 200)
        names = [x for x in fa.text.splitlines() if x.startswith(">")]
        self.assertEqual(names, [">s1", ">s2", ">s3", ">consensus"])
        rows = [x for x in fa.text.split(">")[1:]]
        self.assertEqual(len({len(x.split("\n", 1)[1].replace("\n", "")) for x in rows}), 1)
        t = self.client.get(f"/runs/{self.run_.id}/lineup.tsv?kind=insert&set=m13")
        self.assertEqual(t.text.splitlines()[0].split("\t"), list(engine.TABLE_COLUMNS))
        self.assertEqual(t.text.splitlines()[1].split("\t")[4:], [
            "401", self.insert[400], _sub(self.insert, 400)[400], "s2", "3"])
        self.assertEqual(self.client.get(
            f"/runs/{self.run_.id}/lineup.fasta?kind=insert&set=m13&group=2").status_code, 404)

    def test_plasmids_without_a_design(self):
        r = self.client.get(f"/runs/{self.run_.id}/lineup?kind=plasmid")
        self.assertEqual(r.status_code, 200)
        self.assertIn("Line-up: plasmids without a design", r.text)
        # s4 has no insert at all: 927 bases fewer, more than 2%, so not in the family
        m = lineups.lineup(self.run_, "plasmid", "", lambda s: s.job.deliverables_path)
        self.assertEqual([x["name"] for x in m["groups"][0]["members"]], ["s1", "s2", "s3"])
        # a plasmid checked against a design is the clones-of-one-design page's, not this
        self.samples[1].job.reference_result = json.dumps({"name": "pA", "aligned": True})
        self.db.commit()
        m = lineups.lineup(self.run_, "plasmid", "", lambda s: s.job.deliverables_path)
        self.assertEqual([x["name"] for x in m["groups"][0]["members"]], ["s1", "s3"])

    def test_nothing_to_line_up_says_so(self):
        for s in self.samples[1:]:
            s.job.status = models.JOB_ERROR
        self.db.commit()
        r = self.client.get(f"/runs/{self.run_.id}/lineup?kind=insert&set=m13")
        self.assertEqual(r.status_code, 200)
        self.assertIn("nothing to line up", r.text)

    def test_only_for_those_who_may_see_the_run(self):
        stranger = models.User(email="stranger@t.test", password_hash="x")
        self.db.add(stranger)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: stranger
        for url in (f"/runs/{self.run_.id}/lineup?kind=insert&set=m13",
                    f"/runs/{self.run_.id}/lineup.fasta?kind=insert&set=m13",
                    f"/runs/{self.run_.id}/lineup.tsv?kind=plasmid",
                    f"/runs/{self.run_.id}/inserts.tsv"):
            self.assertEqual(self.client.get(url).status_code, 404, url)
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.assertEqual(self.client.get(f"/runs/{self.run_.id}/lineup?kind=bogus").status_code,
                         404)


if __name__ == "__main__":
    unittest.main()
