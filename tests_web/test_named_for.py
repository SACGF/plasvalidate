"""A sample named for one design but closest to another is said so, and a finished sample can
be validated against one chosen design.

In closest mode the alias was never consulted, so a mislabelled tube read "identical to pB"
with no hint that it was meant to be pA. Now the design the alias names (as a whole word) is
recorded when it isn't the closest, the reference check warns "named for pA, but closest to
pB", the run's tally counts it as differing, and every page and the summary CSV say "named for
pA". And Validate offered only whole sets: it now lists each design too.

Run (web env, repo root):  python -m unittest tests_web.test_named_for -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import json
import random
import tempfile
from pathlib import Path
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models, references, services
from validation_engine import reference_match
from validation_engine.reference_validation import run_summary

from tests_web.harness import PortalTest

PKG = Path(webapp.__file__).parent


class IntendedNameTest(PortalTest):
    def test_the_design_the_alias_names(self):
        f = reference_match.intended_name
        names = ["pA", "pB", "pET28", "pET28-GFP"]
        self.assertEqual(f("pA-3", names), "pA")
        self.assertEqual(f("clone 7 of PB", names), "pB")              # any case
        self.assertIsNone(f("pA12", names))                           # not a whole word
        self.assertEqual(f("pET28-GFP_c2", names), "pET28-GFP")      # the longest
        self.assertIsNone(f("barcode07", names, "barcode07"))         # the default alias
        self.assertIsNone(f("pA+pB", names))                          # two, equally long
        self.assertIsNone(f("", names))


class ResolveTest(PortalTest):
    def setUp(self):
        super().setUp()
        rng = random.Random(7)
        self.pB = "".join(rng.choice("ACGT") for _ in range(3000))
        pa = list(self.pB)
        for i in range(100, 3000, 140):                 # pA: 20 substitutions away
            pa[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[pa[i]]
        self.pA = "".join(pa)
        self.tmp = Path(tempfile.mkdtemp(prefix="pv-test-"))
        self.refs = self.tmp / "designs.fasta"
        self.refs.write_text(f">pA\n{self.pA}\n>pB\n{self.pB}\n")

    def match(self, alias):
        out = self.tmp / f"out-{alias}"
        reference_match.resolve(self.refs, "barcode01", self.pB, out, mode="closest",
                                alias=alias)
        return reference_match.read_match(out, "barcode01")

    def test_named_for_another_design_is_recorded(self):
        m = self.match("pA-clone3")
        self.assertEqual((m["chosen"], m["intended"]), ("pB", "pA"))
        self.assertEqual(m["intended_differences"], 21)

    def test_nothing_when_the_name_and_the_closest_agree(self):
        self.assertNotIn("intended", self.match("pB-clone3"))
        self.assertNotIn("intended", self.match("my clone"))

    def test_the_summary_warns(self):
        run = self.tmp / "run"
        (run / "10a_reference").mkdir(parents=True)
        (run / "10a_reference" / "barcode01.match.json").write_text(json.dumps({
            "barcode": "barcode01", "mode": "closest", "chosen": "pB", "n_references": 2,
            "length": 3000, "insert": False, "intended": "pA", "intended_differences": 2000,
            "candidates": []}))
        s = run_summary(run, "barcode01")
        self.assertEqual((s["intended"], s["intended_differences"]), ("pA", 2000))
        self.assertIn("named for pA, but closest to pB", s["warnings"])
        self.assertNotEqual(s["verdict"], "PASS")


class PortalTest_(PortalTest):
    def setUp(self):
        super().setUp()
        self.run_, (self.s,) = self.make_run(1, job_status=models.JOB_DONE)
        rs = references.create_set(self.db, self.run_.owner_id, "designs", None,
                                   ">pA\nACGT\n>pB\nTTGA\n")
        self.rs = rs
        self.run_.ref_set_id, self.run_.submitted = rs.id, True
        self.s.job.verdict = "PASS"
        self.s.job.reference_result = json.dumps({
            "name": "pB", "mode": "closest", "n_references": 2, "status": "identical",
            "aligned": True, "identity": 100.0, "n_differences": 0, "snps": 0, "indels": 0,
            "likely_artifacts": 0, "ref_len": 4, "plasmid_len": 4, "insert": False,
            "verdict": "WARN", "intended": "pA", "intended_differences": 4, "runner_up": None})
        self.db.commit()
        self.owner = self.db.get(models.User, self.run_.owner_id)
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def test_counted_as_no_match_and_said_everywhere(self):
        # 1.3.5: a swapped tube can match the wrong design base for base, so it is NO MATCH
        self.assertEqual(services.reference_class(json.loads(self.s.job.reference_result),
                                                  self.s.job), "no_match")
        self.assertIn("NO MATCH", self.client.get(f"/runs/{self.run_.id}").text)
        self.assertIn("closest of 2; named for pA", services.reference_summary_csv(self.run_))
        self.assertIn("named for pA", self.client.get(f"/runs/{self.run_.id}").text)
        js = (PKG / "static" / "console.js").read_text(encoding="utf-8")
        self.assertIn("named for ' + escAttr(rr.intended)", js)
        share = (PKG / "templates" / "run_share.html").read_text(encoding="utf-8")
        self.assertIn("'named for ' + rr.intended", share)
        report = (PKG / "report" / "src" / "report.js").read_text(encoding="utf-8")
        self.assertIn("Named for '+esc(R.intended)+'; closest is '+esc(R.name)", report)

    def test_validate_against_one_chosen_design(self):
        page = self.client.get(f"/samples/{self.s.id}/validate").text
        pa = next(r for r in self.rs.references if r.name == "pA")
        self.assertIn(f'<option value="{pa.id}">pA', page)
        with mock.patch.object(references, "start_reference_validation") as st:
            r = self.client.post(f"/samples/{self.s.id}/validate",
                                 data={"reference_id": str(pa.id)})
        self.assertEqual(r.status_code, 302)
        self.assertEqual(st.call_args.args[1:], (self.s.id, pa.id))

    def test_another_users_design_is_refused(self):
        _run, _ = self.make_run(1)
        theirs = references.create_set(self.db, _run.owner_id, "theirs", None, ">pX\nACGT\n")
        r = self.client.post(f"/samples/{self.s.id}/validate",
                             data={"reference_id": str(theirs.references[0].id)})
        self.assertEqual(r.status_code, 400)
        self.assertIn("Design not found", r.text)
        r = self.client.post(f"/samples/{self.s.id}/validate", data={})
        self.assertIn("Pick a reference set, or one design", r.text)


if __name__ == "__main__":
    import unittest
    unittest.main()
