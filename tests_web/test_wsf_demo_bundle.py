"""The bundled /demo report and the files it links to must agree, and be current.

The demo was baked once (2026-07-20) with no script to rebuild it, so it drifted: it still
showed the old report wording, and its sequence carried a 2 bp deletion that the later
seam-trim fix removed. scripts/build_demo_report.py now rebuilds it through the portal's
own job path. These tests check the committed bundle, not a fresh run (that needs the tools).

Run (web env, repo root):  python -m unittest tests_web.test_wsf_demo_bundle -v
"""

from __future__ import annotations

import importlib.util
import json
import unittest
from pathlib import Path

from tests_web.harness import PortalTest   # sets the temp-DB env BEFORE plasvalidate imports

from plasvalidate import app as webapp

REPO = Path(__file__).resolve().parents[1]
EXAMPLE = REPO / "plasvalidate" / "example_data"


def _baked_data() -> dict:
    html = (EXAMPLE / "demo_report.html").read_text(encoding="utf-8")
    start = html.index("render({") + len("render(")
    data, _ = json.JSONDecoder().raw_decode(html, start)
    return data


def _script():
    spec = importlib.util.spec_from_file_location(
        "build_demo_report", REPO / "scripts" / "build_demo_report.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class DemoBundleTest(PortalTest):
    def setUp(self):
        super().setUp()
        from fastapi.testclient import TestClient
        self.client = TestClient(webapp.app)
        self.data = _baked_data()

    def test_baked_report_is_finished_and_checked_against_its_design(self):
        # (1.2) the example is checked against its design with one base changed on purpose.
        # From 1.3.5 that difference is its Validation, DIFFERS, and its QC PASSes
        self.assertTrue(self.data["_done"])
        self.assertEqual(self.data["verdict"]["status"], "PASS")
        ref = self.data["reference"]
        self.assertEqual(ref["validation"]["state"], "DIFFERS")
        self.assertEqual((ref["name"], ref["n_differences"]), ("demo_design", 1))
        (d,) = self.data["verification"]["differences"]
        self.assertEqual(d["plasmid_pos"], 1667)

    def test_baked_report_uses_the_current_report_wording(self):
        self.assertIn("methods", self.data)
        details = [i[1] for i in self.data["checks"]["items"]]
        self.assertNotIn("3/3 agreement", details)
        self.assertNotIn("(fallback)", self.data["assembler"])

    def test_baked_report_is_built_from_the_current_template(self):
        # a report change (wording, the research-use line) must be followed by a rebuild
        from plasvalidate import reporting
        html = (EXAMPLE / "demo_report.html").read_text(encoding="utf-8")
        self.assertTrue(reporting.build_static(self.data) == html,
                        "rebuild: python scripts/build_demo_report.py")

    def test_baked_report_uses_the_current_methods_wording(self):
        # the methods text is baked data, not template: a wording change needs a rebuild too
        text = self.data["methods"]["text"]
        self.assertNotIn("signed-in users can", text)
        self.assertIn("The sequence was compared with the supplied reference.", text)

    def test_baked_report_says_research_use_only(self):
        html = (EXAMPLE / "demo_report.html").read_text(encoding="utf-8")
        self.assertIn("For research use only", html)

    def test_every_deliverable_link_resolves(self):
        d = self.data["deliverables"]
        files = d["files"]
        self.assertEqual(sorted(f["ext"] for f in files),
                         ["CSV", "FASTA", "FASTQ", "GBK", "HTML", "REF", "TSV"])
        for f in files + d["revcomp"]:
            self.assertTrue(f["url"].startswith("/demo/download/"), f)
            self.assertEqual(self.client.get(f["url"]).status_code, 200, f["url"])

    def test_its_validation_report_is_linked_and_served(self):
        page = self.client.get("/demo/report").text
        self.assertIn('window.PV_VALIDATION={"state": "done", "url": "/demo/validation"}', page)
        r = self.client.get("/demo/validation")
        self.assertEqual(r.status_code, 200)
        self.assertIn("missense", r.text)
        self.assertIn("demo_design", r.text)

    def test_the_downloadable_sequence_is_the_reported_one(self):
        fasta = (EXAMPLE / "demo" / "barcode01.final.fasta").read_text(encoding="utf-8")
        seq = "".join(l.strip() for l in fasta.splitlines() if not l.startswith(">"))
        self.assertEqual(len(seq), self.data["assembly"]["length"])


class DemoScriptTest(unittest.TestCase):
    def test_deliverables_point_at_the_public_routes(self):
        data = {"deliverables": {"ready": True, "files": [
            {"ext": "FASTA"}, {"ext": "GBK"}, {"ext": "HTML"}, {"ext": "CSV"}, {"ext": "VCF"}]}}
        out = _script().point_deliverables_at_demo(data)["deliverables"]["files"]
        self.assertEqual([f["url"] for f in out],
                         ["/demo/download/fasta", "/demo/download/gbk",
                          "/demo/download/map", "/demo/download/csv"])   # VCF not served: dropped

    def test_the_script_serves_the_same_files_as_the_app(self):
        names = {name for name, _ in webapp._DEMO_FILES.values()}
        script = _script()
        self.assertEqual(set(script.DEMO_FILES) | set(script.REVCOMP_FILES), names)


if __name__ == "__main__":
    unittest.main()
