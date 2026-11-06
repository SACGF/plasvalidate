"""The report's Insert section (--primers) and its Details section (the dot plot): the data
generate_report builds, and what the report's own script draws from it in a headless browser
(skipped when no Chrome or Chromium is installed; set PV_CHROME to one).

Run:  python -m unittest tests.test_report_details -v
"""

from __future__ import annotations

import html as _html
import json
import random
import subprocess
import unittest

from plasvalidate import reporting

from tests._support import requires_numpy, temp_dir
from tests.test_report_js import _PROBE, _chrome, _demo

from validation_engine.confirm import revcomp

F, R = "CAGGAAACAGCTATGAC", "TGTAAAACGACGGCCAGT"


def _rnd(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _inserts(L: int) -> dict:
    return {"max_mismatches": 2, "sets": [
        {"name": "m13", "status": "found", "site": None, "reference": {
            "name": "pIns", "span": [L - 299, 1200], "differences": 0},
         "candidates": [{"start": L - 299, "end": 1200, "length": 1500, "strand": "-",
                         "mm5": 0, "mm3": 1, "crosses_origin": True}]},
        {"name": "T7", "status": "not_found", "site": None, "reference": None,
         "candidates": []},
        {"name": "SP6", "status": "only_5_primer", "reference": None, "candidates": [],
         "site": {"start": 761, "end": 777, "strand": "+"}}]}


def _seq(data: dict) -> str:
    s = data["support"]["seq"]
    return s if isinstance(s, str) else "".join(s)


@unittest.skipUnless(_chrome(), "no Chrome or Chromium to run the report's script")
@requires_numpy
class ReportDetailsScriptTest(unittest.TestCase):
    def _run(self, data, probe_js, width=1280):
        html = reporting.build_static(data).replace("</body>", (_PROBE % probe_js) + "</body>")
        tmp = temp_dir(self)
        (tmp / "r.html").write_text(html, encoding="utf-8")
        dom = subprocess.run(
            [_chrome(), "--headless", "--no-sandbox", "--disable-gpu",
             f"--window-size={width},900", "--virtual-time-budget=4000", "--dump-dom",
             (tmp / "r.html").as_uri()], capture_output=True, text=True, timeout=120).stdout
        marker = 'data-probe="'
        self.assertIn(marker, dom, "the probe never ran")
        out = json.loads(_html.unescape(dom.split(marker, 1)[1].split('"', 1)[0]))
        self.assertNotIn("error", out, out.get("error"))
        return out

    def test_the_insert_section(self):
        data = _demo()
        L = len(_seq(data))
        data["inserts"] = _inserts(L)
        out = self._run(data, """
          var sec=[].filter.call(document.querySelectorAll('section'),function(s){return s.querySelector('h2').textContent==='Insert';})[0];
          out.rows=[].map.call(sec.querySelectorAll('.row'),function(r){return r.querySelector('.k').textContent+': '+r.querySelector('.v').textContent;});
          out.say=[].map.call(sec.querySelectorAll('.inssay'),function(p){return p.textContent;});
          out.rects=sec.querySelectorAll('.alstrip .al-cov').length;
          out.aria=sec.querySelector('.alstrip').getAttribute('aria-label');
          sec.querySelector('.row .golink').click();out.hl=window.__sv.hl;""")
        rows = out["rows"]
        self.assertEqual(rows[0], "Primers: m13 (up to 2 mismatches in each)")
        self.assertEqual(rows[1], f"Where: bases {L - 299:,} to 1,200 of {L:,}, across base 1")
        self.assertEqual(rows[2], "Length: 1,500 bp, primers included")
        self.assertEqual(rows[3], "Strand: on the other strand (written 5′ primer first)")
        self.assertEqual(rows[4], "Mismatches: 1 in the 3′ primer")
        self.assertEqual(rows[5], "Insert reference: pIns · covers the same bases, no differences")
        self.assertEqual(out["say"], [
            "Neither primer of T7 was found on either strand, with up to 2 mismatches.",
            "Only the 5′ primer was found (bases 761 to 777)."])
        self.assertEqual(out["rects"], 2, "an insert across base 1 is drawn in two pieces")
        self.assertIn(f"the insert from base {L - 299:,} to 1,200", out["aria"])
        self.assertEqual(out["hl"], [L - 300, L], "Where moves the read support to the insert")

    def test_no_insert_section_without_primers(self):
        out = self._run(_demo(), """
          out.titles=[].map.call(document.querySelectorAll('.sec-h h2'),function(h){return h.textContent;});""")
        self.assertNotIn("Insert", out["titles"])

    def test_the_dot_plot_fold(self):
        from validation_engine import dotplot
        data = _demo()
        data["dotplot"] = dotplot.for_report(_seq(data))
        probe = """
          var d=document.getElementById('dotplot');out.open=d.open;
          out.titles=[].map.call(document.querySelectorAll('.sec-h h2'),function(h){return h.textContent;});
          d.open=true;var s=d.querySelector('svg');out.w=s?s.getBoundingClientRect().width:null;
          out.aria=s?s.getAttribute('aria-label'):null;
          out.summary=d.querySelector('summary').textContent;
          out.lines=d.querySelectorAll('svg line.dp-dir,svg line.dp-inv').length;
          out.items=[].map.call(d.querySelectorAll('.dplist li'),function(l){return l.textContent;});"""
        closed = self._run(data, probe)
        self.assertFalse(closed["open"], "a plain plasmid's fold stays closed")
        t = closed["titles"]
        self.assertEqual(t[t.index("Details") + 1:], ["Deliverables"])
        self.assertEqual(closed["summary"], "Dot plot: the sequence against itself")
        # with an array (and an inverted repeat): open by itself, and saying why
        seq = _seq(data)
        unit, ir = seq[3000:3150], seq[600:900]
        seq2 = seq[:2000] + unit * 8 + seq[2000:2500] + revcomp(ir) + seq[2500:]
        data["dotplot"] = dotplot.for_report(
            seq2, [{"start": 2001, "end": 3200, "period": 150, "copies": 8.0}])
        opened = self._run(data, probe, width=390)
        self.assertTrue(opened["open"])
        self.assertIn("open: the sequence holds a repeat array at bases 2,001 to 3,200, 8 copies "
                      "of about 150 bp", opened["summary"])
        self.assertLessEqual(opened["w"], 360)
        self.assertGreater(opened["w"], 200)
        self.assertRegex(opened["aria"], r"^Dot plot of the [\d,]+ bp sequence against itself: "
                                         r"\d+ direct repeats, 1 inverted repeat, 1 repeat array")
        self.assertGreater(opened["lines"], 10)
        self.assertTrue(any(i.startswith("Inverted repeat, 300 bp: bases 601 to 900")
                            for i in opened["items"]), opened["items"])

    def test_a_sequence_too_repetitive_to_draw_says_so(self):
        data = _demo()
        data["dotplot"] = {"ready": False, "length": 6361, "why": "repetitive", "open": False}
        out = self._run(data, """var d=document.getElementById('dotplot');d.open=true;
          out.t=d.querySelector('.dp-cap').textContent;out.svg=!!d.querySelector('svg');""")
        self.assertEqual(out["t"], "The sequence is too repetitive to draw: it holds too many "
                                   "matching stretches.")
        self.assertFalse(out["svg"])


class TestReportData(unittest.TestCase):
    """generate_report: data["inserts"], the insert's download and methods sentence."""

    def _run_dir(self):
        tmp = temp_dir(self)
        d = tmp / "12b_inserts"
        d.mkdir()
        (d / "insert_summary.tsv").write_text(
            "barcode\talias\tprimers\tstatus\tcandidate\tstart\tend\tlength\tstrand\tmismatches_5\t"
            "mismatches_3\tcrosses_origin\tinsert_reference\treference_span\treference_differences\n"
            "bc\tbc\tm13\tfound\t1\t6100\t1200\t1500\t-\t0\t1\tyes\tpIns\t6100-1200\t0\n"
            "bc\tbc\tSP6\tonly_5_primer\t\t761\t777\t\t+\t0\t\t\t\t\t\n"
            "other\tother\tm13\tnot_found\t\t\t\t\t\t\t\t\t\t\t\n")
        (d / "bc.insert.fasta").write_text(">bc primers=m13\nACGT\n")
        return tmp

    def test_inserts_data(self):
        from plasvalidate.report import generate_report as gr
        ins = gr._inserts(self._run_dir(), "bc", {"primers": {"max_mismatches": 1}})
        self.assertEqual(ins["max_mismatches"], 1)
        m13, sp6 = ins["sets"]
        self.assertEqual(m13["candidates"], [{"start": 6100, "end": 1200, "length": 1500,
                                              "strand": "-", "mm5": 0, "mm3": 1,
                                              "crosses_origin": True}])
        self.assertEqual(m13["reference"], {"name": "pIns", "span": [6100, 1200],
                                            "differences": 0})
        self.assertEqual((sp6["status"], sp6["site"]), ("only_5_primer",
                                                        {"start": 761, "end": 777, "strand": "+"}))
        self.assertIsNone(gr._inserts(temp_dir(self), "bc", None))

    def test_details_add_the_download_and_the_methods(self):
        from plasvalidate.report import generate_report as gr
        data = {"deliverables": {"ready": True, "files": [{"ext": "FASTA", "name": "s.final.fasta"}]}}
        gr._details(self._run_dir(), "bc", data, stem="s", ready=False)
        self.assertEqual(data["deliverables"]["files"][1]["key"], "insert")
        self.assertEqual(data["deliverables"]["files"][1]["name"], "s.insert.fasta")
        self.assertIn("found by its primers (m13, SP6)", data["_insert_methods"])
        self.assertNotIn("dotplot", data, "the dot plot waits for a finished, assembled run")

    def test_the_insert_download_is_linked_by_its_key(self):
        data = {"deliverables": {"ready": True, "files": [
            {"ext": "FASTA", "name": "s.final.fasta"},
            {"ext": "FASTA", "key": "insert", "name": "s.insert.fasta"}]}}
        reporting.add_download_urls(data, 7)
        self.assertEqual([f["url"] for f in data["deliverables"]["files"]],
                         ["/samples/7/download/fasta", "/samples/7/download/insert"])

    @requires_numpy
    def test_the_dot_plot_on_a_finished_run(self):
        from plasvalidate.report import generate_report as gr
        tmp = temp_dir(self)
        (tmp / "10_reorient").mkdir()
        unit = _rnd(150, 1)
        (tmp / "10_reorient" / "bc.fasta").write_text(">bc\n" + _rnd(2000, 2) + unit * 10
                                                      + _rnd(2000, 3) + "\n")
        (tmp / "13_support").mkdir()
        (tmp / "13_support" / "bc.repeats.tsv").write_text(
            "start\tend\tperiod\tcopies\treads\tlengths\n2001\t3500\t150\t10.0\t5\t1500:5\n")
        data = {"deliverables": {"ready": True, "files": []}}
        gr._details(tmp, "bc", data, stem="bc", ready=True)
        self.assertTrue(data["dotplot"]["open"])
        self.assertEqual(data["dotplot"]["n_direct"], 9)
        # and its file among the deliverables (#49), linked on the portal by its key
        self.assertEqual(data["deliverables"]["files"],
                         [{"ext": "SVG", "key": "dotplot", "name": "bc.dotplot.svg",
                           "desc": "dot plot: the sequence against itself"}])
        reporting.add_download_urls(data, 7)
        self.assertEqual(data["deliverables"]["files"][0]["url"], "/samples/7/download/dotplot")


if __name__ == "__main__":
    unittest.main()
