"""The report's own script, run in a headless browser: the reference summary, the layout,
search, moving the read support, the reference line and the map's marks.

Users asked to see whether a clone matches its design without leaving the report, to search
the per-base read support instead of scrolling, and to see each difference on the map. These
render the bundled example report with a reference added and check what the browser built.
Skipped when no Chrome or Chromium is installed (set PV_CHROME to one).

Run:  python -m unittest tests.test_report_js -v
"""

from __future__ import annotations

import functools
import glob
import http.server
import json
import os
import shutil
import subprocess
import threading
import unittest
from pathlib import Path

from plasvalidate import reporting

from tests._support import temp_dir

REPO = Path(__file__).resolve().parents[1]


@functools.lru_cache(maxsize=1)
def _chrome() -> str | None:
    for c in (os.environ.get("PV_CHROME"), shutil.which("google-chrome"),
              shutil.which("chromium"), shutil.which("chromium-browser"),
              shutil.which("chrome-headless-shell"),
              *sorted(glob.glob(os.path.expanduser(
                  "~/.cache/ms-playwright/chromium_headless_shell-*/"
                  "chrome-headless-shell-linux64/chrome-headless-shell")))):
        if c and os.access(c, os.X_OK):
            return c
    return None


def _demo() -> dict:
    html = (REPO / "plasvalidate" / "example_data" / "demo_report.html").read_text("utf-8")
    start = html.index("render({") + len("render(")
    return json.JSONDecoder().raw_decode(html, start)[0]


def _with_reference(data: dict) -> dict:
    seq = data["support"]["seq"]
    L = len(seq)
    other = next(b for b in "ACGT" if b != seq[1385])
    data["verification"] = {
        "ready": True, "has_reference": True, "status": "ok", "coverage_ok": True,
        "identity": 99.95, "snp": 1, "ins": 1, "del": 1, "likely_artifact": 0,
        "region": False, "plasmid_covered": 1.0, "ref_len": L + 1, "extra_plasmid": False,
        "differences": [
            {"plasmid_pos": 1386, "kind": "SNP", "change": f"{seq[1385]} here, {other} in the "
             "reference", "plasmid": seq[1385], "design": other, "plasmid_share": 0.99,
             "reference_share": 0.01, "feature": "AmpR", "frame": "", "reading": ""},
            {"plasmid_pos": 1395, "kind": "INS", "change": "1 extra base here",
             "plasmid": seq[1394], "design": "", "plasmid_share": 0.95, "reference_share": 0.03,
             "feature": "", "frame": "", "reading": ""},
            {"plasmid_pos": 1402, "kind": "DEL", "change": "2 bases (GA) missing here",
             "plasmid": "", "design": "GA", "plasmid_share": 0.9, "reference_share": 0.05,
             "feature": "", "frame": "", "reading": ""}]}
    data["reference"] = {
        "name": "pDemo-design", "mode": "closest", "n_references": 4, "status": "ok",
        "aligned": True, "identity": 99.95, "n_differences": 3, "snps": 1, "indels": 2,
        "likely_artifacts": 0, "ref_len": L + 1, "plasmid_len": L, "insert": False,
        "plasmid_covered": 1.0, "plasmid_span": [1, L], "verdict": "FAIL", "failures": [],
        "warnings": [], "runner_up": {"name": "pDemo-parent", "differences": 4,
                                      "aligned": True, "tier": 0, "more": 1}}
    return data


class _QuietHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


# collects what the page built into a data attribute, which --dump-dom then returns
_PROBE = """<script>window.addEventListener('load',function(){setTimeout(function(){
var out={};try{%s}catch(e){out.error=String(e);}
document.body.setAttribute('data-probe',JSON.stringify(out));},300);});</script>"""


@unittest.skipUnless(_chrome(), "no Chrome or Chromium to run the report's script")
class ReportScriptTest(unittest.TestCase):
    def _run(self, data, probe_js, *, validation=None, served=False):
        html = reporting.build_static(data)
        html = reporting.with_validation(html, validation)
        html = html.replace("</body>", (_PROBE % probe_js) + "</body>")
        tmp = temp_dir(self)
        (tmp / "r.html").write_text(html, encoding="utf-8")
        url, server = (tmp / "r.html").as_uri(), None
        if served:
            handler = functools.partial(_QuietHandler, directory=str(tmp))
            server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
            threading.Thread(target=server.serve_forever, daemon=True).start()
            url = f"http://127.0.0.1:{server.server_address[1]}/r.html"
        try:
            dom = subprocess.run(
                [_chrome(), "--headless", "--no-sandbox", "--disable-gpu",
                 "--virtual-time-budget=4000", "--dump-dom", url],
                capture_output=True, text=True, timeout=120).stdout
        finally:
            if server is not None:
                server.shutdown()
                server.server_close()
        marker = 'data-probe="'
        self.assertIn(marker, dom, "the probe never ran")
        raw = dom.split(marker, 1)[1].split('"', 1)[0]
        import html as _html
        out = json.loads(_html.unescape(raw))
        self.assertNotIn("error", out, out.get("error"))
        return out

    def test_the_reference_summary_by_the_qc_verdict(self):
        out = self._run(_with_reference(_demo()), """
          out.cells=[].map.call(document.querySelectorAll('.refsum .rs-cell'),function(c){return c.textContent;});""")
        cells = out["cells"]
        self.assertIn("pDemo-design", cells[0])
        self.assertIn("closest of 4 references", cells[0])
        self.assertIn("next: pDemo-parent, 1 difference more", cells[0])
        self.assertIn("99.95%", cells[1])
        self.assertIn("Yes · 1 substitution, 2 insertion/deletions", cells[2])
        self.assertIn("6,361 / 6,362", cells[3].replace("\xa0", " "))
        self.assertIn("FAIL", cells[4])
        self.assertEqual(len(cells), 5, "no validation link outside the portal")

    def test_without_a_reference_the_strip_keeps_its_boxes(self):
        data = _demo()
        data["reference"] = None
        data["verification"] = {"ready": True, "has_reference": False}
        probe = """
          out.cells=[].map.call(document.querySelectorAll('.refsum .rs-cell'),function(c){return c.textContent;});
          out.nil=[].map.call(document.querySelectorAll('.refsum .v.nil'),function(v){return v.textContent;});"""
        saved = self._run(data, probe, validation={"state": "compare", "url": "/r/abc/validate"})
        cells = saved["cells"]
        self.assertEqual(len(cells), 5, "the five boxes, no link in a saved copy")
        self.assertIn("No reference given", cells[0])
        self.assertIn("A PASS means the reads support this sequence, not that it is your design.",
                      cells[0])
        self.assertIn("add designs when you set up a run", cells[0])
        self.assertEqual(cells[1:], ["Identity-", "Differences-", "Size vs reference-",
                                     "Reference check-"])
        self.assertEqual(saved["nil"], ["-"] * 4)
        # the shared view draws the same strip, with the link to compare beside it
        shared = self._run(data, probe, validation={"state": "compare", "url": "/r/abc/validate"},
                           served=True)
        self.assertEqual(shared["cells"][:5], cells)
        self.assertIn("Compare to a design", shared["cells"][5])
        # a comparison made afterwards fills them, the size left as a dash
        later = self._run(data, probe, validation={
            "state": "later", "name": "pA", "identity": 99.95, "n_differences": 2,
            "verdict": "FAIL", "when": "28 Oct 2026", "url": "/r/abc/reference-validation/3"})
        self.assertEqual(later["cells"][1:], ["Identity99.95%", "Differences2",
                                              "Size vs reference-", "Reference checkFAIL"])

    def test_the_layout(self):
        out = self._run(_with_reference(_demo()), """
          out.titles=[].map.call(document.querySelectorAll('.sec-h h2'),function(h){return h.textContent;});
          var sec=document.querySelector('.mapbox').closest('section');
          out.order=[!!sec.querySelector('.mapbox'),
            sec.querySelector('.mapbox').compareDocumentPosition(sec.querySelector('.svbox'))&4,
            sec.querySelector('.svbox').compareDocumentPosition(sec.querySelector('.ftbl'))&4];""")
        titles = out["titles"]
        i = titles.index("Plasmid map, read support & annotation")
        self.assertEqual(titles[i + 1:i + 3], ["Alignment to the reference", "QC checklist"])
        self.assertNotIn("Base support", titles)
        self.assertEqual(out["order"], [True, 4, 4], "map, then read support, then the table")

    def test_search_a_position_and_a_sequence(self):
        out = self._run(_demo(), """
          pvFind('1,386');out.pos=window.__sv.hl;out.posInfo=document.getElementById('sv-qinfo').textContent;
          pvFind('GATC');out.seqInfo=document.getElementById('sv-qinfo').textContent;out.seqHl=window.__sv.hl;
          pvFind('GATC');out.next=document.getElementById('sv-qinfo').textContent;
          pvFind('XYZ');out.bad=document.getElementById('sv-qinfo').textContent;
          pvFind('99999');out.far=document.getElementById('sv-qinfo').textContent;""")
        self.assertEqual(out["pos"], [1385, 1386])
        self.assertEqual(out["posInfo"], "base 1,386")
        self.assertRegex(out["seqInfo"], r"^1 of \d+ · base [\d,]+")
        self.assertEqual(out["seqHl"][1] - out["seqHl"][0], 4)
        self.assertTrue(out["next"].startswith("2 of "))
        self.assertEqual(out["bad"], "a position, or bases (A, C, G, T)")
        self.assertEqual(out["far"], "positions run 1 to 6,361")

    def test_a_feature_or_a_difference_moves_the_read_support(self):
        out = self._run(_with_reference(_demo()), """
          document.querySelector('.dftbl .dfrow').click();out.diff=window.__sv.hl;
          var w=window.__sv.win;out.shows=w[0]<=1385&&w[1]>1385;
          document.querySelector('.ftbl tbody tr[onclick]').click();out.feat=window.__sv.hl;""")
        self.assertEqual(out["diff"], [1385, 1386])
        self.assertTrue(out["shows"])
        # the first feature of the table (by position): the read support moves to it
        first = min((f for f in _demo()["map"]["features"] if f.get("s") is not None),
                    key=lambda f: f["s"])
        self.assertEqual(out["feat"], [first["s"], first["e"]], first.get("n"))

    def test_the_reference_line_and_the_maps_marks(self):
        out = self._run(_with_reference(_demo()), """
          var st=window.__sv;st.win=[1370,1420];svDraw();
          var t=[].map.call(document.querySelectorAll('#sv-svg text'),function(x){return [x.textContent,x.getAttribute('fill')];});
          out.boxes=document.querySelectorAll('#sv-svg .sv-refdiff').length;
          var box=document.querySelector('#sv-svg .sv-refdiff');
          out.red=box?[box.nextSibling.textContent,box.nextSibling.getAttribute('fill')]:null;
          var gap=document.querySelector('#sv-svg .sv-refgap');
          out.gap=gap?[gap.nextSibling.textContent,gap.nextSibling.getAttribute('fill')]:null;
          out.gaps=document.querySelectorAll('#sv-svg .sv-refgap').length;
          out.dels=document.querySelectorAll('#sv-svg .sv-delmark').length;
          out.cols=[].map.call(document.querySelectorAll('#sv-svg .sv-refcol'),function(r){return r.getAttribute('class');});
          // the columns' bands are behind the traces
          var tr=document.querySelector('#sv-svg path');
          out.behind=!!tr&&!!(document.querySelector('#sv-svg .sv-refcol').compareDocumentPosition(tr)&4);
          out.marks=document.querySelectorAll('.pmap .dmark').length;""")
        seq = _demo()["support"]["seq"]
        # the reference's base in white on the red box, a white dash on the amber one
        self.assertEqual(out["red"], [next(b for b in "ACGT" if b != seq[1385]), "#fff"])
        self.assertEqual(out["gap"], ["-", "#fff"])
        self.assertEqual((out["boxes"], out["gaps"], out["dels"], out["marks"]), (1, 1, 1, 3))
        self.assertEqual(out["cols"], ["sv-refcol", "sv-refcol gap", "sv-refcol gap"])
        self.assertTrue(out["behind"])

    def test_the_validation_link_in_the_portal(self):
        out = self._run(_with_reference(_demo()), """
          var f=document.querySelector('.rs-form');out.action=f&&f.getAttribute('action');
          out.text=document.querySelector('.rs-act').textContent;""",
                        validation={"state": "none", "make_url": "/samples/7/validate-run-reference"},
                        served=True)
        self.assertEqual(out["action"], "/samples/7/validate-run-reference")
        self.assertIn("Make a validation report", out["text"])
        out = self._run(_with_reference(_demo()), """
          out.href=document.querySelector('.rs-act a').getAttribute('href');""",
                        validation={"state": "done", "url": "/samples/7/reference-validation/3/report"},
                        served=True)
        self.assertEqual(out["href"], "/samples/7/reference-validation/3/report")

    def test_long_homopolymers_the_size_range_and_the_reverse_complement(self):
        data = _demo()
        data["size_range"] = [6359, 6363]
        data["homopolymer_runs"] = [
            {"start": 300, "end": 323, "base": "A", "length": 24, "reads": 200, "mode": 24,
             "mode_share": 0.35, "lo": 23, "hi": 25, "backed": True, "reference": 24},
            {"start": 900, "end": 912, "base": "T", "length": 13, "reads": 100, "mode": 12,
             "mode_share": 0.6, "lo": 12, "hi": 13, "backed": False, "reference": None}]
        data["deliverables"]["revcomp"] = [{"ext": "FASTA", "key": "fasta_rc",
                                            "url": "/samples/7/download/fasta_rc"},
                                           {"ext": "GBK", "key": "gbk_rc",
                                            "url": "/samples/7/download/gbk_rc"}]
        out = self._run(data, """
          out.foot=document.querySelector('.glance .stat .foot').textContent;
          out.rows=[].map.call(document.querySelectorAll('.hptbl tbody tr'),function(r){return r.textContent;});
          document.querySelector('.hptbl tbody tr').click();out.hl=window.__sv.hl;
          out.rc=[].map.call(document.querySelectorAll('.dl-rc a'),function(a){return [a.textContent,a.getAttribute('href')];});""",
                        served=True)
        self.assertIn("6,359–6,363 bp if long runs are miscounted", out["foot"])
        self.assertEqual(len(out["rows"]), 2)
        self.assertIn("24 A in 35% (23–25)", out["rows"][0])
        self.assertIn("yes", out["rows"][0])
        self.assertIn("uncertain", out["rows"][1])
        self.assertEqual(out["hl"], [299, 323])
        self.assertEqual(out["rc"], [["FASTA", "/samples/7/download/fasta_rc"],
                                     ["GenBank", "/samples/7/download/gbk_rc"]])


if __name__ == "__main__":
    unittest.main()
