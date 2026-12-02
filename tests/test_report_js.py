"""The report's own script, run in a headless browser: the reference summary, the layout,
search, moving the read support, the reference line (a deletion as gap columns) and the
map's marks.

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

    def test_the_linearisation_section_only_with_a_cut_site(self):
        # 1.3.4 (#43): after the read support, information only, the share shown with the sum
        # it comes from; no section without a cut site, and words, not a number, without a site
        from plasvalidate.report.generate_report import _read_linearisation
        from validation_engine import linearisation as lin
        probe = """
          out.secs=[].map.call(document.querySelectorAll('section h2'),function(h){return h.textContent;});
          var h=[].filter.call(document.querySelectorAll('section h2'),function(x){return x.textContent==='Linearisation';})[0];
          if(h){var s=h.closest('section');out.text=s.innerText;out.hint=s.querySelector('.hint').textContent;
            out.bars=s.querySelectorAll('svg rect').length;out.tip=(s.querySelector('svg rect title')||{}).textContent;}"""
        data = _demo()
        self.assertNotIn("Linearisation", self._run(data, probe)["secs"])
        L = len(data["support"]["seq"])
        t = lin.Tally(L, lin.Site(1000, 6, "both"))
        t.add([(400, 1, [(603, 0)])] * 60 + [(1003, 1, [(L, 0)])] * 20
              + [(900, 1, [(300, 0)])] * 50 + [(2000, 1, [(500, 0)])] * 10)
        d = temp_dir(self)
        (d / "13_support").mkdir()
        lin.write(lin.path_for(d / "13_support", "bc"),
                  lin.finish(lin.Result("bc", lin.parse_cut_site("EcoRI"), sites=[t.site],
                                        length=L, tally=t)))
        data["linearisation"] = _read_linearisation(d, "bc")
        out = self._run(data, probe)
        i = out["secs"].index("Linearisation")
        self.assertEqual(out["secs"][i - 1], "Plasmid map, read support & annotation")
        self.assertIn("information only", out["hint"])
        self.assertIn("EcoRI, GAATTC, at bases 1,001-1,006", out["hint"])
        # 100 read ends (60 + 2 x 20): 50 cut molecules to 50 uncut
        self.assertIn("50% linearised", out["text"])
        self.assertIn("50 cut molecules ÷ (50 cut + 50 uncut)", out["text"])
        self.assertIn("Read ends at the site\n100\ntwo per cut molecule, in 80 reads", out["text"])
        self.assertIn("Reads ending elsewhere\n10\nnot counted", out["text"])
        self.assertIn("not yet on laboratory mixes of cut and uncut plasmid", out["text"])
        self.assertGreater(out["bars"], 3)
        self.assertRegex(out["tip"], r"^Bases [\d,]+-[\d,]+: [\d,]+ read ends$")
        # the site twice: no number, and why
        data["linearisation"] = dict(data["linearisation"], status="repeated", sites=2,
                                     linearised=None, positions="1001-1006:both;3001-3006:both")
        data["linearisation"]["note"] = lin.status_note(data["linearisation"])
        out = self._run(data, probe)
        self.assertIn("The site is in the delivered sequence 2 times (at bases 1,001-1,006 and "
                      "3,001-3,006)", out["text"])
        self.assertNotIn("linearised (", out["text"])

    def test_a_fast_report_names_its_preset_and_the_checks_it_did_not_run(self):
        # 1.3.1: the header says Fast, and a check Fast skipped is a grey "Not run" row that
        # isn't counted among the checks, so a Fast PASS can't read as a Default one
        data = _demo()
        data["preset"] = {"key": "fast", "label": "Fast", "gives_up": "",
                          "not_run": ["minority-clone test", "second-plasmid assembly"]}
        n = len(data["checks"]["items"])
        data["checks"]["items"] += [["Minority-clone test", "not run (Fast)", "skip"],
                                    ["Second-plasmid assembly", "not run (Fast)", "skip"]]
        out = self._run(data, """
          out.eye=document.querySelector('.eyebrow').textContent;
          out.sub=document.querySelector('.verdict .sub').textContent;
          out.skip=[].map.call(document.querySelectorAll('.check'),function(c){
            var ic=c.querySelector('svg');return [c.querySelector('.t').textContent,
              ic.getAttribute('aria-label'),c.querySelector('.d').textContent];}).filter(
              function(r){return r[1]==='Not run';});""")
        self.assertEqual(out["eye"], "Plasmid validation report · Fast preset")
        self.assertTrue(out["sub"].endswith(f" / {n} QC checks · 2 not run (Fast)"), out["sub"])
        self.assertEqual(out["skip"], [["Minority-clone test", "Not run", "not run (Fast)"],
                                       ["Second-plasmid assembly", "Not run", "not run (Fast)"]])
        # the default report says neither
        out = self._run(_demo(), """
          out.eye=document.querySelector('.eyebrow').textContent;
          out.sub=document.querySelector('.verdict .sub').textContent;""")
        self.assertEqual(out["eye"], "Plasmid validation report")
        self.assertNotIn("not run", out["sub"])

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
                                     "Validation-"])
        self.assertEqual(saved["nil"], ["-"] * 4)
        # the shared view draws the same strip, with the link to compare beside it
        shared = self._run(data, probe, validation={"state": "compare", "url": "/r/abc/validate"},
                           served=True)
        self.assertEqual(shared["cells"][:5], cells)
        self.assertIn("Validate against a design", shared["cells"][5])
        # a comparison made afterwards fills them, the size left as a dash
        later = self._run(data, probe, validation={
            "state": "later", "name": "pA", "identity": 99.95, "n_differences": 2,
            "verdict": "FAIL", "when": "28 Oct 2026", "url": "/r/abc/reference-validation/3"})
        self.assertEqual(later["cells"][1:], ["Identity99.95%", "Differences2",
                                              "Size vs reference-", "Reference checkFAIL"])
        # with its Validation (1.3.5), the Validation, not the old verdict
        later = self._run(data, probe, validation={
            "state": "later", "name": "pA", "identity": 99.95, "n_differences": 2,
            "verdict": "FAIL", "when": "28 Oct 2026", "url": "/r/abc/reference-validation/3",
            "validation": {"state": "DIFFERS", "label": "DIFFERS", "reason": "2 differences from pA",
                           "notes": [], "insert": False}})
        self.assertEqual(later["cells"][4], "ValidationDIFFERS2 differences from pA")

    def test_the_differences_cell_counts_as_the_validation_does(self):
        # 1.3.5 review: a MATCH whose only change is a possible read error reads "None counted",
        # in green, and a DIFFERS with a backed change at a read-error site no longer calls it one
        data = _with_reference(_demo())
        probe = """
          var c=[].filter.call(document.querySelectorAll('.refsum .rs-cell'),function(x){
            return x.querySelector('.k').textContent==='Differences';})[0];
          out.text=c.textContent;out.cls=c.querySelector('.v').className;
          out.chip=!!document.querySelector('.verdicts .chip svg.glyph');"""
        r = data["reference"]
        r.update(n_differences=1, snps=1, indels=0, likely_artifacts=1, possible_read_errors=1,
                 real_differences=0, unresolved_runs=0,
                 validation={"state": "MATCH", "label": "MATCH", "reason": "matches pDemo-design",
                             "notes": ["1 possible read error"], "insert": False})
        got = self._run(data, probe)
        self.assertIn("None counted", got["text"])
        self.assertIn("1 possible read error: noted, not counted", got["text"])
        self.assertIn("ok", got["cls"])
        self.assertTrue(got["chip"], "the Validation chip has its symbol")
        r.update(possible_read_errors=0, real_differences=1,
                 validation={"state": "DIFFERS", "label": "DIFFERS", "reason": "1 difference",
                             "notes": [], "insert": False})
        got = self._run(data, probe)
        self.assertIn("Yes · 1 substitution", got["text"])
        self.assertNotIn("read error", got["text"])
        self.assertIn("info", got["cls"])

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

    def test_the_read_support_quality_stat(self):
        # 1.3.1 (F4): named so it is never taken for Medaka's quality; absent without data
        probe = """
          var st=[].filter.call(document.querySelectorAll('.glance .stat'),function(s){
            return s.querySelector('.lab').textContent==='Read-support quality';});
          out.n=st.length;
          if(st.length){out.big=st[0].querySelector('.big').textContent;
            out.foot=st[0].querySelector('.foot').textContent;out.tip=st[0].title;}"""
        data = _demo()
        data["read_support_quality"] = 20.84
        out = self._run(data, probe)
        self.assertEqual((out["n"], out["big"], out["foot"]), (1, "Q20.8", "mean, from the reads"))
        self.assertIn("It is not Medaka's quality", out["tip"])
        data["read_support_quality"] = None
        self.assertEqual(self._run(data, probe)["n"], 0)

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

    def test_search_matches_what_is_shown_from_one_base_and_as_you_type(self):
        data = _with_reference(_demo())
        seq = data["support"]["seq"]
        unique = next(seq[i:i + 12] for i in range(0, len(seq) - 12, 97)
                      if seq.count(seq[i:i + 12]) == 1)
        # a stretch whose reverse complement is in the plasmid but which isn't itself
        comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
        rc_only = next((r for r in ("".join(comp[b] for b in reversed(seq[i:i + 8]))
                                    for i in range(0, len(seq) - 8, 53)) if r not in seq + seq[:7]),
                       None)
        other = data["verification"]["differences"][0]["design"]
        ref_q = seq[1377:1385] + other + seq[1386:1393]        # the design's base at the SNP
        out = self._run(data, """
          var info=function(){return document.getElementById('sv-qinfo').textContent;};
          var dis=function(){return [document.getElementById('sv-prev').disabled,document.getElementById('sv-next').disabled];};
          out.idle=dis();
          pvFind('A');out.one=info();out.oneHl=window.__sv.hl;out.oneDis=dis();
          pvFind('%(rc)s');out.rc=info();
          pvFind('%(ref)s');out.ref=info();out.refHl=window.__sv.hl;
          var box=document.getElementById('sv-q');box.value='%(u)s';
          box.dispatchEvent(new Event('input'));out.before=window.__sv.hitq==='%(U)s';
          setTimeout(function(){out.live=info();out.liveHl=window.__sv.hl;out.liveDis=dis();
            box.blur();
            document.querySelector('.svbox svg').dispatchEvent(new MouseEvent('mousedown',{bubbles:true}));
            var e=new KeyboardEvent('keydown',{key:'f',ctrlKey:true,bubbles:true,cancelable:true});
            document.dispatchEvent(e);out.ctrlF=[document.activeElement===box,e.defaultPrevented];
            document.querySelector('h1').dispatchEvent(new MouseEvent('mousedown',{bubbles:true}));
            box.blur();var e2=new KeyboardEvent('keydown',{key:'f',ctrlKey:true,bubbles:true,cancelable:true});
            document.dispatchEvent(e2);out.ctrlFOut=[document.activeElement===box,e2.defaultPrevented];
            box.dispatchEvent(new KeyboardEvent('keydown',{key:'Escape',bubbles:true}));out.esc=[box.value,info()];
            document.body.setAttribute('data-probe',JSON.stringify(out));},600);""" % {
            "rc": rc_only or "", "ref": ref_q, "u": unique.lower(), "U": unique})
        self.assertEqual(out["idle"], [True, True], "nothing to step through yet")
        self.assertRegex(out["one"], r"^1 of [\d,]+ · base 1$")    # one base is searched
        self.assertEqual(out["oneHl"], [0, 1])
        self.assertEqual(out["oneDis"], [False, False])
        if rc_only:
            self.assertEqual(out["rc"], "not found", "no match on the other strand")
        self.assertRegex(out["ref"], r"^1 of 1 · base 1,378 \(reference\)$")
        self.assertEqual(out["refHl"], [1377, 1393])
        self.assertFalse(out["before"], "the search waits for the typing to stop")
        i = seq.index(unique)
        self.assertEqual(out["live"], f"1 of 1 · base {i + 1:,}", "a single match is shown at once")
        self.assertEqual(out["liveHl"], [i, i + 12])
        self.assertEqual(out["liveDis"], [True, True])
        self.assertEqual(out["ctrlF"], [True, True], "Ctrl+F after a click in the viewer")
        self.assertEqual(out["ctrlFOut"], [False, False], "elsewhere it stays the browser's")
        self.assertEqual(out["esc"], ["", ""])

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

    def test_each_difference_opens_to_its_primers_and_digest(self):
        # (#14) a line under each difference: the pair and the enzymes, opened for the
        # sequences, their Tm and where they sit, and each version's fragments
        from validation_engine import confirm
        data = _with_reference(_demo())
        seq = data["support"]["seq"]
        i = seq.index("GGATCC") + 2               # a substitution that breaks a BamHI site
        diffs = data["verification"]["differences"]
        diffs.append({"plasmid_pos": i + 1, "kind": "SNP", "change": f"{seq[i]} here, T in "
                      "the reference", "plasmid": seq[i], "design": "T", "plasmid_share": 0.99,
                      "reference_share": 0.0, "feature": "", "frame": "", "reading": ""})
        confirm.add_to(diffs, seq)
        diffs[1]["confirm"] = None                # a difference without them shows no line
        aid = diffs[-1]["confirm"]
        out = self._run(data, """
          out.n=document.querySelectorAll('.dftbl .dfaid').length;
          var rows=document.querySelectorAll('.dftbl .dfaid');
          out.sum=[].map.call(rows,function(r){return r.querySelector('summary').textContent;});
          out.body=rows[rows.length-1].querySelector('details').textContent;
          out.note=document.querySelector('.aidnote').textContent;""")
        self.assertEqual(out["n"], 3)
        self.assertEqual(out["sum"][-1], aid["primers_text"] + " · Enzymes: BamHI")
        self.assertTrue(out["sum"][0].endswith(" · No enzyme in the table"), out["sum"][0])
        f, r = aid["primers"]["forward"], aid["primers"]["reverse"]
        self.assertIn(f"Forward5′-{f['seq']}-3′ {f['tm']:.1f} °C", out["body"])
        self.assertIn(f"Reverse5′-{r['seq']}-3′ {r['tm']:.1f} °C", out["body"])
        self.assertIn(f"BamHIcuts this clone, not the design: {len(seq):,} bp linear vs "
                      f"{len(seq):,} bp uncut (GGATCC)", out["body"])
        self.assertIn("the design's version is this plasmid with the design's bases", out["note"])
        self.assertIn("Worked out for 3 of the 4 differences.", out["note"])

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
          out.dels=document.querySelectorAll('#sv-svg .sv-refdel').length;
          out.cols=[].map.call(document.querySelectorAll('#sv-svg .sv-refcol'),function(r){return r.getAttribute('class');});
          // the columns' bands are behind the traces
          var tr=document.querySelector('#sv-svg path');
          out.behind=!!tr&&!!(document.querySelector('#sv-svg .sv-refcol').compareDocumentPosition(tr)&4);
          out.marks=document.querySelectorAll('.pmap .dmark').length;""")
        seq = _demo()["support"]["seq"]
        # the reference's base in white on the red box, a white dash on the amber one, and the
        # deletion's two bases on amber boxes of their own
        self.assertEqual(out["red"], [next(b for b in "ACGT" if b != seq[1385]), "#fff"])
        self.assertEqual(out["gap"], ["-", "#fff"])
        self.assertEqual((out["boxes"], out["gaps"], out["dels"], out["marks"]), (1, 1, 2, 3))
        self.assertEqual(out["cols"], ["sv-refcol", "sv-refcol gap", "sv-refcol gap"])
        self.assertTrue(out["behind"])

    def test_a_deletion_opens_gap_columns(self):
        # Ashi asked to see a deletion against the reference as an alignment shows it: a "-"
        # per missing base in the plasmid's row, the reference's bases under them, the share
        # of reads as here over them; the ruler, a click and the map keep the plasmid's bases.
        data = _with_reference(_demo())
        L = len(data["support"]["seq"])
        data["verification"]["differences"].append(
            {"plasmid_pos": L, "kind": "DEL", "change": "3 bases (TTA) missing here",
             "plasmid": "", "design": "TTA", "plasmid_share": 1.0, "reference_share": 0.0,
             "feature": "", "frame": "", "reading": ""})
        out = self._run(data, """
          var st=window.__sv,svg=document.getElementById('sv-svg');
          function row(y){return [].filter.call(svg.querySelectorAll('text'),function(t){return t.getAttribute('y')===y;});}
          function look(){var c=st.cols;return {
            letters:row('20').map(function(t){return t.textContent;}).join(''),
            dels:[].map.call(svg.querySelectorAll('.sv-refdel'),function(r){return r.nextSibling.textContent;}).join(''),
            share:[].map.call(svg.querySelectorAll('.sv-delshare text'),function(t){return t.textContent;}),
            ticks:svg.querySelectorAll('line[stroke="#B7791F"]').length,ncol:c?c.length:null};}
          function xOf(i){var r=svg.getBoundingClientRect();return r.left+((46+(i+0.5)/st.cols.length*840)/900)*r.width;}
          function col(q,k){for(var i=0;i<st.cols.length;i++){var c=st.cols[i];
            if(c[0]===q&&(k==null?c.length===1:c[1]===k))return i;}return -1;}
          st.win=[1370,1420];svDraw();out.mid=look();
          // the ruler's 1.41k sits after base 1,410, two columns on from where it would be
          var tk=row('9').filter(function(t){return t.textContent==='1.41k';})[0];
          out.tick=[+tk.getAttribute('x'),46+(col(1409)+1)/st.cols.length*840];
          out.tip=svg.querySelector('.sv-delshare title').textContent;
          svInspect(xOf(col(1402)));out.after=document.getElementById('sv-inspect').textContent.replace(/\\u00a0/g," ");
          svInspect(xOf(col(1401,1)));out.gap=document.getElementById('sv-inspect').textContent.replace(/\\u00a0/g," ");
          pvFind('1,403');out.hl=st.hl;
          st.win=[1352,1402];svDraw();out.edge=look();
          st.win=[%d,%d];svDraw();out.origin=look();
          st.win=[0,%d];svDraw();out.whole=look();""" % (L - 50, L, L))
        seq = data["support"]["seq"]
        # bases 1,371 to 1,420 with the two missing bases after 1,402 as "-"
        self.assertEqual(out["mid"]["letters"],
                         "".join(seq[1370:1402]) + "--" + "".join(seq[1402:1420]))
        self.assertEqual((out["mid"]["dels"], out["mid"]["share"], out["mid"]["ncol"]),
                         ("GA", ["90%"], 52))
        self.assertIn("90.0% of reads as here, 5.0% as the reference", out["tip"])
        self.assertAlmostEqual(out["tick"][0], out["tick"][1], places=1)
        self.assertIn("Position 1,403", out["after"])
        self.assertIn("After position 1,402", out["gap"])
        self.assertIn("the reference has GA here", out["gap"])
        self.assertEqual(out["hl"], [1402, 1403])
        # at the window's edge, and after the last base (across the origin)
        self.assertTrue(out["edge"]["letters"].endswith(seq[1401] + "--"))
        self.assertEqual(out["origin"]["letters"], "".join(seq[L - 50:]) + "---")
        self.assertEqual((out["origin"]["dels"], out["origin"]["share"]), ("TTA", ["100%"]))
        # zoomed out each stays a tick: the insertion's and the two deletions'
        self.assertEqual((out["whole"]["ncol"], out["whole"]["dels"], out["whole"]["ticks"]),
                         (None, "", 3))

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


    def test_the_read_support_from_the_keyboard(self):
        # #16: the per-base counts and panning worked only with a mouse. The viewer takes the
        # focus; the arrows move a cursor base (through a deletion's columns zoomed in), Shift
        # with an arrow pans, + and - zoom, Home and End go to the ends, and the counts follow.
        data = _with_reference(_demo())
        L = len(data["support"]["seq"])
        out = self._run(data, """
          var st=window.__sv,svg=document.getElementById('sv-svg'),box=document.getElementById('sv-inspect');
          function key(k,shift){var e=new KeyboardEvent('keydown',{key:k,shiftKey:!!shift,bubbles:true,cancelable:true});
            svg.dispatchEvent(e);return e.defaultPrevented;}
          function txt(){return box.textContent.replace(/\\u00a0/g,' ');}
          out.attrs=[svg.getAttribute('tabindex'),svg.getAttribute('role'),svg.getAttribute('aria-roledescription'),
            svg.getAttribute('aria-label'),box.getAttribute('aria-live'),
            document.getElementById('sv-qinfo').getAttribute('role'),
            [].map.call(document.querySelectorAll('.sv-bar button'),function(b){return b.getAttribute('aria-label');})];
          svg.focus();out.focused=document.activeElement===svg;
          out.first=[key('ArrowRight'),st.cur,txt()];
          out.next=[key('ArrowRight'),st.cur,txt(),document.querySelectorAll('#sv-svg .sv-cur').length];
          key('End');out.end=[st.cur,st.win[1],txt()];
          key('Home');out.home=[st.cur,st.win[0]];
          var w0=st.win.slice();key('+');out.zin=[st.win[1]-st.win[0],w0[1]-w0[0]];
          key('-');out.zout=st.win[1]-st.win[0];
          for(var i=0;i<60;i++)key('ArrowRight');out.follow=[st.cur[0],st.win[0]<=60&&st.win[1]>60];
          var p0=st.win[0],sp=st.win[1]-st.win[0];out.pan=[key('ArrowRight',true),st.win[0]-p0,sp];
          key('ArrowLeft',true);out.panBack=st.win[0]-p0;
          // the deletion after base 1,402: its two columns, then the next base
          st.win=[1380,1430];st.cur=[1401,null];svDraw();
          key('ArrowRight');out.gap1=[st.cur,txt()];
          key('ArrowRight');out.gap2=st.cur;
          key('ArrowRight');out.after=[st.cur,txt()];
          key('ArrowLeft');out.back=st.cur;
          out.other=key('a');
          // a position typed in the search opens its counts
          pvFind('1,386');out.find=[st.cur,txt()];""")
        self.assertEqual(out["attrs"][:3], ["0", "application", "read support viewer"])
        self.assertIn("Left and Right arrows move one base", out["attrs"][3])
        self.assertEqual(out["attrs"][4:6], ["polite", "status"])
        self.assertEqual(out["attrs"][6], ["Previous match", "Next match", "Zoom out", "Zoom in", None])
        self.assertTrue(out["focused"])
        self.assertEqual(out["first"][:2], [True, [0, None]], "the first press: the first base in view")
        self.assertIn("Position 1 ·", out["first"][2])
        self.assertEqual(out["next"][1], [1, None])
        self.assertIn("Position 2 ·", out["next"][2])
        self.assertEqual(out["next"][3], 1, "the cursor's column is drawn")
        self.assertEqual(out["end"][:2], [[L - 1, None], L])
        self.assertIn(f"Position {L:,} ·", out["end"][2])
        self.assertEqual(out["home"], [[0, None], 0])
        self.assertEqual(out["zin"], [25, 50])
        self.assertEqual(out["zout"], 50)
        self.assertEqual(out["follow"], [60, True], "the view follows the cursor")
        self.assertEqual(out["pan"], [True, 5, 50])
        self.assertEqual(out["panBack"], 0)
        self.assertEqual(out["gap1"][0], [1401, 0])
        self.assertIn("After position 1,402", out["gap1"][1])
        self.assertEqual(out["gap2"], [1401, 1])
        self.assertEqual(out["after"][0], [1402, None])
        self.assertIn("Position 1,403", out["after"][1])
        self.assertEqual(out["back"], [1401, 1])
        self.assertFalse(out["other"], "other keys are left alone")
        self.assertEqual(out["find"][0], [1385, None])
        self.assertIn("Position 1,386", out["find"][1])

    def test_names_for_assistive_technology(self):
        # #16: the icons, charts and map say what they show; the tables' rows are buttons; the
        # page has a main landmark, a title naming the sample, and a finished run's steps fold
        out = self._run(_with_reference(_demo()), """
          out.icons=[].map.call(document.querySelectorAll('.check svg'),function(s){return [s.getAttribute('role'),s.getAttribute('aria-label')];});
          out.glyph=document.querySelector('.chip svg').getAttribute('aria-hidden');
          out.map=document.querySelector('.pmap').getAttribute('aria-label');
          out.charts=[].map.call(document.querySelectorAll('.chart svg,.alstrip'),function(s){return [s.getAttribute('role'),s.getAttribute('aria-label')];});
          out.main=!!document.querySelector('main #sheet');
          var stEl=document.getElementById('pv-status');
          out.status=[stEl.getAttribute('role'),document.getElementById('sheet').contains(stEl)];
          out.title=document.title;
          var tog=document.querySelector('.steps-tog'),grid=document.getElementById('pv-steps');
          out.steps=[document.querySelector('.steps h2').textContent,tog.getAttribute('aria-expanded'),grid.hidden,
            document.querySelector('.steps #pv-elapsed')!==null];
          tog.click();out.open=[tog.getAttribute('aria-expanded'),grid.hidden];
          var wf=document.querySelector('.wf-toggle');
          out.wf=wf?[wf.getAttribute('aria-expanded'),wf.getAttribute('aria-controls')]:null;
          if(wf){wf.click();out.wfOpen=[wf.getAttribute('aria-expanded'),document.getElementById('pv-waterfall').hidden];}
          var fb=document.querySelectorAll('.ftbl:not(.dftbl):not(.hptbl) tbody .golink');
          out.fbtn=[fb.length,document.querySelectorAll('.ftbl:not(.dftbl):not(.hptbl) tbody tr').length];
          fb[0].focus();out.spot=document.getElementById(fb[0].id.replace('fgo','frow')).style.background;
          window.__sv.hl=null;fb[0].click();out.went=window.__sv.hl;
          fb[0].blur();out.unspot=document.getElementById(fb[0].id.replace('fgo','frow')).style.background;
          window.__sv.hl=null;
          var row=document.querySelector('.dftbl .dfrow');
          var e=new KeyboardEvent('keydown',{key:' ',bubbles:true,cancelable:true});row.dispatchEvent(e);
          out.space=[window.__sv.hl,e.defaultPrevented];""")
        self.assertTrue(out["icons"])
        self.assertTrue(all(r == "img" and lab in ("Pass", "Warning", "Fail") for r, lab in out["icons"]),
                        out["icons"])
        self.assertEqual(out["glyph"], "true")
        self.assertTrue(out["map"].startswith("Plasmid map: 6,361 bp circular, 5 features"), out["map"])
        self.assertIn("3 differences from the reference", out["map"])
        self.assertEqual(len(out["charts"]), 4, "two histograms, the agreement chart, the strip")
        self.assertTrue(all(r == "img" and lab for r, lab in out["charts"]), out["charts"])
        self.assertIn("3 differences (listed in the table below)", out["charts"][3][1])
        self.assertTrue(out["main"])
        self.assertEqual(out["status"], ["status", False])
        self.assertEqual(out["title"], "PlasValidate · barcode01 · PASS")
        self.assertEqual(out["steps"], ["Pipeline progress 9 steps", "false", True, True])
        self.assertEqual(out["open"], ["true", False])
        if out["wf"]:
            self.assertEqual(out["wf"], ["false", "pv-waterfall"])
            self.assertEqual(out["wfOpen"], ["true", False])
        self.assertEqual(out["fbtn"][0], out["fbtn"][1], "a button in every feature row")
        self.assertEqual(out["spot"], "var(--accent-soft)", "focus spotlights it as a hover does")
        self.assertIsNotNone(out["went"])
        self.assertEqual(out["unspot"], "")
        self.assertEqual(out["space"], [[1385, 1386], True])

    def test_a_live_report_polled_again(self):
        # #16: the live report re-rendered the whole page every 1.5 s, taking the focus with it.
        # The same data again leaves the page alone; new data keeps the focus and the search,
        # and a screen reader hears a change of step or verdict.
        data = _demo()
        live = json.loads(json.dumps(data))
        live["_done"] = False
        live["verdict"] = {"ready": False}
        for p in live["progress"][5:]:
            p["done"] = False
        done = json.loads(json.dumps(live))
        done["_done"] = True
        done["verdict"] = data["verdict"]
        for p in done["progress"]:
            p["done"] = True
        blob = json.dumps([live, done]).replace("</", "<\\/")
        out = self._run(live, """
          var D=%s,sheet=document.getElementById('sheet'),st=document.getElementById('pv-status');
          out.title0=document.title;out.said0=st.textContent;
          var first=sheet.firstChild,svg=document.getElementById('sv-svg');svg.focus();
          render(JSON.parse(JSON.stringify(D[0])));
          out.same=[sheet.firstChild===first,document.activeElement===svg];
          var q=document.getElementById('sv-q');q.focus();q.value='1,386';pvFind(q.value);q.setSelectionRange(2,4);
          var nxt=JSON.parse(JSON.stringify(D[0]));nxt.progress[5].done=true;nxt.elapsed+=3;render(nxt);
          var q2=document.getElementById('sv-q');
          out.kept=[sheet.firstChild!==first,document.activeElement===q2,q2.value,q2.selectionStart,
            document.getElementById('sv-qinfo').textContent];
          out.said1=st.textContent;
          render(JSON.parse(JSON.stringify(D[1])));out.said2=st.textContent;out.title2=document.title;""" % blob,
                        )
        self.assertEqual(out["title0"], "PlasValidate · barcode01 · In progress")
        self.assertEqual(out["said0"], "", "nothing is announced as the page opens")
        self.assertEqual(out["same"], [True, True])
        self.assertEqual(out["kept"], [True, True, "1,386", 2, "base 1,386"])
        self.assertEqual(out["said1"], "barcode01: Step: " + data["progress"][6]["label"])
        self.assertEqual(out["said2"], "barcode01: Verdict: PASS. Validation: DIFFERS")
        self.assertEqual(out["title2"], "PlasValidate · barcode01 · PASS · DIFFERS")

    def test_a_saved_reports_fasta_buttons(self):
        # opened from a file, outside an export, the report makes its FASTA itself: the
        # sequence, and the sequence read from the other strand (#21)
        data = _demo()
        seq = data["support"]["seq"]
        out = self._run(data, """
          var got=[],click=HTMLAnchorElement.prototype.click;
          HTMLAnchorElement.prototype.click=function(){
            if(this.download)got.push([this.download,decodeURIComponent(this.href.split(',')[1])]);
            else click.call(this);};
          document.querySelector('[data-fasta=fwd]').click();
          document.querySelector('[data-fasta=rc]').click();
          out.files=got;out.left=document.querySelectorAll('a[download]').length;""")
        (fwd_name, fwd), (rc_name, rc) = out["files"]
        name = data["sample"].get("alias") or data["sample"]["barcode"]
        self.assertEqual((fwd_name, rc_name), (f"{name}.fasta", f"{name}.revcomp.fasta"))
        self.assertEqual(fwd.splitlines()[0], f">{name}")
        self.assertEqual(rc.splitlines()[0], f">{name} reverse complement")
        self.assertTrue(all(len(line) <= 60 for line in fwd.splitlines()[1:]))
        self.assertEqual("".join(fwd.splitlines()[1:]), seq)
        comp = str.maketrans("ACGTN", "TGCAN")
        self.assertEqual("".join(rc.splitlines()[1:]), seq.translate(comp)[::-1])
        self.assertEqual(out["left"], 0, "the temporary link is removed")


if __name__ == "__main__":
    unittest.main()
