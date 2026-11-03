"""A fastq_pass folder can be dragged onto either upload box, and a sample sheet or reference
file onto its own box.

The Register a run box looked like a drop zone but had no drop handling, so a dragged folder
did nothing (or the browser opened the file). static/dropfiles.js walks a dropped folder and
records each file's path within it, as the folder picker's webkitRelativePath does, so
barcodes are found the same way; both upload pages use it. (No JavaScript runtime here: these
check the wiring; the walk itself was checked by dragging a folder in a browser, 29 Sep 2026.)

The sample sheet and reference boxes only opened a chooser (#26). pvDropInput fills one from a
drop as choosing does, takes only what its accept attribute names and refuses the rest with a
message; on Register a run, /demo, the configure screen and the References page. A drop on the
real /demo page is checked in headless Chrome when one is installed.

Run:  python -m unittest tests_web.test_drag_drop -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import functools
import html as _html
import http.server
import json
import re
import shutil
import subprocess
import threading
import unittest
from pathlib import Path
from unittest import mock

from fastapi.testclient import TestClient
from tests_web.harness import PortalTest

from plasvalidate import app as appmod

from tests._support import temp_dir
from tests.test_report_js import _chrome

PKG = Path(appmod.__file__).parent
JS = (PKG / "static" / "dropfiles.js").read_text(encoding="utf-8")


class DropScriptTest(PortalTest):
    def test_it_walks_folders_to_the_end_and_keeps_each_path(self):
        self.assertIn("webkitGetAsEntry", JS)
        self.assertRegex(JS, r"readEntries\(function \(batch\) \{\s*if \(!batch\.length\)")
        self.assertIn("f.pvPath = (entry.fullPath", JS)

    def test_a_drop_off_the_box_does_not_leave_the_page(self):
        self.assertRegex(JS, r"window\.addEventListener\(ev, function \(e\) \{ e\.preventDefault\(\)")

    def test_it_is_served(self):
        c = TestClient(appmod.app)
        self.addCleanup(c.close)
        self.assertEqual(c.get("/static/dropfiles.js").status_code, 200)


class PagesUseItTest(PortalTest):
    def test_register_a_run_takes_a_drop_and_uploads_its_paths(self):
        html = (PKG / "templates" / "new_run.html").read_text(encoding="utf-8")
        self.assertIn('<script src="/static/dropfiles.js"></script>', html)
        self.assertIn("pvDropZone(document.getElementById('up-drop'), onFiles)", html)
        self.assertIn("fd.append('relpath', pathOf(file))", html)
        self.assertIn("f.pvPath || f.webkitRelativePath || f.name", html)

    def test_the_no_login_upload_takes_a_drop_too(self):
        c = TestClient(appmod.app)
        self.addCleanup(c.close)
        html = c.get("/demo").text
        if 'id="anon-fastq"' not in html:          # uploads paused in this environment
            html = (PKG / "templates" / "demo.html").read_text(encoding="utf-8")
        self.assertIn('/static/dropfiles.js', html)
        self.assertTrue(re.search(r"pvDropZone\(anonPicker\.closest\('\.card'\)", html))
        self.assertIn("fd.append('relpath', anonPath(f))", html)


class FileBoxesTakeADropTest(PortalTest):
    def test_the_helper_fills_the_input_as_choosing_does(self):
        self.assertIn("window.pvDropInput = function (input, box)", JS)
        self.assertIn("input.files = dt.files;", JS)
        self.assertIn("input.dispatchEvent(new Event('change', { bubbles: true }));", JS)
        self.assertIn("pvDropZone(box, function (files)", JS)           # one drop handler
        self.assertIn("' can\\'t go here: ' + what", JS)
        self.assertIn("'Drop one file here, not '", JS)

    def test_each_sheet_and_reference_box_is_a_drop_zone(self):
        for page, wiring in (
                ("new_run.html", "['sheet-file', 'design-files', 'keep-sheet'].forEach(function (id) {\n"
                                 "    pvDropInput(document.getElementById(id));"),
                ("demo.html", "['anon-sheet', 'anon-designs'].forEach(function(id){ "
                              "pvDropInput(document.getElementById(id)); });"),
                ("run_detail.html", "['designs', 'sheet'].forEach(function (name) {\n"
                                    "  var input = document.querySelector('.refadd input[name=' + name + ']');\n"
                                    "  if (input) pvDropInput(input, input.closest('.card'));"),
                ("references.html", "['full_fasta', 'insert_fasta'].forEach(function (name) {\n"
                                    "  pvDropInput(document.querySelector('input[name=' + name + ']'));"),
                ("validate_design.html", "var input = document.querySelector('input[name=full_fasta]');\n"
                                         "  if (input) pvDropInput(input, input.closest('.card'));")):
            html = (PKG / "templates" / page).read_text(encoding="utf-8")
            self.assertIn('<script src="/static/dropfiles.js"></script>', html, page)
            self.assertIn(wiring, html, page)
        # each named input is there, with the types it takes
        for page, inputs in (("new_run.html", ('id="sheet-file"', 'id="design-files"', 'id="keep-sheet"')),
                             ("demo.html", ('id="anon-sheet"', 'id="anon-designs"')),
                             ("run_detail.html", ('name="designs"', 'name="sheet"')),
                             ("references.html", ('name="full_fasta"', 'name="insert_fasta"')),
                             ("validate_design.html", ('name="full_fasta"',))):
            html = (PKG / "templates" / page).read_text(encoding="utf-8")
            for attr in inputs:
                self.assertRegex(html, r'<input [^>]*' + re.escape(attr) + r'[^>]*accept="', (page, attr))

    def test_the_configure_screen_serves_it(self):
        run, _ = self.make_run(1)
        owner = self.db.get(appmod.models.User, run.owner_id)
        appmod.app.dependency_overrides[appmod.auth.current_user] = lambda: owner
        self.addCleanup(appmod.app.dependency_overrides.clear)
        c = TestClient(appmod.app)
        self.addCleanup(c.close)
        page = c.get(f"/runs/{run.id}").text                # not submitted: configure
        self.assertIn('id="references"', page)
        self.assertIn('<script src="/static/dropfiles.js"></script>', page)
        self.assertIn('name="designs"', page)
        self.assertIn('name="sheet"', page)


class _Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


# drops files on the /demo page's boxes as a browser does, then reports what each box holds
_DROPS = """<script>window.addEventListener('load',function(){
function file(n){return new File(['>a\\nACGT\\n'],n);}
function drag(el,files,kinds){var dt=new DataTransfer();files.forEach(function(f){dt.items.add(f);});
  kinds.forEach(function(k){el.dispatchEvent(new DragEvent(k,{bubbles:true,cancelable:true,dataTransfer:dt}));});}
var out={},sheet=document.getElementById('anon-sheet'),des=document.getElementById('anon-designs');
var sbox=sheet.closest('label'),card=sheet.closest('.card'),changes=0;
sheet.addEventListener('change',function(){changes++;});
function msg(el){var m=el.parentNode.querySelector('.drop-msg');return m&&m.style.display!=='none'?m.textContent:'';}
function names(el){return [].map.call(el.files,function(f){return f.name;});}
var steps=[
 function(){drag(card,[file('x.fastq')],['dragenter']);drag(sbox,[file('s.csv')],['dragenter']);
   out.lit=[sbox.classList.contains('dragover'),card.classList.contains('dragover')];
   drag(sbox,[file('s.csv')],['drop']);},
 function(){out.sheet=names(sheet);out.changes=changes;out.ok=msg(sheet);
   drag(sbox,[file('notes.docx')],['dragenter','drop']);},
 function(){out.bad=msg(sheet);out.kept=names(sheet);
   drag(sbox,[file('a.csv'),file('b.csv')],['dragenter','drop']);},
 function(){out.two=msg(sheet);
   drag(des.closest('label'),[file('a.fasta'),file('b.GBK'),file('c.pdf')],['dragenter','drop']);},
 function(){out.designs=names(des);out.left=msg(des);out.reads=window.anonDropped;
   document.body.setAttribute('data-probe',JSON.stringify(out));}];
(function next(){var f=steps.shift();if(!f)return;try{f();}catch(e){out.error=String(e);steps=[steps.pop()];}
  setTimeout(next,150);})();});</script>"""


@unittest.skipUnless(_chrome(), "no Chrome or Chromium to drop files in")
class DropInABrowserTest(PortalTest):
    def test_the_demo_pages_sheet_and_reference_boxes(self):
        c = TestClient(appmod.app)
        self.addCleanup(c.close)
        with mock.patch.object(appmod, "_anon_uploads_paused", return_value=False):
            page = c.get("/demo").text                  # not paused by this disk's use
        self.assertIn('id="anon-sheet"', page)
        tmp = temp_dir(self)
        shutil.copytree(PKG / "static", tmp / "static")
        (tmp / "demo.html").write_text(page.replace("</body>", _DROPS + "</body>"), encoding="utf-8")
        server = http.server.ThreadingHTTPServer(
            ("127.0.0.1", 0), functools.partial(_Quiet, directory=str(tmp)))
        threading.Thread(target=server.serve_forever, daemon=True).start()
        try:
            dom = subprocess.run(
                [_chrome(), "--headless", "--no-sandbox", "--disable-gpu",
                 "--virtual-time-budget=5000", "--dump-dom",
                 f"http://127.0.0.1:{server.server_address[1]}/demo.html"],
                capture_output=True, text=True, timeout=120).stdout
        finally:
            server.shutdown()
            server.server_close()
        self.assertIn('data-probe="', dom, "the drops never ran")
        out = json.loads(_html.unescape(dom.split('data-probe="', 1)[1].split('"', 1)[0]))
        self.assertNotIn("error", out, out.get("error"))
        self.assertEqual(out["lit"], [True, False], "only the box under the file is lit")
        self.assertEqual((out["sheet"], out["changes"], out["ok"]), (["s.csv"], 1, ""))
        self.assertEqual(out["bad"], "notes.docx can't go here: this box takes .csv files.")
        self.assertEqual(out["kept"], ["s.csv"])
        self.assertEqual(out["two"], "Drop one file here, not 2.")
        self.assertEqual(out["designs"], ["a.fasta", "b.GBK"])
        self.assertTrue(out["left"].startswith("Left out c.pdf: this box takes .fasta, .fa,"), out["left"])
        self.assertIsNone(out["reads"], "the reads box didn't take the drop")


class RetryTest(PortalTest):
    """A dropped connection is retried instead of losing the whole upload (16 Oct 2026: three
    files at once came back 400 with an empty body from the web server in front of the portal,
    and the page cancelled an upload of 413 files). RetryInABrowserTest below runs it against a
    scripted server (#21)."""

    def test_the_helper_retries_only_failures_without_a_portal_message(self):
        self.assertIn("window.pvSendFile = function (url, makeForm, name, onRetry, signal)", JS)
        self.assertIn("var RETRY_WAITS = [2000, 5000, 15000, 30000, 60000];", JS)
        self.assertIn("if (msg && !RETRY_STATUS[r.status]) throw { final: true, message: msg };", JS)
        self.assertIn("the connection dropped while uploading it", JS)

    def test_both_upload_pages_send_files_through_it(self):
        for page, url in (("new_run.html", "'/runs/upload/' + token + '/file'"),
                          ("demo.html", "'/demo/upload/' + token + '/file'")):
            html = (PKG / "templates" / page).read_text(encoding="utf-8")
            self.assertIn("pvSendFile(" + url, html, page)
            self.assertNotRegex(html, r"fetch\('/(runs|demo)/upload/' \+ token \+ '/file'", page)


class _Scripted(http.server.BaseHTTPRequestHandler):
    """POST /<a,b,c>: answers each try at that path with the next step of its script: ok (200
    with JSON), e400 (400 with no body, as the web server in front of the portal sent), refuse
    (400 with the portal's JSON message), 502, or drop (the connection closed, no answer). The
    page and the script are served on GET."""
    hits: dict = {}
    files: dict = {}

    def log_message(self, *args):
        pass

    def do_GET(self):
        body = self.files.get(self.path)
        self.send_response(200 if body else 404)
        self.send_header("Content-Type", "text/html" if self.path.endswith(".html")
                         else "application/javascript")
        self.end_headers()
        self.wfile.write((body or "").encode())

    def do_POST(self):
        self.rfile.read(int(self.headers.get("Content-Length") or 0))
        steps = self.path.strip("/").split(",")
        n = self.hits[self.path] = self.hits.get(self.path, 0) + 1
        step = steps[min(n, len(steps)) - 1]
        if step == "drop":
            self.close_connection = True
            self.connection.shutdown(2)
            return
        code, body = {"ok": (200, '{"saved": %d}' % n), "e400": (400, ""),
                      "refuse": (400, '{"detail": "not a FASTQ file"}'), "502": (502, "")}[step]
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body.encode())


# each case in turn (the wait after a drop is shared by every file, so not at once); what each
# came to, and the retries it reported, into data-probe for --dump-dom
_SENDS = """<!doctype html><html><body><script src="/dropfiles.js"></script><script>
var cases = %s, out = {};
function form(){ var f = new FormData(); f.append('file', new Blob(['@r1\\nACGT\\n+\\nIIII\\n']), 'a.fastq'); return f; }
(function next(){
  var c = cases.shift();
  if (!c) { document.body.setAttribute('data-probe', JSON.stringify(out)); return; }
  var tries = [], ctl = c.abort ? new AbortController() : null;
  window.pvSendFile('/' + c.script, form, 'a.fastq', function(name, n){
    tries.push(n); if (ctl) ctl.abort(); }, ctl && ctl.signal)
    .then(function(j){ out[c.name] = {ok: j, tries: tries}; },
          function(e){ out[c.name] = {error: e.message, paused: !!e.paused, aborted: !!e.aborted, tries: tries}; })
    .then(next);
})();
</script></body></html>"""


@unittest.skipUnless(_chrome(), "no Chrome or Chromium to run the upload script")
class RetryInABrowserTest(unittest.TestCase):
    """pvSendFile in headless Chrome against a scripted server: virtual time runs the waits
    between tries (about 2 minutes in all when the connection never comes back) at once."""

    CASES = [
        {"name": "first_try", "script": "ok"},
        {"name": "two_empty_400s", "script": "e400,e400,ok"},
        {"name": "refused", "script": "refuse,ok"},
        {"name": "gateway", "script": "502,ok"},
        {"name": "dropped_then_back", "script": "drop,ok"},
        {"name": "never_back", "script": "drop"},
        {"name": "stopped", "script": "502", "abort": True},
    ]

    def test_it_retries_what_the_portal_did_not_refuse(self):
        _Scripted.hits = {}
        _Scripted.files = {"/dropfiles.js": JS, "/sends.html": _SENDS % json.dumps(self.CASES)}
        server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _Scripted)
        threading.Thread(target=server.serve_forever, daemon=True).start()
        try:
            dom = subprocess.run(
                [_chrome(), "--headless", "--no-sandbox", "--disable-gpu",
                 "--virtual-time-budget=600000", "--dump-dom",
                 f"http://127.0.0.1:{server.server_address[1]}/sends.html"],
                capture_output=True, text=True, timeout=180).stdout
        finally:
            server.shutdown()
            server.server_close()
        self.assertIn('data-probe="', dom, "the sends never finished")
        out = json.loads(_html.unescape(dom.split('data-probe="', 1)[1].split('"', 1)[0]))
        hits = {k.strip("/"): v for k, v in _Scripted.hits.items()}
        self.assertEqual(out["first_try"], {"ok": {"saved": 1}, "tries": []})
        self.assertEqual(out["two_empty_400s"], {"ok": {"saved": 3}, "tries": [1, 2]})
        # the portal's own refusal explains itself: no second try
        self.assertEqual(out["refused"]["error"], "not a FASTQ file")
        self.assertEqual((out["refused"]["tries"], hits["refuse,ok"]), ([], 1))
        self.assertEqual(out["gateway"], {"ok": {"saved": 2}, "tries": [1]})
        self.assertEqual(out["dropped_then_back"], {"ok": {"saved": 2}, "tries": [1]})
        # a connection that never comes back: six tries, then paused for Resume, not lost
        never = out["never_back"]
        self.assertTrue(never["paused"])
        self.assertEqual((never["tries"], hits["drop"]), ([1, 2, 3, 4, 5], 6))
        self.assertIn("a.fastq: the connection dropped while uploading it (tried 6 times", never["error"])
        # stopped by the page (Cancel) while waiting to try again: stopped, not paused
        self.assertEqual((out["stopped"]["aborted"], out["stopped"]["paused"]), (True, False))
        self.assertEqual(hits["502"], 1)
