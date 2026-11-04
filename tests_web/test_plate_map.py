"""The plate map on the run page (#15): the run's samples as a 96-well plate, each well's
verdict and design, drawn by console.js from the table's own rows.

Run (web env, repo root):  python -m unittest tests_web.test_plate_map -v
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

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models

from tests._support import temp_dir
from tests.test_report_js import _chrome
from tests_web.harness import PortalTest
from tests_web.test_drag_drop import _Quiet

PKG = Path(webapp.__file__).parent

# after console.js has drawn the plate (the page opened at #plate), the wells as data-probe
_PROBE = """<script>window.addEventListener('load',function(){setTimeout(function(){
var w=[].map.call(document.querySelectorAll('.pgrid .well'),function(x){return [x.className,x.textContent,x.getAttribute('title')];});
document.body.setAttribute('data-probe',JSON.stringify({wells:w,pressed:document.querySelector('.platebtn').getAttribute('aria-pressed'),
  key:[].map.call(document.querySelectorAll('.plegd'),function(x){return x.textContent;})}));},300);});</script>"""


class _PlateRun(PortalTest):
    def setUp(self):
        super().setUp()
        self.run_, self.samples = self.make_run(3, job_status=models.JOB_DONE)
        self.samples[2].barcode = "barcode09"                  # down the first column, then A2
        for s, verdict, ref in zip(self.samples, ("PASS", "FAIL", "WARN"), ("pA", "pA", "pB")):
            s.job.verdict = verdict
            s.job.reference_result = json.dumps({"name": ref, "aligned": True, "identity": 100.0,
                                                 "n_differences": 0, "status": "ok"})
        self.run_.submitted = True
        self.db.commit()
        owner = self.db.get(models.User, self.run_.owner_id)
        webapp.app.dependency_overrides[auth.current_user] = lambda: owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)


class PlateMarkupTest(_PlateRun):
    def test_the_run_page_offers_it(self):
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn(f'class="ghost platebtn" data-run="{self.run_.id}" aria-pressed="false"', page)
        self.assertIn(f'<div class="plate" id="plate-{self.run_.id}" hidden></div>', page)
        self.assertIn(f'<tr id="srow-{self.samples[0].id}"', page)


@unittest.skipUnless(_chrome(), "no Chrome or Chromium to draw the plate")
class PlateInABrowserTest(_PlateRun):
    def test_each_sample_in_its_well(self):
        page = self.client.get(f"/runs/{self.run_.id}").text
        page = re.sub(r'(src|href)="/static/', r'\1="static/', page)
        tmp = temp_dir(self)
        shutil.copytree(PKG / "static", tmp / "static")
        (tmp / "run.html").write_text(page.replace("</body>", _PROBE + "</body>"), encoding="utf-8")
        server = http.server.ThreadingHTTPServer(
            ("127.0.0.1", 0), functools.partial(_Quiet, directory=str(tmp)))
        threading.Thread(target=server.serve_forever, daemon=True).start()
        try:
            dom = subprocess.run(
                [_chrome(), "--headless", "--no-sandbox", "--disable-gpu",
                 "--virtual-time-budget=5000", "--dump-dom",
                 f"http://127.0.0.1:{server.server_address[1]}/run.html#plate"],
                capture_output=True, text=True, timeout=120).stdout
        finally:
            server.shutdown()
            server.server_close()
        self.assertIn('data-probe="', dom, "the plate was never drawn")
        out = json.loads(_html.unescape(dom.split('data-probe="', 1)[1].split('"', 1)[0]))
        self.assertEqual(out["pressed"], "true")
        wells = out["wells"]
        self.assertEqual(len(wells), 96)
        filled = {t.split(" · ")[0]: (c, n) for c, n, t in wells if "wempty" not in c}
        self.assertEqual(sorted(filled), ["A1", "A2", "B1"])           # barcode09 heads column 2
        self.assertIn("v-pass", filled["A1"][0])
        self.assertIn("v-fail", filled["B1"][0])
        self.assertIn("v-warn", filled["A2"][0])
        self.assertEqual([filled[w][1] for w in ("A1", "B1", "A2")], ["1", "1", "2"])   # design keys
        self.assertEqual(out["key"], ["1 pA 2", "2 pB 1"])


if __name__ == "__main__":
    unittest.main()
