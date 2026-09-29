"""A fastq_pass folder can be dragged onto either upload box.

The Register a run box looked like a drop zone but had no drop handling, so a dragged folder
did nothing (or the browser opened the file). static/dropfiles.js walks a dropped folder and
records each file's path within it, as the folder picker's webkitRelativePath does, so
barcodes are found the same way; both upload pages use it. (No JavaScript runtime here: these
check the wiring; the walk itself was checked by dragging a folder in a browser, 29 Sep 2026.)

Run:  python -m unittest tests_web.test_drag_drop -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import re
from pathlib import Path

from fastapi.testclient import TestClient
from tests_web.harness import PortalTest

from plasvalidate import app as appmod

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
