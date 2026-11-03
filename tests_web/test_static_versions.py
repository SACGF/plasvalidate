"""A release's scripts and stylesheet are fetched afresh, not drawn from a browser's cache.

After 1.2.4 was deployed the run page came out new, but the browser kept its 1.2.3 console.js
and app.css, whose live update drew the old run table (the size range, the wide Deliverables,
a wrapped verdict) until a hard reload. Every link to them now carries the version.

Run (web env, repo root):  python -m unittest tests_web.test_static_versions -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import re
import unittest
from pathlib import Path

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from validation_engine import __version__

from tests_web.harness import PortalTest

TEMPLATES = Path(webapp.__file__).parent / "templates"


class StaticVersionTest(PortalTest):
    def test_every_link_to_a_script_or_stylesheet_carries_the_version(self):
        for page in sorted(TEMPLATES.glob("*.html")):
            text = page.read_text(encoding="utf-8")
            bare = re.findall(r'(?:src|href)="/static/[a-z_]+\.(?:js|css)"', text)
            self.assertEqual(bare, [], page.name)

    def test_a_page_asks_for_this_releases_files(self):
        c = TestClient(webapp.app)
        self.addCleanup(c.close)
        page = c.get("/login").text
        self.assertIn(f'href="/static/app.css?v={__version__}"', page)
        # and the file is served with the version on
        self.assertEqual(c.get(f"/static/app.css?v={__version__}").status_code, 200)


if __name__ == "__main__":
    unittest.main()
