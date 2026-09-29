"""The cookie notice goes away when OK is clicked, and stays away.

It was shown with the ``hidden`` attribute, but its inline ``display:flex`` overrides
``hidden``, so it showed on every page even after OK, and OK did nothing visible. It is now
shown and hidden through ``style.display``.

Run:  python -m unittest tests_web.test_cookie_banner -v
"""

from __future__ import annotations

import re
import unittest
from pathlib import Path

BASE = Path(__file__).resolve().parents[1] / "plasvalidate" / "templates" / "base.html"


class CookieBannerTest(unittest.TestCase):
    def setUp(self):
        html = BASE.read_text(encoding="utf-8")
        self.tag = re.search(r'<div id="cookie-consent"[^>]*>', html).group(0)
        self.script = html[html.index("dismissCookieConsent"):]

    def test_it_starts_hidden_by_its_style_not_the_hidden_attribute(self):
        self.assertIn("display:none", self.tag)
        self.assertNotIn("display:flex", self.tag)
        self.assertNotRegex(self.tag, r"\shidden[\s>]")

    def test_ok_hides_it_through_its_style(self):
        self.assertIn("style.display='none'", self.script.replace('"', "'").replace(" = ", "="))
        self.assertIn("style.display='flex'", self.script.replace('"', "'").replace(" = ", "="))


if __name__ == "__main__":
    unittest.main()
