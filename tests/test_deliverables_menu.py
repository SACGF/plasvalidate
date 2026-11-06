"""The run table's "⋯" deliverables menu isn't clipped by the table's scroll box (#60).

The table sits in .tblwrap{overflow-x:auto}, which also clips below its edge, so on a one- or
two-sample run, or the last rows of any, only the menu's first item showed. The menu is now
fixed, placed from its button by console.js when it opens (upward when there's more room
above). Checked in the headless browser on 1-, 2- and 96-sample runs at 1280, 1024 and 390 px;
this guards the pieces that make it work.

Run:  python -m unittest tests.test_deliverables_menu -v
"""

from __future__ import annotations

import re
import unittest
from pathlib import Path

STATIC = Path(__file__).resolve().parents[1] / "plasvalidate" / "static"


class DeliverablesMenuTest(unittest.TestCase):
    def test_the_menu_is_fixed_not_absolute(self):
        css = (STATIC / "app.css").read_text()
        rule = re.search(r"\.dlmenu\{([^}]*)\}", css).group(1)
        self.assertIn("position:fixed", rule)
        self.assertNotIn("absolute", rule)

    def test_console_places_it_when_it_opens_and_on_scroll(self):
        js = (STATIC / "console.js").read_text()
        self.assertIn("function _placeDlmenu(d)", js)
        # 'toggle' doesn't bubble: it has to be caught on the way down
        self.assertRegex(js, r"addEventListener\('toggle', function \(e\) \{[^}]*_placeDlmenu[^}]*\}, true\)")
        self.assertIn("window.addEventListener('resize', _placeOpenDlmenus)", js)
        self.assertIn("document.addEventListener('scroll', _placeOpenDlmenus, true)", js)

    def test_escape_still_closes_it_and_returns_focus(self):
        js = (STATIC / "console.js").read_text()
        esc = js[js.index("if (e.key !== 'Escape') return;"):]
        self.assertIn("d.open = false", esc[:400])
        self.assertIn("d.querySelector('summary').focus()", esc[:400])


if __name__ == "__main__":
    unittest.main()
