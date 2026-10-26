"""The plasmid map's box fits its feature labels.

Labels sit outside the ring; on the left they run leftwards from about x = 22 of a fixed
0-400 box, so a long name was cut off at the edge ("AmpR promoter" showed as "romoter" on the
demo report). The box now widens, symmetrically so the circle stays centred, to fit the
longest label. (No JavaScript runtime in the suite: this checks the template; the demo map
was checked by screenshot.)

Run:  python -m unittest tests.test_map_labels -v
"""

from __future__ import annotations

import re
import unittest
from pathlib import Path


class TestMapLabels(unittest.TestCase):
    def setUp(self):
        from plasvalidate.report import generate_report as gr
        self.tpl = (Path(gr.__file__).parent / "report_template.html").read_text(encoding="utf-8")

    def test_the_map_box_is_not_fixed(self):
        self.assertNotIn('class="pmap" viewBox="0 0 400 400"', self.tpl)

    def test_it_grows_to_the_labels_on_both_sides(self):
        # (1.2: each label's x is worked out before the labels are spaced, as l.x)
        self.assertRegex(self.tpl, r"bx1=Math\.max\(bx1,l\.x\+tw\)")
        self.assertRegex(self.tpl, r"bx0=Math\.min\(bx0,l\.x-tw\)")
        self.assertTrue(re.search(r"viewBox=\"'\+\(-pad\)", self.tpl))


if __name__ == "__main__":
    unittest.main()
