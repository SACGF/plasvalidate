"""The report says which reads refine realigned from the run's own settings, not a fixed 600x.

Run:  python -m unittest tests.test_refine_subtitle -v
"""

from __future__ import annotations

import json
import unittest
from pathlib import Path

from tests._support import temp_dir


class TestRefineSubtitle(unittest.TestCase):
    def test_the_report_data_carries_the_runs_refine_settings(self):
        from plasvalidate.report import generate_report as gr
        d = temp_dir(self)
        (d / "qc_config.json").write_text(json.dumps(
            {"refine_selection": "v3", "refine_strand_x": 450.0, "refine_max_coverage": 1000.0}))
        data = gr.extract(d, "barcode01")
        self.assertEqual((data["params"]["refine_selection"], data["params"]["refine_strand_x"]),
                         ("v3", 450.0))

    def test_the_template_builds_the_subtitle_from_them(self):
        from plasvalidate.report import generate_report as gr
        tpl = (Path(gr.__file__).parent / "report_template.html").read_text(encoding="utf-8")
        self.assertIn("P.refine_strand_x", tpl)
        self.assertIn("P.refine_max_coverage", tpl)
        self.assertNotIn("about 600x each", tpl)


if __name__ == "__main__":
    unittest.main()
