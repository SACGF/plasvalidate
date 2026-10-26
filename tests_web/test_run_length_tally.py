"""The run page counts a clone whose only "differences" are long runs' lengths the reads don't
settle apart from real differences (see tests.test_unresolved_run for the rule itself).

Run (web env, repo root):  python -m unittest tests_web.test_run_length_tally -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

from pathlib import Path

from plasvalidate import app as webapp
from plasvalidate import models, services

from tests_web.harness import PortalTest

PKG = Path(webapp.__file__).parent


class TallyTest(PortalTest):
    def rr(self, **kw):
        base = {"aligned": True, "status": "ok", "n_differences": 1, "likely_artifacts": 1,
                "unresolved_runs": 1, "verdict": "WARN"}
        base.update(kw)
        return base

    def test_the_class(self):
        job = models.Job(status=models.JOB_DONE, verdict="WARN")
        rc = services.reference_class
        self.assertEqual(rc(self.rr(), job), "run_length")
        self.assertEqual(rc(self.rr(n_differences=2, likely_artifacts=1), job), "differs")
        self.assertEqual(rc(self.rr(n_differences=2, likely_artifacts=2), job), "read_errors")

    def test_the_words(self):
        t = {k: 0 for k, _a, _b in services.REFERENCE_CLASSES}
        t.update(identical=1, run_length=2)
        self.assertEqual(webapp._ref_tally_text(t),
                         '<span class="ok">1 identical</span> · <span class="warn">2 match apart '
                         "from a run length the reads can't settle</span>")

    def test_the_pages_word_it_too(self):
        js = (PKG / "static" / "console.js").read_text(encoding="utf-8")
        self.assertIn("key === 'run_length'", js)
        report = (PKG / "report" / "src" / "report.js").read_text(encoding="utf-8")
        self.assertIn("mut='Run length unresolved", report)


if __name__ == "__main__":
    import unittest
    unittest.main()
