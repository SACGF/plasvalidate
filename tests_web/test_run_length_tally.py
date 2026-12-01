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

    # 1.3.5: a run length the reads don't settle leaves a MATCH, with a note
    def test_the_class(self):
        job = models.Job(status=models.JOB_DONE, verdict="WARN")
        rc = services.reference_class
        self.assertEqual(rc(self.rr(), job), "match")
        self.assertEqual(rc(self.rr(n_differences=2, likely_artifacts=1), job), "differs")
        self.assertEqual(rc(self.rr(n_differences=2, likely_artifacts=2), job), "match")

    def test_the_note(self):
        from validation_engine.reference_validation import validation
        self.assertEqual(validation(self.rr())["notes"], ["1 run length unresolved"])

    def test_the_pages_word_it_too(self):
        js = (PKG / "static" / "console.js").read_text(encoding="utf-8")
        self.assertIn("key !== 'match'", js)
        report = (PKG / "report" / "src" / "report.js").read_text(encoding="utf-8")
        self.assertIn("mut='Run length unresolved", report)


if __name__ == "__main__":
    import unittest
    unittest.main()
