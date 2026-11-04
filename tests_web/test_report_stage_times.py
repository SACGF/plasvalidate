"""The report's stage times stay in order when a stage folder changes after the run.

01_concat is a folder marker, and deleting its reads after the run (the benchmark's prune,
the portal's candidate scratch) moved its mtime past every later stage: the later stages
showed 0 s and a run without _start.json showed a negative "Total elapsed".

Run (web env, repo root):  python -m unittest tests_web.test_report_stage_times -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports

import json
import os
import tempfile
import unittest
from pathlib import Path

from plasvalidate.report import generate_report as G

T0 = 1_700_000_000.0


class StageTimesTest(unittest.TestCase):
    def _run(self, *, start: bool) -> Path:
        d = Path(tempfile.mkdtemp())
        marks = {"01_concat": 10, "03_trim/stats.tsv": 20, "04_predict/predicted_sizes.tsv": 25,
                 "05_subsample/subsample_summary.tsv": 30,
                 "06_assemble/assembly_summary.tsv": 100,
                 "09_polish/polish_summary.tsv": 130,
                 "11_annotate/annotation_summary.tsv": 160}
        for rel, t in marks.items():
            p = d / rel
            if rel == "01_concat":
                p.mkdir(parents=True)
            else:
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text("x\n")
            os.utime(p, (T0 + t, T0 + t))
        if start:
            (d / "_start.json").write_text(json.dumps({"t": T0}))
        os.utime(d / "01_concat", (T0 + 1000, T0 + 1000))     # reads pruned after the run
        return d

    def test_pruned_concat_without_start_marker(self):
        times, total, _ = G._stage_times(self._run(start=False))
        self.assertEqual(total, 140.0)                   # concat capped at trim's end
        self.assertEqual(times["assemble"], 70.0)
        self.assertTrue(all(v >= 0 for v in times.values()))

    def test_pruned_concat_with_start_marker(self):
        times, total, start = G._stage_times(self._run(start=True))
        self.assertEqual(start, T0)
        self.assertEqual(total, 160.0)
        self.assertEqual(times["concat"], 20.0)          # capped at trim's end
        self.assertEqual(times["trim"], 0.0)
        self.assertEqual(times["assemble"], 70.0)
        self.assertEqual(times["annotate"], 30.0)


if __name__ == "__main__":
    unittest.main()
