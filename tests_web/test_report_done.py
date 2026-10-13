"""A report is only 'done' once the barcode's run has ended.

Stage 13 (support) runs after annotate but has no stepper entry, so the live view stopped
polling at annotate and finished WITHOUT the base-support viewer; waiting for the track fixed
that, but the mixed-clone and structural checks finish seconds after it, and a barcode too
thin to assemble never writes it. The pipeline writes _timings.json when a barcode ends,
however it ends, and the report waits for that.

Run (web env, repo root):  python -m unittest tests_web.test_report_done -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports

import json
import os
import tempfile
import unittest
from pathlib import Path

from plasvalidate.report import generate_report as G


class ReportDoneTest(unittest.TestCase):
    # A finished benchmark barcode (FBC24981 barcode09, sup) on the local machine, if any.
    SRC = Path(os.environ.get("PLASVALIDATE_BENCH_BARCODE", "/nonexistent"))

    def setUp(self):
        if not self.SRC.is_dir():
            self.skipTest("benchmark subtree not available")

    def _subtree(self, *, support: bool, base_support_enabled: bool = True,
                 finished: bool = True) -> Path:
        """A real finished barcode's summary files (the small TSVs the report reads),
        copied so the fixture can't drift from the pipeline's actual output. Without
        *finished*, the end-of-run marker is left out: the run is still going."""
        import json
        import shutil
        d = Path(tempfile.mkdtemp()) / "barcode09"
        d.mkdir(parents=True)
        for src in self.SRC.rglob("*"):
            if not src.is_file():
                continue
            rel = src.relative_to(self.SRC)
            if rel.parts[0] == "13_support" and not support:
                continue
            if rel.name == "_timings.json" and not finished:
                continue
            if src.suffix in (".tsv", ".json", ".fasta", ".csv"):
                (d / rel).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(src, d / rel)
        (d / "01_concat").mkdir(parents=True, exist_ok=True)
        (d / "01_concat" / "freed_summary.tsv").write_text(
            "barcode\tfiles_freed\tbytes_freed\nbarcode09\t1\t1\n")
        cfg = json.loads((d / "qc_config.json").read_text())
        cfg["report_base_support"] = base_support_enabled
        (d / "qc_config.json").write_text(json.dumps(cfg))
        return d

    def test_not_done_while_the_run_is_going(self):
        self.assertFalse(G.extract(self._subtree(support=False, finished=False),
                                   "barcode09")["_done"])

    def test_the_support_track_alone_is_not_the_end(self):
        self.assertFalse(G.extract(self._subtree(support=True, finished=False),
                                   "barcode09")["_done"])

    def test_done_once_the_run_ends(self):
        self.assertTrue(G.extract(self._subtree(support=True), "barcode09")["_done"])

    def test_done_without_support_when_the_viewer_is_switched_off(self):
        d = self._subtree(support=False, base_support_enabled=False)
        self.assertTrue(G.extract(d, "barcode09")["_done"])

