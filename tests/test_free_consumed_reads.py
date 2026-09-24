"""Freeing a stage's read copy once the next stage has consumed it.

The portal's scratch is tmpfs (RAM), so the concat copy (~250 MB per running barcode) is
dead weight after trim has written its own filtered copy. It cannot simply be deleted: the
progress line and the report stepper both treat an EMPTY stage directory as "never ran", so
a marker file has to stay behind.

The portal side (its worker really does switch this on, and writes plain intermediates) is
tested against the real worker in tests_web/test_wse_portal_job_config.py.

Run:  python -m unittest tests.test_free_consumed_reads -v
"""
from __future__ import annotations

import unittest
from pathlib import Path

from validation_engine.pipeline import _free_stage_reads

from tests._support import temp_dir


class TestFreeStageReads(unittest.TestCase):
    def _stage(self, names):
        d = temp_dir(self)
        for n in names:
            (d / n).write_bytes(b"x" * 1024)
        return d

    def test_fastqs_go_and_a_marker_stays(self):
        d = self._stage(["barcode01.fastq", "barcode01.fastq.gz"])
        freed = _free_stage_reads(d, "barcode01")
        self.assertEqual(freed, 2048)
        names = sorted(p.name for p in d.iterdir())
        self.assertEqual(names, ["freed_summary.tsv"])
        self.assertTrue(any(p.iterdir() for p in [d]))          # the "stage ran" test
        body = (d / "freed_summary.tsv").read_text()
        self.assertIn("barcode01\t2\t2048", body)

    def test_other_barcodes_and_non_fastq_files_are_kept(self):
        d = self._stage(["barcode01.fastq", "barcode02.fastq", "stats.tsv"])
        _free_stage_reads(d, "barcode01")
        self.assertEqual(sorted(p.name for p in d.iterdir()),
                         ["barcode02.fastq", "freed_summary.tsv", "stats.tsv"])

    def test_nothing_to_free_writes_no_marker(self):
        d = self._stage(["stats.tsv"])
        self.assertEqual(_free_stage_reads(d, "barcode01"), 0)
        self.assertEqual(sorted(p.name for p in d.iterdir()), ["stats.tsv"])

    def test_missing_dir_is_harmless(self):
        self.assertEqual(_free_stage_reads(Path("/nonexistent/stage"), "barcode01"), 0)


class TestConfigDefaults(unittest.TestCase):
    def test_off_by_default_for_the_cli(self):
        from validation_engine.config import PipelineConfig
        self.assertFalse(PipelineConfig().free_consumed_reads)
