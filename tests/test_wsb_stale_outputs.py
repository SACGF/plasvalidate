"""Re-running into an existing output folder must not reuse the earlier run's results.

run_barcode used to write over a subtree without clearing it, and the final-sequence pick is
"the most-processed stage that has a FASTA": a 10b_polish left by an earlier run that DID
rotate out-ranked this run's own sequence, a 12_variants left by a run with --references was
still reported after a run without, a 02_filter left by a run with a host reference fed trim
in a run without one, and Medaka reused a stale .fai beside a changed draft and failed. The
published top level had the same problem: a summary no subtree produces any more was never
removed. A stage now clears its own directory and every later stage's before it runs;
``--start`` keeps the stages before it.

Run:  python -m unittest tests.test_wsb_stale_outputs -v
"""

from __future__ import annotations

import shutil
import tempfile
import unittest
from pathlib import Path

from validation_engine import pipeline
from validation_engine.config import PipelineConfig

try:
    from test_wsb_pipeline_wiring import BC, FakeStages, _seq, run_barcode
except ImportError:                                   # run as tests.test_wsb_stale_outputs
    from tests.test_wsb_pipeline_wiring import BC, FakeStages, _seq, run_barcode


class _Tmp(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.root, ignore_errors=True)
        self.sub = self.root / "subtree"

    def d(self, stage: str) -> Path:
        return self.sub / pipeline._DIRS[stage]


class TestRerunIntoTheSameSubtree(_Tmp):
    def test_a_stale_repolish_does_not_win_the_final_pick(self):
        run_barcode(FakeStages(rotate=True), self.sub,
                    PipelineConfig(repolish=True))                  # leaves 10b_polish
        self.assertTrue(self.d("repolish").is_dir())
        f = FakeStages(rotate=False)                              # this run doesn't rotate
        res = run_barcode(f, self.sub)
        self.assertFalse(self.d("repolish").exists())
        self.assertEqual(f.call("annotate")["final_dir"], self.d("reorient"))
        self.assertEqual(res.length, len(_seq(self.d("reorient"))))

    def test_stale_variants_are_not_reported_after_a_run_without_references(self):
        refs = self.root / "refs"
        refs.mkdir()
        run_barcode(FakeStages(), self.sub, references=refs)
        self.assertTrue(self.d("variants").is_dir())
        run_barcode(FakeStages(), self.sub)
        self.assertFalse(self.d("variants").exists())

    def test_stale_host_filtered_reads_do_not_feed_trim(self):
        host = self.root / "host.fa"
        host.write_text(">h\nACGT\n")
        run_barcode(FakeStages(), self.sub, host_reference=host)
        f = FakeStages()
        run_barcode(f, self.sub)
        self.assertEqual(f.call("trim")["input_dir"], self.d("concat"))
        self.assertFalse(self.d("filter").exists())

    def test_a_stale_draft_index_is_removed(self):
        run_barcode(FakeStages(), self.sub)
        stale = self.d("refine") / f"{BC}.fasta.fai"
        stale.write_text("stale index\n")
        run_barcode(FakeStages(), self.sub)
        self.assertFalse(stale.exists())

    def test_leftover_subsample_draws_are_removed(self):
        run_barcode(FakeStages(), self.sub)
        leftover = self.d("subsample") / f"{BC}.sub25.fastq.gz"
        leftover.parent.mkdir(parents=True, exist_ok=True)
        leftover.write_text("x")
        run_barcode(FakeStages(), self.sub, start="assemble")      # the adaptive unit redraws
        self.assertFalse(leftover.exists())

    def test_root_level_files_are_left_alone(self):
        self.sub.mkdir(parents=True)
        sheet = self.sub / "sample_sheet.csv"               # the portal writes this before a run
        sheet.write_text("barcode,alias\n")
        run_barcode(FakeStages(), self.sub)
        self.assertTrue(sheet.exists())


class TestResumeKeepsEarlierStages(_Tmp):
    def test_start_at_polish_keeps_refine_and_clears_everything_after(self):
        run_barcode(FakeStages(rotate=True), self.sub, PipelineConfig(repolish=True))
        keep = self.d("refine") / "keep.me"
        keep.write_text("x")
        stale = {s: self.d(s) / "stale.txt" for s in
                 ("polish", "reorient", "repolish", "annotate", "support")}
        for p in stale.values():
            p.write_text("x")
        for extra in ("14_heterogeneity", "15_structural"):
            (self.sub / extra / "stale.txt").write_text("x")
        run_barcode(FakeStages(rotate=True), self.sub, start="polish")
        self.assertTrue(keep.exists())
        for stage, p in stale.items():
            self.assertFalse(p.exists(), stage)
        for extra in ("14_heterogeneity", "15_structural"):
            self.assertFalse((self.sub / extra / "stale.txt").exists(), extra)


class TestPublishDropsStaleTopLevelResults(_Tmp):
    def _subtree(self, out: Path, *, variants: bool, repolish: bool) -> Path:
        sub = out / "barcodes" / BC
        (sub / "09_polish").mkdir(parents=True, exist_ok=True)
        (sub / "09_polish" / f"{BC}.fasta").write_text(f">{BC}\nACGT\n")
        (sub / "09_polish" / "polish_summary.tsv").write_text(f"barcode\tstatus\n{BC}\tok\n")
        if variants:
            (sub / "12_variants").mkdir(exist_ok=True)
            (sub / "12_variants" / "variant_summary.tsv").write_text(f"barcode\tstatus\n{BC}\tok\n")
        else:
            shutil.rmtree(sub / "12_variants", ignore_errors=True)
        if repolish:
            (sub / "10b_polish").mkdir(exist_ok=True)
            (sub / "10b_polish" / f"{BC}.fasta").write_text(f">{BC}\nTTTT\n")
        else:
            shutil.rmtree(sub / "10b_polish", ignore_errors=True)
        return sub

    def test_a_summary_no_subtree_produces_any_more_is_removed(self):
        out = self.root / "run"
        self._subtree(out, variants=True, repolish=False)
        pipeline.publish(out)
        self.assertTrue((out / "12_variants" / "variant_summary.tsv").exists())
        self._subtree(out, variants=False, repolish=False)
        pipeline.publish(out)
        self.assertFalse((out / "12_variants" / "variant_summary.tsv").exists())

    def test_a_barcodes_stale_published_artefact_is_removed(self):
        out = self.root / "run"
        self._subtree(out, variants=False, repolish=True)
        pipeline.publish(out)
        self.assertTrue((out / "10b_polish" / f"{BC}.fasta").exists())
        self._subtree(out, variants=False, repolish=False)
        pipeline.publish(out)
        self.assertFalse((out / "10b_polish" / f"{BC}.fasta").exists())
        self.assertTrue((out / "09_polish" / f"{BC}.fasta").exists())

    def test_another_barcodes_artefacts_are_kept(self):
        out = self.root / "run"
        self._subtree(out, variants=False, repolish=True)
        (out / "10b_polish").mkdir(parents=True, exist_ok=True)
        other = out / "10b_polish" / f"{BC}0.fasta"          # barcode070 must not match barcode07
        other.write_text(">x\nA\n")
        pipeline.publish(out)
        self.assertTrue(other.exists())


if __name__ == "__main__":
    unittest.main()
