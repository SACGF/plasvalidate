"""Feature 08 - rotate-then-repolish (2nd Medaka pass after rotation).

Tool-free: Medaka is never invoked. These lock the wiring that Feature 08 depends on:
the new 10b_polish stage is registered and ordered after reorient, the final-sequence
selection prefers repolish > reorient > polish, the deliverable/summary layout includes
it, and the config/CLI toggle round-trips. The seam-repair itself needs the real Medaka
stack and is covered by the WSL acceptance run noted in the roadmap.

Run:  python -m unittest tests.test_repolish_stage -v
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from validation_engine import pipeline
from validation_engine.config import PipelineConfig


class TestStageRegistration(unittest.TestCase):
    def test_repolish_is_ordered_right_after_reorient(self):
        s = pipeline.STAGES
        self.assertIn("repolish", s)
        self.assertEqual(s.index("repolish"), s.index("reorient") + 1)
        # must run before the downstream consumers of the final sequence
        self.assertLess(s.index("repolish"), s.index("annotate"))
        self.assertLess(s.index("repolish"), s.index("support"))

    def test_auto_stages_mirrors_pipeline_stages(self):
        from validation_engine.cli import AUTO_STAGES
        self.assertEqual(AUTO_STAGES, pipeline.STAGES)

    def test_repolish_dir_and_publish_registration(self):
        self.assertEqual(pipeline._DIRS["repolish"], "10b_polish")
        # summary merged by publish, and the FASTA copied up as a deliverable
        self.assertIn(("10b_polish", "polish_summary.tsv"), pipeline._SUMMARY_FILES)
        self.assertIn("10b_polish", pipeline._ARTIFACT_DIRS)


class TestFinalSelectionPreference(unittest.TestCase):
    """The 'most-processed sequence' selector must prefer repolish > reorient > polish."""

    @staticmethod
    def _select(root: Path):
        # Mirror pipeline.run_barcode's selector exactly.
        def d(name):
            return root / pipeline._DIRS[name]
        return next(
            (d(s) for s in ("repolish", "reorient", "polish")
             if d(s).is_dir() and any(d(s).glob("*.fasta"))),
            d("polish"),
        )

    def _mk(self, root, stage):
        p = root / pipeline._DIRS[stage]
        p.mkdir(parents=True, exist_ok=True)
        (p / "bc01.fasta").write_text(">bc01\nACGT\n")

    def test_prefers_repolish_when_present(self):
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            for stage in ("polish", "reorient", "repolish"):
                self._mk(root, stage)
            self.assertEqual(self._select(root).name, "10b_polish")

    def test_falls_back_to_reorient_then_polish(self):
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            self._mk(root, "polish")
            self._mk(root, "reorient")
            self.assertEqual(self._select(root).name, "10_reorient")   # no repolish
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            self._mk(root, "polish")
            self.assertEqual(self._select(root).name, "09_polish")     # neither ran


class TestRepolishSkip(unittest.TestCase):
    """The repolish gate must skip the 2nd Medaka pass when reorient rotated nothing.

    Reorient always writes a FASTA (it passes the polished draft through unchanged on
    no-reference / no-start-gene / dnaapler-missing paths), so the file's presence alone
    is not proof anything was rotated. `_reorient_changed_sequence` is the cheap guard
    that makes the config's stated "no-op when nothing was rotated" intent actually true.
    """

    def _mk(self, root: Path, stage: str, text: str) -> None:
        p = root / pipeline._DIRS[stage]
        p.mkdir(parents=True, exist_ok=True)
        (p / "bc01.fasta").write_text(text)

    def test_identical_sequence_is_not_a_change(self):
        # Same sequence, different header + line-wrap -> _longest_seq normalises both,
        # so the guard sees no change and repolish is skipped.
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            self._mk(root, "polish", ">bc01 draft\nACGTACGTAC\nGTACGT\n")
            self._mk(root, "reorient", ">bc01 reoriented\nACGTACGTACGTACGT\n")
            self.assertFalse(pipeline._reorient_changed_sequence(
                root / pipeline._DIRS["polish"],
                root / pipeline._DIRS["reorient"], "bc01"))

    def test_rotated_sequence_is_a_change(self):
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            self._mk(root, "polish", ">bc01\nACGTACGTACGTACGT\n")
            self._mk(root, "reorient", ">bc01\nGTACGTACGTACGTAC\n")  # rotated
            self.assertTrue(pipeline._reorient_changed_sequence(
                root / pipeline._DIRS["polish"],
                root / pipeline._DIRS["reorient"], "bc01"))

    def test_missing_reorient_file_defaults_to_change(self):
        # Conservative default: never skip repolish when we cannot compare.
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            self._mk(root, "polish", ">bc01\nACGTACGTACGTACGT\n")
            (root / pipeline._DIRS["reorient"]).mkdir(parents=True, exist_ok=True)
            self.assertTrue(pipeline._reorient_changed_sequence(
                root / pipeline._DIRS["polish"],
                root / pipeline._DIRS["reorient"], "bc01"))


class TestConfigToggle(unittest.TestCase):
    def test_repolish_defaults_off(self):
        # The first Medaka pass cuts reads at the draft's origin, so it polishes the seam; on
        # the 16 profile barcodes rotated to their origin, a second pass changed no base.
        self.assertFalse(PipelineConfig().repolish)

    def test_no_repolish_flag_disables(self):
        import argparse
        ns = _min_ns()
        ns.no_repolish = True
        self.assertFalse(PipelineConfig.from_args(ns).repolish)

    def test_absent_flag_leaves_it_off(self):
        self.assertFalse(PipelineConfig.from_args(_min_ns()).repolish)

    def test_repolish_flag_turns_it_on(self):
        ns = _min_ns()
        ns.repolish = True
        self.assertTrue(PipelineConfig.from_args(ns).repolish)
        ns.no_repolish = True                       # the old off switch still wins
        self.assertFalse(PipelineConfig.from_args(ns).repolish)


def _min_ns():
    import argparse
    return argparse.Namespace(
        min_length=0, max_length=0, min_quality=9.0, hist_bin=100,
        host_min_coverage=0.5, min_size=500, min_plasmid_size=1000,
        target_coverage=60.0, min_coverage_frac=0.8, subsamples=4, max_subsamples=12,
        seed=0, read_window_low=0.0, read_window_high=0.0, threads=1,
        no_deconcat_reads=False, deconcat_read_copy_tol=0.15, deconcat_tolerance=0.2,
        reconcile_tolerance=0.02, medaka_model=None, medaka_cmd="medaka_consensus",
        polish_max_overlap=1000, reorient_min_coverage=0.5,
    )


class TestTheGuardCoversTheSecondPass(unittest.TestCase):
    """The first Medaka pass reverts a substitution the reads contradict, using refine's
    per-base calls beside its draft; the second pass polished the rotated sequence, which had
    no calls beside it, so the same substitution came back in the delivered sequence."""

    def test_calls_follow_the_sequence_through_rotation_and_strand(self):
        import random
        import tempfile
        from pathlib import Path
        from validation_engine.steps import polish as P
        from validation_engine.steps.refine import CALLS_SUFFIX
        rng = random.Random(8)
        src = "".join(rng.choice("ACGT") for _ in range(3000))
        comp = str.maketrans("ACGT", "TGCA")
        dst = src[700:] + src[:700]
        dst = dst.translate(comp)[::-1]                 # rotated, and on the other strand
        d = Path(tempfile.mkdtemp())
        (d / "refine").mkdir()
        (d / "reorient").mkdir()
        (d / "refine" / "bc.fasta").write_text(f">bc\n{src}\n")
        (d / "refine" / f"bc.{CALLS_SUFFIX}").write_text(
            "pos\tdepth\tagreement\n" + "".join(f"{i}\t500\t0.99\n" for i in range(3000)))
        (d / "reorient" / "bc.fasta").write_text(f">bc\n{dst}\n")
        P.transfer_base_calls(d / "refine" / "bc.fasta", d / "reorient" / "bc.fasta")
        calls = P._read_base_calls(d / "reorient" / "bc.fasta")
        self.assertGreater(len(calls), 2900)
        # a Medaka substitution the reads contradict is undone on the rotated draft too
        i = 1234
        polished = dst[:i] + ("A" if dst[i] != "A" else "C") + dst[i + 1:]
        fixed, n = P._guard_medaka_substitutions(dst, polished, calls)
        self.assertEqual((fixed, n), (dst, 1))


if __name__ == "__main__":
    unittest.main(verbosity=2)
