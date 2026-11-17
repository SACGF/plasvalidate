"""pipeline.run_barcode wiring, with every stage faked.

Each stage module's entry point is replaced by a fake that records what it was handed and
writes the file the next stage looks for, so these tests pin the ORDER and the HAND-OFFS
between stages without running any tool: refine polishes the reconcile draft, Medaka polishes
refine's output (not the raw draft), a second Medaka pass runs only when reorient actually
changed the sequence, the most-processed sequence (repolish > reorient > polish) is the one
annotate/variants/support see, support is also handed the pre-Medaka draft, and stages whose
option is off are skipped. Nothing else runs pipeline.run_barcode end to end in the suite.

Run:  python -m unittest tests.test_wsb_pipeline_wiring -v
"""

from __future__ import annotations

import shutil
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest import mock

from validation_engine import pipeline
from validation_engine.config import PipelineConfig

BC = "barcode07"


def _fasta(path: Path, seq: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f">{BC}\n{seq}\n", encoding="utf-8")


def _seq(directory: Path) -> str:
    return "".join(l.strip() for l in (directory / f"{BC}.fasta").read_text().splitlines()[1:])


class FakeStages:
    """Replace every stage entry point pipeline.run_barcode calls; record the calls.

    ``rotate`` makes the fake reorient emit a different sequence (a real rotation), which
    is what triggers the repolish pass.
    """

    def __init__(self, *, rotate: bool = True):
        self.rotate = rotate
        self.calls: list[tuple[str, dict]] = []

    def _log(self, name, **kw):
        self.calls.append((name, kw))

    def names(self) -> list[str]:
        return [n for n, _ in self.calls]

    def call(self, name: str, i: int = 0) -> dict:
        return [kw for n, kw in self.calls if n == name][i]

    # -- fakes -----------------------------------------------------------------------
    def concat_barcode(self, raw_dir, out_path, *, compress=True, progress=None):
        self._log("concat", raw_dir=Path(raw_dir), out_path=Path(out_path), compress=compress)
        Path(out_path).parent.mkdir(parents=True, exist_ok=True)
        Path(out_path).write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")

    def hostfilter_run(self, input_dir, output_dir, host_reference, **kw):
        self._log("filter", input_dir=Path(input_dir), output_dir=Path(output_dir))
        Path(output_dir).mkdir(parents=True, exist_ok=True)
        (Path(output_dir) / f"{BC}.fastq").write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")

    def stats_run(self, input_dir, output_dir, **kw):
        self._log("trim", input_dir=Path(input_dir), output_dir=Path(output_dir),
                  compress=kw.get("compress"))
        Path(output_dir).mkdir(parents=True, exist_ok=True)
        (Path(output_dir) / f"{BC}.fastq").write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")

    def predict_run(self, trim_dir, predict_dir, **kw):
        self._log("predict", trim_dir=Path(trim_dir))
        Path(predict_dir).mkdir(parents=True, exist_ok=True)
        (Path(predict_dir) / "predicted_sizes.tsv").write_text(
            f"barcode\tpredicted_size\n{BC}\t40\n", encoding="utf-8")

    def run_adaptive(self, barcode, subtree, config, *, trim_dir, predict_dir, subsample_dir,
                     assemble_dir, deconcat_dir, reconcile_dir, approx_size=None):
        self._log("assemble", reconcile_dir=Path(reconcile_dir), compress=config.compress)
        _fasta(Path(reconcile_dir) / f"{BC}.fasta", "R" * 40)
        (Path(reconcile_dir) / "reconcile_summary.tsv").write_text(
            "barcode\tsubsample_lengths\tconsensus_length\tcircular\tagreement\tstatus\n"
            f"{BC}\t40,40,40\t40\tyes\t3/3\tok\n", encoding="utf-8")

    def refine_run(self, draft_dir, reads_dir, output_dir, predict_dir, **kw):
        self._log("refine", draft_dir=Path(draft_dir), reads_dir=Path(reads_dir))
        _fasta(Path(output_dir) / f"{BC}.fasta", "F" + _seq(Path(draft_dir))[1:])

    def polish_run(self, drafts_dir, reads_dir, output_dir, **kw):
        self._log("polish", drafts_dir=Path(drafts_dir), output_dir=Path(output_dir),
                  hac_hybrid=kw.get("hac_hybrid"), threads=kw.get("threads"))
        _fasta(Path(output_dir) / f"{BC}.fasta", "P" + _seq(Path(drafts_dir))[1:])

    def reorient_canonical(self, polish_dir, output_dir, **kw):
        self._log("reorient", input_dir=Path(polish_dir), mode="canonical")
        s = _seq(Path(polish_dir))
        _fasta(Path(output_dir) / f"{BC}.fasta", s[5:] + s[:5] if self.rotate else s)

    def reorient_run(self, polish_dir, output_dir, references, **kw):
        self._log("reorient", input_dir=Path(polish_dir), mode="reference")
        s = _seq(Path(polish_dir))
        _fasta(Path(output_dir) / f"{BC}.fasta", s[5:] + s[:5] if self.rotate else s)

    def annotate_run(self, final_dir, output_dir, **kw):
        self._log("annotate", final_dir=Path(final_dir), threads=kw.get("threads"))
        Path(output_dir).mkdir(parents=True, exist_ok=True)

    def variants_run(self, final_dir, output_dir, references, **kw):
        self._log("variants", final_dir=Path(final_dir))
        Path(output_dir).mkdir(parents=True, exist_ok=True)
        (Path(output_dir) / "variant_summary.tsv").write_text("barcode\tstatus\n", encoding="utf-8")

    def support_run(self, final_dir, reads_dir, output_dir, **kw):
        self._log("support", final_dir=Path(final_dir), draft_dir=Path(kw.get("draft_dir")),
                  max_depth=kw.get("max_depth"), threads=kw.get("threads"))
        Path(output_dir).mkdir(parents=True, exist_ok=True)

    def het_run(self, final_dir, reads_dir, output_dir, **kw):
        self._log("heterogeneity", final_dir=Path(final_dir))
        Path(output_dir).mkdir(parents=True, exist_ok=True)

    def structural_run(self, final_dir, reads_dir, output_dir, **kw):
        self._log("structural", final_dir=Path(final_dir))
        Path(output_dir).mkdir(parents=True, exist_ok=True)

    # -- install ---------------------------------------------------------------------
    def patches(self):
        p = pipeline
        return [
            mock.patch.object(p.concat_step, "concat_barcode", self.concat_barcode),
            mock.patch.object(p.hostfilter_step, "run", self.hostfilter_run),
            mock.patch.object(p.stats_step, "run", self.stats_run),
            mock.patch.object(p.predict_step, "run", self.predict_run),
            mock.patch.object(p.predict_step, "read_length_hist", lambda path: {}),
            mock.patch.object(p.adaptive, "run_adaptive", self.run_adaptive),
            mock.patch.object(p.refine_step, "run", self.refine_run),
            mock.patch.object(p.polish_step, "run", self.polish_run),
            mock.patch.object(p.reorient_step, "run_canonical", self.reorient_canonical),
            mock.patch.object(p.reorient_step, "run", self.reorient_run),
            mock.patch.object(p.annotate_step, "run", self.annotate_run),
            mock.patch.object(p.variants_step, "run", self.variants_run),
            mock.patch.object(p.support_step, "run", self.support_run),
            mock.patch.object(p.heterogeneity_step, "run", self.het_run),
            mock.patch.object(p.structural_step, "run", self.structural_run),
        ]


def run_barcode(fakes: FakeStages, subtree: Path, config: PipelineConfig | None = None, **kw):
    """Run pipeline.run_barcode for BC under *fakes*; raise if the barcode errored."""
    raw = subtree.parent / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        for patch in fakes.patches():
            stack.enter_context(patch)
        res = pipeline.run_barcode(BC, raw, subtree, config or PipelineConfig(), **kw)
    if res.status == "error":
        raise AssertionError(f"run_barcode errored: {res.error}")
    return res


class _Tmp(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.root, ignore_errors=True)
        self.sub = self.root / "subtree"

    def d(self, stage: str) -> Path:
        return self.sub / pipeline._DIRS[stage]


class TestHandOffs(_Tmp):
    def test_stage_order(self):
        f = FakeStages()
        run_barcode(f, self.sub)
        self.assertEqual(f.names(), [
            "concat", "trim", "predict", "assemble", "refine", "polish", "reorient",
            "annotate", "support", "heterogeneity", "structural"])

    def test_refine_polishes_the_reconcile_draft_and_medaka_polishes_refine(self):
        f = FakeStages()
        run_barcode(f, self.sub)
        self.assertEqual(f.call("refine")["draft_dir"], self.d("reconcile"))
        self.assertEqual(f.call("refine")["reads_dir"], self.d("trim"))
        self.assertEqual(f.call("polish", 0)["drafts_dir"], self.d("refine"))
        self.assertEqual(f.call("polish", 0)["output_dir"], self.d("polish"))

    def test_trim_reads_concat_without_a_host_reference(self):
        f = FakeStages()
        run_barcode(f, self.sub)
        self.assertNotIn("filter", f.names())
        self.assertEqual(f.call("trim")["input_dir"], self.d("concat"))

    def test_trim_reads_the_host_filtered_copy_with_a_host_reference(self):
        f = FakeStages()
        host = self.root / "host.fa"
        host.write_text(">h\nACGT\n")
        run_barcode(f, self.sub, host_reference=host)
        self.assertEqual(f.call("filter")["input_dir"], self.d("concat"))
        self.assertEqual(f.call("trim")["input_dir"], self.d("filter"))


class TestFinalSequencePick(_Tmp):
    def test_a_real_rotation_is_repolished_and_the_repolish_is_final(self):
        f = FakeStages(rotate=True)
        res = run_barcode(f, self.sub, PipelineConfig(repolish=True))     # repolish is opt-in
        repolish = f.call("polish", 1)
        self.assertEqual(repolish["drafts_dir"], self.d("reorient"))
        self.assertEqual(repolish["output_dir"], self.d("repolish"))
        for stage in ("annotate", "support", "heterogeneity", "structural"):
            self.assertEqual(f.call(stage)["final_dir"], self.d("repolish"), stage)
        self.assertEqual(res.length, len(_seq(self.d("repolish"))))

    def test_the_repolish_is_guarded_with_the_first_passs_read_calls(self):
        f = FakeStages(rotate=True)
        with mock.patch.object(pipeline.polish_step, "transfer_base_calls") as carry:
            run_barcode(f, self.sub, PipelineConfig(repolish=True))
        carry.assert_called_once_with(self.d("refine") / f"{BC}.fasta",
                                      self.d("reorient") / f"{BC}.fasta")

    def test_a_no_op_rotation_is_not_repolished_and_reorient_is_final(self):
        f = FakeStages(rotate=False)
        run_barcode(f, self.sub)
        self.assertEqual(f.names().count("polish"), 1)
        for stage in ("annotate", "support", "heterogeneity", "structural"):
            self.assertEqual(f.call(stage)["final_dir"], self.d("reorient"), stage)

    def test_without_rotation_the_medaka_output_is_final(self):
        f = FakeStages()
        run_barcode(f, self.sub, PipelineConfig(canonical_rotation=False))
        self.assertNotIn("reorient", f.names())
        self.assertEqual(f.call("annotate")["final_dir"], self.d("polish"))

    def test_support_is_handed_the_pre_medaka_draft(self):
        f = FakeStages()
        run_barcode(f, self.sub)
        self.assertEqual(f.call("support")["draft_dir"], self.d("refine"))

    def test_references_reorient_to_the_reference_and_call_variants_on_the_final(self):
        f = FakeStages(rotate=True)
        refs = self.root / "refs"
        refs.mkdir()
        run_barcode(f, self.sub, PipelineConfig(repolish=True), references=refs)
        self.assertEqual(f.call("reorient")["mode"], "reference")
        self.assertEqual(f.call("variants")["final_dir"], self.d("repolish"))

    def test_by_default_the_rotated_sequence_is_final_without_a_second_pass(self):
        f = FakeStages(rotate=True)
        res = run_barcode(f, self.sub)
        self.assertEqual([n for n in f.names() if n == "polish"], ["polish"])
        for stage in ("annotate", "support", "heterogeneity", "structural"):
            self.assertEqual(f.call(stage)["final_dir"], self.d("reorient"), stage)
        self.assertEqual(res.length, len(_seq(self.d("reorient"))))


class TestOptionsOff(_Tmp):
    def test_sections_and_features_off_skip_their_stages(self):
        f = FakeStages()
        run_barcode(f, self.sub, PipelineConfig(
            report_annotation=False, report_base_support=False, het_enabled=False,
            structural_enabled=False, repolish=False))
        names = f.names()
        for stage in ("annotate", "heterogeneity", "structural", "variants"):
            self.assertNotIn(stage, names)
        self.assertEqual(names.count("polish"), 1)
        # the viewer off only hides it: the read checks QC runs on its pileup (most reads
        # disagree, split sites) still run, or the sample could pass without them
        self.assertIn("support", names)

    def test_the_viewer_depth_limit_never_starves_the_read_checks(self):
        for limit, used in ((10, 2000), (2000, 2000), (5000, 5000), (0, 0)):
            f = FakeStages()
            run_barcode(f, self.sub, PipelineConfig(support_max_depth=limit))
            self.assertEqual(f.call("support")["max_depth"], used, limit)

    def test_no_assembly_section_runs_no_assembly(self):
        f = FakeStages()
        run_barcode(f, self.sub, PipelineConfig(
            report_assembly=False, report_annotation=False, report_base_support=False))
        self.assertEqual(f.names(), ["concat", "trim", "predict"])


class TestIdleCores(_Tmp):
    """Once a run of many barcodes has none left to hand out, the barcodes still running take
    the idle workers' cores (1.3.4), in the stages whose output doesn't depend on them only."""

    def _run(self, idle: int):
        import json
        import multiprocessing as mp
        f = FakeStages()
        with mock.patch.object(pipeline, "_IDLE_WORKERS", (mp.Value("i", idle), 3)):
            run_barcode(f, self.sub, PipelineConfig(threads=4))
        settings = json.loads((self.sub / pipeline.PROVENANCE_FILENAME).read_text())["settings"]
        return f, settings

    def test_support_and_annotation_take_the_cores_other_workers_left(self):
        for idle, threads in ((0, 4), (1, 6), (2, 12)):
            f, settings = self._run(idle)
            self.assertEqual(f.call("support")["threads"], threads, idle)
            self.assertEqual(f.call("annotate")["threads"], threads, idle)
            self.assertEqual(f.call("polish")["threads"], 4, idle)     # Medaka: --threads
            self.assertEqual(settings["threads"], 4, idle)             # as it was set

    def test_a_barcode_run_alone_keeps_its_threads(self):
        f = FakeStages()
        run_barcode(f, self.sub, PipelineConfig(threads=4))
        self.assertEqual(f.call("support")["threads"], 4)
        self.assertEqual(f.call("annotate")["threads"], 4)
        self.assertEqual(pipeline.stage_threads(0), 1)


class TestResume(_Tmp):
    def test_start_at_polish_reuses_refine_and_reruns_from_polish(self):
        run_barcode(FakeStages(), self.sub)
        f = FakeStages()
        run_barcode(f, self.sub, start="polish")
        self.assertEqual(f.names()[0], "polish")
        self.assertEqual(f.call("polish", 0)["drafts_dir"], self.d("refine"))
        self.assertNotIn("assemble", f.names())


if __name__ == "__main__":
    unittest.main()
