"""--primers in the pipeline: nothing new runs without it, it runs right after variants with
it, and a resume keeps or remakes 12b_inserts as it does the variants.

Every stage is faked (tests.test_wsb_pipeline_wiring); the inserts step itself is real.

Run:  python -m unittest tests.test_inserts_pipeline -v
"""

from __future__ import annotations

import json
import shutil
import unittest
from pathlib import Path
from unittest import mock

from tests._support import requires_numpy, temp_dir
from tests.test_wsb_pipeline_wiring import BC, FakeStages, run_barcode

from validation_engine import pipeline

F, R = "CAGGAAACAGCTATGAC", "TGTAAAACGACGGCCAGT"


@requires_numpy
class TestPrimersInThePipeline(unittest.TestCase):
    def setUp(self):
        self.root = temp_dir(self)
        self.sub = self.root / "subtree"
        self.primers = self.root / "m13.tsv"
        self.primers.write_text(f"m13\t{F}\t{R}\n")

    def test_without_primers_nothing_new_runs_or_is_written(self):
        f = FakeStages()
        with mock.patch.object(pipeline.inserts_step, "run") as step:
            run_barcode(f, self.sub)
        step.assert_not_called()
        self.assertFalse((self.sub / "12b_inserts").exists())
        prov = json.loads((self.sub / pipeline.PROVENANCE_FILENAME).read_text())
        self.assertNotIn("primers", prov)
        timings = (self.sub / "_timings.json").read_text()
        self.assertNotIn("inserts", timings)

    def test_with_primers_the_inserts_are_looked_for_on_the_final_sequence(self):
        f = FakeStages()
        run_barcode(f, self.sub, primers=self.primers)
        rows = (self.sub / "12b_inserts" / "insert_summary.tsv").read_text().splitlines()
        self.assertEqual(rows[1].split("\t")[:4], [BC, BC, "m13", "not_found"])
        prov = json.loads((self.sub / pipeline.PROVENANCE_FILENAME).read_text())
        self.assertEqual(prov["primers"]["file"], "m13.tsv")
        self.assertEqual(prov["primers"]["max_mismatches"], 2)
        self.assertEqual(len(prov["primers"]["sha256"]), 64)

    def test_the_step_is_handed_the_final_sequence_and_the_settings(self):
        f = FakeStages()
        refs = self.root / "refs"
        refs.mkdir()
        with mock.patch.object(pipeline.inserts_step, "run") as step:
            run_barcode(f, self.sub, primers=self.primers, references=refs, alias="s7")
        (final, out, primers), kw = step.call_args
        self.assertEqual(final, self.sub / "10_reorient" / f"{BC}.fasta")
        self.assertEqual(out, self.sub / "12b_inserts")
        self.assertEqual(primers, self.primers)
        self.assertEqual((kw["alias"], kw["max_mismatches"], kw["variants_dir"]),
                         ("s7", 2, self.sub / "12_variants"))

    def test_resume_at_support_keeps_it_and_at_variants_remakes_it(self):
        run_barcode(FakeStages(), self.sub, primers=self.primers)
        marker = self.sub / "12b_inserts" / "keep.txt"
        marker.write_text("x")
        run_barcode(FakeStages(), self.sub, start="support", primers=self.primers)
        self.assertTrue(marker.exists())
        run_barcode(FakeStages(), self.sub, start="variants")        # without primers now
        self.assertFalse((self.sub / "12b_inserts").exists())

    def test_the_task_tuple_carries_the_primers(self):
        with mock.patch.object(pipeline, "run_barcode") as rb:
            pipeline._run_barcode_task(("bc", "raw", "sub", None, None, None, None, "concat",
                                        "a", None, "", self.primers))
            self.assertEqual(rb.call_args.kwargs["primers"], self.primers)
            pipeline._run_barcode_task(("bc", "raw", "sub", None, None, None, None, "concat"))
            self.assertIsNone(rb.call_args.kwargs["primers"])

    def test_publish_merges_the_table_and_copies_the_fasta(self):
        out = self.root / "run"
        for bc in ("barcode01", "barcode02"):
            d = out / "barcodes" / bc / "12b_inserts"
            d.mkdir(parents=True)
            (d / "insert_summary.tsv").write_text(f"barcode\tstatus\n{bc}\tfound\n")
            (d / f"{bc}.insert.fasta").write_text(f">{bc}\nACGT\n")
        pipeline.publish(out)
        self.assertEqual((out / "12b_inserts" / "insert_summary.tsv").read_text(),
                         "barcode\tstatus\nbarcode01\tfound\nbarcode02\tfound\n")
        self.assertTrue((out / "12b_inserts" / "barcode02.insert.fasta").is_file())
        # a run without primers afterwards leaves no stale table behind
        for bc in ("barcode01", "barcode02"):
            shutil.rmtree(out / "barcodes" / bc / "12b_inserts")
        pipeline.publish(out)
        self.assertFalse((out / "12b_inserts" / "insert_summary.tsv").exists())
        self.assertFalse((out / "12b_inserts" / "barcode02.insert.fasta").exists())


class TestCli(unittest.TestCase):
    def test_a_bad_primers_file_fails_before_anything_runs(self):
        from validation_engine import cli
        tmp = temp_dir(self)
        bad = tmp / "p.tsv"
        bad.write_text("name\tfwd\trev\n")
        (tmp / "barcode01").mkdir()
        (tmp / "barcode01" / "r.fastq").write_text("@r\nACGT\n+\nIIII\n")
        out = tmp / "out"
        import contextlib
        import io
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            rc = cli.main(["auto", str(tmp), "-o", str(out), "--primers", str(bad),
                           "--start", "concat"])
        self.assertEqual(rc, 1)
        self.assertIn("line 1:", err.getvalue())
        self.assertFalse(out.exists())

    def test_primer_mismatches_reaches_the_config(self):
        from validation_engine import cli
        from validation_engine.config import PipelineConfig
        args = cli.build_parser().parse_args(["auto", "x", "-o", "y", "--primer-mismatches", "1"])
        self.assertEqual(PipelineConfig.from_args(args).primer_mismatches, 1)
        args = cli.build_parser().parse_args(["auto", "x", "-o", "y"])
        self.assertEqual(PipelineConfig.from_args(args).primer_mismatches, 2)
        self.assertIsNone(args.primers)


if __name__ == "__main__":
    unittest.main()
