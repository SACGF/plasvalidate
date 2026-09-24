"""`run-barcode`, the per-sample entry the portal's console launches, run through the CLI.

Its option parsing and --help were tested, but cmd_run_barcode itself never ran under test:
dropping the sample sheet's size or alias, the references, or --start on the way to
pipeline.run_barcode, or returning 0 for a barcode that errored, would all have passed. These
drive the real `cli.main(["run-barcode", ...])`, first with pipeline.run_barcode replaced by a
recorder (to see exactly what reaches it), then end to end with every stage faked.

Run:  python -m unittest tests.test_cli_run_barcode -v
"""

from __future__ import annotations

import contextlib
import io
import json
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest import mock

from validation_engine import cli
from validation_engine.pipeline import BarcodeResult

from tests._support import temp_dir

try:
    from test_wsb_pipeline_wiring import BC, FakeStages
except ImportError:
    from tests.test_wsb_pipeline_wiring import BC, FakeStages


def _main(argv: list[str]) -> tuple[int, str, str]:
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        rc = cli.main(argv)
    return rc, out.getvalue(), err.getvalue()


class _Layout(unittest.TestCase):
    def setUp(self):
        self.root = temp_dir(self)
        self.reads = self.root / "fastq_pass"
        (self.reads / BC).mkdir(parents=True)
        (self.reads / BC / "chunk_0.fastq").write_text("@r1\nACGT\n+\nIIII\n")
        self.out = self.root / "out"
        self.refs = self.root / "refs"
        self.refs.mkdir()
        self.sheet = self.root / "sheet.csv"
        self.sheet.write_text(f"barcode,alias,approx_size\n{BC},pUC-test,6361\n")


class TestWhatReachesThePipeline(_Layout):
    """pipeline.run_barcode replaced by a recorder; QC left out of it."""

    def _run(self, argv, result=None):
        seen = []

        def record(barcode, raw_dir, subtree, config, **kw):
            seen.append({"barcode": barcode, "raw_dir": Path(raw_dir), "subtree": Path(subtree),
                         "config": config, **kw})
            return result or BarcodeResult(barcode, Path(subtree), produced=True, length=6361,
                                           circular=True, agreement="4/4")

        with mock.patch.object(cli.pipeline_mod, "run_barcode", record), \
                mock.patch.object(cli.qc_mod, "run", lambda *a, **k: []):
            rc, out, err = _main(argv)
        return rc, out, err, seen

    def test_the_options_and_the_sample_sheet_reach_the_pipeline(self):
        rc, _, err, seen = self._run([
            "run-barcode", BC, "-i", str(self.reads), "-o", str(self.out),
            "--assembler", "flye", "--references", str(self.refs),
            "--sample-sheet", str(self.sheet)])
        self.assertEqual(rc, 0, err)
        self.assertEqual(len(seen), 1)
        call = seen[0]
        self.assertEqual((call["barcode"], call["raw_dir"], call["subtree"]),
                         (BC, self.reads / BC, self.out))
        self.assertEqual(call["config"].assembler, "flye")
        self.assertEqual(call["references"], self.refs)
        self.assertEqual(call["approx_size"], 6361)          # the sheet's size
        self.assertEqual(call["alias"], "pUC-test")          # how an alias-named reference is found
        self.assertEqual(call["start"], "concat")

    def test_a_sheet_that_writes_the_barcode_differently_still_applies(self):
        self.sheet.write_text("barcode,alias,approx_size\nBarcode7,pUC-test,6361\n")
        rc, _, err, seen = self._run([
            "run-barcode", BC, "-i", str(self.reads), "-o", str(self.out),
            "--sample-sheet", str(self.sheet)])
        self.assertEqual(rc, 0, err)
        self.assertEqual((seen[0]["approx_size"], seen[0]["alias"]), (6361, "pUC-test"))

    def test_resuming_hands_the_start_stage_on(self):
        self.out.mkdir()
        rc, _, err, seen = self._run(["run-barcode", BC, "-o", str(self.out), "--start", "polish"])
        self.assertEqual(rc, 0, err)
        self.assertEqual(seen[0]["start"], "polish")

    def test_an_errored_barcode_exits_non_zero_and_says_why(self):
        failed = BarcodeResult(BC, self.out, status="error",
                               error="NoReadsError: only .bam files")
        rc, _, err, _ = self._run(
            ["run-barcode", BC, "-i", str(self.reads), "-o", str(self.out)], result=failed)
        self.assertEqual(rc, 1)
        self.assertIn("NoReadsError", err)


class _RecordingStages(FakeStages):
    """FakeStages that also records the config the assembler was handed, and can make one
    stage fail the way a real tool does."""

    def __init__(self, *, fail_at: str | None = None, **kw):
        super().__init__(**kw)
        self.fail_at = fail_at

    def run_adaptive(self, barcode, subtree, config, **kw):
        super().run_adaptive(barcode, subtree, config, **kw)
        self.calls[-1][1]["config"] = config

    def refine_run(self, draft_dir, reads_dir, output_dir, predict_dir, **kw):
        if self.fail_at == "refine":
            raise RuntimeError("refine: pileup failed")
        super().refine_run(draft_dir, reads_dir, output_dir, predict_dir, **kw)


class TestEndToEnd(_Layout):
    """The real pipeline.run_barcode and QC behind the CLI, with every stage faked."""

    def _run(self, stages, argv):
        with ExitStack() as stack:
            for patch in stages.patches():
                stack.enter_context(patch)
            return _main(argv)

    def test_a_clean_barcode_runs_every_stage_then_qc_and_exits_zero(self):
        stages = _RecordingStages()
        qc_runs = []
        with mock.patch.object(cli.qc_mod, "run",
                               lambda run_dir, sheet=None: qc_runs.append(Path(run_dir)) or []):
            rc, out, err = self._run(stages, [
                "run-barcode", BC, "-i", str(self.reads), "-o", str(self.out),
                "--assembler", "flye"])
        self.assertEqual(rc, 0, err)
        self.assertEqual(stages.names()[:6],
                         ["concat", "trim", "predict", "assemble", "refine", "polish"])
        self.assertEqual(stages.call("assemble")["config"].assembler, "flye")
        self.assertEqual(stages.call("concat")["raw_dir"], self.reads / BC)
        self.assertEqual(qc_runs, [self.out])                # QC reads the flat output

    def test_a_stage_that_fails_exits_non_zero_and_leaves_the_error_behind(self):
        stages = _RecordingStages(fail_at="refine")
        rc, _, err = self._run(stages, [
            "run-barcode", BC, "-i", str(self.reads), "-o", str(self.out)])
        self.assertEqual(rc, 1)
        self.assertIn("refine: pileup failed", err)
        marker = json.loads((self.out / "_error.json").read_text())
        self.assertEqual(marker["stage"], "refine")


if __name__ == "__main__":
    unittest.main()
