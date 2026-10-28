"""Command-line behaviour a user relies on: clear errors, honest exit codes, true help text.

Run:  python -m unittest tests.test_wsb_cli -v
"""

from __future__ import annotations

import contextlib
import io
import shutil
import tempfile
import unittest
from pathlib import Path

from validation_engine import cli


def _main(argv) -> tuple[int, str]:
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        try:
            rc = cli.main(argv)
        except SystemExit as exc:                     # argparse errors
            rc = exc.code
    return rc, out.getvalue()


class _Tmp(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)


class TestMissingRun(_Tmp):
    def test_qc_on_a_missing_run_is_a_clear_error(self):
        rc, text = _main(["qc", "--run", str(self.tmp / "nope")])
        self.assertEqual(rc, 1)
        self.assertIn(str(self.tmp / "nope"), text)

    def test_qc_on_a_folder_with_no_pipeline_output_says_so(self):
        (self.tmp / "empty").mkdir()
        rc, text = _main(["qc", "--run", str(self.tmp / "empty")])
        self.assertEqual(rc, 1)
        self.assertIn("no pipeline output", text)

    def test_export_on_a_missing_run_fails_and_creates_nothing(self):
        dest = self.tmp / "exported"
        rc, _ = _main(["export", "--run", str(self.tmp / "nope"), "-o", str(dest)])
        self.assertEqual(rc, 1)
        self.assertFalse(dest.exists())


def _help(command: str) -> str:
    parser = cli.build_parser()
    sub = next(a for a in parser._actions if a.__class__.__name__ == "_SubParsersAction")
    return " ".join(sub.choices[command].format_help().split())      # unwrap the lines


class TestHelpTellsTheTruth(unittest.TestCase):
    def test_start_lists_every_stage(self):
        for command in ("auto", "run-barcode"):
            text = _help(command)
            for stage in cli.AUTO_STAGES:
                self.assertIn(stage, text, f"{command} --start help lacks {stage}")

    def test_auto_describes_the_whole_pipeline(self):
        text = _help("auto")
        for stage in ("refine", "polish", "annotate", "support", "qc"):
            self.assertIn(stage, text)

    def test_run_barcode_names_every_output_folder(self):
        self.assertIn("15_structural", _help("run-barcode"))

    def test_standalone_reconcile_offers_only_what_it_uses(self):
        text = _help("reconcile")
        self.assertIn("--reconcile-tolerance", text)
        for flag in ("--assembler", "--size-anchor-tol", "--fallback-assembler",
                     "--no-read-consensus", "--anchor-confirm"):
            self.assertNotIn(flag, text)
        self.assertIn("auto", text)                   # says where the size logic runs

    def test_standalone_assemble_says_it_is_flye_only(self):
        self.assertIn("Flye", _help("assemble"))
        self.assertIn("auto", _help("assemble"))

    def test_auto_still_offers_the_adaptive_options(self):
        text = _help("auto")
        for flag in ("--reconcile-tolerance", "--assembler", "--size-anchor-tol",
                     "--fallback-assembler", "--no-read-consensus"):
            self.assertIn(flag, text)

    def test_the_unimplemented_ensemble_flag_is_hidden_but_accepted(self):
        # --ensemble does nothing yet, so the help doesn't offer it (#20); scripts that pass it
        # still run
        for command in ("auto", "run-barcode"):
            self.assertNotIn("--ensemble", _help(command))
        args = cli.build_parser().parse_args(["auto", "reads", "-o", "out", "--ensemble"])
        self.assertTrue(args.ensemble)


if __name__ == "__main__":
    unittest.main()
