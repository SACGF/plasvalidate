"""Unit tests for the command-line interface (validation_engine.cli).

The CLI is a pure argparse layer plus one pure formatter, and the whole thing is
exercisable in a bare environment: importing ``cli`` pulls in every step module,
but none of them touches a bio tool (mappy/Flye/Medaka/...) at import time, so the
parser can be built and driven with crafted argv without any external binary.

These tests cover:
  * ``_format_duration`` — a pure seconds->string helper, every branch.
  * ``build_parser().parse_args(...)`` — namespace values, defaults, ``.func``
    binding, and the pipeline-wide ``-p`` that precedes the subcommand.
  * ``PipelineConfig.from_args`` — the negation-flag translation on a parsed
    ``auto`` namespace (real logic), without executing any stage.
  * ``main([...])`` — driven only at the argparse layer (``--version``, unknown
    command) so no command handler that would touch a bio tool ever runs.
Negative cases assert ``SystemExit`` for invalid choices, missing-required args,
and unknown subcommands.

Run:  python -m unittest tests.test_cli -v
"""

from __future__ import annotations

import contextlib
import io
import tempfile
import unittest
from pathlib import Path

from validation_engine import __version__
from validation_engine import cli
from validation_engine.config import PipelineConfig


class TestFormatDuration(unittest.TestCase):
    """_format_duration is a pure seconds->human-string function."""

    def test_zero_seconds(self):
        self.assertEqual(cli._format_duration(0), "0s")

    def test_seconds_only(self):
        self.assertEqual(cli._format_duration(45), "45s")

    def test_minutes_and_seconds(self):
        self.assertEqual(cli._format_duration(90), "1m 30s")

    def test_hours_minutes_seconds(self):
        # 3723 = 1h 2m 3s: distinct h/m/s pins field order, so an h/m/s swap
        # in the format string (e.g. "{m}h {h}m {s}s") would be caught.
        self.assertEqual(cli._format_duration(3723), "1h 2m 3s")

    def test_rounds_to_nearest_second(self):
        # int(round(89.6)) == 90 -> "1m 30s", proving the round() branch.
        self.assertEqual(cli._format_duration(89.6), "1m 30s")


class TestPipelineWideProcesses(unittest.TestCase):
    """The pipeline-wide -p option precedes the subcommand."""

    def test_processes_before_subcommand(self):
        parser = cli.build_parser()
        args = parser.parse_args(["-p", "6", "concat", "-i", "in", "-o", "out"])
        self.assertEqual(args.processes, 6)
        self.assertEqual(args.command, "concat")
        self.assertIs(args.func, cli.cmd_concat)
        # concat-specific default:
        self.assertFalse(args.include_unclassified)
        # -i/-o are type=Path:
        self.assertEqual(args.input, Path("in"))
        self.assertEqual(args.output, Path("out"))

    def test_processes_default_is_one(self):
        parser = cli.build_parser()
        args = parser.parse_args(["concat", "-i", "in", "-o", "out"])
        self.assertEqual(args.processes, 1)


class TestAutoConfigRoundTrip(unittest.TestCase):
    """Parse an 'auto' invocation, then translate it to a PipelineConfig.

    This exercises the negation-flag logic (compress=not uncompressed, etc.)
    without executing any pipeline stage.
    """

    def test_defaults_and_negation_flags(self):
        parser = cli.build_parser()
        args = parser.parse_args([
            "auto", "runf", "-o", "out",
            "--uncompressed",
            "--no-heterogeneity",
            "--no-canonical-rotation",
            "--threads", "4",
        ])
        # The parsed namespace itself:
        self.assertEqual(args.command, "auto")
        self.assertIs(args.func, cli.cmd_auto)
        self.assertEqual(args.run, Path("runf"))
        self.assertEqual(args.output, Path("out"))
        self.assertTrue(args.uncompressed)
        self.assertTrue(args.no_heterogeneity)
        self.assertTrue(args.no_canonical_rotation)
        self.assertEqual(args.threads, 4)

        # The real logic under test — negation-flag translation:
        config = PipelineConfig.from_args(args)
        self.assertEqual(config.compress, "off")     # --uncompressed == --compress off
        self.assertFalse(config.het_enabled)         # not no_heterogeneity
        self.assertFalse(config.canonical_rotation)  # not no_canonical_rotation
        self.assertEqual(config.threads, 4)
        # Untouched flag keeps its default (structural on by default):
        self.assertTrue(config.structural_enabled)

    def test_auto_defaults_config_stays_default(self):
        # A bare 'auto' run should translate to the dataclass defaults for the
        # flags we asserted above.
        parser = cli.build_parser()
        args = parser.parse_args(["auto", "runf", "-o", "out"])
        config = PipelineConfig.from_args(args)
        self.assertEqual(config.compress, "auto")
        self.assertTrue(config.het_enabled)
        self.assertTrue(config.canonical_rotation)
        self.assertEqual(config.threads, 1)
        self.assertTrue(config.structural_enabled)
        self.assertEqual(config.medaka_timeout, 0)   # no Medaka cap unless asked

    def test_medaka_timeout_flows_into_auto_config(self):
        args = cli.build_parser().parse_args(["auto", "runf", "-o", "out", "--medaka-timeout", "900"])
        self.assertEqual(PipelineConfig.from_args(args).medaka_timeout, 900)

    def test_subsample_subcommand_forwards_the_read_length_cap(self):
        # the flag was shown in --help but never passed, so giant reads were kept
        from unittest import mock
        args = cli.build_parser().parse_args(
            ["subsample", "-i", "trim", "-s", "sizes.tsv", "-o", "out", "--max-read-multiple",
             "3", "--no-progress"])
        with mock.patch.object(cli.subsample_step, "run", return_value=[]) as run, \
                mock.patch.object(cli, "_print_subsample_summary"):
            cli.cmd_subsample(args)
        self.assertEqual(run.call_args.kwargs["max_read_multiple"], 3)

    def test_assemble_subcommand_forwards_its_caps(self):
        # Flye ran with no timeout and no memory cap, whatever the flags said
        from unittest import mock
        args = cli.build_parser().parse_args(
            ["assemble", "-i", "sub", "-o", "out", "--flye-timeout", "600", "--flye-max-gb",
             "8", "--no-progress"])
        with mock.patch.object(cli.assemble_step, "run", return_value=[]) as run, \
                mock.patch.object(cli, "_print_assemble_summary"):
            cli.cmd_assemble(args)
        self.assertEqual((run.call_args.kwargs["timeout"], run.call_args.kwargs["flye_max_gb"]),
                         (600, 8.0))

    def test_polish_subcommand_forwards_medaka_timeout(self):
        # cmd_polish must hand --medaka-timeout to polish.run, not just accept the flag.
        from unittest import mock
        args = cli.build_parser().parse_args(
            ["polish", "-i", "drafts", "-r", "reads", "-o", "out", "--medaka-timeout", "321", "--no-progress"])
        with mock.patch.object(cli.polish_step, "run", return_value=[]) as run, \
                mock.patch.object(cli, "_print_polish_summary"):
            cli.cmd_polish(args)
        self.assertEqual(run.call_args.kwargs["timeout"], 321)


class TestInvalidChoices(unittest.TestCase):
    """choices= are enforced by argparse (exit code 2)."""

    def test_invalid_start_stage(self):
        parser = cli.build_parser()
        with self.assertRaises(SystemExit) as ctx:
            parser.parse_args(["auto", "runf", "-o", "out", "--start", "bogus"])
        self.assertEqual(ctx.exception.code, 2)

    def test_invalid_fallback_assembler(self):
        parser = cli.build_parser()
        with self.assertRaises(SystemExit) as ctx:
            parser.parse_args(
                ["auto", "r", "-o", "o", "--fallback-assembler", "spades"]
            )
        self.assertEqual(ctx.exception.code, 2)

    def test_valid_canu_fallback_assembler(self):
        parser = cli.build_parser()
        args = parser.parse_args(
            ["auto", "r", "-o", "o", "--fallback-assembler", "canu"]
        )
        self.assertEqual(args.fallback_assembler, "canu")

    def test_primary_assembler_flows_into_config(self):
        from validation_engine.config import PipelineConfig
        parser = cli.build_parser()
        args = parser.parse_args(["auto", "r", "-o", "o", "--assembler", "canu"])
        self.assertEqual(PipelineConfig.from_args(args).assembler, "canu")
        # absent flag -> the dataclass default (miniasm)
        args2 = parser.parse_args(["auto", "r", "-o", "o"])
        self.assertEqual(PipelineConfig.from_args(args2).assembler, "miniasm")

    def test_invalid_primary_assembler(self):
        parser = cli.build_parser()
        with self.assertRaises(SystemExit) as ctx:
            parser.parse_args(["auto", "r", "-o", "o", "--assembler", "spades"])
        self.assertEqual(ctx.exception.code, 2)


class TestMissingRequired(unittest.TestCase):
    """Missing required args / subcommand -> exit code 2."""

    def test_no_subcommand(self):
        parser = cli.build_parser()
        with self.assertRaises(SystemExit) as ctx:
            parser.parse_args([])
        self.assertEqual(ctx.exception.code, 2)

    def test_concat_missing_output(self):
        parser = cli.build_parser()
        with self.assertRaises(SystemExit) as ctx:
            parser.parse_args(["concat", "-i", "in"])
        self.assertEqual(ctx.exception.code, 2)


class TestVersionAction(unittest.TestCase):
    """--version prints 'PlasValidate <ver>' and exits 0."""

    def test_version_exits_zero_with_string(self):
        parser = cli.build_parser()
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            with self.assertRaises(SystemExit) as ctx:
                parser.parse_args(["--version"])
        self.assertEqual(ctx.exception.code, 0)
        self.assertEqual(buf.getvalue().strip(), f"PlasValidate {__version__}")


class TestMainDispatch(unittest.TestCase):
    """main() surfaces argparse errors before any command handler runs."""

    def test_unknown_subcommand(self):
        # 'nope' is not a registered subcommand; argparse rejects it (exit 2)
        # before args.func is ever resolved, so no bio-tool handler runs.
        with self.assertRaises(SystemExit) as ctx:
            cli.main(["nope"])
        self.assertEqual(ctx.exception.code, 2)

    def test_filenotfound_returns_one_and_prints_error(self):
        # main() wraps args.func(args) in try/except (FileNotFoundError, ValueError)
        # and returns 1 after printing 'error: ...' to stderr. Drive that branch
        # tool-free: 'auto --start filter' on a fresh, empty output dir makes
        # cmd_auto mkdir the dir, then _auto_barcodes raises FileNotFoundError
        # because <out>/barcodes does not exist -- no bio tool is ever reached.
        with tempfile.TemporaryDirectory() as tmp:
            err = io.StringIO()
            with contextlib.redirect_stderr(err), \
                    contextlib.redirect_stdout(io.StringIO()):
                rc = cli.main(["auto", "--start", "filter", "-o", tmp])
        self.assertEqual(rc, 1)
        self.assertIn("error:", err.getvalue())


if __name__ == "__main__":
    unittest.main(verbosity=2)
