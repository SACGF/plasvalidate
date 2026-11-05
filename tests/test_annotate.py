"""Unit tests for the pLannotate annotation step (validation_engine/steps/annotate.py).

These tests exercise the module's tool-free seams without ever invoking the real
pLannotate binary:

  * ``_count_features`` and ``_error_line`` are pure functions with real branching
    (GenBank FEATURES-block column-6 parsing that excludes 'source' and stops at
    ORIGIN; error/traceback line extraction). They are called directly against a
    GenBank text file written to a tempdir and against captured-output strings.
  * ``annotate_barcode`` shells out via ``subprocess.run(['plannotate', ...])`` with
    no injected runner, so it is faked with ``mock.patch`` on the module's
    ``subprocess.run``; the fake side_effect writes '<barcode>*.gbk'/'*.html' into
    out_dir (which annotate_barcode globs for) and returns a stub with .returncode
    and .stdout. FileNotFoundError exercises the RuntimeError branch.
  * ``run``'s empty-input graceful-skip branch needs no mock at all: it is pointed
    at an empty input_dir.

Run:  python -m unittest tests.test_annotate -v
"""

from __future__ import annotations

import subprocess
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

from validation_engine.steps import annotate
from validation_engine.steps.annotate import (
    AnnotateResult,
    _count_features,
    _error_line,
    _own_output,
    annotate_barcode,
    run,
)


class TestOwnOutput(unittest.TestCase):
    """The output picker must not steal a prefix-sharing barcode's files."""

    def _dir(self, *names):
        d = Path(tempfile.mkdtemp())
        for n in names:
            (d / n).write_text("", encoding="utf-8")
        return d

    def test_does_not_match_longer_prefix_sharing_barcode(self):
        d = self._dir("barcode1_pLann.gbk", "barcode10_pLann.gbk")
        self.assertEqual(_own_output(d, "barcode1", ".gbk"), d / "barcode1_pLann.gbk")
        self.assertEqual(_own_output(d, "barcode10", ".gbk"), d / "barcode10_pLann.gbk")

    def test_matches_exact_stem_and_underscore_variant(self):
        d = self._dir("bc01.html", "bc01_plannotate.gbk")
        self.assertEqual(_own_output(d, "bc01", ".html"), d / "bc01.html")
        self.assertEqual(_own_output(d, "bc01", ".gbk"), d / "bc01_plannotate.gbk")

    def test_returns_none_when_absent(self):
        self.assertIsNone(_own_output(self._dir("other_pLann.gbk"), "bc01", ".gbk"))


def _genbank_text(feature_keys: list[str], *, with_origin: bool = True) -> str:
    """Build a minimal GenBank record whose FEATURES block holds *feature_keys*.

    Each key is emitted as a real column-6 feature-key line (5 leading spaces),
    interleaved with a deeper-indented (21-space) qualifier line so the parser's
    'qualifiers are not counted' branch is exercised.
    """
    lines = ["LOCUS       test        1000 bp    DNA     circular",
             "FEATURES             Location/Qualifiers"]
    start = 1
    for key in feature_keys:
        lines.append(f"     {key:<15} {start}..{start + 99}")
        lines.append("                     /label=" + key)
        start += 100
    if with_origin:
        lines.append("ORIGIN")
        lines.append("        1 acgtacgtac")
        lines.append("//")
    return "\n".join(lines) + "\n"


class TestCountFeatures(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.addCleanup(self._tmp.cleanup)

    def test_counts_keys_and_excludes_source_and_stops_at_origin(self):
        gbk = self.tmp / "rec.gbk"
        gbk.write_text(
            _genbank_text(["source", "CDS", "rep_origin", "promoter"]),
            encoding="utf-8",
        )
        # source is excluded; parsing stops at ORIGIN -> the three real keys remain.
        self.assertEqual(_count_features(gbk), 3)

    def test_qualifier_lines_are_not_counted(self):
        # Two real feature keys, each followed by a deeper-indented /label qualifier.
        gbk = self.tmp / "quals.gbk"
        gbk.write_text(_genbank_text(["CDS", "terminator"]), encoding="utf-8")
        # Only the two column-6 keys are tallied; the /label= qualifier lines are not.
        self.assertEqual(_count_features(gbk), 2)

    def test_no_features_block_returns_zero(self):
        gbk = self.tmp / "nofeat.gbk"
        gbk.write_text(
            "LOCUS       test        1000 bp\nORIGIN\n        1 acgt\n//\n",
            encoding="utf-8",
        )
        self.assertEqual(_count_features(gbk), 0)

    def test_empty_file_returns_zero(self):
        gbk = self.tmp / "empty.gbk"
        gbk.write_text("", encoding="utf-8")
        self.assertEqual(_count_features(gbk), 0)


class TestErrorLine(unittest.TestCase):
    def test_returns_last_two_error_and_traceback_lines(self):
        # Three error/traceback lines so that errors[-2:] (correct) yields a
        # different result from errors[:2] (a plausible bug): the first 'Error'
        # must be dropped and only the final two joined.
        output = (
            "starting pLannotate\n"
            "Error: first\n"
            "intermediate chatter\n"
            "Error: second\n"
            "Traceback (most recent call last):\n"
        )
        self.assertEqual(
            _error_line(output),
            "Error: second | Traceback (most recent call last):",
        )

    def test_returns_last_line_when_no_error_keywords(self):
        output = "loading database\nwriting output\nall done\n\n"
        self.assertEqual(_error_line(output), "all done")

    def test_empty_output_returns_placeholder(self):
        self.assertEqual(_error_line(""), "(no output)")

    def test_whitespace_only_output_returns_placeholder(self):
        self.assertEqual(_error_line("   \n\t\n   \n"), "(no output)")


class _FakePopen:
    """Minimal subprocess.Popen stand-in: runs *on_start(cmd)* (which writes the fake
    pLannotate outputs) and reports *returncode* / *stdout*."""

    def __init__(self, cmd, on_start=None, returncode=0, stdout=""):
        self.args = cmd
        self.pid = 424242
        self.returncode = returncode
        self._stdout = stdout
        if on_start is not None:
            on_start(cmd)

    def communicate(self, timeout=None):
        return self._stdout, None


def _popen_factory(on_start=None, returncode=0, stdout=""):
    calls = []

    def _popen(cmd, *_a, **_k):
        calls.append(cmd)
        return _FakePopen(cmd, on_start, returncode, stdout)
    _popen.calls = calls
    return _popen


class TestAnnotateBarcode(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.addCleanup(self._tmp.cleanup)
        self.fasta = self.tmp / "bc01.fasta"
        self.fasta.write_text(">bc01\nACGT\n", encoding="utf-8")
        self.out_dir = self.tmp / "out"

    def _side_effect(self, *, returncode=0, write_gbk=True, write_html=True,
                     n_features=2, stdout=""):
        """Return a subprocess.Popen replacement that fakes a pLannotate run."""
        def _write(_cmd):
            if write_gbk:
                # source key + n_features real keys -> _count_features == n_features
                (self.out_dir / "bc01_plannotate.gbk").write_text(
                    _genbank_text(["source"] + [f"gene{i}" for i in range(n_features)]),
                    encoding="utf-8",
                )
            if write_html:
                (self.out_dir / "bc01.html").write_text("<html></html>", encoding="utf-8")
        return _popen_factory(_write, returncode, stdout)

    def test_success_returns_ok_with_counted_features(self):
        with mock.patch.object(annotate.subprocess, "Popen",
                               side_effect=self._side_effect(returncode=0, n_features=2)):
            result = annotate_barcode("bc01", self.fasta, self.out_dir)
        self.assertIsInstance(result, AnnotateResult)
        self.assertEqual(result.status, "ok")
        self.assertEqual(result.n_features, 2)
        self.assertEqual(result.gbk, self.out_dir / "bc01_plannotate.gbk")
        self.assertEqual(result.html, self.out_dir / "bc01.html")

    def test_command_line_is_constructed_correctly(self):
        # Capture the argv passed to subprocess.run and pin every load-bearing
        # token: the program/subcommand, the paired flag values, the always-on
        # output flags, and the threads -> --cores mapping (threads=4 -> '4').
        with mock.patch.object(
            annotate.subprocess, "Popen",
            side_effect=self._side_effect(returncode=0, n_features=2),
        ) as mock_popen:
            annotate_barcode("bc01", self.fasta, self.out_dir, threads=4)
        cmd = mock_popen.call_args.args[0]
        self.assertEqual(cmd[0], "plannotate")
        self.assertEqual(cmd[1], "batch")
        self.assertIn("--htmlfull", cmd)          # BokehJS inside the map (1.3.1)
        self.assertNotIn("--html", cmd)
        self.assertIn("--csv", cmd)
        self.assertEqual(cmd[cmd.index("--input") + 1], str(self.fasta))
        self.assertEqual(cmd[cmd.index("--output") + 1], str(self.out_dir))
        self.assertEqual(cmd[cmd.index("--file_name") + 1], "bc01")
        self.assertEqual(cmd[cmd.index("--cores") + 1], "4")

    def test_nonzero_exit_marks_failed(self):
        with mock.patch.object(annotate.subprocess, "Popen",
                               side_effect=self._side_effect(returncode=1, n_features=2)):
            result = annotate_barcode("bc01", self.fasta, self.out_dir)
        self.assertEqual(result.status, "failed")
        # A failed run's partial output is not trusted: no gbk shipped, feature count unknown
        # (None, not 0, so QC warns "annotation failed" instead of failing the clone).
        self.assertIsNone(result.gbk)
        self.assertIsNone(result.n_features)

    def test_zero_exit_but_no_gbk_flips_to_failed(self):
        with mock.patch.object(annotate.subprocess, "Popen",
                               side_effect=self._side_effect(returncode=0,
                                                             write_gbk=False,
                                                             write_html=False)):
            result = annotate_barcode("bc01", self.fasta, self.out_dir)
        self.assertEqual(result.status, "failed")
        self.assertIsNone(result.n_features)
        self.assertIsNone(result.gbk)

    def test_missing_binary_raises_runtimeerror(self):
        with mock.patch.object(annotate.subprocess, "Popen", side_effect=FileNotFoundError):
            with self.assertRaises(RuntimeError) as ctx:
                annotate_barcode("bc01", self.fasta, self.out_dir)
        self.assertIn("plannotate", str(ctx.exception))

    def test_timeout_marks_failed_without_raising(self):
        # A wedged pLannotate must not propagate; the barcode is marked failed
        # (unannotated) so the batch continues and the report still completes.
        class _Hang(_FakePopen):
            def communicate(self, timeout=None):
                if timeout is not None:
                    raise subprocess.TimeoutExpired(cmd=["plannotate"], timeout=timeout)
                return "", None
        killed = []
        with mock.patch.object(annotate.subprocess, "Popen", side_effect=lambda c, **k: _Hang(c)), \
                mock.patch.object(annotate, "_kill_proc_tree", side_effect=killed.append):
            result = annotate_barcode("bc01", self.fasta, self.out_dir)
        self.assertEqual(result.status, "failed")
        self.assertIsNone(result.gbk)
        self.assertIsNone(result.n_features)
        self.assertEqual(killed, [424242, 424242])      # the whole tree, on each attempt

    def test_a_slow_first_attempt_is_retried_with_a_longer_cap(self):
        # agreed policy: kill at ~5 min, one retry of up to ~25 min, then "annotation failed"
        caps = []
        out_dir, side = self.out_dir, self._side_effect(returncode=0, n_features=3)

        class _SlowOnce(_FakePopen):
            started = 0

            def __init__(self, cmd):
                super().__init__(cmd)
                _SlowOnce.started += 1
                self.first = _SlowOnce.started == 1
                self.waited = False

            def communicate(self, timeout=None):
                if not self.waited:                     # the wait, not the post-kill drain
                    caps.append(timeout)
                    self.waited = True
                    if self.first:
                        raise subprocess.TimeoutExpired(cmd=["plannotate"], timeout=timeout)
                    side(self.args)                     # the retry finishes and writes
                return "", None

        with mock.patch.dict(annotate.os.environ, {}, clear=False), \
                mock.patch.object(annotate.subprocess, "Popen",
                                  side_effect=lambda c, **k: _SlowOnce(c)), \
                mock.patch.object(annotate, "_kill_proc_tree"):
            annotate.os.environ.pop("PLASVALIDATE_ANNOTATE_TIMEOUT", None)
            result = annotate_barcode("bc01", self.fasta, out_dir)
        self.assertEqual(caps, [300.0, 1500.0])
        self.assertEqual((result.status, result.n_features), ("ok", 3))

    def test_stale_output_from_an_earlier_run_is_not_reused(self):
        # a previous run left a full annotation; this run fails -> nothing stale ships
        self.out_dir.mkdir(parents=True)
        (self.out_dir / "bc01_plannotate.gbk").write_text(_genbank_text(["source", "old"]), encoding="utf-8")
        (self.out_dir / "bc01.html").write_text("<html>old</html>", encoding="utf-8")
        (self.out_dir / "bc010_plannotate.gbk").write_text("other barcode", encoding="utf-8")
        with mock.patch.object(annotate.subprocess, "Popen",
                               side_effect=self._side_effect(returncode=1, write_gbk=False,
                                                             write_html=False)):
            result = annotate_barcode("bc01", self.fasta, self.out_dir)
        self.assertIsNone(result.gbk)
        self.assertFalse((self.out_dir / "bc01_plannotate.gbk").exists())
        self.assertFalse((self.out_dir / "bc01.html").exists())
        self.assertTrue((self.out_dir / "bc010_plannotate.gbk").exists())   # not ours, kept


class TestRunEmptyInput(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.addCleanup(self._tmp.cleanup)

    def test_empty_input_dir_skips_gracefully(self):
        input_dir = self.tmp / "in"
        input_dir.mkdir()
        output_dir = self.tmp / "out"
        # No *.fasta present -> graceful skip; no subprocess should ever be called.
        with mock.patch.object(annotate.subprocess, "Popen",
                               side_effect=AssertionError("subprocess must not run")):
            results = run(input_dir, output_dir)
        self.assertEqual(results, [])

        summary = output_dir / annotate.SUMMARY_FILENAME
        self.assertTrue(summary.exists())
        # Only the header row is written when there is nothing to annotate.
        self.assertEqual(
            summary.read_text(encoding="utf-8"),
            "barcode\tn_features\tgbk\thtml\tstatus\tsource\n",
        )


class TestRunPrimaryPath(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.addCleanup(self._tmp.cleanup)

    def _fake_run(self, feature_counts):
        """subprocess.Popen replacement that reads --file_name/--output from argv.

        For each barcode it writes a real '<barcode>_plannotate.gbk' whose
        FEATURES block holds a 'source' key plus *feature_counts[barcode]* real
        keys (so _count_features == the mapped count), and a '<barcode>.html'.
        """
        def _write(cmd):
            barcode = cmd[cmd.index("--file_name") + 1]
            odir = Path(cmd[cmd.index("--output") + 1])
            n = feature_counts[barcode]
            (odir / f"{barcode}_plannotate.gbk").write_text(
                _genbank_text(["source"] + [f"gene{i}" for i in range(n)]),
                encoding="utf-8",
            )
            (odir / f"{barcode}.html").write_text("<html></html>", encoding="utf-8")
        return _popen_factory(_write)

    def test_run_annotates_each_fasta_and_writes_data_rows(self):
        input_dir = self.tmp / "in"
        input_dir.mkdir()
        output_dir = self.tmp / "out"
        (input_dir / "bc01.fasta").write_text(">bc01\nACGT\n", encoding="utf-8")
        (input_dir / "bc02.fasta").write_text(">bc02\nTTGG\n", encoding="utf-8")

        with mock.patch.object(
            annotate.subprocess, "Popen",
            side_effect=self._fake_run({"bc01": 2, "bc02": 3}),
        ):
            results = run(input_dir, output_dir, processes=1)

        # processes=1 walks sorted(*.fasta), so results are bc01 then bc02.
        self.assertEqual([r.barcode for r in results], ["bc01", "bc02"])
        self.assertEqual([r.n_features for r in results], [2, 3])
        self.assertEqual([r.status for r in results], ["ok", "ok"])
        self.assertEqual(results[0].gbk, output_dir / "bc01_plannotate.gbk")
        self.assertEqual(results[0].html, output_dir / "bc01.html")
        self.assertEqual(results[1].gbk, output_dir / "bc02_plannotate.gbk")
        self.assertEqual(results[1].html, output_dir / "bc02.html")

        summary = output_dir / annotate.SUMMARY_FILENAME
        # Exact TSV pins field order, basename (not full-path) emission, and status.
        self.assertEqual(
            summary.read_text(encoding="utf-8"),
            "barcode\tn_features\tgbk\thtml\tstatus\tsource\n"
            "bc01\t2\tbc01_plannotate.gbk\tbc01.html\tok\tplannotate\n"
            "bc02\t3\tbc02_plannotate.gbk\tbc02.html\tok\tplannotate\n",
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)


class RfamTest(unittest.TestCase):
    """Rfam is off by default (1.3.2): the full search runs pLannotate's own sources less Rfam,
    named in the options (so the cache key) by a token that reaches pLannotate as --yaml-file."""

    def test_the_options(self):
        self.assertEqual(annotate.plannotate_options(), annotate.PLANNOTATE_OPTIONS + (annotate.NO_RFAM,))
        self.assertEqual(annotate.plannotate_options(rfam=True), annotate.PLANNOTATE_OPTIONS)
        # fast mode never searches Rfam, and pLannotate refuses --yaml-file with --fast
        self.assertEqual(annotate.plannotate_options(True, rfam=False),
                         annotate.PLANNOTATE_OPTIONS + (annotate.PLANNOTATE_FAST_OPTION,))

    def test_the_token_becomes_a_source_list_without_rfam(self):
        src = Path(tempfile.mkdtemp()) / "databases.yml"
        src.write_text("---\nRfam:\n  method: infernal\n  parameters: []\n\n"
                       "fpbase:\n  method: diamond\n  parameters:\n    - -k 0\n\n"
                       "snapgene:\n  method: blastn\n")
        with mock.patch.dict(annotate._NO_RFAM_YAML, clear=True), \
                mock.patch.object(annotate, "_packaged_sources", return_value=src):
            cli = annotate._cli_options(annotate.plannotate_options())
            self.assertNotIn(annotate.NO_RFAM, cli)
            text = Path(cli[cli.index("--yaml-file") + 1]).read_text()
        self.assertNotIn("Rfam", text)
        self.assertNotIn("infernal", text)
        self.assertIn("fpbase:\n  method: diamond\n  parameters:\n    - -k 0", text)
        self.assertIn("snapgene:", text)
        self.assertEqual(annotate._cli_options(annotate.PLANNOTATE_OPTIONS),
                         list(annotate.PLANNOTATE_OPTIONS))

    def test_without_the_source_list_it_searches_as_it_is(self):
        fa = Path(tempfile.mkdtemp()) / "bc.fasta"
        fa.write_text(">bc\nACGT\n")
        seen = []
        with mock.patch.dict(annotate._NO_RFAM_YAML, clear=True), \
                mock.patch.object(annotate, "_packaged_sources", return_value=None), \
                mock.patch.object(annotate, "_run_plannotate",
                                  side_effect=lambda *a, **k: seen.append(a[3]) or "failed"), \
                self.assertLogs(annotate.log, "WARNING"):
            annotate.annotate_barcode("bc", fa, fa.parent / "out")
        self.assertEqual(seen, [annotate.PLANNOTATE_OPTIONS])

    def test_the_flags(self):
        from validation_engine import cli
        from validation_engine.config import PipelineConfig
        def cfg(*argv):
            return PipelineConfig.from_args(cli.parse_args(["auto", "r", "-o", "o", *argv]))
        self.assertFalse(cfg().annotate_rfam)
        self.assertTrue(cfg("--rfam").annotate_rfam)
        self.assertFalse(cfg("--rfam", "--no-rfam").annotate_rfam)
