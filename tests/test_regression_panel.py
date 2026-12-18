"""The regression panel's harness (scripts/regression, C6), without running the pipeline.

The panel runs about 16 chosen samples through the real tools and compares each delivered
sequence, verdict, length and QC reasons with golden.tsv; scripts/redeploy.sh runs it on the
incoming code, and a weekly workflow runs the bundled sample. These check the harness itself:
the panel and golden files agree, a change is reported, and the workflow is wired.

Run:  python -m unittest tests.test_regression_panel -v
"""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path
from unittest import mock

REPO = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location(
    "run_regression", REPO / "scripts" / "regression" / "run_regression.py")
rr = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rr)


class PanelTest(unittest.TestCase):
    def test_the_panel(self):
        panel = rr.read_panel()
        self.assertGreaterEqual(len(panel), 14)
        groups = {r["group"] for r in panel}
        self.assertEqual(groups, {"example", "example_aligned", "sup_FBC24981",
                                  "sup_FBC27848", "hac_FBC24981", "elp"})
        self.assertTrue(all(r["why"] for r in panel))
        self.assertEqual(len({(r["group"], r["barcode"]) for r in panel}), len(panel))

    def test_golden_has_the_bundled_sample(self):
        golden = rr.read_golden()
        for be in ("cpu", "gpu"):
            g = golden[("example", "barcode01", be)]
            self.assertEqual((g["verdict"], g["length"]), ("PASS", "6361"))
            self.assertRegex(g["sha256"], r"^[0-9a-f]{64}$")
        panel = {(r["group"], r["barcode"]) for r in rr.read_panel()}
        self.assertTrue({k[:2] for k in golden} <= panel)

    def test_where_the_reads_come_from(self):
        data, elp = Path("/d"), Path("/e")
        self.assertEqual(rr.source("sup_FBC24981", data, elp), Path("/d/basecalls/sup/FBC24981"))
        self.assertEqual(rr.source("hac_FBC24981", data, elp), Path("/d/basecalls/hac/FBC24981"))
        self.assertEqual(rr.source("elp", data, elp), elp)
        self.assertIsNone(rr.source("sup_FBC24981", None, None))
        self.assertTrue((rr.source("example", None, None) / "barcode01.sample.fastq.gz").is_file())
        self.assertEqual(rr.source("example_aligned", None, None),
                         rr.source("example", None, None))

    def test_the_primers_group_must_deliver_what_sup_delivers(self):
        # m13_FBC24981 reruns sup_FBC24981's reads with --primers and is held to its golden rows
        data = Path("/d")
        self.assertEqual(rr.source("m13_FBC24981", data, None), Path("/d/basecalls/sup/FBC24981"))
        self.assertEqual(rr.EXTRA_ARGS["m13_FBC24981"][0], "--primers")
        from validation_engine.inserts import read_primers
        self.assertEqual(read_primers(Path(rr.EXTRA_ARGS["m13_FBC24981"][1]))[0].name, "m13")
        row = {"group": "m13_FBC24981", "barcode": "barcode01", "backend": "cpu",
               "verdict": "PASS", "length": "100", "sha256": "a" * 64, "reasons": ""}
        golden = {("sup_FBC24981", "barcode01", "cpu"): dict(row, group="sup_FBC24981")}
        self.assertEqual(rr.compare([row], golden), [])
        self.assertEqual(len(rr.compare([dict(row, sha256="b" * 64)], golden)), 1)


class CompareTest(unittest.TestCase):
    ROW = {"group": "g", "barcode": "barcode01", "backend": "cpu", "verdict": "PASS",
           "length": "100", "sha256": "a" * 64, "reasons": ""}

    def test_a_change_is_named(self):
        golden = {("g", "barcode01", "cpu"): dict(self.ROW)}
        self.assertEqual(rr.compare([dict(self.ROW)], golden), [])
        got = dict(self.ROW, verdict="WARN", sha256="b" * 64, reasons="homopolymer")
        (line,) = rr.compare([got], golden)
        self.assertIn("verdict 'PASS' -> 'WARN'", line)
        self.assertIn("sha256", line)
        (line,) = rr.compare([got], golden, keys=("length", "sha256"))
        self.assertNotIn("verdict", line)                  # --sequence-only
        (line,) = rr.compare([dict(self.ROW, backend="gpu")], golden)
        self.assertIn("no golden value for the gpu backend", line)

    def test_sequence_only_ignores_the_start_base(self):
        # GitHub's runner has no pLannotate database, so no origin is found and the same circle
        # starts elsewhere: the weekly check failed on that alone from 2 Nov 2026
        from validation_engine.steps.reorient import revcomp
        seq = "ACGTTGCAAGGCTTACCGATAGGCT"

        def row(s):
            with tempfile.TemporaryDirectory() as tmp:
                run = Path(tmp)
                (run / "qc_summary.tsv").write_text("barcode\tverdict\treasons\nbarcode01\tPASS\t\n")
                fa = run / "x.fasta"
                fa.write_text(f">x\n{s}\n")
                with mock.patch("validation_engine.export._final_fasta", return_value=fa):
                    return rr.results("g", run, ["barcode01"], "cpu")[0]

        golden = {("g", "barcode01", "cpu"): row(seq)}
        for same in (seq[9:] + seq[:9], revcomp(seq)):
            self.assertEqual(rr.compare([row(same)], golden, keys=rr.SEQUENCE_KEYS), [])
            self.assertEqual(len(rr.compare([row(same)], golden)), 1)      # the full check sees it
        changed = row("T" + seq[1:])
        self.assertEqual(len(rr.compare([changed], golden, keys=rr.SEQUENCE_KEYS)), 1)

    def test_every_golden_row_has_its_circle(self):
        for key, g in rr.read_golden().items():
            self.assertRegex(g["circle_sha256"], r"^[0-9a-f]{64}$", key)

    def test_record_keeps_other_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "golden.tsv"
            rr.write_golden([dict(self.ROW)], path)
            rr.write_golden([dict(self.ROW, backend="gpu", sha256="c" * 64)], path)
            got = rr.read_golden(path)
            self.assertEqual(sorted(got), [("g", "barcode01", "cpu"), ("g", "barcode01", "gpu")])


class WiringTest(unittest.TestCase):
    def test_the_weekly_workflow_and_the_redeploy(self):
        wf = (REPO / ".github" / "workflows" / "regression.yml").read_text()
        self.assertIn("schedule:", wf)
        self.assertIn("environment-file: environment.lock.yml", wf)
        self.assertIn("--only example --cpu", wf)
        self.assertIn("--sequence-only", wf)
        self.assertIn("regression_check", (REPO / "scripts" / "redeploy.sh").read_text())

    def test_the_redeploy_script_can_be_run_as_documented(self):
        # docs/deploy.md says ./scripts/redeploy.sh; it was stored without its executable
        # bit, so on the server that was "Permission denied"
        import os
        for script in ("redeploy.sh", "backup.sh", "redeploy_requested.sh"):
            self.assertTrue(os.access(REPO / "scripts" / script, os.X_OK), script)

    def test_the_runs_find_the_environments_tools(self):
        # redeploy.sh calls the env's python by full path from a shell with no env active:
        # the pipeline's tools (minimap2, Flye, Medaka) must be found beside that python
        import os
        import sys
        from unittest import mock
        with mock.patch.dict(os.environ, {"PATH": "/usr/bin"}):
            path = rr.tool_env()["PATH"].split(os.pathsep)
        self.assertEqual(path, [os.path.dirname(sys.executable), "/usr/bin"])


if __name__ == "__main__":
    unittest.main()
