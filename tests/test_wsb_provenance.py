"""Every barcode's subtree records what produced it: <subtree>/provenance.json.

Neither the run outputs nor the report said which PlasValidate or which tool versions made
them, so a result could not be traced back or reproduced. run_barcode now writes, at the
start of each barcode (so it exists even if the run fails):

    {"plasvalidate": "1.0.0", "python": "3.10.20",
     "tools": {"minimap2": "2.31-r1302", ...},
     "intermediates": "plain" | "gzip", "disk_used_pct": 86.6}

The version is the running code's own __version__, not installed package metadata (which on
a machine with an editable install of another checkout names the wrong version). Tool
versions are looked up once per process with cheap calls only: package metadata for the
Python tools, a --version flag for the binaries, never `medaka --version` (a 2.4 s torch
import).

Run:  python -m unittest tests.test_wsb_provenance -v
"""

from __future__ import annotations

import json
import platform
import shutil
import subprocess
import tempfile
import unittest
from collections import namedtuple
from contextlib import ExitStack
from pathlib import Path
from unittest import mock

import validation_engine
from validation_engine import pipeline

try:
    from test_wsb_pipeline_wiring import FakeStages, run_barcode
except ImportError:
    from tests.test_wsb_pipeline_wiring import FakeStages, run_barcode

Usage = namedtuple("Usage", "total used free")


class TestProvenanceFile(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.root, ignore_errors=True)

    def _run(self, used_pct: float):
        total = 1000
        with mock.patch.object(pipeline, "tool_versions", return_value={"minimap2": "2.31-r1302"}), \
                mock.patch.object(pipeline.shutil, "disk_usage",
                                  return_value=Usage(total, int(total * used_pct / 100), 0)):
            run_barcode(FakeStages(), self.root / "sub")
        return json.loads((self.root / "sub" / "provenance.json").read_text())

    def test_contents(self):
        prov = self._run(30.0)
        self.assertEqual(prov, {
            "plasvalidate": validation_engine.__version__,
            "python": platform.python_version(),
            "tools": {"minimap2": "2.31-r1302"},
            "intermediates": "plain",
            "disk_used_pct": 30.0,
            "config": {"assembler": pipeline.PipelineConfig.assembler,
                       "fallback_assembler": pipeline.PipelineConfig.fallback_assembler},
        })

    def test_the_assemblers_actually_configured_are_recorded(self):
        # the report labels an assembly "(fallback)" from these, so they must be the run's own
        with mock.patch.object(pipeline, "tool_versions", return_value={}):
            run_barcode(FakeStages(), self.root / "sub", pipeline.PipelineConfig(
                assembler="miniasm", fallback_assembler="flye"))
        prov = json.loads((self.root / "sub" / "provenance.json").read_text())
        self.assertEqual(prov["config"], {"assembler": "miniasm", "fallback_assembler": "flye"})

    def test_gzip_is_recorded(self):
        self.assertEqual(self._run(80.0)["intermediates"], "gzip")

    def test_written_even_when_a_stage_fails(self):
        def boom(*a, **k):
            raise RuntimeError("medaka exploded")

        raw = self.root / "raw"
        raw.mkdir()
        with ExitStack() as stack:
            for p in FakeStages().patches():
                stack.enter_context(p)
            stack.enter_context(mock.patch.object(pipeline.polish_step, "run", boom))
            stack.enter_context(mock.patch.object(pipeline, "tool_versions", return_value={}))
            res = pipeline.run_barcode("barcode07", raw, self.root / "sub",
                                       pipeline.PipelineConfig())
        self.assertEqual(res.status, "error")
        self.assertTrue((self.root / "sub" / "provenance.json").exists())


class TestToolVersions(unittest.TestCase):
    def setUp(self):
        pipeline._TOOL_VERSIONS = None
        self.addCleanup(setattr, pipeline, "_TOOL_VERSIONS", None)

    def test_looked_up_once_per_process(self):
        calls = []
        real = subprocess.run

        def counting(cmd, *a, **k):
            calls.append(cmd[0])
            return real(cmd, *a, **k)

        with mock.patch.object(pipeline.subprocess, "run", side_effect=counting):
            first = pipeline.tool_versions()
            n = len(calls)
            second = pipeline.tool_versions()
        self.assertEqual(first, second)
        self.assertEqual(len(calls), n)                    # no second round of subprocesses

    def test_never_calls_medaka_version(self):
        seen = []
        real = subprocess.run

        def spy(cmd, *a, **k):
            seen.append(list(cmd))
            return real(cmd, *a, **k)

        with mock.patch.object(pipeline.subprocess, "run", side_effect=spy):
            pipeline.tool_versions()
        self.assertFalse([c for c in seen if Path(c[0]).name.startswith("medaka")])

    def test_a_missing_binary_is_left_out(self):
        with mock.patch.object(pipeline.shutil, "which", return_value=None):
            versions = pipeline.tool_versions()
        for name in ("minimap2", "miniasm", "racon", "flye", "samtools"):
            self.assertNotIn(name, versions)


if __name__ == "__main__":
    unittest.main()
