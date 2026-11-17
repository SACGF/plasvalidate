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
        settings = prov.pop("settings")
        self.assertEqual(prov, {
            "schema_version": 1,
            "plasvalidate": validation_engine.__version__,
            "barcode": "barcode07",
            "preset": "default",
            "python": platform.python_version(),
            "tools": {"minimap2": "2.31-r1302"},
            "intermediates": "plain",
            "disk_used_pct": 30.0,
            "config": {"assembler": pipeline.PipelineConfig.assembler,
                       "fallback_assembler": pipeline.PipelineConfig.fallback_assembler},
        })
        self.assertEqual(settings["assembler"], pipeline.PipelineConfig.assembler)
        self.assertEqual(settings["compress"], "auto")      # as asked; intermediates says plain

    def test_settings_are_every_field_but_the_private_ones(self):
        import dataclasses
        settings = self._run(30.0)["settings"]
        names = {f.name for f in dataclasses.fields(pipeline.PipelineConfig)}
        # (the cut site, 1.3.4, only when one is given: a run without one writes as before)
        self.assertEqual(set(settings), names - set(pipeline.PROVENANCE_PRIVATE)
                         - set(pipeline.PROVENANCE_WHEN_SET))
        for private in ("annotate_cache_dir", "annotate_cache_scope", "medaka_cmd"):
            self.assertNotIn(private, settings)
        # schema 1 holds 1.3.1's own settings from the start
        self.assertEqual((settings["basecaller_model"], settings["medaka_model_explicit"],
                          settings["offline"]), ("", False, False))

    def test_no_server_path_or_owner_is_written(self):
        cfg = pipeline.PipelineConfig(annotate_cache_dir="/srv/pv/data/annotate-cache",
                                      annotate_cache_scope="owner-42",
                                      medaka_cmd="/opt/medaka/bin/medaka_consensus",
                                      medaka_model="/data/lab7/models/my_model.tar.gz")
        with mock.patch.object(pipeline, "tool_versions", return_value={}):
            run_barcode(FakeStages(), self.root / "sub", cfg)
        text = (self.root / "sub" / "provenance.json").read_text()
        for secret in ("/srv/pv", "owner-42", "/opt/medaka", "/data/lab7"):
            self.assertNotIn(secret, text)
        self.assertEqual(json.loads(text)["settings"]["medaka_model"], "my_model.tar.gz")

    def test_the_reference_inserts_are_a_list(self):
        cfg = pipeline.PipelineConfig(reference_inserts=("ins1", "ins2"))
        with mock.patch.object(pipeline, "tool_versions", return_value={}):
            run_barcode(FakeStages(), self.root / "sub", cfg)
        prov = json.loads((self.root / "sub" / "provenance.json").read_text())
        self.assertEqual(prov["settings"]["reference_inserts"], ["ins1", "ins2"])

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


class TestDeclaredVersionWins(unittest.TestCase):
    """Package metadata can name a different install than the one that runs: a pip install
    over a conda one leaves both dist-info folders, and metadata returns whichever it finds
    first. On the benchmark machine that recorded medaka 2.2.2 while 2.2.1 ran. The version a
    package's own __init__.py declares is what runs."""

    def _site(self, name: str, declared: str | None, metadata: str) -> Path:
        import importlib, sys
        site = Path(tempfile.mkdtemp())
        pkg = site / name
        pkg.mkdir()
        (pkg / "__init__.py").write_text(
            f'"""Stand-in tool."""\n__version__ = "{declared}"\n' if declared else "x = 1\n")
        dist = site / f"{name}-{metadata}.dist-info"
        dist.mkdir()
        (dist / "METADATA").write_text(
            f"Metadata-Version: 2.1\nName: {name}\nVersion: {metadata}\n")
        sys.path.insert(0, str(site))
        self.addCleanup(sys.path.remove, str(site))
        importlib.invalidate_caches()
        return site

    def _versions(self, *tools):
        pipeline._TOOL_VERSIONS = None
        self.addCleanup(setattr, pipeline, "_TOOL_VERSIONS", None)
        with mock.patch.object(pipeline, "_PY_TOOLS", tools), \
                mock.patch.object(pipeline, "_BIN_TOOLS", ()):
            return pipeline.tool_versions()

    def test_the_version_the_package_declares_beats_stale_metadata(self):
        self._site("pvstandin_declared", declared="2.2.1", metadata="2.2.2")
        self.assertEqual(self._versions("pvstandin_declared"), {"pvstandin_declared": "2.2.1"})

    def test_metadata_is_used_when_the_package_declares_nothing(self):
        self._site("pvstandin_plain", declared=None, metadata="3.4.5")
        self.assertEqual(self._versions("pvstandin_plain"), {"pvstandin_plain": "3.4.5"})


if __name__ == "__main__":
    unittest.main()
