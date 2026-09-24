"""Intermediate read files are compressed automatically when disk is tight.

The pipeline writes several copies of each barcode's reads (concat, trim, subsample draws,
Medaka's sample). Gzipping them costs about 12% of a run's CPU; writing them plain costs 2-3x
the disk while the run is going. ``compress`` is now ``auto`` (the default), ``on`` or
``off``: ``auto`` measures the filesystem holding the barcode's subtree at the start of each
barcode and writes plain files below 50% used, gzip at 50% or more. Every stage still sees a
plain bool, resolved once per barcode.

Run:  python -m unittest tests.test_wsb_compress -v
"""

from __future__ import annotations

import shutil
import tempfile
import unittest
from collections import namedtuple
from pathlib import Path
from unittest import mock

from validation_engine import cli, pipeline
from validation_engine.config import PipelineConfig

try:
    from test_wsb_pipeline_wiring import FakeStages, run_barcode
except ImportError:
    from tests.test_wsb_pipeline_wiring import FakeStages, run_barcode

Usage = namedtuple("Usage", "total used free")


def _usage(pct: float):
    total = 1000 * 1024 ** 3
    used = int(total * pct / 100)
    return Usage(total, used, total - used)


class TestResolve(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def _auto(self, pct: float):
        with mock.patch.object(pipeline.shutil, "disk_usage", return_value=_usage(pct)):
            return pipeline.resolve_compress("auto", self.tmp)

    def test_auto_writes_plain_below_half_full(self):
        self.assertEqual(self._auto(49.9), (False, 49.9))
        self.assertEqual(self._auto(10.0), (False, 10.0))

    def test_auto_gzips_at_half_full_and_above(self):
        self.assertEqual(self._auto(50.0), (True, 50.0))
        self.assertEqual(self._auto(91.0), (True, 91.0))

    def test_on_and_off_ignore_the_disk(self):
        with mock.patch.object(pipeline.shutil, "disk_usage", return_value=_usage(10.0)):
            self.assertTrue(pipeline.resolve_compress("on", self.tmp)[0])
            self.assertTrue(pipeline.resolve_compress(True, self.tmp)[0])
        with mock.patch.object(pipeline.shutil, "disk_usage", return_value=_usage(95.0)):
            self.assertFalse(pipeline.resolve_compress("off", self.tmp)[0])
            self.assertFalse(pipeline.resolve_compress(False, self.tmp)[0])

    def test_a_path_that_does_not_exist_yet_measures_its_nearest_parent(self):
        seen = []

        def fake(path):
            seen.append(Path(path))
            return _usage(20.0)

        with mock.patch.object(pipeline.shutil, "disk_usage", side_effect=fake):
            pipeline.resolve_compress("auto", self.tmp / "not" / "yet" / "here")
        self.assertEqual(seen, [self.tmp])

    def test_an_unknown_setting_is_an_error(self):
        with self.assertRaises(ValueError):
            pipeline.resolve_compress("maybe", self.tmp)


class TestCli(unittest.TestCase):
    def _config(self, *extra):
        args = cli.build_parser().parse_args(["auto", "run", "-o", "out", *extra])
        return PipelineConfig.from_args(args)

    def test_default_is_auto(self):
        self.assertEqual(PipelineConfig().compress, "auto")
        self.assertEqual(self._config().compress, "auto")

    def test_on_off_auto_round_trip(self):
        for value in ("on", "off", "auto"):
            self.assertEqual(self._config("--compress", value).compress, value)

    def test_uncompressed_is_kept_as_off(self):
        self.assertEqual(self._config("--uncompressed").compress, "off")

    def test_uncompressed_with_compress_on_is_refused(self):
        with self.assertRaises(ValueError):
            self._config("--uncompressed", "--compress", "on")


class TestRunBarcodeResolvesOnce(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.root, ignore_errors=True)

    def _run(self, pct: float, setting="auto"):
        f = FakeStages()
        with mock.patch.object(pipeline.shutil, "disk_usage", return_value=_usage(pct)):
            run_barcode(f, self.root / "sub", PipelineConfig(compress=setting))
        return f

    def test_plain_intermediates_on_a_roomy_disk(self):
        f = self._run(30.0)
        self.assertIs(f.call("concat")["compress"], False)
        self.assertEqual(f.call("concat")["out_path"].name, "barcode07.fastq")
        self.assertIs(f.call("trim")["compress"], False)
        self.assertIs(f.call("assemble")["compress"], False)     # the adaptive unit gets a bool

    def test_gzip_intermediates_on_a_full_disk(self):
        f = self._run(70.0)
        self.assertIs(f.call("concat")["compress"], True)
        self.assertEqual(f.call("concat")["out_path"].name, "barcode07.fastq.gz")
        self.assertIs(f.call("assemble")["compress"], True)

    def test_forced_off_on_a_full_disk(self):
        f = self._run(95.0, setting="off")
        self.assertIs(f.call("concat")["compress"], False)


if __name__ == "__main__":
    unittest.main()
