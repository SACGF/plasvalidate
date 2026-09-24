"""Unit tests for the depth cap polish puts on the reads it hands Medaka.

A plasmid run is thousands of x deep over a few kb. Medaka's per-position call stops
moving long before that, so the surplus is minimap2 and feature-generation time for
nothing: polish now hands it an even every-k-th sample of about `medaka_max_depth` x.
What must hold is that the sample spans the whole file (not its first corner), that it
is handed to Medaka in place of the full set and cleaned up afterwards, and that a
shallow barcode is passed through untouched.

Medaka itself is stubbed here; the real proof that the consensus doesn't change is the
32-barcode full-vs-capped comparison recorded in CHANGELOG.md.

Run:  python -m unittest tests.test_polish_depth_cap -v
"""

from __future__ import annotations

import gzip
import os
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

from validation_engine.steps import polish as P

try:                        # polish trims the seam with mappy; a bare CI runner may not have it
    import mappy  # noqa: F401
    _HAVE_MAPPY = True
except ImportError:
    _HAVE_MAPPY = False
_NEEDS_MAPPY = "needs mappy (minimap2's Python binding), which polish uses to trim the seam"


def _write_reads(path: Path, n: int, read_len: int) -> None:
    with gzip.open(path, "wt") as fh:
        for i in range(n):
            fh.write(f"@read{i}\n{'A' * read_len}\n+\n{'I' * read_len}\n")


def _read_names(path: Path) -> list[str]:
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        return [l.strip() for i, l in enumerate(fh) if i % 4 == 0]


class TestDepthCappedReads(unittest.TestCase):
    """The sampler itself: how many reads survive, and which ones."""

    def setUp(self):
        self._tmp = TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)
        self.draft = self.tmp / "bc.fasta"
        self.draft.write_text(">bc\n" + "ACGT" * 250 + "\n")      # 1,000 bp
        self.reads = self.tmp / "bc.fastq.gz"

    def _cap(self, max_depth):
        return P._depth_capped_reads("bc", self.reads, self.draft, self.tmp, max_depth)

    def test_deep_reads_are_sampled_down(self):
        _write_reads(self.reads, 1000, 1000)                       # 1,000x over a 1 kb draft
        path, kept = self._cap(100.0)
        self.assertNotEqual(path, self.reads)
        self.assertEqual(kept, 100)
        self.assertEqual(len(_read_names(path)), 100)

    def test_the_sample_spans_the_whole_file(self):
        """Every k-th read, not the first N: a run's last reads must be represented."""
        _write_reads(self.reads, 1000, 1000)
        path, _ = self._cap(100.0)
        names = _read_names(path)
        self.assertEqual(names[0], "@read0")
        self.assertEqual(names[1], "@read10")
        self.assertGreater(int(names[-1][5:]), 900)

    def test_shallow_reads_are_passed_through(self):
        _write_reads(self.reads, 50, 1000)                         # 50x, under the cap
        path, kept = self._cap(400.0)
        self.assertEqual(path, self.reads)
        self.assertEqual(kept, 0)
        self.assertFalse(list(self.tmp.glob("*" + P._SAMPLE_SUFFIX)))

    def test_cap_off_passes_every_read(self):
        _write_reads(self.reads, 1000, 1000)
        for off in (0, 0.0, -1):
            path, kept = self._cap(off)
            self.assertEqual(path, self.reads)
            self.assertEqual(kept, 0)

    def test_unreadable_reads_fall_back_to_the_full_set(self):
        """A sampling failure may cost time; it must never cost a polish."""
        self.reads.write_bytes(b"not a gzip file at all")
        path, kept = self._cap(100.0)
        self.assertEqual(path, self.reads)
        self.assertEqual(kept, 0)


@unittest.skipUnless(_HAVE_MAPPY, _NEEDS_MAPPY)
class TestPolishUsesTheSample(unittest.TestCase):
    """polish_barcode hands Medaka the sample, records it, and tidies it away.

    These fake medaka_consensus itself, so they pin polish to the wrapper path (with Medaka
    installed it would otherwise run the steps directly; see test_wsc_medaka_direct)."""

    def setUp(self):
        pin = mock.patch.dict(os.environ, {P._FORCE_WRAPPER_ENV: "1"})
        pin.start()
        self.addCleanup(pin.stop)
        self._tmp = TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)
        self.draft = self.tmp / "bc.fasta"
        self.draft.write_text(">bc\n" + "ACGT" * 250 + "\n")
        self.reads = self.tmp / "bc.fastq.gz"
        _write_reads(self.reads, 1000, 1000)
        self.out = self.tmp / "out"
        self.seen: list[str] = []

        consensus = ">bc\n" + "ACGT" * 250 + "\n"

        class _Proc:
            returncode = 0

            def __init__(self, cmd, work_dir):
                self.cmd = cmd
                self.work_dir = work_dir

            def communicate(self, timeout=None):
                self.work_dir.mkdir(parents=True, exist_ok=True)
                (self.work_dir / "consensus.fasta").write_text(consensus)
                return "", ""

        outer = self

        def fake_popen(cmd, **kwargs):
            outer.seen = list(cmd)
            work_dir = Path(cmd[cmd.index("-o") + 1])
            return _Proc(cmd, work_dir)

        self._real_popen = P.subprocess.Popen
        P.subprocess.Popen = fake_popen
        self.addCleanup(lambda: setattr(P.subprocess, "Popen", self._real_popen))

    def test_medaka_is_given_the_sample_and_it_is_removed_after(self):
        res = P.polish_barcode("bc", self.draft, self.reads, self.out, max_depth=100.0)
        handed = Path(self.seen[self.seen.index("-i") + 1])
        self.assertEqual(handed.name, "bc" + P._SAMPLE_SUFFIX)
        self.assertEqual(res.reads_sampled, 100)
        self.assertFalse(handed.exists())        # transient, gone once Medaka has run
        self.assertTrue(self.reads.exists())     # the real reads are untouched

    def test_without_a_cap_medaka_gets_the_original_file(self):
        res = P.polish_barcode("bc", self.draft, self.reads, self.out, max_depth=0)
        self.assertEqual(Path(self.seen[self.seen.index("-i") + 1]), self.reads)
        self.assertEqual(res.reads_sampled, 0)

    def test_the_summary_records_the_sample(self):
        res = P.polish_barcode("bc", self.draft, self.reads, self.out, max_depth=100.0)
        summary = self.out / "polish_summary.tsv"
        P.write_summary(summary, [res])
        header, row = summary.read_text().splitlines()
        self.assertEqual(header.split("\t")[-1], "reads_sampled")
        self.assertEqual(row.split("\t")[-1], "100")


class TestWiring(unittest.TestCase):
    def test_the_configured_cap_reaches_both_medaka_passes(self):
        # Runs pipeline.run_barcode with every stage faked and a real rotation, so both the
        # polish pass and the repolish pass run, and records the depth each was handed. It
        # used to count "max_depth=config.medaka_max_depth" in pipeline.py's source.
        from validation_engine.config import PipelineConfig

        from tests._support import temp_dir
        try:
            from test_wsb_pipeline_wiring import FakeStages, run_barcode
        except ImportError:
            from tests.test_wsb_pipeline_wiring import FakeStages, run_barcode

        class Recording(FakeStages):
            def polish_run(self, drafts_dir, reads_dir, output_dir, **kw):
                super().polish_run(drafts_dir, reads_dir, output_dir, **kw)
                self.calls[-1][1]["max_depth"] = kw.get("max_depth")

        self.assertEqual(PipelineConfig.medaka_max_depth, 400.0)
        for cap in (PipelineConfig.medaka_max_depth, 123.0, 0.0):
            stages = Recording(rotate=True)
            run_barcode(stages, temp_dir(self) / "subtree",
                        PipelineConfig(repolish=True, medaka_max_depth=cap))
            passes = [kw["max_depth"] for name, kw in stages.calls if name == "polish"]
            self.assertEqual(passes, [cap, cap], f"medaka_max_depth={cap}")

    @unittest.skipUnless(_HAVE_MAPPY, _NEEDS_MAPPY)
    def test_run_passes_the_cap_to_each_barcode(self):
        seen = []
        real = P.polish_barcode
        P.polish_barcode = lambda *a, **kw: seen.append(kw.get("max_depth")) or real(*a, **kw)
        self.addCleanup(lambda: setattr(P, "polish_barcode", real))
        with TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            drafts, reads, out = tmp / "d", tmp / "r", tmp / "o"
            for p in (drafts, reads):
                p.mkdir()
            (drafts / "bc.fasta").write_text(">bc\nACGT\n")
            _write_reads(reads / "bc.fastq.gz", 4, 4)
            P.run(drafts, reads, out, max_depth=123.0, medaka_cmd="/bin/false")
        self.assertEqual(seen, [123.0])


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
