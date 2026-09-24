"""The mixed-clone check needs `min_variable` co-segregating sites before it calls a mixture.

het_min_variable (default 3, portal "Mixed-clone min variable sites") is the number of
co-segregating variable positions required before a sample can be called mixed. Removing the
gate left the suite green: with the defaults a read is only phased when it covers
`min_covered` (3) variable positions, which hides the gate whenever the two are equal. These
run the real analyze_barcode, reads aligned by minimap2, on a genuine mixture of two
molecules differing at three positions, and ask for 3 and for 4 sites; and check the
pipeline hands the configured value to the step.

Run:  python -m unittest tests.test_het_min_variable -v
"""

from __future__ import annotations

import random
import unittest
from contextlib import ExitStack

from validation_engine import pipeline
from validation_engine.config import PipelineConfig

from tests._support import requires_mappy, temp_dir

try:
    from test_wsb_pipeline_wiring import FakeStages
except ImportError:
    from tests.test_wsb_pipeline_wiring import FakeStages

SNPS = (500, 1500, 2500)


def _random_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


@requires_mappy
class TestTheGateInAnalyzeBarcode(unittest.TestCase):
    def setUp(self):
        from validation_engine.steps import heterogeneity

        self.het = heterogeneity
        self.tmp = temp_dir(self)
        seq = _random_seq(3000, seed=9)
        other = list(seq)
        for pos in SNPS:
            other[pos] = next(b for b in "ACGT" if b != seq[pos])
        other = "".join(other)
        # 20 molecules of the plasmid and 8 of a second one differing at three positions:
        # 29% of full-length reads, inside the 20-50% band a second species is looked for.
        # No read of the second one starts or ends on a SNP, where the aligner would clip it.
        reads = [seq[s:] + seq[:s] for s in range(0, 3000, 150)]
        reads += [other[s:] + other[:s] for s in range(100, 3000, 375)]
        self.final = self.tmp / "bc.fasta"
        self.final.write_text(f">bc\n{seq}\n")
        self.reads = self.tmp / "reads.fastq"
        self.reads.write_text("".join(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n"
                                      for i, s in enumerate(reads)))

    def _verdict(self, min_variable: int):
        p = self.het.HetParams(min_variable=min_variable)
        return self.het.analyze_barcode("bc", self.final, self.reads, self.tmp / "out", p)

    def test_three_co_segregating_sites_make_a_mixture(self):
        res = self._verdict(3)
        self.assertEqual((res.verdict, res.n_variable), ("mixed", 3))
        self.assertAlmostEqual(res.minority_fraction, 8 / 28, places=2)

    def test_asking_for_four_sites_keeps_three_from_calling_a_mixture(self):
        res = self._verdict(4)
        self.assertEqual((res.verdict, res.n_variable), ("homogeneous", 3))


class _RecordingStages(FakeStages):
    def het_run(self, final_dir, reads_dir, output_dir, **kw):
        super().het_run(final_dir, reads_dir, output_dir, **kw)
        self.calls[-1][1]["params"] = kw.get("params")


class TestThePipelineHandsItOn(unittest.TestCase):
    def test_the_configured_minimum_reaches_the_step(self):
        stages = _RecordingStages()
        raw = temp_dir(self) / "raw"
        raw.mkdir()
        with ExitStack() as stack:
            for patch in stages.patches():
                stack.enter_context(patch)
            res = pipeline.run_barcode("barcode07", raw, raw.parent / "subtree",
                                       PipelineConfig(het_min_variable=5))
        self.assertEqual(res.status, "ok", res.error)
        self.assertEqual(stages.call("heterogeneity")["params"].min_variable, 5)

    def test_a_stored_value_below_three_runs_as_three(self):
        # A read is only phased when it covers 3 variable positions, so 1 or 2 never did
        # anything; a configuration saved with one runs as the floor it always behaved as.
        stages = _RecordingStages()
        raw = temp_dir(self) / "raw"
        raw.mkdir()
        with ExitStack() as stack:
            for patch in stages.patches():
                stack.enter_context(patch)
            res = pipeline.run_barcode("barcode07", raw, raw.parent / "subtree",
                                       PipelineConfig(het_min_variable=1))
        self.assertEqual(res.status, "ok", res.error)
        self.assertEqual(stages.call("heterogeneity")["params"].min_variable, 3)


class TestTheCommandLineFloor(unittest.TestCase):
    def _parse(self, value):
        import contextlib
        import io
        from validation_engine import cli
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            args = cli.build_parser().parse_args(
                ["auto", "reads", "-o", "out", "--het-min-variable", value])
        return args, err.getvalue()

    def test_fewer_than_three_sites_is_refused(self):
        for value in ("1", "2"):
            with self.subTest(value=value), self.assertRaises(SystemExit):
                self._parse(value)

    def test_three_or_more_is_accepted(self):
        for value in (3, 5):
            with self.subTest(value=value):
                args, _ = self._parse(str(value))
                self.assertEqual(PipelineConfig.from_args(args).het_min_variable, value)


if __name__ == "__main__":
    unittest.main()
