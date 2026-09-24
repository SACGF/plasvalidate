"""Flye as the FALLBACK assembler (the inverted arrangement).

With `--assembler miniasm --fallback-assembler flye`, the cheap overlap assembler runs on
every subsample and Flye's repeat graph is paid for only where the cheap one disagreed with
the read-length size prior. That is the case an overlap assembler gets wrong: on benchmark
barcode75 miniasm collapsed a 4,690 bp plasmid to 2,345 bp (exactly half) on all fourteen
subsamples, and only the size prior caught it.

These tests pin the routing, not the assembly: that `assembler="flye"` reaches Flye's own
path rather than the miniasm one, that the Flye-only guards (timeout, memory cap) are carried
through, and that a fallback producing nothing stays a non-fatal None.

Run:  python -m unittest tests.test_flye_fallback -v
"""

from __future__ import annotations

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from validation_engine.steps import assemble as A


class TestFlyeFallbackRouting(unittest.TestCase):
    def setUp(self):
        self._tmp = TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)
        self.reads = self.tmp / "bc.sub1.fastq"
        self.reads.write_text("@r1\nACGT\n+\nIIII\n")
        self.calls: list[dict] = []

        real = A.assemble_barcode

        def spy(barcode, reads_path, out_dir, **kw):
            self.calls.append(kw)
            return A.AssembleResult(barcode, self.tmp / "assembly.fasta", [], 0.0, 0)

        A.assemble_barcode = spy
        self.addCleanup(lambda: setattr(A, "assemble_barcode", real))

    def _fallback(self, assembler, **kw):
        return A.assemble_barcode_fallback(
            "bc.sub1", self.reads, self.tmp, assembler, predicted=4690, **kw)

    def test_flye_fallback_goes_to_flyes_own_path(self):
        res = self._fallback("flye")
        self.assertEqual(len(self.calls), 1)
        self.assertEqual(self.calls[0]["assembler"], "flye")
        self.assertIsNotNone(res)

    def test_the_flye_only_guards_are_carried_through(self):
        """A fallback Flye run is still the one that can wedge or balloon, so the timeout
        and the memory cap have to reach it."""
        self._fallback("flye", timeout=600, flye_max_gb=16.0)
        self.assertEqual(self.calls[0]["timeout"], 600)
        self.assertEqual(self.calls[0]["flye_max_gb"], 16.0)

    def test_a_flye_fallback_that_produces_nothing_is_a_non_fatal_none(self):
        A.assemble_barcode = lambda b, r, o, **kw: A.AssembleResult(b, None, [], 0.0, 0)
        self.assertIsNone(self._fallback("flye"))

    def test_miniasm_and_canu_do_not_reach_the_flye_path(self):
        for name in ("miniasm", "canu"):
            self.calls.clear()
            try:
                self._fallback(name)
            except Exception:
                pass                      # the tools aren't stubbed; only the routing matters
            self.assertEqual(self.calls, [], f"{name} must not route through Flye")

    def test_an_unknown_fallback_is_skipped_not_raised(self):
        self.assertIsNone(self._fallback("nosuchassembler"))


class TestWiring(unittest.TestCase):
    """The CLI and the adaptive loop, exercised for real rather than grepped for a string."""

    def _parse(self, *extra):
        import contextlib
        import io

        from validation_engine import cli
        from validation_engine.config import PipelineConfig

        with contextlib.redirect_stderr(io.StringIO()):
            args = cli.build_parser().parse_args(["auto", "in", "-o", "out", *extra])
        return PipelineConfig.from_args(args)

    def test_flye_is_offered_as_both_primary_and_fallback(self):
        cfg = self._parse("--assembler", "flye", "--fallback-assembler", "miniasm")
        self.assertEqual((cfg.assembler, cfg.fallback_assembler), ("flye", "miniasm"))
        cfg = self._parse("--assembler", "miniasm", "--fallback-assembler", "flye")
        self.assertEqual((cfg.assembler, cfg.fallback_assembler), ("miniasm", "flye"))

    def test_every_documented_choice_parses_and_an_unknown_one_is_refused(self):
        for name in ("flye", "miniasm", "canu"):
            self.assertEqual(self._parse("--assembler", name).assembler, name)
        for name in ("miniasm", "canu", "flye", "none"):
            self.assertEqual(self._parse("--fallback-assembler", name).fallback_assembler, name)
        with self.assertRaises(SystemExit):
            self._parse("--assembler", "raven")
        with self.assertRaises(SystemExit):
            self._parse("--fallback-assembler", "raven")

    def test_the_adaptive_loop_hands_the_flye_guards_to_the_fallback(self):
        """A size conflict (every subsample half the predicted size) sends the barcode to the
        Flye fallback; that Flye run is the one that can wedge or balloon, so it must get the
        configured timeout and memory cap, not the defaults."""
        from tests._support import FakeAdaptiveRun

        fake = FakeAdaptiveRun(self, primary_len=2345, fallback_len=4690)
        rec = fake.run(assembler="miniasm", fallback_assembler="flye", flye_timeout=123,
                       flye_max_gb=7.5, read_consensus_enabled=False)
        fallbacks = [kw for name, kw in fake.fallback_calls if name == "flye"]
        self.assertEqual(len(fallbacks), 1)
        self.assertEqual(fallbacks[0]["timeout"], 123)
        self.assertEqual(fallbacks[0]["flye_max_gb"], 7.5)
        self.assertEqual((rec.status, rec.consensus_length), ("ok", 4690))

    def test_the_hard_retry_gets_the_same_guards(self):
        from tests._support import FakeAdaptiveRun

        fake = FakeAdaptiveRun(self, primary_len=2345, fallback_len=None)
        fake.run(assembler="flye", fallback_assembler="none", flye_timeout=321,
                 flye_max_gb=3.0, read_consensus_enabled=False)
        self.assertTrue(fake.primary_calls)
        for kw in fake.primary_calls:          # the pool draws and the hard retry alike
            self.assertEqual((kw["timeout"], kw["flye_max_gb"]), (321, 3.0))


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
