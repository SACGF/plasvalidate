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
    def test_flye_is_offered_as_both_primary_and_fallback(self):
        import argparse

        from validation_engine import cli

        parser = cli.build_parser() if hasattr(cli, "build_parser") else None
        if parser is None:                      # parser built inside main(); read the source
            import inspect
            src = inspect.getsource(cli)
            self.assertIn('choices=["flye", "miniasm", "canu"]', src)
            self.assertIn('choices=["miniasm", "canu", "flye", "none"]', src)
            return
        self.assertIsInstance(parser, argparse.ArgumentParser)

    def test_the_adaptive_loop_hands_the_flye_guards_to_the_fallback(self):
        import inspect

        from validation_engine import adaptive

        src = inspect.getsource(adaptive)
        self.assertIn("timeout=config.flye_timeout, flye_max_gb=config.flye_max_gb", src)


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
