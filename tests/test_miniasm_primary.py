"""miniasm as the primary assembler: sized for small plasmids, and held to the same caps.

miniasm's default minimum overlap and span are 2,000 bp. On the benchmark's 2.2 kb clones
(barcodes 68 and 69) that left 12 of 36 subsample assemblies with no contig and none circular
at the design length; with both scaled to half the predicted size, 36 of 36 were circular at
exactly the design length. Plasmids of 4 kb and up keep miniasm's defaults (the same flags).

miniasm also ran without the configured per-assembly timeout and memory cap: those reached
the Flye path only, so the portal's 16 GB cap did not protect a miniasm-primary run.

Run:  python -m unittest tests.test_miniasm_primary -v
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from validation_engine import assembly as A
from validation_engine.fastq import open_text
from validation_engine.steps import assemble as S


class _FakeProc:
    returncode = 0
    pid = 999999

    def __init__(self, cmd, log, kwargs):
        self.cmd, self.log, self.kwargs = cmd, log, kwargs

    def communicate(self, timeout=None):
        self.log.append({"cmd": self.cmd, "timeout": timeout,
                         "preexec_fn": self.kwargs.get("preexec_fn")})
        return b"", b""


class _Base(unittest.TestCase):
    def setUp(self):
        self.calls = []
        self._real = A.subprocess.Popen
        A.subprocess.Popen = lambda cmd, **kw: _FakeProc(cmd, self.calls, kw)
        self.addCleanup(lambda: setattr(A.subprocess, "Popen", self._real))
        d = Path(tempfile.mkdtemp())
        self.reads = d / "r.fastq"
        self.reads.write_text("@r\nACGT\n+\nIIII\n")
        self.out = d / "out"

    def _miniasm_cmd(self):
        return next(c["cmd"] for c in self.calls if c["cmd"][0] == "miniasm")


class TestMiniasmSizing(_Base):
    def test_small_plasmids_scale_overlap_and_span(self):
        S.assemble_barcode("bc.sub1", self.reads, self.out, assembler="miniasm",
                           predicted=2165, deconcat_reads=False)
        cmd = self._miniasm_cmd()
        self.assertEqual(cmd[cmd.index("-s") + 1], "1082")
        self.assertEqual(cmd[cmd.index("-o") + 1], "1082")

    def test_large_plasmids_keep_the_defaults(self):
        S.assemble_barcode("bc.sub1", self.reads, self.out, assembler="miniasm",
                           predicted=7221, deconcat_reads=False)
        cmd = self._miniasm_cmd()
        self.assertNotIn("-s", cmd)
        self.assertNotIn("-o", cmd)

    def test_no_prediction_keeps_the_defaults(self):
        S.assemble_barcode("bc.sub1", self.reads, self.out, assembler="miniasm",
                           predicted=None, deconcat_reads=False)
        self.assertNotIn("-s", self._miniasm_cmd())


class TestMiniasmCaps(_Base):
    def _run(self):
        S.assemble_barcode("bc.sub1", self.reads, self.out, assembler="miniasm",
                           timeout=5, flye_max_gb=1.0, predicted=None, deconcat_reads=False)
        self.assertTrue(self.calls, "no subprocess was started")

    def test_configured_timeout_reaches_miniasm_tools(self):
        # one budget for the assembly: each tool gets what is left of the 5 s
        self._run()
        given = [c["timeout"] for c in self.calls]
        self.assertTrue(4 < given[0] <= 5, given)
        self.assertEqual(given, sorted(given, reverse=True))

    def test_memory_cap_reaches_miniasm_tools(self):
        self._run()
        self.assertTrue(all(c["preexec_fn"] is not None for c in self.calls))

    def test_without_caps_the_fallback_timeout_applies(self):
        S.assemble_barcode("bc.sub1", self.reads, self.out, assembler="miniasm",
                           predicted=None, deconcat_reads=False)
        cap = A._fallback_timeout()
        self.assertTrue(all(cap - 60 < c["timeout"] <= cap for c in self.calls))
        self.assertTrue(all(c["preexec_fn"] is None for c in self.calls))


class TestDeconcatNaming(_Base):
    """The same path runs miniasm as the primary assembler and as a fallback, so the reads it
    de-concatenates are named for the assembler, not labelled 'fallback' on every run."""

    def _fake_deconcat(self):
        real = (S.count_tandem_reads, S.deconcatenate_fastq)
        self.addCleanup(lambda: (setattr(S, "count_tandem_reads", real[0]),
                                 setattr(S, "deconcatenate_fastq", real[1])))
        written = []

        def deconcat(src, dst, predicted, **kw):
            written.append(Path(dst))
            with open_text(Path(dst), "wt") as fh:           # gzip for a .gz name
                fh.write("@r\nACGT\n+\nIIII\n")

        S.count_tandem_reads = lambda path, predicted, **kw: (10, 2, 7000)
        S.deconcatenate_fastq = deconcat
        return written

    def test_deconcat_reads_are_named_for_the_assembler(self):
        written = self._fake_deconcat()
        with self.assertLogs(S.log, level="INFO") as logs:
            S.assemble_barcode("bc.sub1", self.reads, self.out, assembler="miniasm",
                               predicted=7221)
        self.assertEqual([p.name for p in written], ["bc.sub1.miniasm.deconcat.fastq"])
        self.assertFalse([m for m in logs.output if "fallback" in m], logs.output)


class TestDeconcatCopy(_Base):
    """The de-concatenated read copy follows --compress and is deleted once its assembly is
    done (it was written plain whatever --compress said, and left in 06_assemble)."""

    def setUp(self):
        super().setUp()
        self.written = TestDeconcatNaming._fake_deconcat(self)

    def test_assembled_from_then_deleted(self):
        S.assemble_barcode("bc.sub1", self.reads, self.out, assembler="miniasm", predicted=7221)
        [copy] = self.written
        self.assertIn(str(copy), self._miniasm_cmd())          # miniasm -f the copy
        self.assertFalse(copy.exists())
        self.assertTrue(self.reads.exists())                    # the subsample stays

    def test_gzipped_when_compress_says_so(self):
        S.assemble_barcode("bc.sub1", self.reads, self.out, assembler="miniasm",
                           predicted=7221, compress=True)
        self.assertEqual([p.name for p in self.written], ["bc.sub1.miniasm.deconcat.fastq.gz"])
        self.assertFalse(self.written[0].exists())

    def test_deleted_when_the_assembly_fails(self):
        A.subprocess.Popen = self._real
        real_run = A.run_tool

        def boom(cmd, stdout, **kw):
            raise RuntimeError("boom")
        A.run_tool = boom
        self.addCleanup(lambda: setattr(A, "run_tool", real_run))
        S.assemble_barcode("bc.sub1", self.reads, self.out, assembler="miniasm", predicted=7221)
        self.assertFalse(self.written[0].exists())

    def test_the_flye_path_too(self):
        flye = []
        real = S._run_flye
        S._run_flye = lambda barcode, cmd, timeout, gb: flye.append(cmd) or False
        self.addCleanup(lambda: setattr(S, "_run_flye", real))
        S.assemble_barcode("bc.sub1", self.reads, self.out, assembler="flye",
                           predicted=7221, compress=True)
        [copy] = self.written
        self.assertEqual(copy.name, "bc.sub1.deconcat.fastq.gz")
        self.assertEqual(flye[0][2], str(copy))
        self.assertFalse(copy.exists())


if __name__ == "__main__":
    unittest.main()
