"""Flye running out of its memory limit fails that sample, saying so, and nothing else.

The portal caps each Flye run's address space (flye_max_gb, RLIMIT_AS) so a runaway cannot
take the host down. The cap applies to Flye's own processes, so the worker carries on, but
Flye then failed with "Error running minimap2" (the real cause, "samtools sort: couldn't
allocate memory", is in a file inside Flye's work dir) and a sample with no other assembly was
reported only as "no assembly produced". Flye needs about 4.8 GB of address space even for a
plasmid it holds in 0.2 GB of RAM (its samtools sort reserves -@ 4 x -m 1G), so a cap set
below that fails every Flye run this way.

These tests put a fake ``flye`` on PATH that really allocates past the cap, and check that
the run carries on, the barcode's assemble folder records the limit, and QC names it.

Run:  python -m unittest tests.test_flye_memory_limit -v
"""

from __future__ import annotations

import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from validation_engine import qc
from validation_engine.steps import assemble as A

try:
    import resource  # noqa: F401
    _HAVE_RLIMIT = True
except ImportError:
    _HAVE_RLIMIT = False

FAKE_FLYE = """
import os, sys
out = sys.argv[sys.argv.index("--out-dir") + 1]
os.makedirs(os.path.join(out, "10-consensus"), exist_ok=True)
mode = os.environ.get("FAKE_FLYE", "alloc")
if mode.startswith("alloc_then_"):       # the retry with Flye's own overlap does otherwise
    mode = mode[len("alloc_then_"):] if out.endswith(".flye_own") else "alloc"
if mode == "ok":
    with open(os.path.join(out, "assembly.fasta"), "w") as fh:
        fh.write(">contig_1\\n" + "ACGT" * 1250 + "\\n")
    with open(os.path.join(out, "assembly_info.txt"), "w") as fh:
        fh.write("#seq_name\\tlength\\tcov.\\tcirc.\\nrepeat\\tmult.\\n")
        fh.write("contig_1\\t5000\\t60\\tY\\tN\\t1\\n")
    sys.exit(0)
print("[flye] INFO: >>>STAGE: consensus", flush=True)
if mode == "alloc":                      # past the cap: Python raises MemoryError
    block = bytearray(3 * 1024 ** 3)
elif mode == "samtools":                 # what real Flye shows: the cause is in a nested log
    with open(os.path.join(out, "10-consensus", "minimap.stderr"), "w") as fh:
        fh.write("samtools sort: couldn't allocate memory for bam_mem\\n")
    print("ERROR: Error running minimap2, terminating. See the alignment error log")
else:                                    # an ordinary failure
    print("ERROR: No disjointigs were assembled - please check if the read type is correct")
sys.exit(1)
"""


@unittest.skipUnless(_HAVE_RLIMIT and sys.platform.startswith("linux"),
                     "the memory cap is RLIMIT_AS, Linux only here")
class FlyeOverItsLimit(unittest.TestCase):
    def setUp(self):
        self._t = tempfile.TemporaryDirectory()
        self.addCleanup(self._t.cleanup)
        self.tmp = Path(self._t.name)
        bin_dir = self.tmp / "bin"
        bin_dir.mkdir()
        flye = bin_dir / "flye"
        flye.write_text(f"#!{sys.executable}\n{FAKE_FLYE}")
        flye.chmod(0o755)
        env = mock.patch.dict(os.environ, {
            "PATH": f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}"})
        env.start()
        self.addCleanup(env.stop)
        os.environ.pop("PLASVALIDATE_FLYE_MAX_GB", None)
        self.reads = self.tmp / "bc.sub1.fastq"
        self.reads.write_text("@r1\nACGT\n+\nIIII\n")
        self.stage = self.tmp / "06_assemble"

    def _assemble(self, mode, gb, name="barcode05.sub1", **kw):
        with mock.patch.dict(os.environ, {"FAKE_FLYE": mode}), \
                self.assertLogs(A.log, "INFO") as logs:
            res = A.assemble_barcode(name, self.reads, self.stage,
                                     flye_max_gb=gb, assembler="flye", **kw)
        return res, "\n".join(logs.output)

    def test_running_out_is_recorded_and_the_run_carries_on(self):
        res, logs = self._assemble("alloc", 1.0)
        self.assertIsNone(res.output)                           # no assembly, no crash
        self.assertIn("Flye ran out of its 1 GB memory limit", logs)
        self._assemble("alloc", 1.0, name="barcode05.sub2")
        self.assertEqual((self.stage / A.MEMORY_LIMIT_FILE).read_text(),
                         "subassembly\tflye_max_gb\nbarcode05.sub1\t1\nbarcode05.sub2\t1\n")

    def test_running_out_before_the_retry_with_flyes_own_overlap_still_counts(self):
        with mock.patch.object(A, "flye_min_overlap", lambda reads, predicted: 4000):
            _, logs = self._assemble("alloc_then_other", 1.0, predicted=5000,
                                     deconcat_reads=False)
        self.assertIn("retrying with Flye's own overlap", logs)
        self.assertIn("No disjointigs were assembled", logs)          # the retry's own failure
        self.assertTrue((self.stage / A.MEMORY_LIMIT_FILE).exists())

    def test_a_retry_that_assembles_is_not_recorded(self):
        with mock.patch.object(A, "flye_min_overlap", lambda reads, predicted: 4000):
            res, logs = self._assemble("alloc_then_ok", 1.0, predicted=5000,
                                       deconcat_reads=False)
        self.assertIn("Flye ran out of its 1 GB memory limit", logs)
        self.assertIsNotNone(res.output)
        self.assertFalse((self.stage / A.MEMORY_LIMIT_FILE).exists())

    def test_the_cause_inside_flyes_work_dir_is_found(self):
        _, logs = self._assemble("samtools", 16.0)
        self.assertIn("Flye ran out of its 16 GB memory limit", logs)
        self.assertTrue((self.stage / A.MEMORY_LIMIT_FILE).exists())

    def test_an_ordinary_failure_is_not_called_memory(self):
        _, logs = self._assemble("other", 16.0)
        self.assertNotIn("memory limit", logs)
        self.assertFalse((self.stage / A.MEMORY_LIMIT_FILE).exists())

    def test_without_a_cap_nothing_is_blamed_on_it(self):
        _, logs = self._assemble("samtools", 0.0)
        self.assertNotIn("memory limit", logs)
        self.assertFalse((self.stage / A.MEMORY_LIMIT_FILE).exists())


class QCNamesTheLimit(unittest.TestCase):
    def _run(self, *, nested: bool):
        d = Path(tempfile.mkdtemp(dir=self._t.name))
        (d / "05_subsample").mkdir()
        (d / "05_subsample" / "subsample_summary.tsv").write_text(
            "barcode\tpredicted_size\tavailable_coverage\tstatus\n"
            "barcode05\t22129\t334.6\tok\nbarcode06\t5040\t300\tok\n")
        stage = (d / "barcodes" / "barcode05" if nested else d) / "06_assemble"
        stage.mkdir(parents=True)
        (stage / A.MEMORY_LIMIT_FILE).write_text(
            "subassembly\tflye_max_gb\nbarcode05.sub25\t16\nbarcode05.sub26\t\n")
        return {r.barcode: r for r in qc.run(d)}

    def setUp(self):
        self._t = tempfile.TemporaryDirectory()
        self.addCleanup(self._t.cleanup)

    def test_a_sample_flye_could_not_assemble_within_the_limit_says_so(self):
        for nested in (True, False):          # a batch run, and one barcode's own folder
            with self.subTest(nested=nested):
                recs = self._run(nested=nested)
                self.assertEqual(recs["barcode05"].verdict, "FAIL")
                self.assertIn("not assembled: Flye ran out of its 16 GB memory limit",
                              recs["barcode05"].reasons)
                self.assertIn("no assembly produced", recs["barcode06"].reasons)


if __name__ == "__main__":
    unittest.main()
