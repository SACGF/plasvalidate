"""Feature 09 - optional Clair3 read-level variant backend.

Tool-free: no Clair3/minimap2/samtools. Covers (1) the VCF parser that turns a Clair3 VCF
into Variant records, (2) graceful fallback to the pure-Python assembly-vs-reference diff
when Clair3 isn't installed (runner returns None) or errors, and (3) the default backend
being unchanged.

Run:  python -m unittest tests.test_clair3_backend -v
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest import mock

from validation_engine.steps import variants as V
from validation_engine.config import PipelineConfig


REF = ("ACGTACGTACGTACGTACGT" * 6)          # 120 bp
ASM = REF

# call_variants() uses mappy (absent in the tool-free test env), and the Clair3 path calls
# it for the identity/status baseline. Stub it so these tests exercise ONLY the backend
# branching + fallback, never mappy. This mirrors a clean ASM==REF result (no py variants).
_PY_DIFF = ([], 0.995, "identical")


def _patch_py_diff(result=_PY_DIFF):
    return mock.patch.object(V, "call_variants", return_value=result)


class TestVcfParser(unittest.TestCase):
    def _write(self, body: str, gz: bool = False) -> Path:
        d = Path(tempfile.mkdtemp())
        if gz:
            import gzip
            p = d / "merge_output.vcf.gz"
            with gzip.open(p, "wt") as fh:
                fh.write(body)
        else:
            p = d / "out.vcf"
            p.write_text(body)
        return p

    VCF = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "ref\t10\t.\tA\tG\t30\tPASS\t.\n"        # SNP
        "ref\t20\t.\tA\tACC\t25\tPASS\t.\n"      # INS
        "ref\t30\t.\tATT\tA\t25\tPASS\t.\n"      # DEL
        "ref\t40\t.\tA\tT\t5\tLowQual\t.\n"      # filtered out
    )

    def test_parses_snp_ins_del_and_drops_nonpass(self):
        vs = V._parse_vcf_variants(self._write(self.VCF))
        kinds = sorted(v.kind for v in vs)
        self.assertEqual(kinds, ["DEL", "INS", "SNP"])       # LowQual dropped
        self.assertTrue(any(v.pos == 10 and v.kind == "SNP" for v in vs))

    def test_parses_gzipped_vcf(self):
        vs = V._parse_vcf_variants(self._write(self.VCF, gz=True))
        self.assertEqual(len(vs), 3)


class TestGracefulFallback(unittest.TestCase):
    def test_runner_none_falls_back_to_python_diff(self):
        # Clair3 not installed -> runner returns None -> pure-Python diff result is used.
        with _patch_py_diff(), tempfile.TemporaryDirectory() as t:
            reads = Path(t) / "reads.fastq"
            reads.write_text("@r\nACGT\n+\nIIII\n")
            vs, ident, status = V.call_variants_clair3(
                ASM, REF, reads, Path(t),
                runner=lambda *a, **k: None)            # simulate missing tool
        self.assertEqual(status, "identical")           # fell back to the py diff (no variants)
        self.assertEqual(vs, [])

    def test_runner_raises_falls_back(self):
        def boom(*a, **k):
            raise RuntimeError("clair3 exploded")
        with _patch_py_diff(), tempfile.TemporaryDirectory() as t:
            reads = Path(t) / "reads.fastq"
            reads.write_text("@r\nACGT\n+\nIIII\n")
            vs, ident, status = V.call_variants_clair3(ASM, REF, reads, Path(t), runner=boom)
        self.assertEqual(status, "identical")           # did not crash; fell back

    def test_no_reads_falls_back(self):
        with _patch_py_diff(), tempfile.TemporaryDirectory() as t:
            vs, ident, status = V.call_variants_clair3(
                ASM, REF, None, Path(t), runner=lambda *a, **k: None)
        self.assertEqual(status, "identical")

    def test_clair3_vcf_supplies_calls(self):
        # Runner returns a VCF path -> its calls become the result (py diff stubbed to empty,
        # so any variant must have come from Clair3, proving the branch is wired).
        def fake_runner(reference, reads_path, out_dir, model, cmd, threads):
            p = Path(out_dir) / "clair3.vcf"
            p.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                         "ref\t15\t.\tA\tG\t40\tPASS\t.\n")
            return p
        with _patch_py_diff(), tempfile.TemporaryDirectory() as t:
            reads = Path(t) / "reads.fastq"
            reads.write_text("@r\nACGT\n+\nIIII\n")
            vs, ident, status = V.call_variants_clair3(ASM, REF, reads, Path(t), runner=fake_runner)
        self.assertEqual(status, "ok")
        self.assertEqual([(v.pos, v.kind) for v in vs], [(15, "SNP")])
        self.assertEqual(ident, 0.995)                  # identity still from the assembly diff


class TestKeepsTheComparison(unittest.TestCase):
    """The Clair3 path rewrote a region check as 'identical' (a WARN became a PASS), and
    its fallback redid the comparison without the features, losing the protein effects."""

    def test_a_region_check_stays_a_region_check(self):
        cmp = V.Comparison([], 1.0, "region", 1.0, 0.07)
        with tempfile.TemporaryDirectory() as t:
            reads = Path(t) / "reads.fastq"
            reads.write_text("@r\nACGT\n+\nIIII\n")

            def fake_runner(reference, reads_path, out_dir, model, cmd, threads):
                p = Path(out_dir) / "clair3.vcf"
                p.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                return p
            vs, ident, status = V.call_variants_clair3(ASM, REF, reads, Path(t),
                                                       runner=fake_runner, comparison=cmp)
        self.assertEqual(status, "region")

    def test_the_fallback_keeps_the_placed_differences(self):
        v = V.Variant(10, "A", "G", "SNP", feature="AmpR", frame_consequence="missense Leu3Pro")
        cmp = V.Comparison([v], 0.99, "ok", 1.0, 1.0)
        with tempfile.TemporaryDirectory() as t:
            vs, ident, status = V.call_variants_clair3(ASM, REF, None, Path(t),
                                                       runner=lambda *a, **k: None,
                                                       comparison=cmp)
        self.assertEqual((vs, status), ([v], "ok"))


class TestConfigDefault(unittest.TestCase):
    def test_default_backend_is_python(self):
        c = PipelineConfig()
        self.assertEqual(c.variants_backend, "python")
        self.assertEqual(c.clair3_cmd, "run_clair3.sh")
        self.assertIsNone(c.clair3_model)


if __name__ == "__main__":
    unittest.main(verbosity=2)
