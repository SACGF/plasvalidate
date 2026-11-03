"""Feature 06 - context-aware variant confidence.

Tool-free: exercises annotate_variants() and its helpers over synthetic references (no
mappy). Confirms homopolymer + Dam/Dcm flagging, indel frame consequence, the
likely_artifact verdict, and the VCF INFO encoding.

Run:  python -m unittest tests.test_variant_confidence -v
"""

from __future__ import annotations

import random
import unittest
from unittest import mock

import validation_engine.steps.variants as V
from validation_engine.steps.variants import (
    Variant, annotate_variants, _in_homopolymer, _in_dam_dcm, _is_ccwgg, _vcf_info,
    _classify_variant_status,
)


class _Hit:
    """A crafted minimap2-style hit for driving call_variants without mappy."""
    def __init__(self, strand, r_st, r_en, q_st, q_en, cigar):
        self.strand, self.r_st, self.r_en = strand, r_st, r_en
        self.q_st, self.q_en, self.cigar = q_st, q_en, cigar
        span = q_en - q_st
        self.mlen = self.blen = span


class TestReverseStrandVariants(unittest.TestCase):
    """A reverse-strand assembly whose reorient failed must not manufacture SNPs."""

    def _ref(self, n=60):
        return "".join(random.Random(4).choice("ACGT") for _ in range(n))

    def test_reverse_strand_identical_yields_no_variants(self):
        ref = self._ref()
        asm = V.revcomp(ref)                       # same molecule, opposite strand
        n = len(ref)
        with mock.patch.object(V, "orient", return_value=(None, 0.4, "low_coverage", None)), \
             mock.patch.object(V, "_best_hit", return_value=_Hit(-1, 0, n, 0, n, [(n, 0)])):
            variants, _identity, status = V.call_variants(asm, ref, min_coverage=0.5)
        self.assertEqual(variants, [])             # no spurious base-for-base mismatches
        self.assertEqual(status, "identical")

    def test_reverse_strand_recovers_a_real_snp(self):
        ref = self._ref()
        n = len(ref)
        alt = "A" if ref[30] != "A" else "C"
        asm_fwd = ref[:30] + alt + ref[31:]        # one real substitution, plus strand
        asm = V.revcomp(asm_fwd)                    # delivered on the minus strand
        with mock.patch.object(V, "orient", return_value=(None, 0.4, "low_coverage", None)), \
             mock.patch.object(V, "_best_hit", return_value=_Hit(-1, 0, n, 0, n, [(n, 0)])):
            variants, _identity, status = V.call_variants(asm, ref, min_coverage=0.5)
        self.assertEqual(len(variants), 1)         # exactly the real SNP, not n spurious ones
        self.assertEqual(variants[0].kind, "SNP")
        self.assertEqual(variants[0].pos, 31)      # 1-based


class TestClassifyVariantStatus(unittest.TestCase):
    """The comparison verdict must not call a truncated/oversized assembly 'identical'."""

    def test_full_coverage_matching_length_no_variants_is_identical(self):
        self.assertEqual(_classify_variant_status(1.0, False, 5000, 5000, 0.5), "identical")
        self.assertEqual(_classify_variant_status(0.99, False, 4990, 5000, 0.5), "identical")

    def test_truncated_assembly_is_partial_not_identical(self):
        # 3500 bp assembly vs 5000 bp reference: a real 1500 bp deletion is unaligned,
        # so no variants are called and ref_covered ~0.70 -- must NOT read as identical.
        self.assertEqual(_classify_variant_status(0.70, False, 3500, 5000, 0.5), "partial")

    def test_oversized_assembly_is_partial_not_identical(self):
        # Insertion beyond one turn: ref_covered caps at 1.0 but asm_len >> reflen.
        self.assertEqual(_classify_variant_status(1.0, False, 6500, 5000, 0.5), "partial")

    def test_below_min_coverage_is_low_coverage(self):
        self.assertEqual(_classify_variant_status(0.40, False, 2000, 5000, 0.5), "low_coverage")

    def test_variants_present_is_ok(self):
        self.assertEqual(_classify_variant_status(1.0, True, 5000, 5000, 0.5), "ok")

    def test_empty_reference_is_no_alignment(self):
        self.assertEqual(_classify_variant_status(0.0, False, 0, 0, 0.5), "no_alignment")


class TestAStretchIsNotAReadError(unittest.TestCase):
    """Nanopore reads miscall a base or a few, or a run's length: an 861-base deletion that
    starts at a run of 6 T was flagged as a likely read error "in a run of 6 T"."""

    REF = "ACGTAGCTAGGATCCGA" + "T" * 6 + "GCATGCAAGCTTGGCACTGGCCGTCGTTTTACAACG" + "A" * 12 + "CGTGAC"

    def _one(self, v):
        (v,) = V.annotate_variants([v], self.REF)
        return v

    def test_a_long_mixed_deletion_is_not(self):
        i = self.REF.index("TTTTTT")
        v = self._one(V.Variant(pos=i + 1, ref=self.REF[i:i + 30], alt=self.REF[i], kind="DEL"))
        self.assertFalse(v.likely_artifact)
        self.assertEqual(v.context, "")

    def test_a_run_length_change_still_is(self):
        i = self.REF.index("A" * 12) - 1
        v = self._one(V.Variant(pos=i + 1, ref=self.REF[i] + "AAAAA", alt=self.REF[i], kind="DEL"))
        self.assertTrue(v.likely_artifact)
        self.assertIn("run of", v.context)

    def test_a_few_bases_at_a_run_still_are(self):
        i = self.REF.index("TTTTTT")
        v = self._one(V.Variant(pos=i + 1, ref=self.REF[i:i + 3], alt=self.REF[i], kind="DEL"))
        self.assertTrue(v.likely_artifact)


class TestHomopolymer(unittest.TestCase):
    def test_detects_run(self):
        seq = "ACGAAAAACGT"       # AAAAA run at indices 3..7
        self.assertTrue(_in_homopolymer(seq, 5))
        self.assertFalse(_in_homopolymer(seq, 0))

    def test_run_below_threshold_is_false(self):
        seq = "ACGAAACGT"          # only 3 A's
        self.assertFalse(_in_homopolymer(seq, 4))

    def test_wraps_circularly(self):
        seq = "AAACGTACGTAA"       # A's at the end wrap to A's at the start -> run >=4
        self.assertTrue(_in_homopolymer(seq, 0))


class TestDamDcm(unittest.TestCase):
    def test_dam_gatc(self):
        seq = "TTTGATCTTT"         # GATC at 3..6
        self.assertTrue(_in_dam_dcm(seq, 4))
        self.assertTrue(_in_dam_dcm(seq, 3))
        self.assertFalse(_in_dam_dcm(seq, 0))

    def test_dcm_ccwgg(self):
        self.assertTrue(_is_ccwgg("CCAGG"))
        self.assertTrue(_is_ccwgg("CCTGG"))
        self.assertFalse(_is_ccwgg("CCGGG"))
        seq = "AAACCAGGAAA"        # CCAGG at 3..7
        self.assertTrue(_in_dam_dcm(seq, 5))


class TestAnnotate(unittest.TestCase):
    def test_snp_on_homopolymer_is_likely_artifact(self):
        ref = "ACGT" + "TTTTTT" + "ACGT"     # T-run at pos 5..10 (1-based)
        v = Variant(pos=7, ref="T", alt="A", kind="SNP")
        annotate_variants([v], ref)
        self.assertTrue(v.on_homopolymer)
        self.assertTrue(v.likely_artifact)
        self.assertIsNone(v.frame_consequence)         # SNPs get no frame call

    def test_indel_frame_consequence(self):
        # the frame is only called for an indel inside an annotated coding sequence
        from validation_engine.steps.variants import _place
        ref = "ATGACGACGACGTAA"
        # 1 bp insertion -> frameshift
        ins = Variant(pos=5, ref="A", alt="AG", kind="INS", plasmid_pos=5)
        # 3 bp deletion -> in-frame
        dele = Variant(pos=5, ref="ACGA", alt="A", kind="DEL", plasmid_pos=5)
        annotate_variants([ins, dele], ref)
        self.assertIsNone(ins.frame_consequence)                # no gene known yet
        _place([ins, dele], [("orf", "CDS", 1, 15)])
        self.assertEqual(ins.frame_consequence, "frameshift")   # net 1, 1%3!=0
        self.assertEqual(dele.frame_consequence, "in-frame")    # net 3, 3%3==0

    def test_clean_context_not_artifact(self):
        ref = "ACGTACGTACGTACGT"
        v = Variant(pos=6, ref="C", alt="G", kind="SNP")
        annotate_variants([v], ref)
        self.assertFalse(v.likely_artifact)


class TestVcfInfo(unittest.TestCase):
    def test_info_encoding(self):
        v = Variant(pos=7, ref="T", alt="A", kind="SNP",
                    on_homopolymer=True, on_dam_dcm=False,
                    frame_consequence=None, likely_artifact=True)
        info = _vcf_info(v)
        self.assertIn("TYPE=SNP", info)
        self.assertIn("HOMOPOLYMER", info)
        self.assertIn("LIKELY_ARTIFACT", info)
        self.assertNotIn("DAM_DCM", info)

    def test_frame_in_info_for_indel(self):
        v = Variant(pos=5, ref="A", alt="AG", kind="INS",
                    frame_consequence="frameshift", likely_artifact=False)
        self.assertIn("FRAME=frameshift", _vcf_info(v))


if __name__ == "__main__":
    unittest.main(verbosity=2)
