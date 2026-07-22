"""Feature 06 - context-aware variant confidence.

Tool-free: exercises annotate_variants() and its helpers over synthetic references (no
mappy). Confirms homopolymer + Dam/Dcm flagging, indel frame consequence, the
likely_artifact verdict, and the VCF INFO encoding.

Run:  python -m unittest tests.test_variant_confidence -v
"""

from __future__ import annotations

import unittest

from validation_engine.steps.variants import (
    Variant, annotate_variants, _in_homopolymer, _in_dam_dcm, _is_ccwgg, _vcf_info,
)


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
        ref = "ATGACGACGACGTAA"
        # 1 bp insertion -> frameshift
        ins = Variant(pos=5, ref="A", alt="AG", kind="INS")
        # 3 bp deletion -> in-frame
        dele = Variant(pos=5, ref="ACGA", alt="A", kind="DEL")
        annotate_variants([ins, dele], ref)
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
