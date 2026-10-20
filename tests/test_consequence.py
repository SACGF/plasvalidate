"""What each difference from the reference does (the validation report's deep dive).

The assembly report lists each difference with its reads; the validation report says what it
does. A substitution in a gene: the codon, the amino acids and an HGVS-style line. A
frameshift: where its new stop falls and how long the protein then is. An in-frame change:
the codons added or removed. A change in a promoter, origin or binding site: what that
element does. One between features: the nearest ones. Plus a short stretch of the reference
over the clone, a plain summary, and what a library design's IUPAC codes became.

Run:  python -m unittest tests.test_consequence -v
"""

from __future__ import annotations

import random
import unittest

from validation_engine import consequence as cq

from tests.test_reference_match import _plain

# a gene at bases 101-412 (+ strand): ATG, 102 codons, TAA
_GENE = "ATG" + "GTGAAAGAACTGTTCACCGGCGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC" \
        "AGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGC" \
        "TGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGACCTACGGCGTGCAGTGCTTCAGCCGCTACCCCGACCACAT" \
        "GAAGCAGCACGACTTCTTCAAGTCCGCCATGCCCGAAGGCTACGTCCAGGAGCGCACCATCTTC" + "TAA"


def _plasmid():
    left = _plain(100, 31).replace("ATG", "ACG")
    right = _plain(2000, 32)
    seq = left + _GENE + right
    gene = ("GFP", "CDS", 101, 100 + len(_GENE), 1, None)
    prom = ("lac promoter", "promoter", 60, 90, 1, None)
    ori = ("ColE1 ori", "rep_origin", 1500, 2000, -1, None)
    return seq, [gene, prom, ori]


def _snp(pos, here, design):
    return {"plasmid_pos": pos, "ref_pos": pos, "kind": "SNP", "plasmid": here,
            "design": design, "frame": "", "likely_artifact": False}


class SubstitutionTest(unittest.TestCase):
    def test_a_missense_change_names_the_codon_and_residue(self):
        seq, feats = _plasmid()
        p = 100 + 3 * 10 + 2                    # codon 11 (GTG.. counting ATG as 1), base 2
        here = seq[p - 1]
        design = next(b for b in "ACGT" if b != here)
        (d,) = cq.describe_all(seq, [_snp(p, here, design)], feats)
        c = d["coding"]
        self.assertEqual((c["gene"], c["codon_no"]), ("GFP", 11))
        self.assertEqual(c["codon_alt"], seq[p - 2:p + 1])
        self.assertEqual(c["codon_ref"], seq[p - 2] + design + seq[p])
        self.assertTrue(c["hgvs"].startswith(f"c.32{design}>{here} p."))
        self.assertIn(d["impact"], ("protein changed", "silent", "protein broken"))
        self.assertEqual(d["features"][0]["name"], "GFP")

    def test_a_gene_on_the_other_strand(self):
        seq, _ = _plasmid()
        n = len(seq)
        rc = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        # the same gene, now read on the minus strand at its mirrored position
        start, end = n - (100 + len(_GENE)) + 1, n - 100
        feats = [("GFP", "CDS", start, end, -1, None)]
        p_plus = 100 + 3 * 10 + 2
        p = n - p_plus + 1
        here = rc[p - 1]
        design = next(b for b in "ACGT" if b != here)
        (d,) = cq.describe_all(rc, [_snp(p, here, design)], feats)
        comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
        self.assertEqual(d["coding"]["codon_no"], 11)
        self.assertTrue(d["coding"]["hgvs"].startswith(f"c.32{comp[design]}>{comp[here]}"))

    def test_a_stop_gained(self):
        seq, feats = _plasmid()
        p = 100 + 3 * 1 + 1                    # codon 2 GTG -> TTG? make it TAG: GTG->TAG needs 2
        seq = seq[:p - 1] + "TAG" + seq[p + 2:]   # the clone has TAG at codon 2
        diffs = [_snp(p, "T", "G"), _snp(p + 1, "A", "T")]
        out = cq.describe_all(seq, diffs, feats)
        self.assertEqual(out[0]["coding"]["effect"], "nonsense")
        self.assertEqual(out[0]["impact"], "protein broken")
        self.assertEqual(out[0]["coding"]["aa_ref"], "Val")


class IndelTest(unittest.TestCase):
    def test_a_frameshift_gives_the_new_stop(self):
        seq, feats = _plasmid()
        p = 100 + 3 * 20 + 1                   # one base missing in codon 21
        clone = seq[:p] + seq[p + 1:]
        feats = [("GFP", "CDS", 101, 100 + len(_GENE) - 1, 1, None)] + feats[1:]
        d = {"plasmid_pos": p, "ref_pos": p, "kind": "DEL", "plasmid": "",
             "design": seq[p], "frame": "frameshift", "likely_artifact": False}
        (e,) = cq.describe_all(clone, [d], feats)
        self.assertEqual(e["coding"]["effect"], "frameshift")
        self.assertEqual(e["impact"], "protein broken")
        self.assertIn("frameshift at codon 21", e["consequence"])
        self.assertEqual(e["coding"]["short"], "frameshift at codon 21")

    def test_a_frameshift_against_a_reference_with_a_typo(self):
        # the reference has an extra base; this plasmid's gene is whole and reads to its stop
        seq, feats = _plasmid()
        p = 100 + 3 * 20 + 1
        d = {"plasmid_pos": p, "ref_pos": p, "kind": "DEL", "plasmid": "", "design": "T",
             "frame": "frameshift", "likely_artifact": False}
        (e,) = cq.describe_all(seq, [d], feats)
        self.assertEqual(e["coding"]["effect"], "whole in the clone")
        self.assertEqual(e["impact"], "other feature")
        self.assertIn("the reference may have an extra or missing base here", e["consequence"])

    def test_an_in_frame_deletion(self):
        seq, feats = _plasmid()
        p = 100 + 3 * 30                       # codon 31 removed whole
        clone = seq[:p] + seq[p + 3:]
        feats = [("GFP", "CDS", 101, 100 + len(_GENE) - 3, 1, None)] + feats[1:]
        d = {"plasmid_pos": p, "ref_pos": p, "kind": "DEL", "plasmid": "",
             "design": seq[p:p + 3], "frame": "in-frame", "likely_artifact": False}
        (e,) = cq.describe_all(clone, [d], feats)
        self.assertEqual(e["coding"]["effect"], "in-frame")
        self.assertIn("1 codon deleted at codon 31", e["consequence"])
        self.assertEqual(e["impact"], "protein changed")


class OtherPlacesTest(unittest.TestCase):
    def test_a_promoter_and_an_origin(self):
        seq, feats = _plasmid()
        (d,) = cq.describe_all(seq, [_snp(70, seq[69], "A" if seq[69] != "A" else "C")], feats)
        self.assertEqual(d["impact"], "regulatory element")
        self.assertIn("promoter", d["consequence"])
        (d,) = cq.describe_all(seq, [_snp(1600, seq[1599], "A" if seq[1599] != "A" else "C")],
                               feats)
        self.assertIn("copy number", d["consequence"])

    def test_between_features_names_the_nearest(self):
        seq, feats = _plasmid()
        (d,) = cq.describe_all(seq, [_snp(95, seq[94], "A" if seq[94] != "A" else "C")], feats)
        self.assertEqual(d["impact"], "between features")
        self.assertIn("6 bases before the start of GFP", d["consequence"])
        self.assertIn("5 bases after the end of lac promoter", d["consequence"])

    def test_the_selection_marker_is_said_as_such(self):
        seq, feats = _plasmid()
        feats[0] = ("AmpR", "CDS") + feats[0][2:]
        p = 100 + 3 * 10 + 2
        (d,) = cq.describe_all(seq, [_snp(p, seq[p - 1], "A" if seq[p - 1] != "A" else "C")],
                               feats)
        self.assertIn("selection marker", d["features"][0]["role"])


class WindowAndSummaryTest(unittest.TestCase):
    def test_the_reference_over_the_clone(self):
        seq, feats = _plasmid()
        p = 500
        d1 = _snp(p, seq[p - 1], "A" if seq[p - 1] != "A" else "C")
        d2 = {"plasmid_pos": p + 5, "kind": "INS", "plasmid": seq[p + 4], "design": "",
              "ref_pos": p + 4}
        d3 = {"plasmid_pos": p + 10, "kind": "DEL", "plasmid": "", "design": "GG",
              "ref_pos": p + 9}
        w = cq.describe_all(seq, [d1, d2, d3], feats)[0]["window"]
        self.assertEqual(len(w["ref"]), len(w["clone"]))
        self.assertEqual(w["marks"].count("^"), 1 + 1 + 2)
        i = cq.WINDOW
        self.assertEqual((w["ref"][i], w["clone"][i]), (d1["design"], seq[p - 1]))
        self.assertEqual(w["ref"][i + 5], "-")
        self.assertIn("GG", w["ref"])
        self.assertEqual(w["start"], p - cq.WINDOW)

    def test_the_summary_puts_the_serious_first(self):
        items = [{"impact": "silent", "coding": {"gene": "GFP", "short": "Val11="},
                  "features": [], "plasmid_pos": 132},
                 {"impact": "protein broken", "coding": {"gene": "GFP",
                                                         "short": "frameshift at codon 21"},
                  "features": [], "plasmid_pos": 161, "likely_artifact": True},
                 {"impact": "regulatory element", "coding": None,
                  "features": [{"name": "lac promoter"}], "plasmid_pos": 70}]
        self.assertEqual(cq.summary(items),
                         "1 breaks a protein (GFP frameshift at codon 21); 1 sits in a "
                         "regulatory element (lac promoter); 1 is silent (GFP Val11=). 1 sits "
                         "where nanopore reads often go wrong (a homopolymer or a methylation "
                         "site): confirm by Sanger before acting on it.")


class IupacTest(unittest.TestCase):
    def test_what_a_library_design_became(self):
        from validation_engine.benchmark import compare_detail
        seq, feats = _plasmid()
        k = 100 + 3 * 40                        # codon 41
        codes = "NN" + ("K" if seq[k + 2] in "GT" else "M")    # K: G or T; M: A or C
        design = seq[:k] + codes + seq[k + 3:]
        d = compare_detail(seq, design)
        self.assertEqual(d["snps"], 0, "an IUPAC code is not a difference")
        (pick,) = cq.iupac_picks(d["msa"], seq, feats)
        self.assertEqual((pick["codes"], pick["bases"], pick["plasmid_pos"]),
                         (codes, seq[k:k + 3], k + 1))
        self.assertEqual((pick["gene"], pick["codon_no"]), ("GFP", 41))
        self.assertIsNotNone(pick["amino_acid"])

    def test_on_the_other_strand_too(self):
        from validation_engine.benchmark import compare_detail
        seq, _ = _plasmid()
        k = 1000
        design = seq[:k] + "NN" + seq[k + 2:]
        rc = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        d = compare_detail(rc, design)          # the clone written the other way round
        (pick,) = cq.iupac_picks(d["msa"], rc, [])
        n = len(seq)
        self.assertEqual(pick["plasmid_pos"], n - (k + 2) + 1)


if __name__ == "__main__":
    unittest.main()
