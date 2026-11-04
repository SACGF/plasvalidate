"""Primers either side of a difference and a digest that tells its versions apart (#14).

For each difference from the design the report gives a Sanger primer pair either side of it
(a 400 to 900 bp product, the difference 60 bp clear of each primer, primers 18 to 25 nt
at 57 to 63 °C within 2 °C of each other, 40 to 60% GC, a G or C at the 3' end, no run of 4,
a 3' end found once on either strand) and the enzymes whose site the difference makes or
breaks, with each version's fragments. Melting temperatures are SantaLucia (1998) nearest
neighbours, checked against published values. When no pair or no enzyme meets the rules the
result says so.

Run:  python -m unittest tests.test_confirm -v
"""

from __future__ import annotations

import csv
import random
import unittest

from validation_engine import confirm as cf

from tests._support import requires_mappy, temp_dir

_COMP = str.maketrans("ACGT", "TGCA")


def _rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


def _background(n: int, seed: int) -> str:
    """Random sequence without a run of 4 and without a site of any enzyme in the table
    that the tests make or break (EcoRI, BamHI), so only the planted ones count."""
    rng = random.Random(seed)
    out: list[str] = []
    while len(out) < n:
        b = rng.choice("ACGT")
        if len(out) >= 3 and out[-1] == out[-2] == out[-3] == b:
            continue
        out.append(b)
        tail = "".join(out[-6:])
        if tail in ("GAATTC", "GGATCC"):
            out.pop()
    return "".join(out)


def _circ(seq: str, start: int, end: int) -> str:
    """seq[start..end] 1-based inclusive on a circle (start > end runs across base 1)."""
    if start <= end:
        return seq[start - 1:end]
    return seq[start - 1:] + seq[:end]


def _count_both_strands(seq: str, kmer: str) -> int:
    n = 0
    for strand in (seq, _rc(seq)):
        text = strand + strand[:len(kmer) - 1]
        n += sum(1 for j in range(len(strand)) if text.startswith(kmer, j))
    return n


class TestMeltingTemperature(unittest.TestCase):
    def test_published_values(self):
        # Biopython's MeltingTemp documentation: Tm_NN of this 28-mer with the Allawi and
        # SantaLucia (1997) / SantaLucia (1998) unified table, 50 mM Na+, 25 nM of each
        # strand, is 60.32 °C
        self.assertAlmostEqual(cf.tm("CGTTCCAAAGATGTGGGCATGAGCTTAC", primer_nM=25,
                                     template_nM=25), 60.32, places=2)
        # the M13 forward (-20) primer under the same conditions: 49.17 °C (Biopython 1.86
        # Tm_NN, DNA_NN3), and 53.86 °C with 250 nM primer in excess over its template
        self.assertAlmostEqual(cf.tm("GTAAAACGACGGCCAGT", primer_nM=25, template_nM=25),
                               49.17, places=2)
        self.assertAlmostEqual(cf.tm("GTAAAACGACGGCCAGT"), 53.86, places=2)
        self.assertAlmostEqual(cf.tm("TAATACGACTCACTATAGGG"), 48.68, places=2)   # T7

    def test_worked_by_hand_from_the_table(self):
        # 5'-CGTTGA-3' from SantaLucia (1998) Table 2: initiation with a terminal G.C and
        # with a terminal A.T, then the steps CG, GT, TT, TG (= CA/GT) and GA; the salt term
        # 0.368 x 5 x ln 0.05 and 250 nM primer on top
        import math
        dh = 0.1 + 2.3 - 10.6 - 8.4 - 7.9 - 8.5 - 8.2
        ds = -2.8 + 4.1 - 27.2 - 22.4 - 22.2 - 22.7 - 22.2
        ds += 0.368 * 5 * math.log(0.05)
        want = 1000 * dh / (ds + 1.987 * math.log(250e-9)) - 273.15
        self.assertAlmostEqual(cf.tm("CGTTGA"), want, places=6)

    def test_a_longer_and_richer_primer_melts_higher(self):
        self.assertGreater(cf.tm("GCGCGGCCGCGCGG"), cf.tm("ATATTATAATATAT"))
        self.assertGreater(cf.tm("ACGTACGTACGTACGTACGT"), cf.tm("ACGTACGTACGT"))

    def test_only_plain_bases(self):
        with self.assertRaises(ValueError):
            cf.tm("ACGTNACGT")


class TestPrimers(unittest.TestCase):
    def _check_rules(self, seq: str, pos: int, aid: dict, circular: bool = True):
        p = aid["primers"]
        self.assertIsNotNone(p, aid["primers_text"])
        f, r = p["forward"], p["reverse"]
        L = len(seq)
        self.assertEqual(f["seq"], _circ(seq, f["from"], f["to"]))
        self.assertEqual(r["seq"], _rc(_circ(seq, r["to"], r["from"])))
        for q in (f, r):
            s = q["seq"]
            self.assertTrue(18 <= len(s) <= 25, s)
            self.assertTrue(57 <= cf.tm(s) <= 63, s)
            self.assertAlmostEqual(q["tm"], round(cf.tm(s), 1))
            gc = sum(b in "GC" for b in s) / len(s)
            self.assertTrue(0.40 <= gc <= 0.60, s)
            self.assertIn(s[-1], "GC")
            for b in "ACGT":
                self.assertNotIn(b * 4, s)
            self.assertEqual(_count_both_strands(seq, s[-12:]), 1, s)
        self.assertLessEqual(abs(f["tm"] - r["tm"]), 2.0)
        self.assertTrue(400 <= p["product"] <= 900)
        self.assertEqual(p["product"], (r["from"] - f["from"]) % L + 1)
        # the difference at least 60 bp clear of each primer
        self.assertGreaterEqual((pos - f["to"]) % L - 1, 60)
        self.assertGreaterEqual((r["to"] - pos) % L - 1, 60)
        self.assertEqual(aid["primers_text"], f"Primers either side (product {p['product']:,} bp)")

    def test_a_pair_either_side_meets_every_rule(self):
        seq = _background(6000, 1)
        for pos in (700, 3000, 5200):
            alt = seq[pos - 1]
            ref = next(b for b in "ACGT" if b != alt)
            aid = cf.aids(seq, pos, ref, alt, "SNP")
            self.assertTrue(aid["worked_out"])
            self._check_rules(seq, pos, aid)

    def test_across_base_1_on_a_circle(self):
        seq = _background(5000, 2)
        pos = 20
        aid = cf.aids(seq, pos, "A" if seq[19] != "A" else "C", seq[19], "SNP")
        self._check_rules(seq, pos, aid)
        f = aid["primers"]["forward"]
        self.assertGreater(f["from"], 4000, "the forward primer sits before base 1")
        # the same difference near the end, the reverse primer after base 1
        pos = 4985
        aid = cf.aids(seq, pos, "A" if seq[pos - 1] != "A" else "C", seq[pos - 1], "SNP")
        self._check_rules(seq, pos, aid)
        self.assertLess(aid["primers"]["reverse"]["from"], 1000)

    def test_a_linear_sequence_does_not_wrap(self):
        seq = _background(5000, 2)
        aid = cf.aids(seq, 20, "A" if seq[19] != "A" else "C", seq[19], "SNP", circular=False)
        self.assertIsNone(aid["primers"])
        self.assertTrue(aid["primers_text"].startswith("No primer pair meets the rules for a "
                                                       "400 to 900 bp product"))

    def test_no_pair_when_every_3_prime_end_is_found_twice(self):
        # two copies of one stretch: every 12-mer is on the plasmid twice
        half = _background(3000, 3)
        seq = half + half
        aid = cf.aids(seq, 1500, "A" if seq[1499] != "A" else "C", seq[1499], "SNP")
        self.assertTrue(aid["worked_out"])
        self.assertIsNone(aid["primers"])
        self.assertIn("No primer pair meets the rules", aid["primers_text"])
        self.assertIn("a 3′ end found once on the plasmid", aid["primers_text"])

    def test_no_pair_in_sequence_no_primer_fits(self):
        seq = "AT" * 2000 + _background(2000, 4)
        aid = cf.aids(seq, 1000, "C", seq[999], "SNP")
        self.assertIsNone(aid["primers"])
        self.assertIn("No primer pair meets the rules", aid["primers_text"])

    def test_an_insertion_too_long_for_one_product(self):
        design = _background(6000, 5)
        extra = _background(1000, 6)
        clone = design[:3000] + extra + design[3000:]
        aid = cf.aids(clone, 3001, "", extra, "INS")
        self.assertTrue(aid["worked_out"])
        self.assertIsNone(aid["primers"])
        self.assertEqual(aid["primers_text"],
                         "No primer pair: the difference covers 1,000 bp, more than a 400 to "
                         "900 bp product with the difference 60 bp clear of each primer can "
                         "hold.")

    def test_an_indel_gives_both_products(self):
        design = _background(6000, 7)
        clone = design[:3000] + "GTC" + design[3000:]
        aid = cf.aids(clone, 3001, "", "GTC", "INS")
        p = aid["primers"]
        self.assertEqual(p["product_design"], p["product"] - 3)
        self.assertIn(f"; the design's {p['product'] - 3:,} bp)", aid["primers_text"])
        clone = design[:3000] + design[3004:]
        aid = cf.aids(clone, 3000, design[3000:3004], "", "DEL")
        p = aid["primers"]
        self.assertEqual(p["product_design"], p["product"] + 4)

    def test_bases_that_are_not_there(self):
        seq = _background(5000, 8)
        other = next(b for b in "ACGT" if b not in (seq[99], seq[99].translate(_COMP)))
        aid = cf.aids(seq, 100, seq[99], other, "SNP")
        self.assertFalse(aid["worked_out"])
        self.assertIsNone(aid["primers"])
        self.assertEqual(aid["enzymes"], [])
        self.assertEqual(aid["primers_text"],
                         "Not worked out: the bases given aren't at this position.")
        self.assertFalse(cf.aids(seq, None, "A", "C", "SNP")["worked_out"])


class TestDigest(unittest.TestCase):
    def test_a_substitution_that_destroys_a_site(self):
        bg = _background(6000, 11)
        design = bg[:1000] + "GAATTC" + bg[1006:3500] + "GAATTC" + bg[3506:]
        clone = design[:3502] + "G" + design[3503:]          # GAATTC -> GAGTTC
        aid = cf.aids(clone, 3503, "A", "G", "SNP")
        eco = next(e for e in aid["enzymes"] if e["name"] == "EcoRI")
        self.assertEqual((eco["cuts_design"], eco["cuts_clone"]), (2, 1))
        self.assertEqual(eco["fragments_design"], [3500, 2500])
        self.assertEqual(eco["fragments_clone"], [6000])
        self.assertEqual(eco["text"], "EcoRI cuts the design twice, this clone once: "
                                      "3,500 + 2,500 bp vs 6,000 bp linear")
        self.assertEqual(aid["enzymes_text"], "")

    def test_cut_one_and_not_the_other_comes_first(self):
        bg = _background(6000, 12)
        design = bg[:1000] + "GAATTC" + bg[1006:3500] + "GGATCC" + bg[3506:4200] + "GGATCC" + bg[4206:]
        # one substitution breaks both: GAATTC -> GAGTTC, and one of the two BamHI sites
        clone = design[:1002] + "G" + design[1003:]
        aid = cf.aids(clone, 1003, "A", "G", "SNP")
        self.assertEqual(aid["enzymes"][0]["text"],
                         "EcoRI cuts the design, not this clone: 6,000 bp linear vs "
                         "6,000 bp uncut")
        # names are the caller's (the Compare page names its two clones)
        aid = cf.aids(clone, 1003, "A", "G", "SNP", names=("clone_B", "clone_A"))
        self.assertTrue(aid["enzymes"][0]["text"].startswith("EcoRI cuts clone_A, not clone_B"))

    def test_an_insertion_that_creates_a_site(self):
        bg = _background(6000, 13)
        design = bg[:2995] + "GAATTAGG" + bg[3003:]
        clone = design[:3000] + "C" + design[3000:]           # GAATT + C + AGG
        self.assertIn("GAATTC", clone)
        aid = cf.aids(clone, 3001, "", "C", "INS")
        eco = next(e for e in aid["enzymes"] if e["name"] == "EcoRI")
        self.assertEqual((eco["cuts_clone"], eco["cuts_design"]), (1, 0))
        self.assertEqual(eco["text"],
                         "EcoRI cuts this clone, not the design: 6,001 bp linear vs 6,000 bp uncut")

    def test_a_site_across_base_1(self):
        bg = _background(5000, 14)
        clone = "ATTC" + bg[4:4998] + "GA"                    # GA|ATTC across the origin
        aid = cf.aids(clone, 2, "G", "T", "SNP")
        eco = next(e for e in aid["enzymes"] if e["name"] == "EcoRI")
        self.assertEqual(eco["text"],
                         "EcoRI cuts this clone, not the design: 5,000 bp linear vs 5,000 bp uncut")
        # read as a linear sequence there is no such site
        aid = cf.aids(clone, 2, "G", "T", "SNP", circular=False)
        self.assertNotIn("EcoRI", [e["name"] for e in aid["enzymes"]])

    def test_iupac_sites_are_honoured(self):
        # StyI CCWWGG: CCATGG and CCTAGG both, CCGTGG not (it is NcoI's CCATGG too)
        sty = next(e for e in cf.ENZYMES if e[0] == "StyI")
        self.assertEqual(len(cf._cuts("AAACCTTGGAAACCATGGAAACCGTGGAAA", sty, False)), 2)
        # a non-palindromic site is found on either strand, cut outside it
        bsa = next(e for e in cf.ENZYMES if e[0] == "BsaI")
        self.assertEqual(cf._cuts("A" * 20 + "GGTCTC" + "A" * 20, bsa, False), [27])
        self.assertEqual(cf._cuts("A" * 20 + "GAGACC" + "A" * 20, bsa, False), [15])

    def test_none_found_is_said(self):
        seq = _background(6000, 15)
        alt = seq[2999]
        ref = next(b for b in "ACGT" if b != alt)
        aid = cf.aids(seq, 3000, ref, alt, "SNP")
        self.assertEqual(aid["enzymes"], [])
        self.assertEqual(aid["enzymes_text"],
                         "No enzyme in the table cuts one version here and not the other, "
                         "with 4 cuts or fewer and bands that differ.")

    def test_an_enzyme_cutting_often_is_not_offered(self):
        bg = _background(6000, 16)
        # five more EcoRI sites elsewhere: a digest of 6 or 7 bands is not offered
        design = bg
        for at in (500, 1500, 2500, 4500, 5500):
            design = design[:at] + "GAATTC" + design[at + 6:]
        design = design[:3500] + "GAATTC" + design[3506:]
        clone = design[:3502] + "G" + design[3503:]
        aid = cf.aids(clone, 3503, "A", "G", "SNP")
        self.assertNotIn("EcoRI", [e["name"] for e in aid["enzymes"]])


@requires_mappy
class TestFromTheCheck(unittest.TestCase):
    """The aids for the differences the reference check lists, either strand."""

    def test_a_clone_read_on_the_other_strand(self):
        from validation_engine.reference_validation import reference_verdict
        bg = _background(6000, 21)
        design = bg[:2995] + "GAATTAGG" + bg[3003:]
        fwd = design[:3000] + "C" + design[3000:]
        for clone in (fwd, _rc(fwd)):
            check = reference_verdict(clone, design)
            (d,) = check.differences
            aid = cf.for_difference(clone, d, design=design)
            self.assertTrue(aid["worked_out"])
            self.assertEqual(aid["primers"]["product_design"], aid["primers"]["product"] - 1)
            eco = next(e for e in aid["enzymes"] if e["name"] == "EcoRI")
            self.assertEqual((eco["cuts_clone"], eco["cuts_design"]), (1, 0))

    def test_a_deletion_on_the_other_strand(self):
        from validation_engine.reference_validation import reference_verdict
        bg = _background(6000, 22)
        design = bg[:2995] + "GAATTC" + bg[3001:]
        fwd = design[:2998] + design[2999:]                    # GAA-TTC loses a T
        for clone in (fwd, _rc(fwd)):
            (d,) = reference_verdict(clone, design).differences
            aid = cf.for_difference(clone, d, design=design)
            eco = next(e for e in aid["enzymes"] if e["name"] == "EcoRI")
            self.assertEqual((eco["cuts_clone"], eco["cuts_design"]), (0, 1))
            self.assertEqual(aid["primers"]["product_design"], aid["primers"]["product"] + 1)

    def test_the_differences_file_carries_them(self):
        from validation_engine.steps import variants
        d = temp_dir(self)
        bg = _background(6000, 23)
        design = bg[:1000] + "GAATTC" + bg[1006:]
        clone = design[:1002] + "G" + design[1003:]
        (d / "asm.fasta").write_text(f">c\n{clone}\n")
        (d / "ref.fasta").write_text(f">r\n{design}\n")
        variants.variant_barcode("bc01", d / "asm.fasta", d / "ref.fasta", d / "bc01.vcf")
        with open(d / "bc01.differences.tsv", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        (r,) = rows
        aid = cf.aids(clone, 1003, "A", "G", "SNP", design=design)
        self.assertEqual(r["primers"], aid["primers_text"])
        self.assertEqual(r["forward_primer"], aid["primers"]["forward"]["seq"])
        self.assertEqual(r["reverse_primer"], aid["primers"]["reverse"]["seq"])
        self.assertEqual(r["forward_primer_tm"], f"{aid['primers']['forward']['tm']:.1f}")
        self.assertEqual(r["product_bp"], str(aid["primers"]["product"]))
        self.assertTrue(r["digest"].startswith(
            "EcoRI cuts the design, not this clone: 6,000 bp linear vs 6,000 bp uncut"))
        self.assertEqual(r["removes"], "")


class TestTableAndList(unittest.TestCase):
    def test_table_fields(self):
        self.assertEqual(cf.table_fields(None), {k: "" for k in cf.TABLE_COLUMNS})
        seq = _background(6000, 31)
        aid = cf.aids(seq, 3000, "A" if seq[2999] != "A" else "C", seq[2999], "SNP")
        row = cf.table_fields(aid)
        self.assertEqual(tuple(row), cf.TABLE_COLUMNS)
        self.assertEqual(row["forward_primer"], aid["primers"]["forward"]["seq"])
        self.assertEqual(row["digest"], "; ".join(e["text"] for e in aid["enzymes"])
                         or aid["enzymes_text"])

    def test_add_to_a_list_of_differences(self):
        seq = _background(6000, 32)
        diffs = [{"plasmid_pos": p, "kind": "SNP", "plasmid": seq[p - 1],
                  "design": "A" if seq[p - 1] != "A" else "C"}
                 for p in range(100, 100 + 7 * (cf.MAX_DIFFERENCES + 2), 7)]
        cf.add_to(diffs, seq)
        self.assertTrue(all(d["confirm"] for d in diffs[:cf.MAX_DIFFERENCES]))
        self.assertTrue(all(d["confirm"] is None for d in diffs[cf.MAX_DIFFERENCES:]))

    def test_for_compare(self):
        a = _background(6000, 33)
        a = a[:2000] + "GAATTC" + a[2006:]
        b = a[:2002] + "G" + a[2003:]
        d = {"kind": "SNP", "pos_a": 2003, "pos_b": 2003, "a": "A", "b": "G"}
        aid = cf.for_compare(a, b, d, "clone_A", "clone_B")
        self.assertEqual(aid["enzymes"][0]["text"],
                         "EcoRI cuts clone_A, not clone_B: 6,000 bp linear vs 6,000 bp uncut")
        self.assertIsNotNone(aid["primers"])


if __name__ == "__main__":
    unittest.main()
