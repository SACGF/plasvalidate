"""What the reference check says about each difference, so a user can act on it.

Given a design, the report used to say only "1 difference(s) from design" and point at the
VCF. Each difference now carries what a biologist needs to judge it:
  - where it is on the delivered plasmid (not only on the design), so it can be looked up
    in the map and in the read support;
  - its context: a homopolymer run or a Dam/Dcm site, where nanopore reads go wrong on their
    own. An insertion or deletion was checked at the base VCF anchors it on, which sits
    outside the run, so a run one base short (barcode19: 6 A where the design has 7) was not
    flagged; the check now looks at the bases the change adds or removes;
  - the annotated feature it falls in, and for an indel in a coding sequence whether it
    shifts the frame. "frameshift" was stamped on any indel not a multiple of 3, gene or not.
And a reference much shorter than the plasmid (an insert on its own) is a region check: the
result says how much of the plasmid it covers and the identity inside it, instead of
reporting the rest of the plasmid as missing.

Run:  python -m unittest tests.test_reference_differences -v
"""

from __future__ import annotations

import csv
import random
import unittest

from tests._support import requires_mappy, temp_dir

_COMP = str.maketrans("ACGT", "TGCA")


def _rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


def _plain(n: int, seed: int = 11) -> str:
    """Random sequence with no run of 3 or more and no GATC/CCWGG."""
    rng = random.Random(seed)
    out: list[str] = []
    while len(out) < n:
        b = rng.choice("ACGT")
        if len(out) >= 2 and out[-1] == out[-2] == b:
            continue
        tail = "".join(out[-4:]) + b
        if any(m in tail for m in ("GATC", "CCAGG", "CCTGG")):
            continue
        out.append(b)
    return "".join(out)


class TestContext(unittest.TestCase):
    def _variant(self, reference, kind, pos, ref, alt):
        from validation_engine.steps.variants import Variant, annotate_variants
        v = Variant(pos, ref, alt, kind)
        annotate_variants([v], reference)
        return v

    def test_a_run_one_base_short_is_a_homopolymer_call(self):
        design = _plain(200) + "C" + "A" * 7 + "C" + _plain(200, 12)
        # VCF anchors the deletion on the C before the run: POS 201, REF CA, ALT C
        v = self._variant(design, "DEL", 201, "CA", "C")
        self.assertTrue(v.on_homopolymer)
        self.assertTrue(v.likely_artifact)
        self.assertEqual(v.context, "in a run of 7 A")

    def test_an_extra_base_in_a_run_is_a_homopolymer_call(self):
        design = _plain(200) + "T" + "C" * 7 + "A" + _plain(200, 12)
        v = self._variant(design, "INS", 201, "T", "TC")
        self.assertTrue(v.on_homopolymer)
        self.assertEqual(v.context, "in a run of 7 C")

    def test_an_extra_base_that_makes_a_run_of_four_counts(self):
        design = _plain(200) + "T" + "GGG" + "A" + _plain(200, 12)
        v = self._variant(design, "INS", 201, "T", "TG")
        self.assertTrue(v.on_homopolymer)

    def test_a_new_run_with_nothing_beside_it_is_not_a_homopolymer_call(self):
        # 4 A inserted between C and G: there is no run in the design to miscount, and the
        # context read "in a run of 0 A"
        design = _plain(200) + "C" + "G" + _plain(200, 12)
        v = self._variant(design, "INS", 201, "C", "CAAAA")
        self.assertFalse(v.on_homopolymer)
        self.assertNotIn("run of 0", v.context)

    def test_an_indel_away_from_any_run_is_not(self):
        design = _plain(400)
        v = self._variant(design, "DEL", 200, design[199:201], design[199])
        self.assertFalse(v.on_homopolymer)
        self.assertFalse(v.likely_artifact)
        self.assertEqual(v.context, "")

    def test_a_methylation_site_is_named(self):
        design = _plain(200) + "GATC" + _plain(200, 12)
        v = self._variant(design, "SNP", 203, "T", "A")
        self.assertTrue(v.on_dam_dcm)
        self.assertEqual(v.context, "in a Dam site (GATC)")

    def test_a_substitution_beside_a_run_is_flagged(self):
        # the base next to a homopolymer is where nanopore reads go wrong too
        design = _plain(200) + "T" + "G" * 5 + "C" + _plain(200, 12)
        v = self._variant(design, "SNP", 201, "T", "A")           # the T before the run
        self.assertTrue(v.on_homopolymer)
        self.assertTrue(v.likely_artifact)
        self.assertEqual(v.context, "beside a run of 5 G")

    def test_no_frame_call_outside_a_coding_sequence(self):
        design = _plain(400)
        v = self._variant(design, "DEL", 200, design[199:201], design[199])
        self.assertIsNone(v.frame_consequence)


@requires_mappy
class TestDifferences(unittest.TestCase):
    DESIGN = _plain(3000)

    def _clone(self, snp_at: int, alt: str) -> str:
        d = self.DESIGN
        return d[:snp_at] + alt + d[snp_at + 1:]

    def _compare(self, clone, features=None, reference=None):
        from validation_engine.steps.variants import compare
        return compare(clone, reference or self.DESIGN, features=features)

    def test_each_difference_has_its_position_on_the_plasmid(self):
        alt = next(b for b in "ACGT" if b != self.DESIGN[1200])
        clone = self._clone(1200, alt)
        rot = 700
        delivered = _rc(clone[rot:] + clone[:rot])          # rotated, other strand
        cmp = self._compare(delivered)
        self.assertEqual([(v.pos, v.kind) for v in cmp.variants], [(1201, "SNP")])
        p = cmp.variants[0].plasmid_pos
        self.assertEqual(delivered[p - 1], alt.translate(_COMP))

    def _unoriented(self, delivered):
        # the plasmid left on the other strand from the reference (orientation failed, or
        # a standalone run on a FASTA oriented elsewhere)
        from unittest import mock
        from validation_engine.steps import variants as V
        with mock.patch.object(V, "orient", return_value=(None, 0.4, "low_coverage", None)):
            return V.compare(delivered, self.DESIGN)

    def test_an_insertion_on_the_other_strand_points_at_its_first_base(self):
        d = self.DESIGN
        clone = d[:1500] + "GTC" + d[1500:]
        delivered = _rc(clone)
        (v,) = self._unoriented(delivered).variants
        self.assertEqual(v.kind, "INS")
        self.assertEqual(delivered[v.plasmid_pos - 1:v.plasmid_pos + 2], _rc("GTC"))
        self.assertEqual(v.strand, "-")

    def test_a_deletion_on_the_other_strand_points_at_the_base_before_it(self):
        d = self.DESIGN
        clone = d[:1500] + d[1502:]
        delivered = _rc(clone)
        (v,) = self._unoriented(delivered).variants
        self.assertEqual(v.kind, "DEL")
        # the base before the gap, reading the plasmid's own strand: on the reference, the
        # base after the deleted ones (the call is left-aligned, so read it from the call)
        p, n = v.plasmid_pos, len(v.ref) - 1
        self.assertEqual(delivered[p - 1] + delivered[p], _rc(d[v.pos + n]) + _rc(d[v.pos - 1]))

    def test_a_difference_in_a_gene_names_it_and_gives_the_frame(self):
        d = self.DESIGN
        clone = d[:1500] + d[1501:]                          # one base deleted
        feats = [("AmpR", "CDS", 1400, 2200), ("ori", "rep_origin", 100, 600)]
        cmp = self._compare(clone, features=feats)
        (v,) = cmp.variants
        self.assertEqual(v.feature, "AmpR")
        self.assertEqual(v.frame_consequence, "frameshift")

    def test_outside_every_feature_there_is_no_frame(self):
        d = self.DESIGN
        clone = d[:1500] + d[1501:]
        cmp = self._compare(clone, features=[("ori", "rep_origin", 100, 600)])
        (v,) = cmp.variants
        self.assertEqual(v.feature, "")
        self.assertIsNone(v.frame_consequence)

    def test_in_a_feature_that_is_not_a_gene_there_is_no_frame(self):
        d = self.DESIGN
        clone = d[:1500] + d[1501:]
        cmp = self._compare(clone, features=[("attL2", "misc_feature", 1400, 2200)])
        (v,) = cmp.variants
        self.assertEqual(v.feature, "attL2")
        self.assertIsNone(v.frame_consequence)

    # -- what a substitution does to the protein -----------------------------------------
    ORF = "ATG" + "AAA" + "CTG" + "TGG" + "CAG" + "GAA" + "TAA"      # M K L W Q E *

    def _orf_design(self, minus=False):
        orf = _rc(self.ORF) if minus else self.ORF
        left, right = _plain(1000, 21), _plain(1000, 22)
        return left + orf + right, 1001, 1000 + len(orf)            # CDS at 1001-1021

    def _protein_change(self, codon_no, pos_in_codon, new_base, minus=False, rotate=0):
        design, s, e = self._orf_design(minus)
        k = (codon_no - 1) * 3 + pos_in_codon                        # 0-based in the ORF
        i = (e - 1 - k) if minus else (s - 1 + k)                    # 0-based in the design
        base = new_base.translate(_COMP) if minus else new_base
        clone = design[:i] + base + design[i + 1:]
        n = len(clone)
        delivered = clone[rotate:] + clone[:rotate]
        fs, fe = ((s - 1 - rotate) % n) + 1, ((e - 1 - rotate) % n) + 1
        feats = [("orf", "CDS", fs, fe, -1 if minus else 1)]
        (v,) = self._compare(delivered, features=feats, reference=design).variants
        return v.frame_consequence

    def test_a_missense_change_names_both_amino_acids(self):
        self.assertEqual(self._protein_change(3, 1, "C"), "missense Leu3Pro")   # CTG>CCG

    def test_a_synonymous_change_says_so(self):
        self.assertEqual(self._protein_change(3, 2, "A"), "synonymous Leu3")    # CTG>CTA

    def test_a_new_stop_codon(self):
        self.assertEqual(self._protein_change(2, 0, "T"), "nonsense Lys2*")     # AAA>TAA

    def test_a_lost_stop_codon(self):
        self.assertEqual(self._protein_change(7, 0, "C"), "stop lost *7Gln")    # TAA>CAA

    def test_a_gene_on_the_other_strand(self):
        self.assertEqual(self._protein_change(3, 1, "C", minus=True), "missense Leu3Pro")

    def test_a_plasmid_delivered_on_the_other_strand_from_its_design(self):
        # the delivered sequence is the reverse complement of the design, so the design's
        # base must be complemented before it is put into the codon
        design, s0, e0 = self._orf_design()
        i = s0 - 1 + 7                                               # codon 3, 2nd base: CTG
        clone = design[:i] + "C" + design[i + 1:]                    # CTG > CCG
        delivered = _rc(clone)
        n = len(clone)
        feats = [("orf", "CDS", n - e0 + 1, n - s0 + 1, -1)]
        (v,) = self._compare(delivered, features=feats, reference=design).variants
        self.assertEqual(v.frame_consequence, "missense Leu3Pro")

    def test_a_codon_across_the_origin(self):
        # rotate so the plasmid starts inside codon 3: the gene, and codon 3, wrap the origin
        self.assertEqual(self._protein_change(3, 1, "C", rotate=1008), "missense Leu3Pro")

    # -- the reference must not shape the delivered sequence ------------------------------
    def test_a_real_insertion_is_never_trimmed_to_the_reference_length(self):
        # the seam trim cut the plasmid back to the reference's length whenever its first
        # and last extra bases matched: a genuine 1-bp insertion lost a real base 25% of
        # the time, and the delivered sequence took the design's length
        from validation_engine.steps.reorient import reorient_sequence
        d = self.DESIGN[:-1] + self.DESIGN[0]              # first and last bases the same
        for p in range(1, 3000, 7):
            clone = d[:p] + ("A" if d[p - 1] != "A" else "C") + d[p:]
            oriented, _cov, status = reorient_sequence(clone, d)
            self.assertEqual((status, len(oriented)), ("ok", 3001), p)

    def test_a_duplicated_seam_is_reported_not_hidden(self):
        clone = self.DESIGN + self.DESIGN[:1]
        cmp = self._compare(clone)
        self.assertEqual([(v.kind, len(v.alt) - len(v.ref)) for v in cmp.variants], [("INS", 1)])

    def test_two_changes_in_one_codon_are_read_together(self):
        # TGG > TCT: Trp to Ser. Each change was read against a codon that already held the
        # other, giving "missense Cys3Ser" and "synonymous Ser3"
        design, s, e = self._orf_design()
        i = s - 1 + 9                                               # codon 4: TGG
        clone = design[:i] + "TCT" + design[i + 3:]
        feats = [("orf", "CDS", s, e, 1)]
        vs = self._compare(clone, features=feats, reference=design).variants
        self.assertEqual([v.frame_consequence for v in vs], ["missense Trp4Ser"] * 2)

    def test_a_partial_gene_gives_no_protein_change(self):
        # pLannotate's fragment hits start mid-gene, so codons counted from the hit start are
        # off frame: real bench lacZ-alpha changes were called synonymous or stop lost
        design, s, e = self._orf_design()
        i = s - 1 + 7                                               # CTG > CCG
        clone = design[:i] + "C" + design[i + 1:]
        feats = [("lacZα", "CDS", s, e, 1, (44, 174))]
        (v,) = self._compare(clone, features=feats, reference=design).variants
        self.assertIsNone(v.frame_consequence)
        self.assertEqual(v.feature, "lacZα (partial: 44 of 174 bp)")

    def test_a_partial_gene_still_gives_the_frame_of_an_indel(self):
        d = self.DESIGN
        clone = d[:1500] + d[1501:]
        feats = [("lacZα", "CDS", 1400, 2200, 1, (801, 900))]
        (v,) = self._compare(clone, features=feats).variants
        self.assertEqual((v.feature, v.frame_consequence),
                         ("lacZα (partial: 801 of 900 bp)", "frameshift"))

    def test_the_vcf_info_has_no_spaces(self):
        # htsjdk (GATK, Picard, IGV) rejects a whole VCF with a space in INFO
        from validation_engine.steps.variants import Variant, _vcf_info
        v = Variant(10, "C", "T", "SNP", frame_consequence="missense Leu3Pro")
        self.assertNotIn(" ", _vcf_info(v))
        self.assertIn("FRAME=missense_Leu3Pro", _vcf_info(v))

    def test_a_short_reference_is_a_region_check(self):
        insert = self.DESIGN[1000:1400]
        cmp = self._compare(self.DESIGN, reference=insert)
        self.assertEqual(cmp.status, "region")
        self.assertEqual(cmp.variants, [])
        self.assertAlmostEqual(cmp.plasmid_covered, 400 / 3000, places=2)
        self.assertAlmostEqual(cmp.identity, 1.0)

    def test_the_whole_design_is_still_a_full_check(self):
        cmp = self._compare(self.DESIGN)
        self.assertEqual(cmp.status, "identical")
        self.assertAlmostEqual(cmp.plasmid_covered, 1.0, places=2)


def _apply(reference: str, variants) -> str:
    """The sequence the differences describe: *reference* with each change applied (VCF
    positions, 1-based)."""
    out, last = [], 0
    for v in sorted(variants, key=lambda v: v.pos):
        i = v.pos - 1
        out.append(reference[last:i])
        out.append(v.alt)
        last = i + len(v.ref)
    out.append(reference[last:])
    return "".join(out)


def _same_circle(a: str, b: str) -> bool:
    return len(a) == len(b) and a in b + b


@requires_mappy
class TestSeam(unittest.TestCase):
    """Differences next to the reference's first base. The plasmid is aligned as a line cut
    there, so minimap2 soft-clipped its ends: a SNP within ~20 bp of the cut, or a short
    indel within ~40 bp, was never called and the clone came back identical."""

    DESIGNS = [_plain(3000, 31), _plain(6361, 32)]
    CHANGES = [("SNP", 1), ("INS", 1), ("INS", 2), ("INS", 3), ("INS", 20),
               ("DEL", 1), ("DEL", 2), ("DEL", 3), ("DEL", 20)]

    def _mutate(self, design, kind, n, at):
        if kind == "SNP":
            return design[:at] + ("A" if design[at] != "A" else "C") + design[at + 1:]
        if kind == "INS":
            return design[:at] + _plain(n, 99 + at) + design[at:]
        return design[:at] + design[at + n:]

    def test_every_change_near_the_cut_is_called(self):
        from validation_engine.steps.variants import compare
        missed = []
        for design in self.DESIGNS:
            L = len(design)
            for at in list(range(1, 61, 3)) + list(range(L - 60, L - 20, 3)):
                for kind, n in self.CHANGES:
                    clone = self._mutate(design, kind, n, at)
                    for rot, minus in ((0, False), (len(clone) // 3, True)):
                        delivered = clone[rot:] + clone[:rot]
                        if minus:
                            delivered = _rc(delivered)
                        cmp = compare(delivered, design)
                        if not cmp.variants or not _same_circle(_apply(design, cmp.variants),
                                                                clone):
                            missed.append((L, at, kind, n, rot, minus, cmp.status,
                                           [(v.pos, v.ref, v.alt) for v in cmp.variants]))
        self.assertEqual(missed, [])

    def test_a_deletion_in_a_run_near_the_cut_sits_where_minimap2_would_put_it(self):
        # leftmost in the run (VCF convention), the same as a call in mid-sequence
        from validation_engine.steps.variants import compare
        design = _plain(3000, 42) + "C" + "A" * 5 + "G" + _plain(4, 41)
        clone = design[:3003] + design[3004:]                   # one A fewer
        (v,) = compare(clone, design).variants
        self.assertEqual((v.pos, v.ref, v.alt), (3001, "CA", "C"))

    def test_a_deletion_at_the_first_base_does_not_wrap(self):
        # a VCF record can't run over the end of the reference
        from validation_engine.steps.variants import compare
        for design, cut in (("AA" + _plain(2997, 43)[2:] + "CA", 1),   # a run over the origin
                            ("GA" + _plain(2997, 44)[2:] + "CT", 0)):  # the first base itself
            clone = design[:cut] + design[cut + 1:]
            (v,) = compare(clone, design).variants
            self.assertEqual(v.kind, "DEL")
            self.assertGreaterEqual(v.pos, 1)
            self.assertLessEqual(v.pos + len(v.ref) - 1, len(design))
            self.assertTrue(_same_circle(_apply(design, [v]), clone))

    def test_a_deletion_and_a_substitution_near_the_cut_are_two_changes(self):
        from validation_engine.steps.variants import compare
        design = self.DESIGNS[0]
        alt = "A" if design[30] != "A" else "C"
        clone = design[:10] + design[30:]
        clone = clone[:12] + alt + clone[13:]                    # design[32] changed too
        cmp = compare(clone, design)
        self.assertEqual(sorted((v.kind, abs(len(v.alt) - len(v.ref))) for v in cmp.variants),
                         [("DEL", 20), ("SNP", 0)])
        self.assertTrue(_same_circle(_apply(design, cmp.variants), clone))

    def test_a_substitution_at_the_cut_has_its_plasmid_position(self):
        from validation_engine.steps.variants import compare
        design = self.DESIGNS[0]
        for at in (0, 5, 2995):
            alt = "A" if design[at] != "A" else "C"
            clone = design[:at] + alt + design[at + 1:]
            (v,) = compare(clone, design).variants
            self.assertEqual((v.pos, v.kind, clone[v.plasmid_pos - 1]), (at + 1, "SNP", alt))

    def test_an_insert_reference_calls_errors_at_its_junctions(self):
        from validation_engine.steps.variants import compare
        design = self.DESIGNS[1]
        insert = design[2000:2400]
        for at in (2003, 2010, 2390, 2397):
            alt = "A" if design[at] != "A" else "C"
            clone = design[:at] + alt + design[at + 1:]
            cmp = compare(clone, insert)
            self.assertEqual([(v.pos, v.kind) for v in cmp.variants], [(at - 2000 + 1, "SNP")],
                             at)
            self.assertEqual(cmp.status, "region")      # a region check, with a difference

    def test_changes_at_either_end_of_an_insert_are_always_found(self):
        # minimap2 placed the insert locally; when the backbone after it happened to match
        # the insert's first bases the hit ran on and the start was never checked (a SNP
        # 5-12 bp in was missed in 29% of plasmids), and a 20 bp indel near an end was missed
        from validation_engine.steps.variants import compare
        rng = random.Random(21)
        missed = []
        for trial in range(12):
            backbone = _plain(3600, 100 + trial)
            insert = _plain(rng.choice((900, 1200)), 200 + trial)
            if trial % 3 == 0:                          # backbone starts like the insert
                backbone = insert[:6] + backbone[6:]
            L = len(insert)
            for at in (0, 5, 12, 40, L - 41, L - 13, L - 6, L - 1):
                for kind in ("SNP", "INS20", "DEL20"):
                    if kind == "SNP":
                        m = insert[:at] + ("A" if insert[at] != "A" else "C") + insert[at + 1:]
                    elif kind == "INS20":
                        if at in (0, L - 1):
                            continue                    # at the junction: either reading holds
                        m = insert[:at] + _plain(20, at) + insert[at:]
                    else:
                        a = min(at, L - 20)
                        m = insert[:a] + insert[a + 20:]
                    plasmid = backbone + m
                    k = rng.randrange(len(plasmid))
                    plasmid = plasmid[k:] + plasmid[:k]
                    if trial % 2:
                        plasmid = _rc(plasmid)
                    cmp = compare(plasmid, insert)
                    if not cmp.variants or cmp.status != "region":
                        missed.append((trial, at, kind, cmp.status))
                    elif 40 <= at <= L - 41 and _apply(insert, cmp.variants) != m:
                        # away from the junction the calls must rebuild the insert; right
                        # at it, a cheaper equal reading can move the insert's end instead
                        missed.append((trial, at, kind, "wrong",
                                       [(v.pos, v.ref, v.alt) for v in cmp.variants]))
        self.assertEqual(missed, [])

    def test_an_insert_on_a_plasmid_left_on_the_other_strand(self):
        from unittest import mock
        from validation_engine.steps import variants as V
        insert = _plain(900, 301)
        m = insert[:5] + ("A" if insert[5] != "A" else "C") + insert[6:]
        plasmid = _rc(_plain(3600, 302) + m)
        with mock.patch.object(V, "orient", return_value=(None, 0.4, "low_coverage", None)):
            cmp = V.compare(plasmid, insert)
        self.assertEqual(([(v.pos, v.kind) for v in cmp.variants], cmp.status),
                         ([(6, "SNP")], "region"))

    def test_an_insert_that_is_not_in_the_plasmid_is_never_a_region_match(self):
        from validation_engine.steps.variants import compare
        cmp = compare(_plain(3000, 11), _plain(400, 77))
        self.assertNotEqual(cmp.status, "region")

    def test_an_exact_insert_is_still_a_clean_region(self):
        from validation_engine.steps.variants import compare
        design = self.DESIGNS[1]
        cmp = compare(design, design[2000:2400])
        self.assertEqual((cmp.status, cmp.variants), ("region", []))


@requires_mappy
class TestDifferencesFile(unittest.TestCase):
    def test_the_step_writes_one_row_per_difference(self):
        from validation_engine.steps import variants
        design = _plain(3000)
        alt = next(b for b in "ACGT" if b != design[1200])
        clone = design[:1200] + alt + design[1201:]
        d = temp_dir(self)
        (d / "final").mkdir()
        (d / "final" / "bc01.fasta").write_text(f">bc01\n{clone}\n")
        (d / "refs").mkdir()
        (d / "refs" / "bc01.fasta").write_text(f">bc01\n{design}\n")
        (d / "annotate").mkdir()
        (d / "annotate" / "bc01_pLann.csv").write_text(
            "sseqid,start location,end location,strand,Feature,Type\n"
            "x,1100,1900,1,KanR,CDS\n")
        variants.run(d / "final", d / "out", d / "refs", annotate_dir=d / "annotate")
        rows = list(csv.DictReader(open(d / "out" / "bc01.differences.tsv"), delimiter="\t"))
        self.assertEqual(len(rows), 1)
        r = rows[0]
        self.assertEqual((r["ref_pos"], r["plasmid_pos"], r["kind"], r["ref"], r["alt"]),
                         ("1201", "1201", "SNP", design[1200], alt))
        self.assertEqual(r["feature"], "KanR")
        summ = next(csv.DictReader(open(d / "out" / "variant_summary.tsv"), delimiter="\t"))
        self.assertEqual(summ["plasmid_covered_pct"], "100.0")

    def test_a_fragment_hit_is_read_as_partial(self):
        from validation_engine.steps.variants import load_features
        d = temp_dir(self)
        (d / "bc01_pLann.csv").write_text(
            "sseqid,start location,end location,strand,percent identity,full length of "
            "feature in db,length of found feature,percent match length,fragment,database,"
            "Feature,Type\n"
            "x,99,143,1,100.0,174,44,25.3,True,fpbase,lacZα,CDS\n"
            "y,1100,1900,-1,100.0,801,801,100.0,False,snapgene,KanR,CDS\n")
        self.assertEqual(load_features(d, "bc01"),
                         [("lacZα", "CDS", 100, 143, 1, (44, 174)),
                          ("KanR", "CDS", 1101, 1900, -1, None)])


if __name__ == "__main__":
    unittest.main()
