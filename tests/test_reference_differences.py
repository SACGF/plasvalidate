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


if __name__ == "__main__":
    unittest.main()
