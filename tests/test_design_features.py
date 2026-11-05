"""A GenBank design's own features are carried over to the clone.

A design uploaded as GenBank was reduced to its sequence, so what each difference does came
from pLannotate's features alone: a change in the user's own gene that pLannotate doesn't know
came out "between features". Now the design's features are read, lifted onto the delivered
plasmid through the alignment (turned with it, cut short where it lacks the design's ends) and
used first; the portal keeps the GenBank record, offers it as a download, and adds the lifted
features to the marked GenBank.

Run:  python -m unittest tests.test_design_features -v
"""

from __future__ import annotations

import io
import random
import unittest

from validation_engine import consequence, design_features
from validation_engine.design_features import genbank_features, lift

try:
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord
    import mappy  # noqa: F401
except ImportError:                                 # pragma: no cover - the genbank extra
    SeqIO = None

_COMP = str.maketrans("ACGT", "TGCA")


def _design(seed=3, n=3000):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _genbank(seq: str, feats) -> str:
    rec = SeqRecord(Seq(seq), id="pMine", name="pMine", description="my design",
                    annotations={"molecule_type": "DNA", "topology": "circular"})
    for loc, ftype, label in feats:
        rec.features.append(SeqFeature(loc, type=ftype, qualifiers={"label": [label]}))
    buf = io.StringIO()
    SeqIO.write(rec, buf, "genbank")
    return buf.getvalue()


@unittest.skipIf(SeqIO is None, "needs Biopython and mappy")
class DesignFeaturesTest(unittest.TestCase):
    def setUp(self):
        self.seq = _design()
        self.feats = [("myGene", "CDS", 1001, 1300, 1, None, "design")]

    def test_read_from_genbank_including_across_base_1(self):
        text = _genbank(self.seq, [
            (FeatureLocation(1000, 1300, strand=1), "CDS", "myGene"),
            (FeatureLocation(2900, 3000, strand=-1) + FeatureLocation(0, 50, strand=-1),
             "promoter", "wrapP")])
        got = genbank_features(text)["pMine"]
        self.assertIn(("myGene", "CDS", 1001, 1300, 1, None, "design"), got)
        self.assertIn(("wrapP", "promoter", 2901, 50, -1, None, "design"), got)

    def test_lifted_onto_a_turned_clone(self):
        rot = self.seq[500:] + self.seq[:500]                       # starts 500 bases on
        self.assertEqual(lift(self.feats, self.seq, rot),
                         [("myGene", "CDS", 501, 800, 1, None, "design")])
        rc = rot.translate(_COMP)[::-1]                              # and the other strand
        (f,) = lift(self.feats, self.seq, rc)
        n = len(rc)
        self.assertEqual((f[2], f[3], f[4]), (n - 800 + 1, n - 501 + 1, -1))

    def test_cut_short_where_the_clone_lacks_it(self):
        clone = self.seq[:950] + self.seq[1100:]                     # 150 bases gone
        (f,) = lift(self.feats, self.seq, clone)
        self.assertEqual(f[2], 951)                                  # starts where it resumes
        self.assertEqual(f[5][1], 300)                               # partial: of 300
        self.assertLess(f[5][0], 300)

    def test_a_change_in_the_users_own_gene_says_what_it_does(self):
        p = 1100                                                     # codon 34 of myGene
        alt = {"A": "C", "C": "G", "G": "T", "T": "A"}[self.seq[p - 1]]
        clone = self.seq[:p - 1] + alt + self.seq[p:]
        diff = {"plasmid_pos": p, "ref_pos": p, "kind": "SNP", "plasmid": alt,
                "design": self.seq[p - 1]}
        without = consequence.describe_all(clone, [diff], [])
        self.assertEqual(without[0]["impact"], "between features")
        lifted = lift(self.feats, self.seq, clone)
        (with_,) = consequence.describe_all(clone, [diff], lifted)
        self.assertEqual(with_["coding"]["gene"], "myGene")
        self.assertEqual(with_["coding"]["codon_no"], 34)
        self.assertEqual(with_["features"][0]["source"], "design")

    def test_the_designs_own_gene_comes_before_plannotates(self):
        pl = [("AmpR", "CDS", 1001, 1300, 1, None)]
        d = {"plasmid_pos": 1100, "ref_pos": 1100, "kind": "SNP", "plasmid": "A", "design": "C"}
        (e,) = consequence.describe_all(self.seq, [d], pl + self.feats)
        self.assertEqual(e["features"][0]["name"], "myGene")

    def test_nothing_without_an_alignment(self):
        self.assertEqual(lift(self.feats, self.seq, _design(99)), [])
        self.assertEqual(lift([], self.seq, self.seq), [])
        self.assertEqual(design_features.genbank_features(">x\nACGT\n"), {})


if __name__ == "__main__":
    unittest.main()


def _fake_plannotate(calls: list, feats):
    """steps.annotate.annotate_barcode's stand-in: pLannotate's feature table for *feats*
    ((name, type, start0, end, strand)), and a record of each call."""
    from types import SimpleNamespace

    def run(label, fasta, out_dir, *, threads=1, cache=None, progress=None, fast=False,
            rfam=False):
        calls.append(label)
        run.fast.append(fast)
        rows = ["Feature,Type,start location,end location,strand,fragment,"
                "length of found feature,full length of feature in db"]
        rows += [f"{n},{t},{s},{e},{st},False,{e - s},{e - s}" for n, t, s, e, st in feats]
        (out_dir / f"{label}_pLann.csv").write_text("\n".join(rows) + "\n")
        return SimpleNamespace(status="ok")
    run.fast = []
    return run


@unittest.skipIf(SeqIO is None, "needs Biopython and mappy")
class FastaDesignTest(unittest.TestCase):
    """#13: a design uploaded as FASTA gets pLannotate's features, annotated once; a long
    deletion is named by what it removes from the design."""

    def setUp(self):
        from tests._support import temp_dir
        self.tmp = temp_dir(self)
        self.seq = _design(seed=5)
        self.calls = []
        patcher = __import__("unittest.mock", fromlist=["patch"]).patch(
            "validation_engine.steps.annotate.annotate_barcode",
            _fake_plannotate(self.calls, [("myGene", "CDS", 1000, 1300, 1),
                                          ("myP", "promoter", 1300, 1400, 1)]))
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_annotated_once_and_marked_as_pLannotates(self):
        ann = design_features.DesignAnnotator(out_dir=self.tmp / "designs")
        got = ann("pX", self.seq)
        self.assertEqual(got[0], ("myGene", "CDS", 1001, 1300, 1, None, "design-pLannotate"))
        self.assertEqual(ann("pX-again", self.seq.lower()), got)        # the same sequence
        self.assertEqual(len(self.calls), 1)
        # a later run with the same folder reads what was kept
        again = design_features.DesignAnnotator(out_dir=self.tmp / "designs", plannotate=False)
        self.assertEqual(again("pX", self.seq), got)
        self.assertEqual(len(self.calls), 1)
        # without pLannotate and nothing kept: none, and the design is still compared
        self.assertEqual(design_features.DesignAnnotator(
            out_dir=self.tmp / "other", plannotate=False)("pX", self.seq), [])

    def test_annotated_in_the_samples_mode(self):
        # the Fast preset's --fast reaches the design too, so a design the same as its sample
        # is the sample's cache entry, not a second, full search
        design_features.DesignAnnotator(out_dir=self.tmp / "f", fast=True)("pX", self.seq)
        design_features.DesignAnnotator(out_dir=self.tmp / "g")("pX", self.seq)
        from validation_engine.steps import annotate
        self.assertEqual(annotate.annotate_barcode.fast, [True, False])

    def test_a_genbank_design_keeps_its_own(self):
        gb = self.tmp / "designs.gbk"
        gb.write_text(_genbank(self.seq, [(FeatureLocation(1000, 1300, strand=1), "CDS", "mine")]))
        ann = design_features.DesignAnnotator(gb, out_dir=self.tmp / "d")
        self.assertEqual(ann("pMine", self.seq)[0][0], "mine")
        self.assertEqual(self.calls, [])
        # the portal's one FASTA of a run's designs, with the GenBank ones' features beside it
        fa = self.tmp / "designs.fasta"
        fa.write_text(f">pMine\n{self.seq}\n")
        design_features.write_sidecar(fa, {"pMine": [("mine", "CDS", 1001, 1300, 1, None, "design")]})
        ann = design_features.DesignAnnotator(fa, out_dir=self.tmp / "d")
        self.assertEqual(ann("pMine", self.seq), [("mine", "CDS", 1001, 1300, 1, None, "design")])
        self.assertEqual(ann("pOther", self.seq)[0][6], "design-pLannotate")   # not in it

    def test_only_the_designs_asked_for_are_annotated(self):
        ann = design_features.DesignAnnotator(out_dir=self.tmp / "d")
        lazy = design_features.LazyFeatures(ann, {f"p{i}": _design(seed=i) for i in range(96)})
        self.assertTrue(lazy)                  # empty yet, but "lazy or {}" must keep it
        lazy.get("p3")
        lazy.get("p3")
        self.assertIsNone(lazy.get("not a design"))
        self.assertEqual(len(self.calls), 1)

    def _deleted(self, lo, hi):
        from validation_engine.reference_support import brief
        from validation_engine.reference_validation import reference_verdict
        feats = design_features.DesignAnnotator(out_dir=self.tmp / "d")("pX", self.seq)
        clone = self.seq[:lo] + self.seq[hi:]
        check = reference_verdict(clone, self.seq, features=lift(feats, self.seq, clone),
                                  design_features=feats)
        (d,) = check.differences
        return d, brief(d)

    def test_a_long_deletion_says_what_it_removes(self):
        d, words = self._deleted(1100, 1400)              # the end of myGene and all of myP
        names = {r["name"]: (r["bases"], r["length"]) for r in d["removes"]}
        self.assertEqual(names["myP"], (100, 100))
        self.assertEqual(names["myGene"][1], 300)
        self.assertEqual(d["impact"], "protein broken")
        self.assertIn("removes", d["consequence"])
        self.assertIn("all of myP (100 bp)", d["consequence"])
        self.assertEqual(consequence._label({**d, "coding": None}), "myGene and myP removed")
        self.assertTrue(words.startswith("−300 bp at "), words)
        self.assertTrue(words.endswith("removing part of myGene and myP"), words)

    def test_a_feature_both_name_is_listed_once(self):
        # pLannotate on the design and on the clone both call it myGene: one, the design's
        feats = design_features.DesignAnnotator(out_dir=self.tmp / "d")("pX", self.seq)
        clone = self.seq[:1150] + ("A" if self.seq[1150] != "A" else "C") + self.seq[1151:]
        mine = [("myGene", "CDS", 1001, 1300, 1, None)]
        (d,) = consequence.describe_all(clone, [{"plasmid_pos": 1151, "kind": "SNP",
                                                 "plasmid": clone[1150], "design": self.seq[1150]}],
                                        lift(feats, self.seq, clone) + mine)
        self.assertEqual([f["name"] for f in d["features"]], ["myGene"])
        self.assertEqual(d["features"][0]["source"], "design-pLannotate")

    def test_a_short_one_does_not(self):
        d, words = self._deleted(1150, 1152)
        self.assertEqual(d["removes"], [])
        self.assertTrue(words.startswith("myGene frameshift"), words)

    def test_the_variants_step_keeps_them_with_the_differences(self):
        from validation_engine.steps import variants
        (self.tmp / "asm.fasta").write_text(f">bc01\n{self.seq[:1100] + self.seq[1400:]}\n")
        (self.tmp / "ref.fasta").write_text(f">pX\n{self.seq}\n")
        out = self.tmp / "12_variants"
        out.mkdir()
        ann = design_features.DesignAnnotator(out_dir=self.tmp / "designs")
        variants.variant_barcode("bc01", self.tmp / "asm.fasta", self.tmp / "ref.fasta",
                                 out / "bc01.vcf", design_annotator=ann)
        used = design_features.load_used(self.tmp, "bc01")
        self.assertEqual(used[0][0], "myGene")
        rows = (out / "bc01.differences.tsv").read_text().splitlines()
        self.assertIn("removes", rows[0].split("\t"))
        self.assertIn("myP:promoter:100:100", rows[1])
