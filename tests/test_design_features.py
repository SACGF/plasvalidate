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
