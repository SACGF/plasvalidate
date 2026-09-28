"""The mixed-clone test counts a position as variable only when both strands carry the alternate.

In E. coli-grown plasmids the commonest artefact is a strand-linked miscall at methylated motifs:
reads from one strand call the wrong base about half the time, reads from the other strand are
right (PMIDs 40915349, 36964503, 42477877). With several such motifs, every read of that strand
carries every "variant", which is exactly the co-segregation the test reads as a second clone. So
a position is variable only if the alternate reaches min_strand_frac on each strand that has the
depth to judge it (a strand below min_depth abstains).

Run:  python -m unittest tests.test_het_strand -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from collections import Counter
from pathlib import Path

from tests._support import requires_mappy
from validation_engine.steps.heterogeneity import HetParams, analyze_barcode, classify

CONS = "A" * 200
P = HetParams()
VPOS = [10, 40, 70, 100, 130, 160]


def _counts(reads, strands):
    counts = [Counter() for _ in CONS]
    by_strand = [[Counter(), Counter()] for _ in CONS]
    for (r_st, r_en, mm), s in zip(reads, strands):
        for pos in range(r_st, r_en):
            b = mm.get(pos, CONS[pos])
            counts[pos][b] += 1
            by_strand[pos][s][b] += 1
    return counts, by_strand


def _run(reads, strands, strand_aware=True):
    counts, by_strand = _counts(reads, strands)
    return classify("bc", CONS, counts, reads, P,
                    strand_counts=by_strand if strand_aware else None)


class TestStrandAware(unittest.TestCase):
    def test_a_one_strand_miscall_is_not_a_second_clone(self):
        reads = [(0, 200, {p: "T" for p in VPOS}) for _ in range(50)]     # forward: all miscalled
        reads += [(0, 200, {}) for _ in range(50)]                        # reverse: clean
        strands = [0] * 50 + [1] * 50
        self.assertEqual(_run(reads, strands, strand_aware=False).verdict, "mixed")   # pooled
        r = _run(reads, strands)
        self.assertEqual(r.verdict, "homogeneous")
        self.assertEqual(r.n_variable, 0)

    def test_a_real_second_clone_on_both_strands_is_still_mixed(self):
        reads, strands = [], []
        for s in (0, 1):
            reads += [(0, 200, {}) for _ in range(35)] + [(0, 200, {p: "T" for p in VPOS})
                                                           for _ in range(15)]
            strands += [s] * 50
        r = _run(reads, strands)
        self.assertEqual(r.verdict, "mixed")
        self.assertAlmostEqual(r.minority_fraction, 0.30, delta=0.03)

    def test_a_strand_without_depth_abstains(self):
        # only forward reads (a strand-biased library): the forward strand decides, as before
        reads = [(0, 200, {}) for _ in range(70)] + [(0, 200, {p: "T" for p in VPOS})
                                                     for _ in range(30)]
        r = _run(reads, [0] * 100)
        self.assertEqual(r.verdict, "mixed")


def _rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


@requires_mappy
class TestPileupIsStrandAware(unittest.TestCase):
    def test_a_methylation_like_miscall_on_one_strand_passes(self):
        rng = random.Random(3)
        seq = [rng.choice("ACGT") for _ in range(4000)]
        sites = [500, 1100, 1700, 2300, 2900, 3500]
        for p in sites:
            seq[p:p + 4] = list("GATC")
        truth = "".join(seq)
        wrong = list(truth)
        for p in sites:
            wrong[p + 1] = "C"                      # the forward reads misread the A of GATC
        wrong = "".join(wrong)
        d = Path(tempfile.mkdtemp())
        (d / "bc.fasta").write_text(f">bc\n{truth}\n")
        with open(d / "bc.fastq", "w") as fh:
            for i in range(120):
                r = wrong if i % 2 == 0 else _rc(truth)
                k = rng.randrange(len(r))
                r = r[k:] + r[:k]
                fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
        res = analyze_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "out")
        self.assertEqual(res.verdict, "homogeneous")


if __name__ == "__main__":
    unittest.main()
