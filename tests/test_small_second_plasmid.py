"""A second plasmid much smaller than the delivered one is a second plasmid too.

Only reads of at least 0.3x the delivered plasmid's length were placed, so a smaller second
plasmid's whole reads never counted: a 2.7 kb plasmid in 30% of the molecules of a 12.2 kb one
(three times the FAIL line) came out as a single plasmid, its reads only in the non-plasmid
share, which gives no verdict. Reads that barely align to the plasmid, shorter than that and
at least 1 kb (the overlap test needs that much), now go through the same overlap test: host
DNA from a genome thousands of times larger almost never overlaps itself, a small plasmid's
reads do. Reads that map to E. coli are left out first, so a heavy host contamination, whose
sampled reads can start to overlap, isn't taken for a plasmid.

Run:  python -m unittest tests.test_small_second_plasmid -v
"""

from __future__ import annotations

import gzip
import random
import tempfile
import unittest
from pathlib import Path

from tests.test_mixed_sample import HAVE_MAPPY, _noisy, _rand, _reads, _write
from validation_engine import qc
from validation_engine.steps import heterogeneity as H

BIG = _rand(12000)                                   # the delivered plasmid
SMALL = _rand(2700)                                  # an unrelated, smaller plasmid


def _analyse(reads):
    d = Path(tempfile.mkdtemp())
    (d / "bc.fasta").write_text(f">bc\n{BIG}\n")
    _write(d / "bc.fastq", reads)
    return H.analyze_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "out")


def _ecoli_window(n: int, start: int = 1_000_000, span: int = 60_000, size: int = 5000):
    """*n* reads from one 60 kb stretch of the E. coli genome, so they overlap each other."""
    seq = []
    with gzip.open(H.ECOLI_FASTA, "rt") as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
            if sum(map(len, seq)) > start + span:
                break
    g = "".join(seq).upper()[start:start + span]
    rng = random.Random(5)
    return [_noisy(g[k:k + size]) for k in (rng.randrange(span - size) for _ in range(n))]


@unittest.skipUnless(HAVE_MAPPY, "needs mappy")
class TestSmallSecondPlasmid(unittest.TestCase):
    def test_a_small_plasmid_in_30_percent_of_molecules_is_measured(self):
        reads = _reads(BIG, 140) + _reads(SMALL, 60)
        random.Random(3).shuffle(reads)
        res = _analyse(reads)
        self.assertAlmostEqual(res.second_species_share, 0.30, delta=0.08)
        self.assertGreater(res.reads_small_foreign, 0)

    def test_short_junk_does_not_crowd_the_small_plasmid_out(self):
        # 300 non-plasmid reads under 1 kb come first: too short for the overlap test, they
        # must not fill the sample before the small plasmid's reads arrive
        junk = [_rand(600) for _ in range(300)]
        small = _reads(SMALL, 60)
        res = _analyse(junk + _reads(BIG, 140) + small)
        self.assertGreater(res.second_species_share, 0.15)

    def test_a_clean_plasmid_with_short_fragments_is_single(self):
        frags = [r[:random.Random(i).randrange(1500, 3000)] for i, r in enumerate(_reads(BIG, 60))]
        res = _analyse(_reads(BIG, 150) + frags)
        self.assertEqual(res.second_species_share, 0.0)

    def test_scattered_short_host_dna_is_not_a_plasmid(self):
        res = _analyse(_reads(BIG, 160) + [_rand(2500) for _ in range(60)])
        self.assertEqual(res.second_species_share, 0.0)

    def test_overlapping_e_coli_reads_are_not_a_plasmid(self):
        res = _analyse(_reads(BIG, 160) + [r[:3000] for r in _ecoli_window(60)])
        self.assertEqual(res.second_species_share, 0.0)


class TestQcWording(unittest.TestCase):
    def test_a_smaller_second_molecule_is_named_as_one(self):
        rec = qc.QCRecord(barcode="bc", assembled=True, length=12000, circular=True,
                          second_species_share=0.3, reads_informative=200,
                          second_species_small=True)
        qc.evaluate(rec, qc.QCThresholds())
        self.assertEqual(rec.verdict, "FAIL")
        self.assertTrue(any("not a single plasmid" in r and "shorter than this plasmid" in r
                            for r in rec.reasons), rec.reasons)

    def test_the_summary_carries_it_to_qc(self):
        d = Path(tempfile.mkdtemp())
        (d / "14_heterogeneity").mkdir()
        (d / "14_heterogeneity" / "heterogeneity_summary.tsv").write_text(
            "barcode\tverdict\tminority_fraction\tpurity\tn_variable\treads_phased\tn_peaks\t"
            "status\tsecond_species_share\treads_informative\treads_explained\t"
            "foreign_coherent\treads_seen\treads_nonplasmid\treads_ecoli\treads_small_foreign\n"
            "bc\thomogeneous\t0\t1\t0\t0\t1\tok\t0.3\t200\t140\t0\t300\t80\t0\t60\n")
        (d / "09_polish").mkdir()
        (d / "09_polish" / "polish_summary.tsv").write_text("barcode\tstatus\nbc\tok\n")
        (rec,) = qc.run(d)
        self.assertTrue(rec.second_species_small)


if __name__ == "__main__":
    unittest.main(verbosity=2)
