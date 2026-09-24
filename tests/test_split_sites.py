"""A position where a share of the reads carries another base is reported as a possible mixture.

The mixed-clone check needs at least 3 co-segregating positions, so two versions of a plasmid
that differ at one base, or by one small deletion, went unreported: on the benchmark barcode51
is 70% a single-base variant and 30% its design (1,681 A/G), barcode69 carries a 10 bp
deletion in 30% of its reads and barcode30 a 3 bp one in 28%, all with a PASS. Each is the
same on both strands and on all four flow cells, so they are second versions of the plasmid,
not sequencing errors.

The support pileup now reports every position where 20% or more of the reads carry another
base or a deletion, except where nanopore reads go wrong on their own: in or beside a
homopolymer of 4 or more, or inside a Dam (GATC) or Dcm (CCWGG) methylation site. On the
benchmark that leaves barcodes 51, 69 and 30 on every run and no clean clone. A run of
adjacent deleted positions is one site. QC warns about them.

Run:  python -m unittest tests.test_split_sites -v
"""

from __future__ import annotations

import random
import unittest

from validation_engine import qc
from validation_engine.steps import support
from tests._support import temp_dir


def _plain(n: int, seed: int = 4) -> str:
    """A sequence with no homopolymer of 4 or more and no GATC/CCAGG/CCTGG."""
    rng = random.Random(seed)
    out = []
    while len(out) < n:
        b = rng.choice("ACGT")
        cand = "".join(out[-4:]) + b
        if len(out) >= 3 and len(set(out[-3:] + [b])) == 1:
            continue
        if any(m in cand for m in ("GATC", "CCAGG", "CCTGG")):
            continue
        out.append(b)
    return "".join(out)


def _counts(seq: str, depth: int = 100):
    """Every read agreeing with *seq*: [[A, C, G, T], ...] and deletions per position."""
    idx = {b: i for i, b in enumerate("ACGT")}
    counts = [[0, 0, 0, 0] for _ in seq]
    for i, b in enumerate(seq):
        counts[i][idx[b]] = depth
    return counts, [0] * len(seq)


def _substitute(counts, pos: int, ref: str, alt: str, share: float, depth: int = 100):
    idx = {b: i for i, b in enumerate("ACGT")}
    moved = round(depth * share)
    counts[pos][idx[ref]] -= moved
    counts[pos][idx[alt]] += moved


def _delete(counts, dels, pos: int, ref: str, share: float, depth: int = 100):
    idx = {b: i for i, b in enumerate("ACGT")}
    moved = round(depth * share)
    counts[pos][idx[ref]] -= moved
    dels[pos] += moved


class TestFindingSites(unittest.TestCase):
    def setUp(self):
        self.seq = _plain(400)
        self.counts, self.dels = _counts(self.seq)

    def _sites(self, seq=None):
        return support.split_sites(seq or self.seq, self.counts, self.dels)

    def test_a_substitution_in_a_third_of_the_reads_is_reported(self):
        ref = self.seq[200]
        alt = next(b for b in "ACGT" if b != ref)
        _substitute(self.counts, 200, ref, alt, 0.31)
        sites = self._sites()
        self.assertEqual([(s.start, s.end, s.ref, s.alt, s.fraction) for s in sites],
                         [(200, 200, ref, alt, 0.31)])
        self.assertIn("base 201", sites[0].label())

    def test_below_a_fifth_of_the_reads_is_not(self):
        ref = self.seq[200]
        _substitute(self.counts, 200, ref, next(b for b in "ACGT" if b != ref), 0.15)
        self.assertEqual(self._sites(), [])

    def test_too_few_reads_to_tell_is_not(self):
        seq = self.seq
        counts, dels = _counts(seq, depth=10)
        ref = seq[200]
        _substitute(counts, 200, ref, next(b for b in "ACGT" if b != ref), 0.4, depth=10)
        self.assertEqual(support.split_sites(seq, counts, dels), [])

    def test_a_deleted_block_is_one_site(self):
        for pos in range(150, 160):
            _delete(self.counts, self.dels, pos, self.seq[pos], 0.30)
        sites = self._sites()
        self.assertEqual([(s.start, s.end, s.alt) for s in sites], [(150, 159, "-")])
        self.assertIn("bases 151-160", sites[0].label())

    def test_a_split_inside_a_methylation_site_is_not_reported(self):
        seq = self.seq[:198] + "GATC" + self.seq[202:]
        counts, dels = _counts(seq)
        _substitute(counts, 200, "T", "C", 0.3)                   # the T of GATC
        self.assertEqual(support.split_sites(seq, counts, dels), [])

    def test_a_deletion_beside_a_homopolymer_is_not_reported(self):
        seq = self.seq[:200] + "GGGGG" + self.seq[205:]
        counts, dels = _counts(seq)
        _delete(counts, dels, 202, "G", 0.3)                       # inside the run
        _delete(counts, dels, 199, seq[199], 0.3)                  # the base beside it
        self.assertEqual(support.split_sites(seq, counts, dels), [])

    def test_sites_survive_the_summary(self):
        ref = self.seq[200]
        _substitute(self.counts, 200, ref, next(b for b in "ACGT" if b != ref), 0.31)
        for pos in range(150, 153):
            _delete(self.counts, self.dels, pos, self.seq[pos], 0.28)
        sites = self._sites()
        text = support.encode_sites(sites)
        self.assertEqual([s.label() for s in support.decode_sites(text)],
                         [s.label() for s in sites])
        self.assertEqual(support.decode_sites(""), [])


class TestQcWarns(unittest.TestCase):
    def _record(self, **kw):
        base = dict(barcode="bc", assembled=True, length=5000, expected_size=5000,
                    read_estimate=5000, features=5, coverage=60, unique_coverage=200,
                    target_coverage=60, consensus_depth=500, circular=True)
        base.update(kw)
        return qc.QCRecord(**base)

    def test_a_split_site_warns_with_where_it_is(self):
        rec = qc.evaluate(self._record(split_sites=["base 1,681: 31% G instead of A"]))
        self.assertEqual(rec.verdict, "WARN")
        self.assertTrue(any("1,681" in r and "two versions" in r for r in rec.warnings),
                        rec.warnings)

    def test_a_sample_already_called_mixed_is_not_warned_twice(self):
        rec = qc.evaluate(self._record(split_sites=["base 1,681: 31% G instead of A"],
                                       heterogeneous=True))
        self.assertEqual(rec.verdict, "FAIL")                  # the mixed-clone call stands
        self.assertFalse(any("two versions" in r for r in rec.warnings), rec.warnings)

    def test_a_second_version_alone_stays_a_warning(self):
        rec = qc.evaluate(self._record(split_sites=["base 1,681: 31% G instead of A"]))
        self.assertEqual((rec.verdict, rec.failures), ("WARN", []))

    def test_qc_reads_the_sites_from_the_support_summary(self):
        d = temp_dir(self)
        for sub in ("04_predict", "05_subsample", "08_reconcile", "09_polish", "13_support"):
            (d / sub).mkdir()
        (d / "08_reconcile" / "reconcile_summary.tsv").write_text(
            "barcode\tconsensus_length\tcircular\tstatus\nbc01\t2882\tyes\tok\n")
        (d / "09_polish" / "polish_summary.tsv").write_text(
            "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\nbc01\t2882\t0\tok\t\n")
        (d / "09_polish" / "bc01.fasta").write_text(">bc01\n" + "ACGT" * 720 + "AC\n")
        site = support.SplitSite(1680, 1680, "A", "G", 0.31)
        (d / "13_support" / "support_summary.tsv").write_text(
            "barcode\tlength\treads_total\treads_used\tmean_depth\tstatus\treads_sampled\t"
            "max_depth\tsplit_sites\n"
            f"bc01\t2882\t5000\t4800\t1800\tok\t5000\t2000\t{support.encode_sites([site])}\n")
        rec = qc.run(d)[0]
        self.assertEqual(rec.split_sites, [site.label()])
        self.assertTrue(any("two versions" in r for r in rec.reasons), rec.reasons)


if __name__ == "__main__":
    unittest.main()
