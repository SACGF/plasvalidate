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

    # -- insertions (the pileup counted them, but nothing looked) ------------------------
    def _ins(self, pos, share, depth=100):
        ins = [0] * len(self.seq)
        ins[pos] = round(depth * share)
        return ins

    def test_an_insertion_in_a_third_of_the_reads_is_reported(self):
        sites = support.split_sites(self.seq, self.counts, self.dels, self._ins(200, 0.31))
        self.assertEqual([(s.start, s.end, s.alt, s.fraction) for s in sites],
                         [(200, 200, "+", 0.31)])
        self.assertEqual(sites[0].label(), "base 201: extra bases after it in 31% of reads")

    def test_an_insertion_below_a_fifth_is_not(self):
        self.assertEqual(support.split_sites(self.seq, self.counts, self.dels,
                                             self._ins(200, 0.15)), [])

    def test_an_insertion_before_a_homopolymer_is_not_reported(self):
        # an extra base goes between two bases, so the context of both counts: here the
        # base after it sits beside a run
        seq = self.seq[:201] + "GGGGG" + self.seq[206:]
        counts, dels = _counts(seq)
        ins = [0] * len(seq)
        ins[199] = 30
        self.assertEqual(support.split_sites(seq, counts, dels, ins), [])

    def test_an_insertion_after_a_run_is_not_reported(self):
        b = next(x for x in "ACGT" if x not in (self.seq[195], self.seq[200]))
        seq = self.seq[:196] + b * 4 + self.seq[200:]                # run 196-199
        counts, dels = _counts(seq)
        ins = [0] * len(seq)
        ins[200] = 30                                               # after the base beside it
        self.assertEqual(support.split_sites(seq, counts, dels, ins), [])

    def test_an_insertion_inside_a_deleted_block_keeps_it_one_site(self):
        for pos in range(150, 160):
            _delete(self.counts, self.dels, pos, self.seq[pos], 0.30)
        sites = support.split_sites(self.seq, self.counts, self.dels, self._ins(154, 0.25))
        self.assertEqual(sorted((s.start, s.end, s.alt) for s in sites),
                         [(150, 159, "-"), (154, 154, "+")])

    def test_an_insertion_most_reads_carry_is_a_disagreement(self):
        from validation_engine.split_sites import MOST_READS
        (site,) = support.split_sites(self.seq, self.counts, self.dels, self._ins(200, 0.7))
        self.assertGreater(site.fraction, MOST_READS)

    def test_an_insertion_survives_the_summary(self):
        sites = support.split_sites(self.seq, self.counts, self.dels, self._ins(200, 0.31))
        self.assertEqual([s.label() for s in support.decode_sites(support.encode_sites(sites))],
                         [s.label() for s in sites])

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


class TestMethylationSitesExemptOnlySmallEvents(unittest.TestCase):
    """Dam and Dcm sites are skipped because nanopore reads miscall single bases there. A
    larger indel at one is not a methylation artefact: in the limits-of-detection mixtures a
    50:50 mix of a design and its 10 bp deletion came out as a 9 bp deletion (neither version)
    that forms a GATC, and every read check skipped it, so the wrong sequence passed. At a
    methylation site a substitution or a 1-2 bp indel stays exempt; 3 bases or more count."""

    def setUp(self):
        base = _plain(400)
        self.seq = base[:198] + "GATC" + base[202:]           # GATC at 198-201
        self.counts, self.dels = _counts(self.seq)

    def _ins(self, pos, share, depth=100):
        ins = [0] * len(self.seq)
        ins[pos] = round(depth * share)
        return ins

    def test_a_substitution_there_stays_exempt(self):
        _substitute(self.counts, 200, "T", "C", 0.3)
        self.assertEqual(support.split_sites(self.seq, self.counts, self.dels), [])

    def test_a_one_base_deletion_there_stays_exempt(self):
        _delete(self.counts, self.dels, 199, "A", 0.3)
        self.assertEqual(support.split_sites(self.seq, self.counts, self.dels), [])

    def test_a_small_insertion_there_stays_exempt(self):
        ins = self._ins(199, 0.5)
        big = [0] * len(self.seq)                             # none of them 3 bases or more
        self.assertEqual(support.split_sites(self.seq, self.counts, self.dels, ins, big), [])

    def test_a_large_insertion_there_is_reported(self):
        ins = self._ins(199, 0.5)
        sites = support.split_sites(self.seq, self.counts, self.dels, ins, ins)
        self.assertEqual([(s.start, s.alt, s.fraction) for s in sites], [(199, "+", 0.5)])

    def test_a_deletion_of_three_bases_or_more_across_it_is_reported(self):
        for pos in range(197, 202):                           # 5 bases through the GATC
            _delete(self.counts, self.dels, pos, self.seq[pos], 0.3)
        sites = support.split_sites(self.seq, self.counts, self.dels)
        self.assertEqual([(s.start, s.end, s.alt) for s in sites], [(197, 201, "-")])

    def test_a_two_base_deletion_there_stays_exempt(self):
        for pos in (199, 200):
            _delete(self.counts, self.dels, pos, self.seq[pos], 0.3)
        self.assertEqual(support.split_sites(self.seq, self.counts, self.dels), [])

    def test_a_small_deletion_running_into_the_site_stays_exempt(self):
        # starts just before the GATC (197) and ends inside it (198): still a 2-base slip there
        for pos in (197, 198):
            _delete(self.counts, self.dels, pos, self.seq[pos], 0.3)
        self.assertEqual(support.split_sites(self.seq, self.counts, self.dels), [])

    def test_without_insertion_sizes_the_old_rule_holds(self):
        # an older caller passes no sizes: an insertion at a methylation site stays exempt
        self.assertEqual(support.split_sites(self.seq, self.counts, self.dels,
                                             self._ins(199, 0.5)), [])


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


def _qc_record(**kw):
    base = dict(barcode="bc", assembled=True, length=5000, expected_size=5000,
                read_estimate=5000, features=5, coverage=60, unique_coverage=200,
                target_coverage=60, consensus_depth=500, circular=True)
    base.update(kw)
    return qc.QCRecord(**base)


def _support_run(sites):
    """A run QC can read, whose support summary lists *sites*."""
    from tests.test_report_depth_agreement_fail import _build_run
    run = _build_run(achieved_cov=60, mean_depth=500, covered=4990, low_agree=10,
                     reads_in=400, reads_used=380)
    (run / "13_support").mkdir()
    (run / "13_support" / "support_summary.tsv").write_text(
        "barcode\tlength\treads_total\treads_used\tmean_depth\tstatus\treads_sampled\t"
        "max_depth\tsplit_sites\n"
        f"barcode01\t5000\t5000\t4800\t500\tok\t5000\t2000\t{support.encode_sites(sites)}\n")
    return run


class TestMostReadsDisagree(unittest.TestCase):
    """More than half the reads disagreeing with the sequence is the sequence being wrong.

    barcode34 on FBC27848, run from 100x of its reads, came out with 27 bases in a repeat that
    89-91% of its reads lack, and QC called them a possible second version (a WARN). The
    consensus is meant to follow the reads, so where most reads carry another base, outside
    the contexts nanopore gets wrong on its own, the sequence is wrong there and QC FAILs it.
    Half or less stays a possible second version.
    """

    MOST = support.SplitSite(977, 982, "TCGTGT", "-", 0.89)
    HALF = support.SplitSite(899, 899, "C", "T", 0.5)
    SOME = support.SplitSite(1680, 1680, "A", "G", 0.31)

    def test_a_site_most_reads_disagree_with_fails(self):
        rec = qc.evaluate(_qc_record(disagree_sites=[self.MOST.label()]))
        self.assertEqual(rec.verdict, "FAIL")
        self.assertEqual(rec.failures, [
            "most reads disagree with the sequence (bases 978-983 missing in 89% of reads), "
            "where nanopore reads don't go wrong on their own, so the sequence is likely wrong "
            "there"])
        self.assertEqual(rec.warnings, [])

    def test_qc_divides_the_sites_at_half_the_reads(self):
        run = _support_run([self.HALF, self.MOST, self.SOME])
        rec = qc.run(run)[0]
        self.assertEqual(rec.disagree_sites, [self.MOST.label()])
        self.assertEqual(rec.split_sites, [self.HALF.label(), self.SOME.label()])
        self.assertEqual(rec.verdict, "FAIL")
        self.assertTrue(any("978-983" in r for r in rec.failures), rec.failures)
        second = [r for r in rec.warnings if "two versions" in r]
        self.assertEqual(len(second), 1, rec.warnings)
        self.assertNotIn("978-983", second[0])

    def test_most_reads_disagree_even_when_no_one_other_base_has_half(self):
        # hac FBC27807 barcode24 base 5,087: T (delivered) 34%, C (the design) 43%, A 11%,
        # deleted 10%. Two thirds of the reads disagree, but the top alternative is 43%, so
        # it was a possible second version, a WARN, on a sequence that is wrong there
        seq = _plain(400)
        counts, dels = _counts(seq, depth=100)
        ref = seq[200]
        a, b = [x for x in "ACGT" if x != ref][:2]
        idx = {x: i for i, x in enumerate("ACGT")}
        counts[200] = [0, 0, 0, 0]
        counts[200][idx[ref]], counts[200][idx[a]], counts[200][idx[b]] = 35, 43, 12
        dels[200] = 10
        (site,) = support.split_sites(seq, counts, dels)
        self.assertEqual((site.alt, site.fraction), (a, 0.43))
        self.assertAlmostEqual(site.disagree, 0.65)
        rec = qc.run(_support_run([site]))[0]
        self.assertEqual(len(rec.disagree_sites), 1)
        self.assertEqual(rec.disagree_sites[0], f"base 201: {ref} in the sequence but only 35% of "
                                                f"reads carry it ({a} in 43%)")
        self.assertEqual(rec.verdict, "FAIL")

    def test_just_over_half_is_not_rounded_down_to_half(self):
        seq = _plain(400)
        counts, dels = _counts(seq, depth=2000)
        _substitute(counts, 200, seq[200], next(x for x in "ACGT" if x != seq[200]),
                    1001 / 2000, depth=2000)
        (site,) = support.split_sites(seq, counts, dels)
        rec = qc.run(_support_run([site]))[0]
        self.assertEqual(len(rec.disagree_sites), 1, (site, rec.split_sites))

    def test_most_reads_disagree_with_nothing_above_a_fifth(self):
        # the delivered base in 40% and four others spread thin: still most reads disagree
        seq = _plain(400)
        counts, dels = _counts(seq, depth=100)
        ref = seq[200]
        others = [x for x in "ACGT" if x != ref]
        idx = {x: i for i, x in enumerate("ACGT")}
        counts[200] = [0, 0, 0, 0]
        counts[200][idx[ref]] = 40
        for x in others:
            counts[200][idx[x]] = 16
        dels[200] = 12
        (site,) = support.split_sites(seq, counts, dels)
        self.assertAlmostEqual(site.disagree, 0.60)

    def test_a_deleted_block_keeps_the_part_most_reads_disagree_with(self):
        # merged with a 30% neighbour, a 90% deletion took the block's lowest share and the
        # FAIL became a WARN (final scan item 7): the two stay separate sites
        seq = _plain(400)
        counts, dels = _counts(seq)
        for pos, share in ((150, 0.9), (151, 0.9), (152, 0.3)):
            _delete(counts, dels, pos, seq[pos], share)
        sites = support.split_sites(seq, counts, dels)
        self.assertEqual([(s.start, s.end, s.most_reads_disagree()) for s in sites],
                         [(150, 151, True), (152, 152, False)])

    def test_just_over_half_with_an_insertion_is_not_rounded_down(self):
        seq = _plain(400)
        counts, dels = _counts(seq, depth=2000)
        ins = [0] * len(seq)
        ins[200] = 1001
        (site,) = support.split_sites(seq, counts, dels, ins)
        self.assertTrue(site.most_reads_disagree(), site)

    def test_old_summaries_still_read(self):
        (site,) = support.decode_sites("901-901:C>T:0.310")
        self.assertEqual((site.fraction, site.disagree), (0.31, None))

    def test_the_report_shows_it_against_consensus_agreement(self):
        from plasvalidate.report import generate_report as gr
        data = gr.extract(_support_run([self.MOST]), "barcode01")
        rows = {i[0]: i for i in data["checks"]["items"]}
        self.assertEqual(data["verdict"]["status"], "FAIL")
        self.assertEqual(rows["Consensus agreement"][2], "fail")
        self.assertIn("bases 978-983 missing in 89% of reads", rows["Consensus agreement"][1])


if __name__ == "__main__":
    unittest.main()


class TestBothStrands(unittest.TestCase):
    """A second version is in the molecules, so reads of both strands carry it. hac reads miscall
    some positions on one strand only: on the 384 hac benchmark clones every false "second
    version" had 40-60% of one strand's reads against 0-4% of the other's, while barcodes 30, 51
    and 69 carry theirs at the same share on both. A site now needs the other version in 10% of
    the reads of each strand with 20 reads or more (the mixed-clone check's rule)."""

    def setUp(self):
        self.seq = _plain(400)
        self.ref = self.seq[200]
        self.alt = next(b for b in "ACGT" if b != self.ref)

    def _strand(self, share, kind="sub", depth=50):
        counts, dels = _counts(self.seq, depth)
        ins = [0] * len(self.seq)
        if kind == "sub":
            _substitute(counts, 200, self.ref, self.alt, share, depth)
        elif kind == "del":
            _delete(counts, dels, 200, self.ref, share, depth)
        else:
            ins[200] = round(depth * share)
        return counts, dels, ins

    def _sites(self, fwd, rev, kind="sub", depth=50, rev_depth=None):
        f = self._strand(fwd, kind, depth)
        r = self._strand(rev, kind, depth if rev_depth is None else rev_depth)
        counts = [[x + y for x, y in zip(a, b)] for a, b in zip(f[0], r[0])]
        dels = [x + y for x, y in zip(f[1], r[1])]
        ins = [x + y for x, y in zip(f[2], r[2])]
        return support.split_sites(self.seq, counts, dels, ins, [0] * len(self.seq),
                                   strands=(f, r))

    def test_a_substitution_on_one_strand_is_not_a_second_version(self):
        self.assertEqual(self._sites(0.5, 0.02), [])

    def test_a_substitution_on_both_strands_is(self):
        (site,) = self._sites(0.3, 0.28)
        self.assertEqual((site.start, site.alt), (200, self.alt))

    def test_a_deletion_on_one_strand_is_not(self):
        self.assertEqual(self._sites(0.04, 0.6, "del"), [])

    def test_a_deletion_on_both_strands_is(self):
        (site,) = self._sites(0.3, 0.3, "del")
        self.assertEqual(site.alt, "-")

    def test_an_insertion_on_one_strand_is_not(self):
        self.assertEqual(self._sites(0.5, 0.0, "ins"), [])

    def test_an_insertion_on_both_strands_is(self):
        (site,) = self._sites(0.3, 0.3, "ins")
        self.assertEqual(site.alt, "+")

    def test_the_line_is_ten_percent_of_a_strand(self):
        # 25 reads a strand: too few for the strands' difference to be more than chance, so
        # the strand balance (below) keeps both and the 10% line decides
        self.assertEqual(len(self._sites(0.40, 0.12, depth=25)), 1)
        self.assertEqual(self._sites(0.40, 0.08, depth=25), [])

    def test_a_strand_with_too_few_reads_does_not_vote(self):
        f = self._strand(0.4)
        counts, dels = _counts(self.seq, 10)            # 10 reverse reads, none carrying it
        r = (counts, dels, [0] * len(self.seq))
        tot = [[x + y for x, y in zip(a, b)] for a, b in zip(f[0], r[0])]
        sites = support.split_sites(self.seq, tot, [x + y for x, y in zip(f[1], r[1])],
                                    strands=(f, r))
        self.assertEqual([s.start for s in sites], [200])

    def test_most_reads_disagreeing_on_one_strand_only_is_not_a_wrong_sequence(self):
        # 100% of forward reads and none of the reverse: 50%+ overall, but a strand artefact
        self.assertEqual(self._sites(1.0, 0.04), [])

    def test_a_wrong_base_on_both_strands_still_fails(self):
        (site,) = self._sites(0.9, 0.85)
        self.assertTrue(site.most_reads_disagree())

    def test_most_reads_disagreeing_without_one_other_base_counts_every_other_call(self):
        # no single other base reaches 20%, but 60% of each strand lacks the delivered base: the
        # sequence is wrong there, though the most common other base is on one strand only
        idx = {b: i for i, b in enumerate("ACGT")}
        ref = self.seq[200]
        a1, a2, a3 = [b for b in "ACGT" if b != ref]
        strands = []
        for x1, x2, x3, d in ((17, 5, 19, 19), (17, 31, 6, 6)):
            counts, dels = _counts(self.seq)
            counts[200] = [0, 0, 0, 0]
            counts[200][idx[ref]], counts[200][idx[a1]] = 40, x1
            counts[200][idx[a2]], counts[200][idx[a3]] = x2, x3
            dels[200] = d
            strands.append((counts, dels, [0] * len(self.seq)))
        (f, r) = strands
        tot = [[x + y for x, y in zip(a, b)] for a, b in zip(f[0], r[0])]
        (site,) = support.split_sites(self.seq, tot, [x + y for x, y in zip(f[1], r[1])],
                                      strands=(f, r))
        self.assertTrue(site.most_reads_disagree())

    def test_most_reads_disagreeing_with_a_different_main_base_per_strand_is_kept(self):
        # forward: 30 X, 20 ref; reverse: 30 Y, 4 X, 16 ref. 60-68% of each strand lacks the
        # delivered base, but the most common other base differs by strand
        idx = {b: i for i, b in enumerate("ACGT")}
        ref = self.seq[200]
        x, y = [b for b in "ACGT" if b != ref][:2]
        strands = []
        for nx, ny, nref in ((30, 0, 20), (4, 30, 16)):
            counts, dels = _counts(self.seq, 50)
            counts[200] = [0, 0, 0, 0]
            counts[200][idx[ref]], counts[200][idx[x]], counts[200][idx[y]] = nref, nx, ny
            strands.append((counts, dels, [0] * len(self.seq)))
        f, r = strands
        tot = [[a + b for a, b in zip(u, v)] for u, v in zip(f[0], r[0])]
        (site,) = support.split_sites(self.seq, tot, [a + b for a, b in zip(f[1], r[1])],
                                      strands=(f, r))
        self.assertTrue(site.most_reads_disagree())

    def test_without_strand_counts_the_old_rule_holds(self):
        counts, dels = _counts(self.seq)
        _substitute(counts, 200, self.ref, self.alt, 0.3)
        self.assertEqual(len(support.split_sites(self.seq, counts, dels)), 1)


class TestStrandBalance(unittest.TestCase):
    """A real second version is a share of the molecules, so each strand's reads carry it at
    about the same share. On the ELP plasmids (PRJNA1372713) two read errors in p08's backbone
    passed the 10% line on both strands and warned: the T after a GATC site, missing in 33% of
    reverse reads and 14% of forward ones, and a base of a GGG run, 35% against 17%. A possible
    second version now also needs the weaker strand at three quarters of the pooled share or
    more, unless chance explains the strands' difference (Fisher's exact test, p >= 0.01). Most
    reads disagreeing (a FAIL) is judged as before."""

    setUp = TestBothStrands.setUp
    _strand = TestBothStrands._strand
    _sites = TestBothStrands._sites

    def _counted(self, fwd, rev, kind="del"):
        """Sites from exact strand counts: *fwd*, *rev* = (reads carrying it, reads)."""
        strands = [self._strand(n / depth, kind, depth) for n, depth in (fwd, rev)]
        f, r = strands
        counts = [[x + y for x, y in zip(a, b)] for a, b in zip(f[0], r[0])]
        dels = [x + y for x, y in zip(f[1], r[1])]
        ins = [x + y for x, y in zip(f[2], r[2])]
        return support.split_sites(self.seq, counts, dels, ins, [0] * len(self.seq),
                                   strands=(f, r))

    def test_p08s_read_errors_no_longer_warn(self):
        # p08's two counts: base 5,934 (after GATC) and base 5,090 (a GGG run's base), each
        # 23-26% overall and over 10% of each strand
        self.assertEqual(self._counted((20, 145), (44, 135)), [])
        self.assertEqual(self._counted((25, 145), (49, 139)), [])

    def test_a_one_strand_substitution_over_the_ten_percent_line_does_not_warn(self):
        self.assertEqual(self._sites(0.15, 0.40, depth=150), [])

    def test_a_one_strand_insertion_does_not_warn(self):
        self.assertEqual(self._sites(0.40, 0.14, "ins", depth=150), [])

    def test_a_real_second_version_on_both_strands_still_warns(self):
        for kind in ("sub", "del", "ins"):
            with self.subTest(kind=kind):
                (site,) = self._sites(0.24, 0.20, kind, depth=150)
                self.assertFalse(site.most_reads_disagree())

    def test_a_real_one_at_high_depth_with_some_extra_errors_on_one_strand_warns(self):
        # 1,000 reads a strand, 25% against 33%: the difference is more than chance, but the
        # weaker strand still carries 86% of the pooled share
        (site,) = self._counted((250, 1000), (330, 1000), "sub")
        self.assertEqual(site.start, 200)

    def test_a_difference_chance_explains_still_warns(self):
        # 100x a strand at a 22% second version: 13 and 31%, p = 0.20 at 50 reads a strand
        self.assertEqual(len(self._counted((7, 50), (16, 52), "sub")), 1)

    def test_a_strand_with_too_few_reads_does_not_vote_on_the_balance(self):
        # 15 reverse reads, none carrying it: under 20 reads, so the forward strand alone
        self.assertEqual(len(self._sites(0.30, 0.0, depth=100, rev_depth=15)), 1)

    def test_a_small_strand_is_compared_for_what_its_reads_can_show(self):
        # 20 reverse reads at 10% beside 100 forward at 30%: under three quarters of the
        # pooled share, but 20 reads can't tell (p = 0.09)
        self.assertEqual(len(self._counted((30, 100), (2, 20), "sub")), 1)

    def test_most_reads_disagreeing_unevenly_still_fails(self):
        # 90% of forward reads and 55% of reverse: unbalanced, but most reads disagree, which
        # is the sequence being wrong there, not a second version, and stays a FAIL
        (site,) = self._sites(0.90, 0.55, depth=100)
        self.assertTrue(site.most_reads_disagree())

    def test_a_large_insertion_at_a_methylation_site_needs_balance_too(self):
        # the insertion of BIG_INDEL bases or more at a methylation site is judged on its large
        # insertions: unbalanced, it no longer warns; balanced, it does
        seq = self.seq[:198] + "GATC" + self.seq[202:]
        L = len(seq)
        for (fn, rn), want in (((15, 60), 0), ((36, 36), 1)):
            strands = []
            for n in (fn, rn):
                counts, dels = _counts(seq, 150)
                ins, big = [0] * L, [0] * L
                ins[199] = big[199] = n
                strands.append((counts, dels, ins, big))
            f, r = strands
            counts = [[x + y for x, y in zip(a, b)] for a, b in zip(f[0], r[0])]
            sites = support.split_sites(seq, counts, [0] * L, [x + y for x, y in zip(f[2], r[2])],
                                        [x + y for x, y in zip(f[3], r[3])], strands=(f, r))
            with self.subTest(fwd=fn, rev=rn):
                self.assertEqual(len([s for s in sites if s.alt == "+"]), want)

    def test_the_test_matches_fishers(self):
        from validation_engine.split_sites import _fisher_two_sided
        # Fisher's tea-tasting table (3 of 4 against 1 of 4): p = 0.4857, two-sided
        self.assertAlmostEqual(_fisher_two_sided(3, 4, 1, 4), 0.4857, places=4)
        self.assertAlmostEqual(_fisher_two_sided(10, 25, 2, 25), 0.01808, places=4)
        self.assertEqual(_fisher_two_sided(0, 30, 0, 30), 1.0)


class TestHomopolymersExemptOnlySmallEvents(unittest.TestCase):
    """Positions in or beside a run of 4 or more were skipped whatever the change: a 12 bp
    insertion in 90% of the reads right after AAAA, or a substitution beside it in 95%, went
    unreported. What a run does to reads is read too short or too long, often in most of them
    (correct runs of 8-10 C lack a base in 50-65% of hac and sup reads), and miscall the base
    beside it in a share of them. So a deletion counts only at 3 bases or more reaching outside
    the run, an insertion only at 3 bases or more, a substitution only in most reads."""

    def setUp(self):
        base = _plain(400)
        self.seq = base[:200] + "AAAA" + base[204:]           # AAAA at 200-203
        self.counts, self.dels = _counts(self.seq)
        self.none = [0] * len(self.seq)

    def _ins(self, pos, share, depth=100):
        ins = [0] * len(self.seq)
        ins[pos] = round(depth * share)
        return ins

    def _sites(self, ins=None, big=None):
        return support.split_sites(self.seq, self.counts, self.dels, ins or self.none,
                                   big or self.none)

    def test_a_large_insertion_after_the_run_is_reported(self):
        (site,) = self._sites(self._ins(203, 0.9), self._ins(203, 0.9))
        self.assertEqual((site.start, site.alt), (203, "+"))
        self.assertTrue(site.most_reads_disagree())
        (site,) = self._sites(self._ins(203, 0.3), self._ins(203, 0.3))
        self.assertFalse(site.most_reads_disagree())

    def test_a_one_base_slip_in_a_third_stays_exempt(self):
        self.assertEqual(self._sites(self._ins(203, 0.3)), [])

    def test_a_slip_most_reads_carry_stays_exempt(self):
        # reads overcount (and more often undercount) runs in most of them
        self.assertEqual(self._sites(self._ins(203, 0.7)), [])

    def test_a_substitution_beside_the_run(self):
        ref = self.seq[204]
        alt = next(b for b in "ACGT" if b not in (ref, "A"))
        _substitute(self.counts, 204, ref, alt, 0.3)
        self.assertEqual(self._sites(), [])
        _substitute(self.counts, 204, ref, alt, 0.65)            # 95% in all
        (site,) = self._sites()
        self.assertEqual((site.start, site.alt), (204, alt))

    def test_a_one_base_deletion_in_the_run_stays_exempt(self):
        _delete(self.counts, self.dels, 201, "A", 0.3)
        self.assertEqual(self._sites(), [])
        _delete(self.counts, self.dels, 201, "A", 0.3)           # 60%: still a run miscount
        self.assertEqual(self._sites(), [])

    def test_three_bases_missing_from_a_long_run_stay_exempt(self):
        # hac FBC24981 barcode26: a run of nine C, three missing in 28% of the reads
        base = _plain(400)
        seq = base[:200] + "C" * 9 + base[209:]
        counts, dels = _counts(seq)
        for pos in (201, 202, 203):
            _delete(counts, dels, pos, "C", 0.28)
        self.assertEqual(support.split_sites(seq, counts, dels, [0] * 400, [0] * 400), [])

    def test_a_five_base_deletion_across_the_run_is_reported(self):
        for pos in range(199, 204):
            _delete(self.counts, self.dels, pos, self.seq[pos], 0.3)
        (site,) = self._sites()
        self.assertEqual((site.start, site.end, site.alt), (199, 203, "-"))

    def test_a_two_base_deletion_running_up_to_the_run_stays_exempt(self):
        # 198 is not beside the run, 199 is: one site, still a 2-base slip at a run
        for pos in (198, 199):
            _delete(self.counts, self.dels, pos, self.seq[pos], 0.3)
        self.assertEqual(self._sites(), [])

    def test_three_bases_missing_beside_a_run_but_not_from_it_count(self):
        # CCC beside AAAA: the deleted bases are a run of three, not part of the homopolymer
        base = _plain(400)
        seq = base[:197] + "CCCAAAA" + base[204:]
        counts, dels = _counts(seq)
        for pos in (197, 198, 199):
            _delete(counts, dels, pos, "C", 0.3)
        (site,) = support.split_sites(seq, counts, dels, [0] * 400, [0] * 400)
        self.assertEqual((site.start, site.end), (197, 199))

    def test_a_two_base_deletion_in_a_third_stays_exempt(self):
        for pos in (201, 202):
            _delete(self.counts, self.dels, pos, "A", 0.3)
        self.assertEqual(self._sites(), [])


class TestLargeInsertionStrandVote(unittest.TestCase):
    """A site that counts only for its large insertions (at a methylation site or a run) must
    have large insertions on both strands: 1-base slips on the other strand don't vote."""

    def test_large_insertions_on_one_strand_only_are_not_a_site(self):
        base = _plain(400)
        seq = base[:198] + "GATC" + base[202:]
        none = [0] * len(seq)

        def strand(any_ins, big_ins):
            counts, dels = _counts(seq, 50)
            ins, big = list(none), list(none)
            ins[200], big[200] = any_ins, big_ins
            return counts, dels, ins, big

        f, r = strand(20, 20), strand(8, 0)                     # 40% large; 16% 1-base slips
        tot = [[x + y for x, y in zip(a, b)] for a, b in zip(f[0], r[0])]
        dels = [x + y for x, y in zip(f[1], r[1])]
        ins = [x + y for x, y in zip(f[2], r[2])]
        big = [x + y for x, y in zip(f[3], r[3])]
        self.assertEqual(support.split_sites(seq, tot, dels, ins, big, strands=(f, r)), [])
        f, r = strand(20, 20), strand(8, 8)                     # large on both strands
        self.assertEqual(len(support.split_sites(seq, tot, dels, ins,
                                                 [x + y for x, y in zip(f[3], r[3])],
                                                 strands=(f, r))), 1)


class TestADeletionIsJudgedWhole(unittest.TestCase):
    """A deleted run is split where its share crosses 50% (so a 90% deletion isn't reported at
    a neighbour's 30%), but whether it is long enough to count at a methylation site or a run is
    decided on the whole run: a 4 bp deletion over GATC at 51/49/51/49% came apart into 1-2 bp
    pieces that were each excused, and the mixture passed (lost 66-74% of the time at 48-50% in
    a simulation)."""

    def test_a_4_bp_deletion_over_gatc_straddling_half(self):
        base = _plain(400)
        seq = base[:198] + "GATC" + base[202:]
        counts, dels = _counts(seq)
        for pos, share in zip(range(198, 202), (0.51, 0.49, 0.51, 0.49)):
            _delete(counts, dels, pos, seq[pos], share)
        sites = support.split_sites(seq, counts, dels, [0] * 400, [0] * 400)
        self.assertEqual(sorted((s.start, s.end) for s in sites),
                         [(198, 198), (199, 199), (200, 200), (201, 201)])

    def test_a_deletion_reaching_out_of_a_run_straddling_half(self):
        base = _plain(400)
        seq = base[:200] + "AAAA" + base[204:]
        counts, dels = _counts(seq)
        for pos, share in zip(range(198, 202), (0.52, 0.49, 0.52, 0.49)):
            _delete(counts, dels, pos, seq[pos], share)
        sites = support.split_sites(seq, counts, dels, [0] * 400, [0] * 400)
        self.assertEqual(min(s.start for s in sites), 198)
        self.assertEqual(max(s.end for s in sites), 201)

    def test_a_short_slip_still_stays_exempt(self):
        base = _plain(400)
        seq = base[:198] + "GATC" + base[202:]
        counts, dels = _counts(seq)
        for pos, share in zip((199, 200), (0.51, 0.49)):
            _delete(counts, dels, pos, seq[pos], share)
        self.assertEqual(support.split_sites(seq, counts, dels, [0] * 400, [0] * 400), [])


class TestADeletionAcrossTheOrigin(unittest.TestCase):
    """A deleted run across the origin has its pieces at the end and the start of the
    sequence, which were never joined, so each was judged on its own. With no recognised
    origin the frame starts beside an A/T run, so each piece of a 4 bp deletion there was
    excused as a run miscount, at 30%, 45% and 70% alike (1.0 re-scan E3)."""

    def setUp(self):
        base = _plain(400)
        self.seq = "AAAA" + base[4:]          # the frame starts at a run, as with no origin
        self.L = len(self.seq)

    def _sites(self, positions, share, seq=None):
        seq = seq or self.seq
        counts, dels = _counts(seq)
        for pos in positions:
            _delete(counts, dels, pos % self.L, seq[pos % self.L], share)
        return sorted((s.start, s.end) for s in
                      support.split_sites(seq, counts, dels, [0] * self.L, [0] * self.L))

    def test_a_4_bp_deletion_across_the_origin_is_reported(self):
        L = self.L
        for share in (0.30, 0.45, 0.70):
            self.assertEqual(self._sites(range(L - 2, L + 2), share),
                             [(0, 1), (L - 2, L - 1)], share)
            self.assertEqual(self._sites(range(L - 1, L + 3), share),
                             [(0, 2), (L - 1, L - 1)], share)
            self.assertEqual(self._sites(range(L - 3, L + 1), share),
                             [(0, 0), (L - 3, L - 1)], share)

    def test_pieces_that_straddle_half_are_still_one_run(self):
        L = self.L
        counts, dels = _counts(self.seq)
        for pos, share in zip((L - 2, L - 1, 0, 1), (0.51, 0.49, 0.51, 0.49)):
            _delete(counts, dels, pos, self.seq[pos], share)
        sites = support.split_sites(self.seq, counts, dels, [0] * L, [0] * L)
        self.assertEqual(len(sites), 4)

    def test_a_short_slip_across_the_origin_stays_exempt(self):
        L = self.L
        self.assertEqual(self._sites((L - 1, 0), 0.45), [])        # 2 bp beside the run
        seq = "AA" + self.seq[4:] + "AA"                            # a run across the origin
        self.assertEqual(self._sites((L - 2, L - 1, 0), 0.45, seq), [])   # inside it

    def test_a_slip_at_one_end_is_not_joined_to_one_elsewhere(self):
        # 2 bp beside the start's run at the end, and 2 bp beside a run in the middle
        L = self.L
        seq = self.seq[:200] + "TTTT" + self.seq[204:]
        self.assertEqual(self._sites((L - 2, L - 1, 198, 199), 0.45, seq), [])
        self.assertEqual(self._sites((0, 1, 198, 199), 0.45, seq), [])

    def test_a_deletion_of_the_whole_sequence_is_one_run(self):
        sites = self._sites(range(self.L), 0.45)
        self.assertEqual(sites, [(0, self.L - 1)])


class TestBeyondWhatTheContextExplains(unittest.TestCase):
    """A methylation site or a run is excused because reads go wrong there, but never in more
    than about 70% of them (68% at most over 715 correct benchmark sequences). Above 80% it is
    the sequence that is wrong: most reads disagree, and that is reported."""

    def setUp(self):
        base = _plain(400)
        self.gatc = base[:198] + "GATC" + base[202:]
        self.run = base[:200] + "AAAA" + base[204:]
        self.none = [0] * 400

    def _sites(self, seq, counts, dels, ins=None):
        return support.split_sites(seq, counts, dels, ins or self.none, self.none)

    def test_a_substitution_at_gatc(self):
        counts, dels = _counts(self.gatc)
        _substitute(counts, 200, "T", "C", 0.7)
        self.assertEqual(self._sites(self.gatc, counts, dels), [])
        _substitute(counts, 200, "T", "C", 0.2)                   # 90%
        (site,) = self._sites(self.gatc, counts, dels)
        self.assertTrue(site.most_reads_disagree())

    def test_a_one_base_slip_at_a_run(self):
        counts, dels = _counts(self.run)
        _delete(counts, dels, 201, "A", 0.65)
        self.assertEqual(self._sites(self.run, counts, dels), [])
        _delete(counts, dels, 201, "A", 0.2)                      # 85%
        (site,) = self._sites(self.run, counts, dels)
        self.assertTrue(site.most_reads_disagree())

    def test_an_insertion_at_a_run(self):
        counts, dels = _counts(self.run)
        ins = [0] * 400
        ins[203] = 70
        self.assertEqual(self._sites(self.run, counts, dels, ins), [])
        ins[203] = 85
        (site,) = self._sites(self.run, counts, dels, ins)
        self.assertEqual(site.alt, "+")

    def test_three_bases_missing_from_a_long_run(self):
        base = _plain(400)
        seq = base[:200] + "C" * 9 + base[209:]
        counts, dels = _counts(seq)
        for pos in (201, 202, 203):
            _delete(counts, dels, pos, "C", 0.28)
        self.assertEqual(self._sites(seq, counts, dels), [])
        for pos in (201, 202, 203):
            _delete(counts, dels, pos, "C", 0.6)                   # 88%
        (site,) = self._sites(seq, counts, dels)
        self.assertTrue(site.most_reads_disagree())


class TestBeyondVotesOnEveryInsertion(unittest.TestCase):
    def test_most_reads_with_extra_bases_at_a_run_count_any_insertion_per_strand(self):
        # 85% of the reads have extra bases after AAAA; the large ones are all forward, so a
        # vote on large insertions alone would drop it, but no run explains 85%
        base = _plain(400)
        seq = base[:200] + "AAAA" + base[204:]
        none = [0] * 400

        def strand(any_ins, big_ins):
            counts, dels = _counts(seq, 50)
            ins, big = list(none), list(none)
            ins[203], big[203] = any_ins, big_ins
            return counts, dels, ins, big

        f, r = strand(45, 25), strand(40, 0)
        tot = [[x + y for x, y in zip(a, b)] for a, b in zip(f[0], r[0])]
        dels = [x + y for x, y in zip(f[1], r[1])]
        ins = [x + y for x, y in zip(f[2], r[2])]
        big = [x + y for x, y in zip(f[3], r[3])]
        (site,) = support.split_sites(seq, tot, dels, ins, big, strands=(f, r))
        self.assertTrue(site.most_reads_disagree())
