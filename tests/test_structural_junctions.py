"""Large deletions and a second, shorter plasmid sharing the backbone: reads that jump a stretch.

A read of a molecule that lacks a stretch of the delivered plasmid either aligns across it in
one piece, with one large deletion, or in two pieces either side of it. The structural check
missed both. A one-piece read's deletion counted against its identity (3,500 matching bases
over 6,000 aligned is 58%), so the 80% identity gate dropped the read; a two-piece read was
judged on its longest piece only. In the limits-of-detection mixtures a 2.7 kb plasmid sharing
74% of a 5.9 kb one passed at 50% when the 5.9 kb one was delivered: its reads looked like
fragments.

Identity is now measured without the large gaps, and a read's pieces on the same strand are
chained: the stretch between two pieces is a deletion signature like a CIGAR one. A structural
event FAILs when the data are clear, 20% or more of the reads that span it, 10 reads or more
and both strands; below that it stays a WARN.

Run:  python -m unittest tests.test_structural_junctions -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from tests._support import requires_mappy
from validation_engine.steps.structural import StructuralParams, classify_structural

P = StructuralParams()


def _sigs(n: int, strands: str):
    return [("DEL", 2000, 2500, strands[i % len(strands)]) for i in range(n)]


class TestConfidence(unittest.TestCase):
    def test_a_clear_event_on_both_strands_is_confident(self):
        res = classify_structural(_sigs(30, "+-"), n_reads=100, p=P)
        self.assertTrue(res.top.confident)

    def test_one_strand_only_is_not(self):
        res = classify_structural(_sigs(30, "+"), n_reads=100, p=P)
        self.assertEqual(res.verdict, "structural_variant")
        self.assertFalse(res.top.confident)

    def test_a_minor_strand_below_a_fifth_of_the_reads_is_one_strand(self):
        res = classify_structural(_sigs(30, "+" * 9 + "-"), n_reads=100, p=P)
        self.assertFalse(res.top.confident)
        res = classify_structural(_sigs(30, "++++-"), n_reads=100, p=P)
        self.assertTrue(res.top.confident)

    def test_near_the_line_is_not(self):
        res = classify_structural(_sigs(17, "+-"), n_reads=100, p=P)         # 17%
        self.assertEqual(res.verdict, "structural_variant")
        self.assertFalse(res.top.confident)
        res = classify_structural(_sigs(20, "+-"), n_reads=100, p=P)         # 20%
        self.assertTrue(res.top.confident)

    def test_too_few_reads_is_not(self):
        res = classify_structural(_sigs(9, "+-"), n_reads=20, p=P)           # 45%, 9 reads
        self.assertFalse(res.top.confident)
        res = classify_structural(_sigs(10, "+-"), n_reads=20, p=P)
        self.assertTrue(res.top.confident)

    def test_without_strands_it_cannot_be(self):
        res = classify_structural([s[:3] for s in _sigs(30, "+-")], n_reads=100, p=P)
        self.assertFalse(res.top.confident)

    def test_a_confident_event_comes_before_a_larger_unconfident_one(self):
        # a 30% one-strand artefact and a 25% event on both strands
        sigs = _sigs(30, "+") + [("INS", 4000, 1000, "+-"[i % 2]) for i in range(25)]
        res = classify_structural(sigs, n_reads=100, p=P)
        self.assertEqual([(e.kind, e.fraction, e.confident) for e in res.events],
                         [("INS", 0.25, True), ("DEL", 0.3, False)])


class TestQc(unittest.TestCase):
    def _rec(self, confident: bool, label: str = "del ~2500 bp near 2000 bp (~30% of reads)"):
        from validation_engine.qc import QCRecord, QCThresholds, evaluate
        rec = QCRecord(barcode="bc", assembled=True, length=5000, circular=True,
                       structural=True, structural_confident=confident,
                       structural_label=label)
        evaluate(rec, QCThresholds())
        return rec

    def test_a_confident_event_fails(self):
        rec = self._rec(True)
        self.assertEqual(rec.verdict, "FAIL")
        self.assertTrue(any("del ~2500 bp near 2000 bp" in r and "both strands" in r
                            for r in rec.reasons), rec.reasons)

    def test_otherwise_it_warns(self):
        rec = self._rec(False)
        self.assertEqual(rec.verdict, "WARN")

    def test_the_summary_carries_it_to_qc(self):
        from validation_engine import qc
        d = Path(tempfile.mkdtemp())
        (d / "15_structural").mkdir()
        (d / "09_polish").mkdir()
        (d / "09_polish" / "polish_summary.tsv").write_text("barcode\tstatus\nbc\tok\n")
        (d / "15_structural" / "structural_summary.tsv").write_text(
            "barcode\tverdict\tn_events\ttop_kind\ttop_pos\ttop_len\ttop_fraction\tstatus\t"
            "seam_reads\tmean_depth\tcircular\tseam_at\tfull_span_reads\ttop_confident\n"
            "bc\tstructural_variant\t1\tDEL\t2000\t2500\t0.3\tok\t50\t100\tyes\t1\t20\tyes\n")
        recs = {r.barcode: r for r in qc.run(d)}
        self.assertTrue(recs["bc"].structural_confident)

    def _qc_from(self, res):
        from validation_engine import qc
        from validation_engine.steps.structural import write_summary
        d = Path(tempfile.mkdtemp())
        (d / "15_structural").mkdir()
        (d / "09_polish").mkdir()
        (d / "09_polish" / "polish_summary.tsv").write_text("barcode\tstatus\nbc\tok\n")
        res.barcode = "bc"
        write_summary(d / "15_structural" / "structural_summary.tsv", [res])
        return {r.barcode: r for r in qc.run(d)}["bc"]

    def test_any_confident_event_fails_and_is_named(self):
        # a 30% one-strand artefact hid a 25% event on both strands: a WARN, not a FAIL
        sigs = _sigs(30, "+") + [("INS", 4000, 1000, "+-"[i % 2]) for i in range(25)]
        sv = self._qc_from(classify_structural(sigs, n_reads=100, p=P))
        rec = self._rec(sv.structural_confident, sv.structural_label)   # an assembled sample
        self.assertEqual(rec.verdict, "FAIL")
        self.assertTrue(any("ins ~1000 bp near 4000 bp (~25% of the reads that span it)" in r
                            and "both strands" in r for r in rec.reasons), rec.reasons)

    def test_the_summary_says_whether_any_event_is_confident(self):
        from validation_engine.steps.structural import write_summary
        d = Path(tempfile.mkdtemp())
        res = classify_structural(_sigs(30, "+"), n_reads=100, p=P)
        res.barcode = "bc"
        write_summary(d / "s.tsv", [res])
        header, row = (d / "s.tsv").read_text().splitlines()
        self.assertEqual(dict(zip(header.split("\t"), row.split("\t")))["any_confident"], "no")
        self.assertFalse(self._qc_from(res).structural_confident)

    def test_an_older_summary_without_the_column_is_read_by_its_top_event(self):
        from validation_engine import qc
        d = Path(tempfile.mkdtemp())
        (d / "15_structural").mkdir()
        (d / "09_polish").mkdir()
        (d / "09_polish" / "polish_summary.tsv").write_text("barcode\tstatus\nbc\tok\n")
        (d / "15_structural" / "structural_summary.tsv").write_text(
            "barcode\tverdict\tn_events\ttop_kind\ttop_pos\ttop_len\ttop_fraction\tstatus\t"
            "seam_reads\tmean_depth\tcircular\tseam_at\tfull_span_reads\ttop_confident\n"
            "bc\tstructural_variant\t1\tDEL\t2000\t2500\t0.3\tok\t50\t100\tyes\t1\t20\tno\n")
        rec = {r.barcode: r for r in qc.run(d)}["bc"]
        self.assertTrue(rec.structural)
        self.assertFalse(rec.structural_confident)

    def test_qc_reads_the_any_confident_column(self):
        from validation_engine import qc
        d = Path(tempfile.mkdtemp())
        (d / "15_structural").mkdir()
        (d / "09_polish").mkdir()
        (d / "09_polish" / "polish_summary.tsv").write_text("barcode\tstatus\nbc\tok\n")
        (d / "15_structural" / "structural_summary.tsv").write_text(
            "barcode\tverdict\tn_events\ttop_kind\ttop_pos\ttop_len\ttop_fraction\tstatus\t"
            "seam_reads\tmean_depth\tcircular\tseam_at\tfull_span_reads\ttop_confident\t"
            "any_confident\n"
            "bc\tstructural_variant\t2\tDEL\t2000\t2500\t0.3\tok\t50\t100\tyes\t1\t20\tno\tyes\n")
        self.assertTrue({r.barcode: r for r in qc.run(d)}["bc"].structural_confident)


class TestExactMatchRuns(unittest.TestCase):
    """Gaps a few matching bases apart are one event. A CIGAR M counts mismatches as matches, so
    where a read's own insert is aligned against the stretch it replaces, long M blocks full of
    mismatches split the run; the cs string's exact matches don't."""

    def test_cs_ops(self):
        from validation_engine.steps.structural import cs_ops
        self.assertEqual(cs_ops(":10*ag+tt-ccc:5"), [(10, 0), (1, 0), (2, 1), (3, 2), (5, 0)])

    def test_gaps_between_mismatch_filled_blocks_are_one_event(self):
        from validation_engine.steps.structural import _read_signatures
        # 400 missing bases in 8 gaps of 50, between short exact matches and mismatches (as
        # cs_ops gives them): one 400 bp deletion
        ops = [(500, 0)]
        for _ in range(8):
            ops += [(50, 2), (3, 0), (1, 0), (2, 0), (1, 0), (1, 0)]
        ops += [(500, 0)]
        self.assertEqual(_read_signatures(ops, 0, 5000, 50), [("DEL", 500, 400)])

    def test_a_long_exact_match_still_separates(self):
        from validation_engine.steps.structural import _read_signatures
        ops = [(500, 0), (60, 2), (30, 0), (60, 2), (500, 0)]
        self.assertEqual(_read_signatures(ops, 0, 5000, 50), [("DEL", 500, 60), ("DEL", 590, 60)])


class _Hit:
    """A stand-in for a mappy hit: one exact-match block, no gaps."""

    def __init__(self, strand, q_st, q_en, r_st, r_en, mapq=60):
        self.strand, self.q_st, self.q_en, self.r_st, self.r_en = strand, q_st, q_en, r_st, r_en
        self.mapq = mapq
        self.mlen = self.blen = q_en - q_st
        self.cigar = [(q_en - q_st, 0)]


class TestChainingPieces(unittest.TestCase):
    L = 6000

    def _pick(self, hits, qlen):
        from validation_engine.steps.structural import _pick
        return _pick(hits, qlen, P, self.L)

    def test_two_pieces_either_side_of_a_stretch_are_a_deletion(self):
        best, chain, sigs, span = self._pick([_Hit(1, 0, 1500, 500, 2000),
                                              _Hit(1, 1500, 3500, 4500, 6500)], 3500)
        self.assertEqual(sigs, [("DEL", 2000, 2500)])
        self.assertEqual(span, (500, 6500))

    def test_a_reverse_read_orders_its_pieces_along_the_reference(self):
        # reverse hits: the read's end aligns to the reference start
        best, chain, sigs, span = self._pick([_Hit(-1, 2000, 3500, 500, 2000),
                                              _Hit(-1, 0, 2000, 4500, 6500)], 3500)
        self.assertEqual(sigs, [("DEL", 2000, 2500)])

    def test_read_bases_filling_the_stretch_are_no_deletion(self):
        # the read has 2,500 bases of its own between the pieces: a replacement, not a loss
        best, chain, sigs, span = self._pick([_Hit(1, 0, 1500, 500, 2000),
                                              _Hit(1, 4000, 6000, 4500, 6500)], 6000)
        self.assertEqual(sigs, [])

    def test_read_bases_partly_filling_the_stretch_leave_the_net_loss(self):
        # 700 bases of the read's own in place of 2,500: 1,800 lost, as a one-piece read's
        # gaps are sized, so both kinds of read land in one cluster
        best, chain, sigs, span = self._pick([_Hit(1, 0, 1500, 500, 2000),
                                              _Hit(1, 2200, 4200, 4500, 6500)], 4200)
        self.assertEqual(sigs, [("DEL", 2000, 1800)])

    def test_read_bases_between_adjoining_pieces_are_an_insertion(self):
        # an IS element: the read has 1,000 bases of its own between pieces that meet
        best, chain, sigs, span = self._pick([_Hit(1, 0, 2000, 1000, 3000),
                                              _Hit(1, 3000, 5000, 3000, 5000)], 5000)
        self.assertEqual(sigs, [("INS", 3000, 1000)])
        self.assertEqual(span, (1000, 5000))

    def test_an_insertion_between_pieces_that_overlap_or_part_a_little(self):
        # the second piece starts 10 bases back (those 10 read twice), or 30 bases on
        for r_st, size in ((2990, 1010), (3030, 970)):
            best, chain, sigs, span = self._pick([_Hit(1, 0, 2000, 1000, 3000),
                                                  _Hit(1, 3000, 5000, r_st, r_st + 2000)], 5000)
            self.assertEqual(sigs, [("INS", 3000, size)])

    def test_an_insertion_at_the_origin(self):
        best, chain, sigs, span = self._pick([_Hit(1, 0, 2000, 4000, 6000),
                                              _Hit(1, 2800, 4800, 0, 2000)], 4800)
        self.assertEqual(sigs, [("INS", 0, 800)])

    def test_a_dimer_read_counts_its_insertion_once(self):
        # twice round a molecule with 800 bases inserted at 800, split at each copy, the second
        # copy placed 60 bp off by the read's errors
        hits = [_Hit(1, 0, 5500, 1300, 6800), _Hit(1, 6300, 11500, 6800, 12000),
                _Hit(1, 11500, 12360, 0, 860), _Hit(1, 13160, 13860, 860, 1560)]
        best, chain, sigs, span = self._pick(hits, 13860)
        self.assertEqual(len(chain), 4)
        self.assertEqual(sigs, [("INS", 800, 800)])

    def test_a_few_read_bases_between_pieces_are_no_insertion(self):
        best, chain, sigs, span = self._pick([_Hit(1, 0, 2000, 1000, 3000),
                                              _Hit(1, 2030, 4030, 3000, 5000)], 4030)
        self.assertEqual(sigs, [])

    def test_a_one_piece_read_with_a_large_insertion_is_kept(self):
        h = _Hit(1, 0, 5000, 1000, 5000)
        h.mlen, h.blen, h.cigar = 4000, 5000, [(2000, 0), (1000, 1), (2000, 0)]
        best, chain, sigs, span = self._pick([h], 5000)
        self.assertEqual(sigs, [("INS", 3000, 1000)])

    def test_the_copy_on_the_doubled_reference_is_not_a_piece(self):
        best, chain, sigs, span = self._pick([_Hit(1, 0, 3000, 500, 3500),
                                              _Hit(1, 0, 3000, 6500, 9500, mapq=0)], 3000)
        self.assertEqual((len(chain), sigs), (1, []))

    def test_a_step_back_is_no_deletion(self):
        # the second piece starts 10 bases before the first ends (a repeat at the join)
        best, chain, sigs, span = self._pick([_Hit(1, 0, 1500, 500, 2000),
                                              _Hit(1, 1500, 3500, 1990, 3990)], 3500)
        self.assertEqual(sigs, [])
        self.assertEqual(span, (500, 3990))                  # not a whole turn

    def test_pieces_on_the_other_strand_are_not_chained(self):
        best, chain, sigs, span = self._pick([_Hit(1, 0, 2000, 500, 2500),
                                              _Hit(-1, 2000, 3500, 4500, 6000)], 3500)
        self.assertEqual(len(chain), 1)

    def test_a_short_piece_is_not_placed(self):
        best, chain, sigs, span = self._pick([_Hit(1, 0, 3400, 500, 3900),
                                              _Hit(1, 3420, 3500, 5000, 5080)], 3500)
        self.assertEqual(len(chain), 1)

    def test_the_chain_must_cover_enough_of_the_read(self):
        self.assertIsNone(self._pick([_Hit(1, 0, 1000, 500, 1500)], 3500))          # 29%
        self.assertIsNotNone(self._pick([_Hit(1, 0, 1000, 500, 1500),
                                         _Hit(1, 1000, 1600, 3000, 3600)], 3500))  # 46%

    def test_a_gap_inside_the_second_piece_counts_too(self):
        second = _Hit(1, 2000, 3700, 4500, 6500)                  # the shorter piece
        second.cigar = [(700, 0), (300, 2), (1000, 0)]
        best, chain, sigs, span = self._pick([_Hit(1, 0, 2000, 0, 2000), second], 3700)
        self.assertEqual(sorted(sigs), [("DEL", 2000, 2500), ("DEL", 5200, 300)])

    def test_a_dimer_read_counts_its_event_once(self):
        # A read twice round a molecule lacking 500 bp at 800, starting at 1300: one piece
        # runs to the end of the doubled reference (over the deletion's second copy, at 6800),
        # the rest of the read aligns from its start (over the first copy, which the read's
        # errors place 70 bp off, too far to be taken for the same event).
        a = _Hit(1, 0, 10200, 1300, 12000)
        a.cigar = [(5500, 0), (500, 2), (4700, 0)]
        b = _Hit(1, 10200, 11300, 0, 1600)
        b.cigar = [(870, 0), (430, 2), (300, 0)]
        best, chain, sigs, span = self._pick([a, b], 11300)
        self.assertEqual(len(chain), 2)
        self.assertEqual(sigs, [("DEL", 800, 500)])
        self.assertGreaterEqual(span[1] - span[0], 2 * self.L)   # twice round: spans everything

    def test_a_dimer_read_in_pieces_counts_its_event_once(self):
        # the same read, split at each copy of the deletion
        hits = [_Hit(1, 0, 5500, 1300, 6800), _Hit(1, 5500, 10200, 7300, 12000),
                _Hit(1, 10200, 11060, 0, 860), _Hit(1, 11060, 11760, 1300, 2000)]
        best, chain, sigs, span = self._pick(hits, 11760)
        self.assertEqual(len(chain), 4)
        self.assertEqual(sigs, [("DEL", 800, 500)])

    def test_a_piece_is_walked_only_as_far_as_the_turn_left(self):
        # the first piece uses 5,500 of the turn, so the second is walked for 500 bases only,
        # not over the deletion's second copy (placed 70 bp off by the read's errors)
        a = _Hit(1, 0, 5000, 500, 6000)
        a.cigar = [(300, 0), (500, 2), (4700, 0)]
        b = _Hit(1, 5000, 7570, 6000, 9000)
        b.cigar = [(870, 0), (430, 2), (1700, 0)]
        best, chain, sigs, span = self._pick([a, b], 7570)
        self.assertEqual(sigs, [("DEL", 800, 500)])

    def test_a_read_repeating_an_event_votes_once(self):
        from validation_engine.steps.structural import _distinct
        sigs = [("DEL", 799, 502), ("DEL", 820, 480), ("DEL", 3000, 500), ("INS", 800, 500),
                ("DEL", 805, 1500), ("DEL", 5990, 400), ("DEL", 10, 400)]   # the last two: 0
        self.assertEqual(_distinct(sigs, P, self.L),
                         [("DEL", 799, 502), ("DEL", 3000, 500), ("INS", 800, 500),
                          ("DEL", 805, 1500), ("DEL", 5990, 400)])

    def test_identity_leaves_out_the_large_gaps(self):
        from validation_engine.steps.structural import _identity
        h = _Hit(1, 0, 3500, 0, 6000)
        h.mlen, h.blen, h.cigar = 3400, 6000, [(2000, 0), (2500, 2), (1500, 0)]
        self.assertAlmostEqual(_identity(h, 50), 3400 / 3500)


def _noisy(rng, s: str, e: float = 0.06) -> str:
    out = []
    for b in s:
        x = rng.random()
        if x < e / 3:
            continue
        if x < 2 * e / 3:
            out.append(rng.choice("ACGT"))
        elif x < e:
            out.append(rng.choice("ACGT"))
            continue
        out.append(b)
    return "".join(out)


def _revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


@requires_mappy
class TestReadsThatJumpAStretch(unittest.TestCase):
    """Noisy whole reads (6% errors), rotated, half of them reverse complemented."""

    def _run(self, other, share: float, *, both_strands: bool = True, seed: int = 4, n: int = 120):
        from validation_engine.steps.structural import analyze_barcode
        rng = random.Random(seed)
        fixed = random.Random(99)
        plasmid = "".join(fixed.choice("ACGT") for _ in range(6000))
        d = Path(tempfile.mkdtemp())
        (d / "bc.fasta").write_text(f">bc\n{plasmid}\n")
        with open(d / "bc.fastq", "w") as fh:
            for i in range(n):
                src = other(plasmid) if other and i < share * n else plasmid
                k = rng.randrange(len(src))
                read = src[k:] + src[:k]
                if i % 2 and (both_strands or src is plasmid):
                    read = _revcomp(read)
                read = _noisy(rng, read)
                fh.write(f"@r{i}\n{read}\n+\n{'I' * len(read)}\n")
        return analyze_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "out")

    def test_a_2500_bp_deletion_in_30_percent_is_found(self):
        res = self._run(lambda p: p[:2000] + p[4500:], 0.3)
        self.assertEqual(res.verdict, "structural_variant")
        self.assertEqual(res.top.kind, "DEL")
        self.assertAlmostEqual(res.top.pos, 2000, delta=60)
        self.assertAlmostEqual(res.top.length, 2500, delta=150)
        self.assertAlmostEqual(res.top.fraction, 0.3, delta=0.08)
        self.assertTrue(res.top.confident)

    def test_a_4000_bp_deletion_the_aligner_splits_is_found(self):
        res = self._run(lambda p: p[:1000] + p[5000:], 0.3)
        self.assertEqual(res.verdict, "structural_variant")
        self.assertAlmostEqual(res.top.pos, 1000, delta=60)
        self.assertAlmostEqual(res.top.length, 4000, delta=200)
        self.assertTrue(res.top.confident)

    def test_a_shorter_plasmid_sharing_the_backbone_is_found(self):
        other = random.Random(7)
        insert = "".join(other.choice("ACGT") for _ in range(700))
        res = self._run(lambda p: p[:2000] + insert + p[4500:], 0.4)
        self.assertEqual(res.verdict, "structural_variant")
        self.assertAlmostEqual(res.top.pos, 2000, delta=60)
        self.assertTrue(res.top.confident)

    def test_on_one_strand_only_it_is_reported_but_not_confident(self):
        res = self._run(lambda p: p[:2000] + p[4500:], 0.3, both_strands=False)
        self.assertEqual(res.verdict, "structural_variant")
        self.assertFalse(res.top.confident)

    def test_a_clean_plasmid_has_no_event(self):
        for seed in (1, 2, 3):
            self.assertEqual(self._run(None, 0.0, seed=seed).verdict, "clean")


def _mixture(other, share: float, *, whole: int = 120, partial: int = 120, dimers: int = 0,
             seed: int = 4, p: StructuralParams | None = None):
    """Noisy reads (6% errors) of a 6 kb plasmid where *share* of the molecules are
    ``other(plasmid)``: whole reads, partial reads (800 bp to all but 200 bp of the molecule)
    and reads twice round, each from a rotated molecule on either strand, in a shuffled order.
    Exactly *share* of each kind come from *other*."""
    from validation_engine.steps.structural import analyze_barcode
    rng = random.Random(seed)
    fixed = random.Random(99)
    plasmid = "".join(fixed.choice("ACGT") for _ in range(6000))
    reads = []
    for kind, n in (("whole", whole), ("partial", partial), ("dimer", dimers)):
        for i in range(n):
            src = other(plasmid) if i < round(share * n) else plasmid
            k = rng.randrange(len(src))
            read = src[k:] + src[:k]
            if kind == "dimer":
                read += read
            elif kind == "partial":
                read = read[:rng.randint(800, len(src) - 200)]
            if rng.random() < 0.5:
                read = _revcomp(read)
            reads.append(_noisy(rng, read))
    rng.shuffle(reads)
    d = Path(tempfile.mkdtemp())
    (d / "bc.fasta").write_text(f">bc\n{plasmid}\n")
    with open(d / "bc.fastq", "w") as fh:
        for i, read in enumerate(reads):
            fh.write(f"@r{i}\n{read}\n+\n{'I' * len(read)}\n")
    return analyze_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "out", p)


# report events down to 5%, to see the share measured for one in 10% of the molecules
P_LOW = StructuralParams(min_fraction=0.05)


@requires_mappy
class TestSubpopulationShare(unittest.TestCase):
    """A deletion's share is of the reads across either of its ends, and a read twice round the
    circle counts once. A 3.2 kb deletion in 10% of the molecules read as 26% and FAILed, and
    150 reads twice round with a 500 bp deletion in 15% read as 22%."""

    def _share(self, other, share, **kw):
        res = _mixture(other, share, p=P_LOW, **kw)
        self.assertEqual(res.verdict, "structural_variant", (share, kw))
        self.assertEqual(res.n_events, 1, res.events)
        return res.top

    def test_a_3200_bp_deletion(self):
        for share in (0.1, 0.3):
            ev = self._share(lambda p: p[:1500] + p[4700:], share)
            self.assertEqual((ev.kind, round(ev.length, -2)), ("DEL", 3200))
            self.assertAlmostEqual(ev.fraction, share, delta=0.05)

    def test_a_500_bp_deletion(self):
        for share in (0.2, 0.3):
            ev = self._share(lambda p: p[:2000] + p[2500:], share)
            self.assertEqual((ev.kind, round(ev.length, -2)), ("DEL", 500))
            self.assertAlmostEqual(ev.fraction, share, delta=0.05)

    def test_with_reads_twice_round(self):
        ev = self._share(lambda p: p[:2000] + p[2500:], 0.3, whole=60, partial=60, dimers=60)
        self.assertAlmostEqual(ev.fraction, 0.3, delta=0.05)
        ev = self._share(lambda p: p[:800] + p[1300:], 0.15, whole=0, partial=0, dimers=150)
        self.assertAlmostEqual(ev.fraction, 0.15, delta=0.03)      # was 18%
        self.assertFalse(ev.confident)

    def test_a_3200_bp_deletion_in_10_percent_is_not_called(self):
        res = _mixture(lambda p: p[:1500] + p[4700:], 0.1)
        self.assertEqual(res.verdict, "clean", res.events)


def _insert(n: int) -> str:
    rng = random.Random(n)
    return "".join(rng.choice("ACGT") for _ in range(n))


@requires_mappy
class TestInsertions(unittest.TestCase):
    """A subpopulation carrying an insertion of a kilobase or more (an IS element: IS1 is 768 bp,
    IS2 and IS5 about 1.3 kb, a transposon several kb) PASSed: the aligner splits such a read
    either side of the inserted bases, and read bases between two pieces that meet were never an
    event. A 1 kb insertion in 30% of the molecules read as 17%, a 3 kb one as 12%."""

    def test_insertions_of_1_to_3_kb(self):
        for size in (1000, 1300, 3000):
            for share in (0.2, 0.3):
                res = _mixture(lambda p: p[:3000] + _insert(size) + p[3000:], share, p=P_LOW)
                self.assertEqual(res.n_events, 1, (size, share, res.events))
                ev = res.top
                self.assertEqual(ev.kind, "INS")
                self.assertAlmostEqual(ev.pos, 3000, delta=50)
                self.assertAlmostEqual(ev.length, size, delta=0.1 * size)
                # 3-5 points under for 1-1.3 kb: a read needs more than SPAN_FLANK of the
                # plasmid either side of the inserted bases to be split around them
                self.assertAlmostEqual(ev.fraction, share, delta=0.06, msg=(size, share))

    def test_a_1300_bp_insertion_in_30_percent_fails(self):
        res = _mixture(lambda p: p[:3000] + _insert(1300) + p[3000:], 0.3)
        self.assertEqual(res.verdict, "structural_variant")
        self.assertTrue(res.top.confident)

    def test_clean_plasmids_have_no_event(self):
        for seed in (1, 2, 3):
            res = _mixture(None, 0.0, seed=seed, p=P_LOW)
            self.assertEqual(res.verdict, "clean", res.events)
        res = _mixture(None, 0.0, whole=60, partial=60, dimers=60, p=P_LOW)
        self.assertEqual(res.verdict, "clean", res.events)


if __name__ == "__main__":
    unittest.main(verbosity=2)


class TestReportRow(unittest.TestCase):
    """The report's checklist row matches the verdict: red when the event is clear."""

    def _row(self, confident: str):
        from plasvalidate.report import generate_report as gr
        from tests.test_qc_reasons import _assembled_run, _write
        d = _assembled_run()
        _write(d / "15_structural" / "structural_summary.tsv",
               "barcode\tverdict\tn_events\ttop_kind\ttop_pos\ttop_len\ttop_fraction\tstatus\t"
               "seam_reads\tmean_depth\tcircular\tseam_at\tfull_span_reads\ttop_confident\n"
               f"barcode01\tstructural_variant\t1\tDEL\t2000\t2500\t0.3\tok\t50\t100\tyes\t1\t20"
               f"\t{confident}\n")
        data = gr.extract(d, "barcode01")
        return next(i for i in data["checks"]["items"] if i[0] == "No structural variants")

    def test_a_clear_event_is_red_and_says_both_strands(self):
        row = self._row("yes")
        self.assertEqual(row[2], "fail")
        self.assertIn("both strands", row[1])

    def test_otherwise_amber(self):
        row = self._row("no")
        self.assertEqual(row[2], "warn")
        self.assertNotIn("both strands", row[1])

    def test_too_few_reads_to_check_is_amber(self):
        from plasvalidate.report import generate_report as gr
        from tests.test_qc_reasons import _SV_HDR, _assembled_run, _write
        d = _assembled_run()
        _write(d / "15_structural" / "structural_summary.tsv",
               _SV_HDR + "barcode01\tundetermined\t0\t\t\t\t\tlow_depth\t1\t2.4\t\t1\t0\t\t\n")
        data = gr.extract(d, "barcode01")
        row = next(i for i in data["checks"]["items"] if i[0] == "No structural variants")
        self.assertEqual(row[2], "warn")
        self.assertEqual(row[1], "could not check: only 2x of reads aligned to the sequence")
