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


class TestQc(unittest.TestCase):
    def _rec(self, confident: bool):
        from validation_engine.qc import QCRecord, QCThresholds, evaluate
        rec = QCRecord(barcode="bc", assembled=True, length=5000, circular=True,
                       structural=True, structural_confident=confident,
                       structural_label="del ~2500 bp near 2000 bp (~30% of reads)")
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

    def test_the_copy_on_the_doubled_reference_is_not_a_piece(self):
        best, chain, sigs, span = self._pick([_Hit(1, 0, 3000, 500, 3500),
                                              _Hit(1, 0, 3000, 6500, 9500, mapq=0)], 3000)
        self.assertEqual((len(chain), sigs), (1, []))

    def test_a_step_back_is_no_deletion(self):
        # the second piece starts 10 bases before the first ends (a repeat at the join)
        best, chain, sigs, span = self._pick([_Hit(1, 0, 1500, 500, 2000),
                                              _Hit(1, 1500, 3500, 1990, 3990)], 3500)
        self.assertEqual(sigs, [])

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
