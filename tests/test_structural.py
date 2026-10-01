"""Feature 10 - structural-variant verdict.

Tool-free: exercises the pure classifier classify_structural() and the CIGAR-signature
extractor (no mappy). Confirms a seeded large deletion carried by a read subpopulation is
called with an approximate breakpoint + fraction, that scattered noise is NOT called, and
that the QC WARN wiring surfaces it.

Run:  python -m unittest tests.test_structural -v
"""

from __future__ import annotations

import unittest
from pathlib import Path

from tests._support import requires_mappy
from validation_engine.steps.structural import (
    StructuralParams, classify_structural, _read_signatures,
)


P = StructuralParams()


class TestClassify(unittest.TestCase):
    def test_seeded_deletion_is_called_with_breakpoint_and_fraction(self):
        # 25 of 100 reads carry a ~1200 bp deletion near position 3400.
        sigs = [("DEL", 3400 + (i % 20), 1200 + (i % 30)) for i in range(25)]
        res = classify_structural(sigs, n_reads=100, p=P)
        self.assertEqual(res.verdict, "structural_variant")
        self.assertEqual(res.n_events, 1)
        ev = res.top
        self.assertEqual(ev.kind, "DEL")
        self.assertAlmostEqual(ev.pos, 3410, delta=40)         # approximate breakpoint
        self.assertAlmostEqual(ev.length, 1215, delta=40)      # approximate size
        self.assertAlmostEqual(ev.fraction, 0.25, delta=0.02)  # supporting fraction
        self.assertEqual(ev.support, 25)

    def test_scattered_noise_is_not_called(self):
        # a few one-off large indels at unrelated positions -> no cluster clears min_support.
        sigs = [("DEL", 100, 800), ("INS", 5000, 700), ("DEL", 9000, 1500)]
        res = classify_structural(sigs, n_reads=100, p=P)
        self.assertEqual(res.verdict, "clean")
        self.assertEqual(res.n_events, 0)

    def test_below_fraction_threshold_not_called(self):
        # 4 reads out of 100 = 4% < 15% default, even though clustered.
        sigs = [("DEL", 3400, 1200) for _ in range(4)]
        res = classify_structural(sigs, n_reads=100, p=P)
        self.assertEqual(res.verdict, "clean")

    def test_short_indels_ignored(self):
        sigs = [("DEL", 3400, 10) for _ in range(50)]          # 10 bp < min_sv_len 50
        res = classify_structural(sigs, n_reads=100, p=P)
        self.assertEqual(res.verdict, "clean")

    def test_too_few_reads_is_undetermined(self):
        # Below min_depth we cannot judge: 'undetermined', not a clean bill of health.
        res = classify_structural([("DEL", 3400, 1200)] * 3, n_reads=3, p=P)  # < min_depth
        self.assertEqual(res.verdict, "undetermined")
        self.assertEqual(res.status, "low_depth")

    def test_zero_reads_left_to_no_reads_path(self):
        res = classify_structural([], n_reads=0, p=P)
        self.assertNotEqual(res.verdict, "structural_variant")   # never a false SV flag


class TestSignatureExtraction(unittest.TestCase):
    def test_reads_large_del_and_ins_only(self):
        # CIGAR ops: (length, op) with op 0=M,1=I,2=D. L=10000.
        cigar = [(1000, 0), (1200, 2), (500, 0), (10, 1), (300, 0), (80, 1)]
        sigs = _read_signatures(cigar, r_start=2000, L=10000, min_sv_len=50)
        kinds = sorted((k, ) for k, _, _ in sigs)
        # the 1200 D and the 80 I qualify; the 10 I is below threshold
        self.assertEqual([k for k, in kinds], ["DEL", "INS"])
        deln = next(s for s in sigs if s[0] == "DEL")
        self.assertEqual(deln[1], 3000)                        # r advanced 1000 M from 2000
        self.assertEqual(deln[2], 1200)

    def test_dimer_read_counts_each_event_once(self):
        # A tandem-dimer read (span ~2L) whose CIGAR repeats a 900 bp DEL in each copy.
        # With span_cap=L only the FIRST copy's DEL is recorded (no double-count).
        L = 5000
        one = [(2000, 0), (900, 2), (2100, 0)]      # M, DEL, M spanning ~L of reference
        dimer = one + one                            # second copy repeats the DEL
        capped = _read_signatures(dimer, r_start=0, L=L, min_sv_len=50, span_cap=L)
        uncapped = _read_signatures(dimer, r_start=0, L=L, min_sv_len=50)   # no cap
        self.assertEqual(len([s for s in capped if s[0] == "DEL"]), 1)      # one pass
        self.assertEqual(len([s for s in uncapped if s[0] == "DEL"]), 2)    # the bug: doubled


class TestFragmentedGaps(unittest.TestCase):
    """In noisy reads the aligner breaks a large deletion into several smaller gaps with a few
    matching bases between them ("bases 2,250-2,334 missing; 2,341-2,345; 2,351-2,369 and 9
    more"). Counted piece by piece the pieces never cluster, so a 500 bp deletion carried by
    30% of molecules was missed. Gaps separated by short matches now make one event, sized by
    how much shorter the read is than the reference across them."""

    def test_a_deletion_broken_into_pieces_is_one_event(self):
        cigar = [(1000, 0), (240, 2), (6, 0), (3, 1), (250, 2), (8, 0), (2, 2), (1000, 0)]
        sigs = _read_signatures(cigar, r_start=0, L=10000, min_sv_len=50)
        self.assertEqual(sigs, [("DEL", 1000, 489)])     # reference 506 consumed, read 17: 489

    def test_pieces_below_the_length_on_their_own_add_up(self):
        cigar = [(1000, 0), (40, 2), (5, 0), (40, 2), (1000, 0)]
        self.assertEqual(_read_signatures(cigar, r_start=0, L=10000, min_sv_len=50),
                         [("DEL", 1000, 80)])

    def test_gaps_far_apart_stay_separate(self):
        cigar = [(1000, 0), (300, 2), (200, 0), (300, 2), (1000, 0)]
        sigs = _read_signatures(cigar, r_start=0, L=10000, min_sv_len=50)
        self.assertEqual(sigs, [("DEL", 1000, 300), ("DEL", 1500, 300)])

    def test_an_insertion_and_a_deletion_that_cancel_are_no_event(self):
        cigar = [(1000, 0), (60, 1), (4, 0), (60, 2), (1000, 0)]
        self.assertEqual(_read_signatures(cigar, r_start=0, L=10000, min_sv_len=50), [])

    def test_scattered_small_noise_is_not_added_up(self):
        # a noisy stretch of 1-2 bp slips a few bases apart: no single piece is a real gap
        cigar = [(1000, 0)] + [(2, 2), (4, 0)] * 40 + [(1000, 0)]
        self.assertEqual(_read_signatures(cigar, r_start=0, L=10000, min_sv_len=50), [])

    def test_an_event_is_placed_at_its_first_real_gap(self):
        # 1 bp slips a few bases before the deletion join its run, but don't move it: 6% errors
        # spread one deletion's breakpoints over 75 bp, and its reads over several clusters
        cigar = [(1000, 0), (1, 2), (10, 0), (1, 1), (12, 0), (300, 2), (1000, 0)]
        self.assertEqual(_read_signatures(cigar, r_start=0, L=10000, min_sv_len=50),
                         [("DEL", 1023, 300)])

    def test_a_broken_insertion_is_one_event(self):
        cigar = [(1000, 0), (150, 1), (3, 0), (160, 1), (1000, 0)]
        self.assertEqual(_read_signatures(cigar, r_start=0, L=10000, min_sv_len=50),
                         [("INS", 1000, 310)])


class TestShareOfSpanningReads(unittest.TestCase):
    """A subpopulation's share is of the reads that span the event, not of every read: partial
    reads that never reach the site diluted a 500 bp deletion in 30% of molecules to 12% of
    all reads, under the 15% line (F3, barcode88)."""

    def test_the_share_counts_only_reads_that_span_the_event(self):
        L = 5213
        sigs = [("DEL", 2200, 500)] * 38
        spans = [(1500, 4000)] * 120 + [(3500, 5000)] * 207     # 120 reach the site, 207 don't
        old = classify_structural(sigs, n_reads=327, p=P)
        new = classify_structural(sigs, n_reads=327, p=P, spans=spans, L=L)
        self.assertEqual(old.verdict, "clean")                  # 38 / 327 = 12%
        self.assertEqual(new.verdict, "structural_variant")     # 38 / 120 = 32%
        self.assertAlmostEqual(new.top.fraction, 0.317, places=3)

    def test_a_span_across_the_origin_counts(self):
        L = 5000
        sigs = [("DEL", 100, 300)] * 10
        spans = [(4500, 5000 + 1200)] * 30                       # runs over the origin
        res = classify_structural(sigs, n_reads=30, p=P, spans=spans, L=L)
        self.assertAlmostEqual(res.top.fraction, 10 / 30, places=3)

    def test_a_full_read_starting_inside_a_deletion_counts(self):
        # A 3.2 kb deletion: 70 full-molecule reads start inside the deleted stretch, so none
        # spans all of it and its flanks, but each runs on across both of its ends.
        L = 6000
        sigs = [("DEL", 1500, 3200)] * 30
        spans = [(1000, 5300)] * 30 + [(3000, 8900)] * 70
        res = classify_structural(sigs, n_reads=100, p=P, spans=spans, L=L)
        self.assertAlmostEqual(res.top.fraction, 0.30, places=3)    # not 30 / 30

    def test_a_read_across_one_end_of_a_deletion_counts_half(self):
        # a deleted read spans both ends' windows as it jumps between them; 40 partial reads
        # of the full molecule span the left end only and 20 the right end only
        L = 6000
        sigs = [("DEL", 1500, 3200)] * 30
        spans = ([(1000, 5300)] * 30 + [(3000, 8900)] * 30
                 + [(1000, 2500)] * 40 + [(4000, 5500)] * 20)
        res = classify_structural(sigs, n_reads=120, p=P, spans=spans, L=L)
        self.assertAlmostEqual(res.top.fraction, 30 / 90, places=3)    # (100 + 80) / 2

    def test_reads_that_reach_neither_end_dont_count(self):
        L = 6000
        sigs = [("DEL", 2000, 500)] * 15
        spans = [(1000, 4000)] * 50 + [(3000, 4000)] * 50       # 50 stay right of the deletion
        res = classify_structural(sigs, n_reads=100, p=P, spans=spans, L=L)
        self.assertAlmostEqual(res.top.fraction, 15 / 50, places=3)

    def test_an_insertion_counts_the_reads_that_span_as_much_as_it(self):
        # A read of the inserted molecule shows a 1 kb insertion only when it runs across all of
        # it and 100 bp beyond: a read of the full molecule counts when it spans 1,200 bp
        # around the point, or for a read of the whole circle 1,200 x 6,000 / 7,000.
        L = 6000
        sigs = [("INS", 2000, 1000, "+-"[i % 2], i) for i in range(15)]
        spans = ([(1000, 4000)] * 15                  # the reads carrying it
                 + [(1000, 3000)] * 35                # partial, across 1,400-2,600
                 + [(1800, 2300)] * 50                # partial, across the point only
                 + [(2550, 8550)] * 10                # whole, starting 550 bp on
                 + [(2400, 8400)] * 10)               # whole, starting 400 bp on
        res = classify_structural(sigs, n_reads=120, p=P, spans=spans, L=L)
        self.assertAlmostEqual(res.top.fraction, 15 / 60, places=3)

    def test_reads_too_short_to_show_a_deletions_join_dont_count_against_it(self):
        # a 500 bp deletion at 2,000: 10 reads carry it, 20 full-molecule reads span both ends,
        # 20 partial reads reach only 200 bp past the first end. A deleted read needs more than
        # that either side to show the join, so they don't count (DEL_FLANK, 300 bp): 10 / 30.
        L = 6000
        sigs = [("DEL", 2000, 500, "+-"[i % 2], i) for i in range(10)]
        spans = [(1500, 3200)] * 10 + [(1000, 4000)] * 20 + [(1800, 2200)] * 20
        res = classify_structural(sigs, n_reads=50, p=P, spans=spans, L=L)
        self.assertAlmostEqual(res.top.fraction, 10 / 30, places=3)

    def test_a_read_twice_round_spans_every_window(self):
        from validation_engine.steps.structural import _spanning
        # once round from 1000 covers everything but across its own ends; twice round, all
        self.assertEqual(_spanning([(1000, 7000)], 6000, 900, 1100), 0)
        self.assertEqual(_spanning([(1000, 7000)], 6000, 1100, 1300), 1)
        self.assertEqual(_spanning([(1000, 13000)], 6000, 900, 1100), 1)


@requires_mappy
class TestAnalyzeUsesSpanningReads(unittest.TestCase):
    def test_a_subpopulation_is_measured_over_the_reads_that_reach_it(self):
        import random
        import tempfile
        from validation_engine.steps.structural import analyze_barcode
        rng = random.Random(4)
        plasmid = "".join(rng.choice("ACGT") for _ in range(5000))
        deleted = plasmid[:2000] + plasmid[2500:]
        reads = []
        for i in range(60):                               # whole reads, rotated
            src = deleted if i < 18 else plasmid
            k = rng.randrange(len(src))
            reads.append(src[k:] + src[:k])
        for i in range(100):                              # short reads far from the site
            k = rng.randrange(3200, 3900)
            reads.append(plasmid[k:k + 1000])
        d = Path(tempfile.mkdtemp())
        (d / "bc.fasta").write_text(f">bc\n{plasmid}\n")
        with open(d / "bc.fastq", "w") as fh:
            for i, r in enumerate(reads):
                fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
        res = analyze_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "out")
        self.assertEqual(res.verdict, "structural_variant")          # 18 / 60, not 18 / 160
        # 2 of the 18 deleted reads start at the join, so show no deletion: 16 / 58
        self.assertAlmostEqual(res.top.fraction, 0.3, delta=0.03)

    def test_a_read_aligned_past_one_turn_in_one_piece_spans_its_own_start(self):
        import random
        import tempfile
        from validation_engine.steps.structural import analyze_barcode
        rng = random.Random(4)
        plasmid = "".join(rng.choice("ACGT") for _ in range(5000))
        deleted = plasmid[:1950] + plasmid[2450:]
        reads = []
        for i in range(10):                               # deleted molecules, rotated
            k = rng.randrange(len(deleted))
            reads.append(deleted[k:] + deleted[:k])
        # 20 full-molecule reads 1.5 times round from 2000, inside the deletion's left end's
        # window: one piece over 2,000-9,500 of the doubled sequence
        reads += [(plasmid + plasmid)[2000:9500]] * 20
        d = Path(tempfile.mkdtemp())
        (d / "bc.fasta").write_text(f">bc\n{plasmid}\n")
        with open(d / "bc.fastq", "w") as fh:
            for i, r in enumerate(reads):
                fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
        res = analyze_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "out")
        self.assertEqual(res.top.kind, "DEL")
        self.assertAlmostEqual(res.top.fraction, res.top.support / (res.top.support + 20),
                               places=3)                     # not / (support + 10)


class TestQcWiring(unittest.TestCase):
    def test_structural_is_warn_with_reason(self):
        from validation_engine.qc import QCRecord, QCThresholds, evaluate
        rec = QCRecord(barcode="bc", assembled=True, length=5000, circular=True,
                       structural=True,
                       structural_label="del ~1200 bp near 3400 bp (~25% of reads)")
        evaluate(rec, QCThresholds())
        self.assertEqual(rec.verdict, "WARN")
        self.assertTrue(any("structural variant" in r.lower() for r in rec.reasons))


if __name__ == "__main__":
    unittest.main(verbosity=2)
