"""Feature 10 - structural-variant verdict.

Tool-free: exercises the pure classifier classify_structural() and the CIGAR-signature
extractor (no mappy). Confirms a seeded large deletion carried by a read subpopulation is
called with an approximate breakpoint + fraction, that scattered noise is NOT called, and
that the QC WARN wiring surfaces it.

Run:  python -m unittest tests.test_structural -v
"""

from __future__ import annotations

import unittest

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
