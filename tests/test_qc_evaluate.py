"""Tool-free unit tests for the QC verdict engine (validation_engine/qc.py).

Exercises the PURE seams of the module with no bio stack: ``evaluate`` is a pure
verdict function over a plain ``QCRecord`` dataclass, ``detect_tandem`` is a pure
string function, ``QCThresholds.from_file`` reads a JSON path, and
``QCRecord.size_ratio`` is a pure property. QCRecords are constructed directly and
the resulting verdict / failures / warnings / reasons are asserted exactly.

These target the MANY evaluate branches NOT already covered elsewhere (the
polish_failed / heterogeneous / structural WARN branches and the all-clear PASS
baseline live in test_polish_failloud.py / test_structural.py and are not
re-tested here): the not-assembled early return, the expected-size window, the
read-length prediction FAIL/WARN, the tandem-repeat branch, the annotated-genes
check, the reference-identity tiers, the soft-warn accumulation, and the
consensus depth / agreement fails, plus QCThresholds defaults + from_file.

Run:  python -m unittest tests.test_qc_evaluate -v
"""

from __future__ import annotations

import json
import random
import tempfile
import unittest
from pathlib import Path

from validation_engine.qc import (
    QCRecord,
    QCThresholds,
    detect_tandem,
    evaluate,
)


def _random_seq(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def _rec(**overrides) -> QCRecord:
    """A clean, all-clear ASSEMBLED record; override only the field under test.

    Defaults deliberately avoid every check: assembled + circular (no structural
    warns), no expected_size / predicted_size (no size checks), no coverage
    (no depth/diversity warns), features None (annotation didn't run).
    """
    base = dict(barcode="bc", assembled=True, circular=True, length=5000)
    base.update(overrides)
    return QCRecord(**base)


def _judge_ref(rec, t=None):
    """The record's comparison with its design by the reference rules
    (reference_validation.reference_reasons), as the validation report applies them. From
    1.3.5 the QC verdict doesn't count the design (test_validation_split checks that), so
    these tests keep the rules covered on a record's fields instead of through evaluate."""
    from validation_engine.reference_validation import reference_reasons
    fail, warn = reference_reasons(
        status=rec.ref_status, identity=rec.ref_identity, n_differences=rec.ref_variants,
        ref_len=rec.ref_len, plasmid_len=rec.length, plasmid_covered=rec.ref_plasmid_covered,
        ref_covered=rec.ref_covered, difference_texts=rec.ref_differences,
        differences=rec.ref_described or None)
    rec.failures, rec.warnings, rec.reasons = fail, warn, fail + warn
    rec.verdict = "FAIL" if fail else ("WARN" if warn else "PASS")
    return rec


class TestDetectTandem(unittest.TestCase):
    """detect_tandem is a pure string function over synthetic concatemers."""

    def test_two_copy_concatemer(self):
        # A 300 bp random unit duplicated -> a 2x concatemer; only period 300 (k=2) matches.
        unit = _random_seq(random.Random(1), 300)
        self.assertEqual(detect_tandem(unit * 2), (2, 300))

    def test_three_copy_concatemer_picks_smallest_unit_first(self):
        # A 200 bp unit tripled (600 bp): largest k that matches is k=3 (period 200),
        # found BEFORE k=2 -> the fundamental 200 bp unit wins, not a 300 bp half.
        unit = _random_seq(random.Random(2), 200)
        self.assertEqual(detect_tandem(unit * 3), (3, 200))

    def test_multi_matching_k_returns_largest_k_smallest_unit(self):
        # A 120 bp unit copied 6x (720 bp) self-matches at k=6 (p=120), k=3 (p=240)
        # AND k=2 (p=360) -- every divisor of the period matches. The module tests
        # largest k first, so the fundamental 120 bp unit must win: (6, 120), NOT the
        # (2, 360) a reversed ks=(2,3,4,5,6) iteration would return. Pins the ordering.
        unit = _random_seq(random.Random(6), 120)
        self.assertEqual(detect_tandem(unit * 6), (6, 120))

    def test_non_repetitive_sequence_is_not_a_tandem(self):
        seq = _random_seq(random.Random(3), 600)
        self.assertEqual(detect_tandem(seq), (1, 600))

    def test_short_sequence_returns_single_copy(self):
        # L < 400 short-circuits to (1, len) regardless of content.
        seq = _random_seq(random.Random(4), 350)
        self.assertEqual(detect_tandem(seq), (1, 350))


class TestEvaluateNotAssembled(unittest.TestCase):
    """A record with no assembly FAILs immediately and skips every later check."""

    def test_not_assembled_fails_and_returns_early(self):
        # features=0, circular=False, and a wildly-off size are all set: if the
        # function did NOT return early they would append extra reasons. They do not.
        rec = QCRecord(barcode="bc", assembled=False, features=0, circular=False,
                       expected_size=1000, length=10000)
        out = evaluate(rec)
        self.assertIs(out, rec)
        self.assertEqual(rec.verdict, "FAIL")
        self.assertEqual(rec.reasons, ["no assembly produced"])
        # The early return sets only .reasons/.verdict; .failures/.warnings stay default [].
        self.assertEqual(rec.failures, [])
        self.assertEqual(rec.warnings, [])


class TestEvaluateUntestedSize(unittest.TestCase):
    """1.3.1 (7b): above the largest plasmid tested (22,256 bp; 30 kb before 1.3.5) a sample WARNs."""

    def _size_warns(self, rec):
        evaluate(rec)
        return [r for r in rec.reasons if "larger than any plasmid" in r]

    def test_just_under_the_limit_is_quiet(self):
        self.assertEqual(self._size_warns(_rec(length=22_255)), [])
        self.assertEqual(self._size_warns(_rec(length=22_256)), [])

    def test_just_over_the_limit_warns_with_the_tested_size(self):
        rec = _rec(length=22_257)
        self.assertEqual(self._size_warns(rec), [
            "22,257 bp is larger than any plasmid PlasValidate has been tested on (up to "
            "22,256 bp); its checks rely on reads that span the whole plasmid, which are "
            "fewer at this size"])
        self.assertEqual(rec.verdict, "WARN")

    def test_expected_size_when_nothing_assembled(self):
        rec = QCRecord(barcode="bc", assembled=False, expected_size=35_214)
        warns = self._size_warns(rec)
        self.assertEqual(len(warns), 1)
        self.assertTrue(warns[0].startswith("35,214 bp is larger"))
        self.assertEqual(rec.verdict, "FAIL")
        self.assertEqual(rec.reasons[0], "no assembly produced")

    def test_prediction_alone(self):
        rec = QCRecord(barcode="bc", assembled=False, predicted_size=40_000,
                       draw_status="low_coverage")
        self.assertTrue(self._size_warns(rec)[0].startswith("40,000 bp is larger"))

    def test_the_assembled_length_wins_over_the_sizes_given(self):
        # a 5 kb assembly of a sample the operator called 40 kb: the length is what is judged
        self.assertEqual(self._size_warns(_rec(length=5000, predicted_size=40_000)), [])


class TestEvaluateSizeWindow(unittest.TestCase):
    """Assembly length vs the operator's expected-size window (a hard FAIL)."""

    def test_outside_window_fails(self):
        # expected 1300 bp -> window [1040, 1950]; a 10 kb assembly is outside -> FAIL.
        rec = _rec(expected_size=1300, length=10000)
        evaluate(rec)
        self.assertEqual(rec.verdict, "FAIL")
        self.assertEqual(
            rec.failures,
            ["assembly 10000 bp is outside the expected 1300 bp window [1040–1950 bp]"])
        self.assertEqual(rec.warnings, [])

    def test_inside_window_adds_no_size_failure(self):
        rec = _rec(expected_size=1300, length=1300)
        evaluate(rec)
        self.assertEqual(rec.verdict, "PASS")
        self.assertEqual(rec.failures, [])

    def test_length_at_lower_bound_passes(self):
        # length == expected*0.8 == 1040 sits exactly on the CLOSED window edge -> PASS.
        # Mutating "lo <= length" to a strict "lo < length" would wrongly FAIL here.
        rec = _rec(expected_size=1300, length=1040)
        evaluate(rec)
        self.assertEqual(rec.verdict, "PASS")
        self.assertEqual(rec.failures, [])

    def test_length_at_upper_bound_passes(self):
        # length == expected*1.5 == 1950 sits exactly on the CLOSED window edge -> PASS.
        # Mutating "length <= hi" to a strict "length < hi" would wrongly FAIL here.
        rec = _rec(expected_size=1300, length=1950)
        evaluate(rec)
        self.assertEqual(rec.verdict, "PASS")
        self.assertEqual(rec.failures, [])


class TestEvaluateReadPrediction(unittest.TestCase):
    """Read-length peak vs the operator's expected size (FAIL / WARN / skip)."""

    def test_read_peak_strongly_off_fails(self):
        # reads peak ~1300 bp vs expected 5000 bp = 74% off (>30%) -> FAIL.
        rec = _rec(expected_size=5000, length=5000, read_estimate=1300)
        evaluate(rec)
        self.assertEqual(rec.verdict, "FAIL")
        self.assertEqual(
            rec.failures,
            ["reads indicate ~1300 bp but expected 5000 bp (74% off); "
             "the read lengths don't support the expected size"])

    def test_read_peak_below_credible_floor_is_skipped(self):
        # A 500 bp peak (< MIN_CREDIBLE_PEAK 1000) is fragment noise -> no read reason.
        rec = _rec(expected_size=5000, length=5000, read_estimate=500)
        evaluate(rec)
        self.assertEqual(rec.verdict, "PASS")
        self.assertEqual(rec.failures, [])
        self.assertEqual(rec.warnings, [])

    def test_read_peak_moderately_off_warns(self):
        # reads peak 1200 vs expected 1000 = 20% off (between 15% and 30%) -> WARN.
        rec = _rec(expected_size=1000, length=1000, read_estimate=1200)
        evaluate(rec)
        self.assertEqual(rec.verdict, "WARN")
        self.assertEqual(rec.warnings, ["read-length ~1200 bp is 20% off expected 1000 bp"])
        self.assertEqual(rec.failures, [])


class TestEvaluateAssemblyVsReadPrediction(unittest.TestCase):
    """Assembly length vs the read-length prediction (predicted_size) — a soft WARN.

    Distinct from the read_estimate-vs-expected_size branch above: this one compares the
    assembled length to predicted_size and never touches expected_size, so these records
    carry no expected_size (the size-window FAIL stays silent and the branch stands alone).
    """

    def test_assembly_far_from_read_prediction_warns(self):
        # predicted 1300 bp but the assembly is 10000 bp -> 669% off (> predict_size_warn
        # 30%) -> WARN. No expected_size, so this is the only reason on the record.
        rec = _rec(predicted_size=1300, length=10000)
        evaluate(rec)
        self.assertEqual(rec.verdict, "WARN")
        self.assertEqual(
            rec.warnings,
            ["assembly 10000 bp differs from the read prediction 1300 bp (669% off)"])
        self.assertEqual(rec.failures, [])

    def test_assembly_near_read_prediction_adds_no_warning(self):
        # 1600 bp vs a 1300 bp prediction = 23% off (< predict_size_warn 30%) -> no warning.
        rec = _rec(predicted_size=1300, length=1600)
        evaluate(rec)
        self.assertEqual(rec.verdict, "PASS")
        self.assertEqual(rec.warnings, [])
        self.assertEqual(rec.failures, [])


class TestEvaluateTandem(unittest.TestCase):
    """Tandem-concatemer branch, and its opt-out via QCThresholds.disable_tandem."""

    def test_tandem_repeat_fails(self):
        rec = _rec(length=5000, tandem_copies=2, tandem_unit=2500)
        evaluate(rec)
        self.assertEqual(rec.verdict, "FAIL")
        self.assertEqual(
            rec.failures,
            ["recovered 5000 bp is a 2× tandem repeat of a ~2500 bp unit: the same "
             "plasmid duplicated (concatemer / self-ligation), not a unique 5000 bp "
             "plasmid; true size ~2500 bp"])

    def test_tandem_unit_falls_back_to_length_over_copies(self):
        # tandem_unit left None -> unit = length // tandem_copies = 5000 // 2 = 2500. The
        # message must be byte-identical to the explicit-unit case, pinning the fallback
        # operand order (length divided by copies, not the reverse).
        rec = _rec(length=5000, tandem_copies=2)
        evaluate(rec)
        self.assertEqual(rec.verdict, "FAIL")
        self.assertEqual(
            rec.failures,
            ["recovered 5000 bp is a 2× tandem repeat of a ~2500 bp unit: the same "
             "plasmid duplicated (concatemer / self-ligation), not a unique 5000 bp "
             "plasmid; true size ~2500 bp"])

    def test_disable_tandem_suppresses_the_failure_but_says_so(self):
        # switched off it can't FAIL, but like the other switched-off checks it warns
        rec = _rec(length=5000, tandem_copies=2, tandem_unit=2500)
        evaluate(rec, QCThresholds(disable_tandem=True))
        self.assertEqual(rec.verdict, "WARN")
        self.assertEqual(rec.failures, [])
        self.assertEqual([r for r in rec.reasons if "tandem" in r],
                         ["the tandem-repeat (concatemer and duplicate) check was switched off "
                          "in this run's settings"])


class TestEvaluateFeatures(unittest.TestCase):
    """features == 0 (ran, found nothing) vs None (annotation didn't run)."""

    def test_zero_features_warns(self):
        # pLannotate knowing none of a construct's features says nothing about whether the
        # assembly is right (a synthetic or unusual backbone), so it warns rather than fails.
        rec = _rec(features=0)
        evaluate(rec)
        self.assertEqual(rec.verdict, "WARN")
        self.assertEqual(rec.failures, [])
        self.assertEqual(len(rec.warnings), 1)
        self.assertIn("a plasmid was assembled but no features were annotated", rec.warnings[0])

    def test_none_features_adds_no_reason(self):
        rec = _rec(features=None)
        evaluate(rec)
        self.assertEqual(rec.verdict, "PASS")
        self.assertFalse(any("annotated genes" in r for r in rec.reasons))


class TestEvaluateRefIdentity(unittest.TestCase):
    """Reference-identity tiers from the variants stage."""

    def test_identity_below_95_fails(self):
        rec = _rec(ref_identity=94.0)
        _judge_ref(rec)
        self.assertEqual(rec.verdict, "FAIL")
        self.assertEqual(rec.failures, ["identity 94.0% < 95%"])

    def test_identity_below_99_warns(self):
        rec = _rec(ref_identity=98.0)
        _judge_ref(rec)
        self.assertEqual(rec.verdict, "WARN")
        self.assertEqual(rec.warnings, ["identity 98.00% < 99%"])
        self.assertEqual(rec.failures, [])

    def test_identity_exactly_95_warns_not_fails(self):
        # 95.0 is NOT < 95 (no FAIL) but IS < 99 -> WARN only. A "<" -> "<=" mutation on the
        # 95 boundary would wrongly FAIL here.
        rec = _rec(ref_identity=95.0)
        _judge_ref(rec)
        self.assertEqual(rec.verdict, "WARN")
        self.assertEqual(rec.warnings, ["identity 95.00% < 99%"])
        self.assertEqual(rec.failures, [])

    def test_identity_exactly_99_adds_no_identity_reason(self):
        # 99.0 is NOT < 99 -> no identity warning at all. A "<" -> "<=" mutation on the 99
        # boundary would wrongly WARN here.
        rec = _rec(ref_identity=99.0)
        _judge_ref(rec)
        self.assertEqual(rec.verdict, "PASS")
        self.assertFalse(any("identity" in r for r in rec.reasons))
        self.assertEqual(rec.failures, [])

    def test_any_difference_from_the_reference_fails_and_says_where(self):
        # Every difference FAILs: the sequence is not the reference there. The reason names
        # each one (up to three) with its read support, so the user can judge it.
        rec = _rec(ref_identity=99.5, ref_variants=4, ref_differences=[
            "base 1,386: A here, C in the reference (99.7% of reads as here, 0.1% as the "
            "reference)", "base 20: x", "base 30: y", "base 40: z"])
        _judge_ref(rec)
        self.assertEqual(rec.verdict, "FAIL")
        self.assertEqual(rec.failures, [
            "differs from the reference at 4 positions (identity 99.50%): base 1,386: A here, "
            "C in the reference (99.7% of reads as here, 0.1% as the reference); base 20: x; "
            "base 30: y; and 1 more"])
        self.assertEqual(rec.warnings, [])

    def test_one_difference_reads_in_the_singular(self):
        rec = _judge_ref(_rec(ref_identity=99.98, ref_variants=1,
                            ref_differences=["base 5: T here, G in the reference"]))
        self.assertEqual(rec.failures, ["differs from the reference at 1 position (identity "
                                        "99.98%): base 5: T here, G in the reference"])

    def test_a_short_reference_says_how_much_of_the_plasmid_it_checked(self):
        rec = _judge_ref(_rec(ref_identity=100.0, ref_variants=0, ref_status="region",
                            ref_len=316, ref_plasmid_covered=0.067))
        self.assertEqual(rec.verdict, "WARN")
        self.assertEqual(rec.warnings, [
            "the reference (316 bp) covers only 7% of the plasmid; within it the identity is "
            "100.00%, and the rest of the plasmid (about 4,660 bp) was not checked"])

    def test_a_region_covering_nearly_all_the_plasmid_never_says_100_percent(self):
        # 7,670 bp marked as an insert on a 7,673 bp plasmid: a whole percentage said
        # "covers only 100% of the plasmid ... the rest of the plasmid was not checked"
        def warning(covered, length=7673):
            rec = _judge_ref(_rec(ref_identity=99.97, ref_variants=0, ref_status="region",
                                ref_len=7670, ref_plasmid_covered=covered, length=length))
            return rec.warnings[0]
        self.assertEqual(warning(0.9996), "the reference (7,670 bp) covers all but 3 bp of the "
                         "plasmid; within it the identity is 99.97%, and the rest of the plasmid "
                         "(3 bp) was not checked")
        self.assertIn("covers 99.6% of the plasmid", warning(0.9962))
        self.assertIn("(29 bp) was not checked", warning(0.9962))
        self.assertEqual(warning(1.0), "the reference (7,670 bp) covers the whole plasmid, "
                         "checked as an insert; the identity is 99.97%")
        self.assertIn("covers 96% of the plasmid", warning(0.955))
        for w in (warning(c) for c in (0.9996, 0.9962, 1.0, 0.955)):
            self.assertNotIn("only", w)
            self.assertNotIn("100%", w)

    def test_a_difference_inside_a_short_reference_still_fails(self):
        rec = _judge_ref(_rec(ref_identity=99.68, ref_variants=1, ref_status="region",
                            ref_len=316, ref_plasmid_covered=0.067,
                            ref_differences=["base 170: T here, G in the reference"]))
        self.assertEqual(rec.verdict, "FAIL")
        self.assertEqual(len(rec.failures), 1)
        self.assertEqual(len(rec.warnings), 1)


class TestEvaluateSoftWarnings(unittest.TestCase):
    """Soft-warn accumulation keeps the verdict at WARN (no hard fails)."""

    def test_not_circular_and_low_depth_warn(self):
        # circular=False -> "not circularised"; coverage 10 < default depth floor 30 -> "low depth".
        rec = _rec(circular=False, coverage=10)
        evaluate(rec)
        self.assertEqual(rec.verdict, "WARN")
        self.assertEqual(
            rec.warnings,
            ["assembly not circularised", "low depth 10x (min 30x)"])
        self.assertEqual(rec.failures, [])

    def test_failed_annotation_warns_instead_of_not_a_plasmid_fail(self):
        # features unknown (None) because pLannotate didn't finish: a tool problem, not the clone's
        rec = _rec(annotation_failed=True, features=None)
        evaluate(rec)
        self.assertEqual(rec.verdict, "WARN")
        self.assertIn("annotation failed", rec.warnings[0])
        self.assertEqual(rec.failures, [])
        # a completed annotation that found nothing warns too, with its own reason
        rec = _rec(features=0)
        evaluate(rec)
        self.assertEqual(rec.verdict, "WARN")
        self.assertIn("a plasmid was assembled but no features were annotated", rec.warnings[0])

    def test_size_conflict_warns(self):
        rec = _rec(size_conflict=True)
        evaluate(rec)
        self.assertEqual(rec.verdict, "WARN")
        self.assertEqual(len(rec.warnings), 1)
        self.assertIn("size conflict", rec.warnings[0])
        self.assertEqual(rec.failures, [])

    def test_qc_run_reads_size_conflict_from_reconcile(self):
        from validation_engine import qc
        run_dir = Path(tempfile.mkdtemp())
        for d in ("04_predict", "05_subsample", "08_reconcile", "09_polish"):
            (run_dir / d).mkdir()
        (run_dir / "04_predict" / "predicted_sizes.tsv").write_text(
            "barcode\tpredicted_size\tread_estimate\tsource\nbc01\t5000\t4950\treads\n"
            "bc02\t5000\t4950\treads\n")
        (run_dir / "05_subsample" / "subsample_summary.tsv").write_text(
            "barcode\tachieved_coverage\tunique_coverage\nbc01\t60\t150\nbc02\t60\t150\n")
        (run_dir / "08_reconcile" / "reconcile_summary.tsv").write_text(
            "barcode\tconsensus_length\tcircular\tstatus\nbc01\t5000\tyes\tsize_conflict\n"
            "bc02\t5000\tyes\tok\n")
        (run_dir / "09_polish" / "polish_summary.tsv").write_text(
            "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\n"
            "bc01\t5000\t0\tok\t\nbc02\t5000\t0\tok\t\n")
        rng = random.Random(3)
        for bc in ("bc01", "bc02"):
            (run_dir / "09_polish" / f"{bc}.fasta").write_text(f">{bc}\n{_random_seq(rng, 5000)}\n")
        recs = {r.barcode: r for r in qc.run(run_dir)}
        self.assertTrue(recs["bc01"].size_conflict)
        self.assertEqual(recs["bc01"].verdict, "WARN")
        self.assertFalse(recs["bc02"].size_conflict)
        self.assertEqual(recs["bc02"].verdict, "PASS")

    def test_low_read_diversity_warns(self):
        # distinct coverage 100x < 2x the per-subsample 60x -> reads reused -> WARN.
        rec = _rec(coverage=60, unique_coverage=100)
        evaluate(rec)
        self.assertEqual(rec.verdict, "WARN")
        self.assertEqual(
            rec.warnings,
            ["low read diversity: only 100x distinct coverage across all subsamples "
             "vs 60x per subsample; reads were heavily reused (subsamples not independent)"])
        self.assertEqual(rec.failures, [])

    def test_diversity_at_exactly_twice_coverage_adds_no_warning(self):
        # distinct 120x == exactly 2x the 60x per-subsample floor -> NOT < 2x -> no diversity
        # warning (and 60x clears the 30x depth floor, so PASS). A "<" -> "<=" mutation on the
        # SUBSAMPLE_DIVERSITY_MIN comparison would wrongly WARN here.
        rec = _rec(coverage=60, unique_coverage=120)
        evaluate(rec)
        self.assertEqual(rec.verdict, "PASS")
        self.assertEqual(rec.warnings, [])
        self.assertEqual(rec.failures, [])


class TestEvaluateConsensusSupport(unittest.TestCase):
    """Read-anchored consensus depth + column-agreement hard fails."""

    def test_consensus_depth_below_target_fails(self):
        # Only 4x of aligned depth against a 30x target (from QCThresholds) -> FAIL.
        rec = _rec(reads_in_window=30, consensus_depth=4)
        evaluate(rec, QCThresholds(target_coverage=30))
        self.assertEqual(rec.verdict, "FAIL")
        self.assertEqual(
            rec.failures,
            ["read-anchored consensus depth 4x is below the 30x target coverage; "
             "too few reads aligned to support the consensus"])

    def test_keeping_all_reads_does_not_switch_off_the_depth_check(self):
        # target coverage 0 means "keep every read"; it also turned off this FAIL
        rec = _rec(reads_in_window=30, consensus_depth=4)
        evaluate(rec, QCThresholds(target_coverage=0))
        self.assertEqual(rec.failures, [
            "read-anchored consensus depth 4x is below the 60x minimum consensus depth; "
            "too few reads aligned to support the consensus"])

    def test_the_minimum_depth_has_its_own_setting(self):
        rec = _rec(reads_in_window=30, consensus_depth=25)
        evaluate(rec, QCThresholds(target_coverage=60, min_consensus_depth=20))
        self.assertEqual(rec.failures, [])
        rec = _rec(reads_in_window=30, consensus_depth=25)
        evaluate(rec, QCThresholds(target_coverage=0, min_consensus_depth=30))
        self.assertEqual(len(rec.failures), 1)

    def test_the_minimum_depth_is_read_from_the_run(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "qc_config.json"
            path.write_text(json.dumps({"target_coverage": 0, "qc_min_consensus_depth": 25}),
                            encoding="utf-8")
            self.assertEqual(QCThresholds.from_file(path).min_consensus_depth, 25)

    def test_low_column_agreement_fails(self):
        # 40 of 100 covered columns below the agreement floor -> agree_frac 0.6 < 0.9 -> FAIL.
        rec = _rec(agree_columns=100, low_agree_columns=40)
        evaluate(rec)
        self.assertEqual(rec.verdict, "FAIL")
        self.assertEqual(
            rec.failures,
            ["only 60% of consensus columns have ≥70% read agreement (need ≥90%); "
             "reads don\'t support the consensus"])


class TestQCThresholds(unittest.TestCase):
    """Defaults and JSON loading (from_file)."""

    def test_defaults(self):
        t = QCThresholds()
        self.assertEqual(t.predict_size_warn, 0.30)
        self.assertEqual(t.size_window_lo, 0.8)
        self.assertEqual(t.size_window_hi, 1.5)
        self.assertEqual(t.min_agree_columns, 0.9)
        self.assertEqual(t.min_agreement, 0.7)
        self.assertIsNone(t.target_coverage)
        self.assertFalse(t.disable_tandem)

    def test_from_file_overrides_named_keys_and_keeps_defaults(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "qc_config.json"
            path.write_text(json.dumps({"qc_size_window_hi": 3.0, "target_coverage": 45}),
                            encoding="utf-8")
            t = QCThresholds.from_file(path)
        self.assertEqual(t.size_window_hi, 3.0)      # overridden
        self.assertEqual(t.target_coverage, 45)      # overridden
        self.assertEqual(t.size_window_lo, 0.8)      # untouched default
        self.assertEqual(t.predict_size_warn, 0.30)  # untouched default

    def test_from_file_missing_path_returns_defaults(self):
        missing = Path(tempfile.gettempdir()) / "definitely_no_such_qc_config.json"
        self.assertFalse(missing.exists())
        self.assertEqual(QCThresholds.from_file(missing), QCThresholds())

    def test_from_file_malformed_json_returns_defaults(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "bad.json"
            path.write_text("{ this is not valid json", encoding="utf-8")
            self.assertEqual(QCThresholds.from_file(path), QCThresholds())


class TestQCRecordSizeRatio(unittest.TestCase):
    """The pure size_ratio property = length / expected_size, else None."""

    def test_ratio_computed(self):
        self.assertEqual(QCRecord(barcode="b", expected_size=1000, length=1500).size_ratio, 1.5)

    def test_none_when_no_expected_size(self):
        self.assertIsNone(QCRecord(barcode="b").size_ratio)

    def test_none_when_expected_size_zero(self):
        self.assertIsNone(QCRecord(barcode="b", expected_size=0, length=500).size_ratio)

    def test_none_when_no_length(self):
        self.assertIsNone(QCRecord(barcode="b", expected_size=1000, length=None).size_ratio)


class TestReferenceCoverageVerdict(unittest.TestCase):
    """A truncated/under-covered assembly must FAIL, not read as a perfect match."""

    def test_partial_ref_status_fails_despite_high_block_identity(self):
        rec = _rec(ref_identity=99.8, ref_variants=0, ref_status="partial")
        out = _judge_ref(rec)
        self.assertEqual(out.verdict, "FAIL")
        self.assertTrue(any("whole reference" in f for f in out.failures))

    def test_a_reference_covering_part_of_the_plasmid_says_so(self):
        # A design covering 60% of a 5,000 bp plasmid aligns in full, but 2,000 bp of the
        # plasmid are not in it. It still FAILs (a full design would mean the clone carries
        # extra sequence), but it says what happened and what to do, instead of "does not
        # cover the whole reference".
        rec = _judge_ref(_rec(ref_identity=100.0, ref_variants=0, ref_status="partial",
                            ref_len=3000, ref_covered=1.0, ref_plasmid_covered=0.6))
        self.assertEqual(rec.verdict, "FAIL")
        self.assertEqual(rec.failures, [
            "the reference (3,000 bp) covers only 60% of the plasmid: about 2,000 bp of the "
            "plasmid are not in it. If the reference is part of the design, supply the insert "
            "alone (checked as a region) or the full design; if it is the full design, the "
            "plasmid carries extra sequence"])

    def test_extra_plasmid_sequence_beside_differences_is_named_too(self):
        rec = _judge_ref(_rec(ref_identity=99.9, ref_variants=1, ref_status="ok", ref_len=3500,
                            ref_covered=1.0, ref_plasmid_covered=0.7,
                            ref_differences=["base 5: T here, G in the reference"]))
        self.assertEqual(len(rec.failures), 2)
        self.assertTrue(rec.failures[0].startswith("the reference (3,500 bp) covers only 70%"))
        self.assertTrue(rec.failures[1].startswith("differs from the reference at 1 position"))

    def test_a_plasmid_missing_part_of_the_reference_keeps_its_message(self):
        rec = _judge_ref(_rec(ref_identity=100.0, ref_variants=0, ref_status="partial",
                            ref_len=6000, ref_covered=0.8, ref_plasmid_covered=1.0))
        self.assertTrue(any("whole reference" in f for f in rec.failures))

    def test_low_coverage_ref_status_fails(self):
        out = _judge_ref(_rec(ref_identity=100.0, ref_variants=0, ref_status="low_coverage"))
        self.assertEqual(out.verdict, "FAIL")

    def test_identical_ref_status_passes(self):
        out = _judge_ref(_rec(ref_identity=99.99, ref_variants=0, ref_status="identical"))
        self.assertEqual(out.verdict, "PASS")

    def test_ok_status_with_variants_fails(self):
        out = _judge_ref(_rec(ref_identity=99.5, ref_variants=2, ref_status="ok"))
        self.assertEqual(out.verdict, "FAIL")

    def test_no_alignment_fails(self):
        # A reference was supplied but the assembly did not align at all -> FAIL, not pass.
        out = _judge_ref(_rec(ref_status="no_alignment"))     # ref_identity stays None
        self.assertEqual(out.verdict, "FAIL")
        self.assertTrue(any("does not align" in f for f in out.failures))


if __name__ == "__main__":
    unittest.main(verbosity=2)
