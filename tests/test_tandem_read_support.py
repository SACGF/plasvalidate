"""Two near-identical halves are the same molecule twice; halves that really differ are not.

The tandem check was built for an assembler artefact: a 12 kb dimer of a real 6 kb plasmid.
barcode75 is the other case: its design is two identical 2,325 bp copies told apart by two
20 bp junctions, so it is a plasmid BUILT from a long repeat, and ~7,000 full-length reads
per flow cell show whole 4,690 bp molecules. A concatemer, or a long repeat an assembler
collapsed and doubled, is k copies of ONE sequence, so its copies are identical apart from
polishing noise. What separates the two is how much the copies differ, measured with indels
allowed: barcode75's design copies differ by 14 edits, the doubled collapses shipped for it
by 0-3, and every other final sequence in both benchmarks by at least 20% of the unit.

Where the reads peak then says which kind of duplicate it is: at the unit, an assembly
artefact (the plasmid is the unit, and the portal re-runs at that size); at the full length,
whole molecules of the doubled size exist, which is either a dimer in the prep or a collapsed
repeat. Both FAIL; only the first is re-run at the unit size.

Run:  python -m unittest tests.test_tandem_read_support -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from validation_engine import qc

RND = random.Random(4690)


def _rand(n: int) -> str:
    return "".join(RND.choice("ACGT") for _ in range(n))


def _mutate(seq: str, positions) -> str:
    s = list(seq)
    for p in positions:
        s[p] = {"A": "C", "C": "G", "G": "T", "T": "A"}[s[p]]
    return "".join(s)


UNIT = _rand(2325)
JA, JB = _rand(20), _rand(20)
DESIGN = JA + UNIT + JB + UNIT                     # barcode75's shape, 4,690 bp
DIMER = (JA + UNIT) * 2                            # a true 2x concatemer of a 2,345 bp unit
# the collapsed copy doubled, then polished: 2 differences between the copies (the real
# FBC27848 output with read consensus off had 2)
DOUBLED_COLLAPSE = _mutate(DIMER, [300, 3100])
INDEL_DIMER = (JA + UNIT) + (JA + UNIT[:1000] + UNIT[1001:])      # copies differ by a 1 bp deletion


class TestClassifyTandem(unittest.TestCase):
    def test_design_built_from_a_repeat_is_not_a_duplicate(self):
        self.assertEqual(qc.classify_tandem(DESIGN, 4650)[0], "distinct")
        self.assertEqual(qc.classify_tandem(DESIGN, None)[0], "distinct")

    def test_identical_copies_with_reads_at_the_unit_are_a_concatemer(self):
        self.assertEqual(qc.classify_tandem(DIMER, 2340), ("concatemer", 2, 2345))

    def test_identical_copies_without_a_read_estimate_are_a_concatemer(self):
        self.assertEqual(qc.classify_tandem(DIMER, None), ("concatemer", 2, 2345))

    def test_doubled_collapse_with_reads_at_full_length_is_a_duplicate(self):
        # the hole 3341c8f opened: this used to be cleared as read-supported and PASS
        self.assertEqual(qc.classify_tandem(DOUBLED_COLLAPSE, 4650), ("duplicate", 2, 2345))

    def test_a_1bp_indel_between_copies_is_still_a_concatemer(self):
        # positional comparison lost the phase after the indel and missed it entirely
        kind, copies, unit = qc.classify_tandem(INDEL_DIMER, None)
        self.assertEqual((kind, copies), ("concatemer", 2))
        self.assertIn(unit, (2344, 2345))

    def test_a_trimer_with_reads_nearer_the_whole_is_a_duplicate(self):
        trimer = (JA + UNIT[:1980]) * 3                               # 6,000 bp, 3 x 2,000
        self.assertEqual(qc.classify_tandem(trimer, 4100), ("duplicate", 3, 2000))

    def test_a_non_repeat_is_none(self):
        self.assertEqual(qc.classify_tandem(_rand(4690), 2345), ("none", 1, 4690))


class TestReadSupportedTandem(unittest.TestCase):
    """read_supported_tandem answers the portal's question: re-run at the unit size?"""

    def test_design_is_never_rerun(self):
        self.assertEqual(qc.read_supported_tandem(DESIGN, 4650), (1, 4690))

    def test_concatemer_is_rerun_at_the_unit(self):
        self.assertEqual(qc.read_supported_tandem(DIMER, 2340), (2, 2345))

    def test_no_read_estimate_keeps_the_old_call(self):
        self.assertEqual(qc.read_supported_tandem(DIMER, None), (2, 2345))

    def test_duplicate_with_reads_at_full_length_is_not_rerun_at_half_size(self):
        self.assertEqual(qc.read_supported_tandem(DOUBLED_COLLAPSE, 4650), (1, 4690))

    def test_a_non_repeat_is_untouched(self):
        seq = _rand(4690)
        self.assertEqual(qc.read_supported_tandem(seq, 2345), (1, 4690))


def _run_dir(seq: str, read_estimate: int, predicted: int | None = None) -> Path:
    run_dir = Path(tempfile.mkdtemp())
    for d in ("04_predict", "05_subsample", "08_reconcile", "09_polish"):
        (run_dir / d).mkdir()
    (run_dir / "04_predict" / "predicted_sizes.tsv").write_text(
        "barcode\tpredicted_size\tread_estimate\tsource\n"
        f"bc01\t{predicted or read_estimate}\t{read_estimate}\treads\n")
    (run_dir / "05_subsample" / "subsample_summary.tsv").write_text(
        "barcode\tachieved_coverage\tunique_coverage\nbc01\t60\t150\n")
    (run_dir / "08_reconcile" / "reconcile_summary.tsv").write_text(
        f"barcode\tconsensus_length\tcircular\tstatus\nbc01\t{len(seq)}\tyes\tok\n")
    (run_dir / "09_polish" / "polish_summary.tsv").write_text(
        f"barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\nbc01\t{len(seq)}\t0\tok\t\n")
    (run_dir / "09_polish" / "bc01.fasta").write_text(f">bc01\n{seq}\n")
    return run_dir


class TestQcRun(unittest.TestCase):
    def test_barcode75_shape_is_not_failed_as_a_concatemer(self):
        rec = qc.run(_run_dir(DESIGN, 4650))[0]
        self.assertEqual(rec.tandem_copies, 1)
        self.assertEqual(rec.duplicate_copies, 1)
        self.assertFalse(any("tandem" in r or "copies" in r for r in rec.reasons))

    def test_a_real_concatemer_still_fails(self):
        rec = qc.run(_run_dir(DIMER, 2340))[0]
        self.assertEqual(rec.tandem_copies, 2)
        self.assertEqual(rec.verdict, "FAIL")

    def test_a_doubled_collapse_fails_without_a_half_size_rerun(self):
        rec = qc.run(_run_dir(DOUBLED_COLLAPSE, 4650))[0]
        self.assertEqual(rec.verdict, "FAIL")
        self.assertEqual(rec.tandem_copies, 1)            # the portal must not re-run at 2,345
        self.assertEqual(rec.duplicate_copies, 2)
        self.assertTrue(any("near-identical copies" in r for r in rec.reasons), rec.reasons)

    # -- a real k-copy molecule the reads resolve (Ashi, consult 20260925-150722-6f9e #8) --
    def _dup_run(self, full_span, disagree="", split=""):
        run = _run_dir(DOUBLED_COLLAPSE, 4650)
        (run / "15_structural").mkdir()
        (run / "15_structural" / "structural_summary.tsv").write_text(
            "barcode\tverdict\tn_events\ttop_kind\ttop_pos\ttop_len\ttop_fraction\tstatus\t"
            "seam_reads\tmean_depth\tcircular\tseam_at\tfull_span_reads\n"
            f"bc01\tclean\t0\t\t\t\t\tok\t70\t80\tyes\t1\t{full_span}\n")
        if disagree or split:
            (run / "13_support").mkdir()
            (run / "13_support" / "support_summary.tsv").write_text(
                "barcode\tlength\treads_total\treads_used\tmean_depth\tstatus\t"
                "reads_sampled\tmax_depth\tsplit_sites\n"
                f"bc01\t4690\t900\t900\t180\tok\t900\t2000\t{disagree or split}\n")
        return qc.run(run)[0]

    def test_copies_whole_reads_run_across_are_a_warning(self):
        # reads of the whole molecule align end to end and agree with it everywhere: a
        # k-copy molecule is really there (a dimer design, lox variants), not a guess
        rec = self._dup_run(full_span=40)
        self.assertEqual(rec.verdict, "WARN", rec.reasons)
        self.assertTrue(any("near-identical copies" in r and "resolved by 40 reads" in r
                            for r in rec.reasons), rec.reasons)

    def test_too_few_whole_reads_stays_a_fail(self):
        rec = self._dup_run(full_span=3)
        self.assertEqual(rec.verdict, "FAIL")

    def test_whole_reads_that_disagree_with_a_copy_stay_a_fail(self):
        # a collapsed repeat doubled: the reads carry the other copy's junction there
        rec = self._dup_run(full_span=40, disagree="2346-2365:ACGTACGTACGTACGTACGT>-:0.95")
        self.assertEqual(rec.verdict, "FAIL")
        self.assertTrue(any("near-identical copies" in r for r in rec.failures), rec.failures)

    def test_whole_reads_split_between_two_junctions_stay_a_fail(self):
        # the reads can't tell the copies apart, so each junction gets about half of each
        rec = self._dup_run(full_span=40, split="4-4:A>G:0.450:0.4500")
        self.assertEqual(rec.verdict, "FAIL")

    def test_the_read_estimate_decides_not_a_forced_size(self):
        # a forced 2,345 bp run: predicted_size is the operator's, the reads still peak at
        # 4,650, so the doubled collapse is a duplicate, not a concatemer to re-run
        rec = qc.run(_run_dir(DOUBLED_COLLAPSE, 4650, predicted=2345))[0]
        self.assertEqual((rec.tandem_copies, rec.duplicate_copies), (1, 2))

    def test_tandem_of_reads_the_subtree(self):
        self.assertEqual(qc.tandem_of(_run_dir(DESIGN, 4650), "bc01"), (1, 4690))
        self.assertEqual(qc.tandem_of(_run_dir(DIMER, 2340), "bc01"), (2, 2345))
        self.assertEqual(qc.tandem_of(_run_dir(DOUBLED_COLLAPSE, 4650), "bc01"), (1, 4690))


if __name__ == "__main__":
    unittest.main()
