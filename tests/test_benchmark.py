"""Unit tests for validation_engine/benchmark.py (EPI2ME comparison report).

Tool-free. Three seams, none of which touch a real aligner or bio tool:

  1. Pure classifier / dataclass props called directly: _verdict(SampleRow),
     SampleRow.real_diff / len_delta / claim_ok, and sanitize_alias.
  2. CIGAR-walk logic of compare_sequences / compare_detail. The ONLY mappy user
     is the module-level _align_best (it imports mappy lazily inside its body), so
     we monkeypatch benchmark._align_best to return a crafted (FakeHit, query) tuple
     (or None) and assert the pure snps/indel/unaligned counting, variant list and
     MSA construction. FakeHit carries r_st, q_st, q_en, cigar (list of (length, op)
     with op 0=M, 1=I, 2=D), mlen and blen; r_en is derived from r_st + the
     reference-consuming CIGAR ops, as mappy reports it.
  3. Filesystem-layout helpers (_stage_root, _find_our_final, _deliverable_dir,
     _count_our_features, _our_circular) exercised against fixture files written
     into a tmpdir subtree - pure path/CSV/TSV/GenBank-LOCUS parsing.

Run:  python -m unittest tests.test_benchmark -v
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from validation_engine import benchmark
from validation_engine.benchmark import (
    SampleRow,
    _verdict,
    compare_detail,
    compare_sequences,
    sanitize_alias,
)


class FakeHit:
    """Minimal stand-in for a mappy hit: only the attrs the CIGAR walk reads."""

    def __init__(self, r_st, q_st, q_en, cigar, mlen=None, blen=None):
        self.r_st = r_st
        self.q_st = q_st
        self.q_en = q_en
        self.cigar = cigar
        self.r_en = r_st + sum(n for n, op in cigar if op in (0, 2, 3))
        span = q_en - q_st
        self.mlen = span if mlen is None else mlen
        self.blen = span if blen is None else blen


def fake_align(hit):
    """Return a drop-in _align_best that yields (hit, query) for the given hit."""

    def _inner(query, ref_doubled):
        return (hit, query)

    return _inner


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


# --------------------------------------------------------------------------- #
# Seam 1: pure classifier + dataclass properties                              #
# --------------------------------------------------------------------------- #
class TestVerdict(unittest.TestCase):
    def _row(self, **kw):
        base = dict(barcode="bc", alias="a", expected_size=None)
        base.update(kw)
        return SampleRow(**base)

    def test_not_produced_is_missing(self):
        self.assertEqual(_verdict(self._row(our_produced=False)), "MISSING")

    def test_real_difference_is_differs(self):
        row = self._row(our_produced=True, snps=1, our_len=10, epi_len=10)
        self.assertEqual(_verdict(row), "DIFFERS")

    def test_same_length_no_diff_is_identical(self):
        row = self._row(our_produced=True, our_len=10, epi_len=10)
        self.assertEqual(_verdict(row), "IDENTICAL")

    def test_shorter_ours_is_cleaner(self):
        row = self._row(our_produced=True, our_len=9, epi_len=10)
        self.assertEqual(_verdict(row), "CLEANER")

    def test_longer_ours_is_same_less_clean(self):
        row = self._row(our_produced=True, our_len=11, epi_len=10)
        self.assertEqual(_verdict(row), "SAME_LESS_CLEAN")


class TestSampleRowProperties(unittest.TestCase):
    def _row(self, **kw):
        base = dict(barcode="bc", alias="a", expected_size=None)
        base.update(kw)
        return SampleRow(**base)

    def test_real_diff_is_sum_of_components(self):
        row = self._row(snps=2, indel_bp=3, unaligned_bp=5)
        self.assertEqual(row.real_diff, 10)

    def test_len_delta_value_and_none(self):
        self.assertEqual(self._row(our_len=11, epi_len=10).len_delta, 1)
        self.assertEqual(self._row(our_len=9, epi_len=10).len_delta, -1)
        self.assertIsNone(self._row(our_len=None, epi_len=10).len_delta)
        self.assertIsNone(self._row(our_len=10, epi_len=None).len_delta)

    def test_claim_ok_true_when_same_seq_no_longer(self):
        # equal length (boundary of `our_len <= epi_len`)
        row = self._row(our_produced=True, our_len=10, epi_len=10)
        self.assertTrue(row.claim_ok)
        # strictly shorter (the CLEANER headline case) must also claim True;
        # pins the `<` branch of `<=` so dropping CLEANER (== only) would fail
        self.assertTrue(
            self._row(our_produced=True, our_len=9, epi_len=10).claim_ok
        )

    def test_claim_ok_false_when_longer(self):
        row = self._row(our_produced=True, our_len=11, epi_len=10)
        self.assertFalse(row.claim_ok)

    def test_claim_ok_false_on_real_diff_or_missing_length(self):
        # real difference present -> not a clean recovery
        self.assertFalse(
            self._row(our_produced=True, snps=1, our_len=10, epi_len=10).claim_ok
        )
        # a length is unknown -> cannot claim
        self.assertFalse(
            self._row(our_produced=True, our_len=None, epi_len=10).claim_ok
        )
        # never produced -> cannot claim
        self.assertFalse(self._row(our_produced=False, our_len=10, epi_len=10).claim_ok)


class TestSanitizeAlias(unittest.TestCase):
    def test_strip_then_space_to_underscore(self):
        self.assertEqual(sanitize_alias("  AA 1 "), "AA_1")

    def test_plain_passthrough(self):
        self.assertEqual(sanitize_alias("plain"), "plain")


# --------------------------------------------------------------------------- #
# Seam 2: CIGAR walk in compare_sequences / compare_detail                    #
# --------------------------------------------------------------------------- #
class TestCompareSequences(unittest.TestCase):
    def test_identical_full_match(self):
        our = epi = "ACGTACGTAC"  # len 10
        hit = FakeHit(r_st=0, q_st=0, q_en=10, cigar=[(10, 0)], mlen=10, blen=10)
        with patch.object(benchmark, "_align_best", fake_align(hit)):
            res = compare_sequences(our, epi)
        self.assertEqual(res["snps"], 0)
        self.assertEqual(res["indel_bp"], 0)
        self.assertEqual(res["unaligned_bp"], 0)
        self.assertEqual(res["redundancy_bp"], 0)
        self.assertEqual(res["identity"], 1.0)
        self.assertTrue(res["aligned"])

    def test_single_mismatch_counts_one_snp(self):
        our = "ACGTACGTAC"
        epi = "ACGTTCGTAC"  # differs at index 4
        hit = FakeHit(r_st=0, q_st=0, q_en=10, cigar=[(10, 0)])
        with patch.object(benchmark, "_align_best", fake_align(hit)):
            res = compare_sequences(our, epi)
        self.assertEqual(res["snps"], 1)
        self.assertEqual(res["indel_bp"], 0)

    def test_insertion_op_counts_indel_bp(self):
        our = "ACGTACGT"       # short (len 8)
        epi = "ACGTACGTAC"     # long_ (len 10)
        # 3M 2I 3M: the 2I contributes 2 bp of indel
        hit = FakeHit(r_st=0, q_st=0, q_en=8, cigar=[(3, 0), (2, 1), (3, 0)])
        with patch.object(benchmark, "_align_best", fake_align(hit)):
            res = compare_sequences(our, epi)
        self.assertEqual(res["indel_bp"], 2)
        # the hit consumes only 6 of epi's 10 bases; the other 4 are missing from ours
        # (too short to be terminal redundancy), so they are a real difference
        self.assertEqual(res["unaligned_bp"], 4)
        self.assertEqual(res["redundancy_bp"], 2)  # abs(8 - 10)

    def test_redundancy_bp_is_pure_length_difference(self):
        our = "ACGTACGTAC"       # len 10
        epi = "ACGTACGTACGT"     # len 12
        hit = FakeHit(r_st=0, q_st=0, q_en=10, cigar=[(10, 0)])
        with patch.object(benchmark, "_align_best", fake_align(hit)):
            res = compare_sequences(our, epi)
        self.assertEqual(res["redundancy_bp"], 2)
        self.assertEqual(res["snps"], 0)
        self.assertTrue(res["aligned"])

    def test_deletion_op_counts_indel_bp(self):
        our = "ACGTGT"          # short (len 6): 4M, 2 deleted from long_, 2M
        epi = "ACGTACGT"        # long_ (len 8)
        # 4M 2D 2M: the 2D contributes 2 bp of indel and advances the ref (r += 2)
        # so the trailing 2M compares GT-vs-GT rather than sliding out of frame.
        hit = FakeHit(r_st=0, q_st=0, q_en=6, cigar=[(4, 0), (2, 2), (2, 0)])
        with patch.object(benchmark, "_align_best", fake_align(hit)):
            res = compare_sequences(our, epi)
        self.assertEqual(res["indel_bp"], 2)
        self.assertEqual(res["snps"], 0)          # D-branch r += length keeps M in frame
        self.assertEqual(res["unaligned_bp"], 0)
        self.assertEqual(res["redundancy_bp"], 2)  # abs(6 - 8)
        self.assertTrue(res["aligned"])

    def test_partial_hit_leaves_uncovered_tail_unaligned(self):
        our = "ACGTACGTAC"      # short (len 10)
        epi = "ACGTACGTACGTAC"  # long_ (len 14) so short == our
        # hit covers only the first 6 bases of the short seq (q_en=6 < len(short))
        hit = FakeHit(r_st=0, q_st=0, q_en=6, cigar=[(6, 0)])
        with patch.object(benchmark, "_align_best", fake_align(hit)):
            res = compare_sequences(our, epi)
        # short-side tail: len(short) - (q_en - q_st) = 10 - 6 = 4, plus the 14 - 6 = 8
        # long-side bases the hit never covered (missing, not redundancy) = 12
        self.assertEqual(res["unaligned_bp"], 12)
        self.assertEqual(res["snps"], 0)
        self.assertTrue(res["aligned"])

    def test_no_alignment_returns_failure_shape(self):
        our = "ACGT"            # short (len 4)
        epi = "ACGTACGT"        # long_ (len 8)
        with patch.object(benchmark, "_align_best", lambda q, r: None):
            res = compare_sequences(our, epi)
        self.assertFalse(res["aligned"])
        # No alignment => the whole short sequence is unaligned; it is NOT also counted as
        # substitutions (that double-count inflated the SNP total). snps must be 0, with
        # the difference carried entirely by unaligned_bp.
        self.assertEqual(res["snps"], 0)
        self.assertEqual(res["unaligned_bp"], 4)  # len(short)
        self.assertEqual(res["identity"], 0.0)
        self.assertEqual(res["redundancy_bp"], 4)

    def test_no_alignment_empty_short_is_all_zero(self):
        with patch.object(benchmark, "_align_best", lambda q, r: None):
            res = compare_sequences("", "ACGT")
        self.assertEqual((res["snps"], res["unaligned_bp"]), (0, 0))


class TestCompareDetail(unittest.TestCase):
    def test_empty_input_guard_skips_align(self):
        def boom(*a, **k):
            raise AssertionError("_align_best must not be called on empty input")

        with patch.object(benchmark, "_align_best", boom):
            res = compare_detail("", "ACGT")
        self.assertFalse(res["aligned"])
        self.assertEqual(res["variants"], [])
        self.assertIsNone(res["msa"])
        self.assertEqual(res["our_len"], 0)
        self.assertEqual(res["ref_len"], 4)

    def test_snp_variant_and_msa(self):
        our = "ACGTTCGT"   # differs from ref at index 4 (T vs A)
        ref = "ACGTACGT"
        hit = FakeHit(r_st=0, q_st=0, q_en=8, cigar=[(8, 0)], mlen=8, blen=8)
        with patch.object(benchmark, "_align_best", fake_align(hit)):
            res = compare_detail(our, ref)
        self.assertEqual(res["snps"], 1)
        self.assertEqual(
            res["variants"][0],
            {"pos": 5, "ref": "A", "alt": "T", "kind": "SNP"},
        )
        self.assertEqual(res["msa"]["ref_start"], 1)
        # base-for-base rows, no gaps for a pure-substitution alignment
        self.assertEqual(res["msa"]["ref"], "ACGTACGT")
        self.assertEqual(res["msa"]["qry"], "ACGTTCGT")

    def test_insertion_variant_and_gap_padding(self):
        our = "ACGTTTACGT"  # 4M, 2 inserted (TT), 4M
        ref = "ACGTACGT"
        hit = FakeHit(r_st=0, q_st=0, q_en=10, cigar=[(4, 0), (2, 1), (4, 0)])
        with patch.object(benchmark, "_align_best", fake_align(hit)):
            res = compare_detail(our, ref)
        self.assertEqual(res["indel_bp"], 2)
        self.assertEqual(
            res["variants"][0],
            {"pos": 5, "ref": "-", "alt": "TT", "kind": "INS", "len": 2},
        )
        self.assertIn("--", res["msa"]["ref"])   # reference padded across the insert
        self.assertEqual(res["msa"]["ref"], "ACGT--ACGT")
        self.assertEqual(res["msa"]["qry"], "ACGTTTACGT")

    def test_deletion_variant_and_gap_padding(self):
        our = "ACGTGT"       # 4M, 2 deleted from ref (AC), 2M
        ref = "ACGTACGT"
        hit = FakeHit(r_st=0, q_st=0, q_en=6, cigar=[(4, 0), (2, 2), (2, 0)])
        with patch.object(benchmark, "_align_best", fake_align(hit)):
            res = compare_detail(our, ref)
        self.assertEqual(res["indel_bp"], 2)
        self.assertEqual(
            res["variants"][0],
            {"pos": 5, "ref": "AC", "alt": "-", "kind": "DEL", "len": 2},
        )
        self.assertIn("--", res["msa"]["qry"])   # assembly padded across the deletion
        self.assertEqual(res["msa"]["ref"], "ACGTACGT")
        self.assertEqual(res["msa"]["qry"], "ACGT--GT")


# --------------------------------------------------------------------------- #
# Seam 3: filesystem-layout helpers                                           #
# --------------------------------------------------------------------------- #
class TestLayoutHelpers(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name)
        self.addCleanup(self._tmp.cleanup)

    def test_stage_root_per_barcode_layout(self):
        run = self.root / "run"
        (run / "bc" / "09_polish").mkdir(parents=True)
        self.assertEqual(benchmark._stage_root(run, "bc"), run / "bc")

    def test_stage_root_merged_layout(self):
        run = self.root / "run2"
        (run / "09_polish").mkdir(parents=True)  # no run2/bc subtree
        self.assertEqual(benchmark._stage_root(run, "bc"), run)

    def test_find_our_final_prefers_reorient_over_polish(self):
        run = self.root / "run"
        _write(run / "bc" / "09_polish" / "bc.fasta", ">x\nACGT\n")
        _write(run / "bc" / "10_reorient" / "bc.fasta", ">x\nACGT\n")
        self.assertEqual(
            benchmark._find_our_final(run, "bc"),
            run / "bc" / "10_reorient" / "bc.fasta",
        )

    def test_deliverable_dir_only_with_final_fasta(self):
        run = self.root / "run"
        self.assertIsNone(benchmark._deliverable_dir(run, "bc"))
        _write(run / "bc_bc" / "bc.final.fasta", ">x\nACGT\n")
        self.assertEqual(benchmark._deliverable_dir(run, "bc"), run / "bc_bc")

    def test_count_our_features_handles_quoted_commas(self):
        run = self.root / "run"
        # First record's quoted Description carries an EMBEDDED NEWLINE, so the record
        # spans two physical lines. csv.reader yields 2 data records (count 2), while a
        # naive `sum(1 for _ in fh) - 1` would see 4 physical lines and return 3 - so
        # this fixture actually exercises the CSV parser the module comment guards.
        csv_text = (
            "Feature,Description\n"
            'blaTEM,"resistance,\nbeta-lactam"\n'
            'ori,"origin, of replication"\n'
        )
        _write(run / "11_annotate" / "bc_pLann.csv", csv_text)
        self.assertEqual(benchmark._count_our_features(run, "bc"), 2)

    def test_count_our_features_missing_is_none(self):
        run = self.root / "run"
        run.mkdir()
        self.assertIsNone(benchmark._count_our_features(run, "bc"))

    def test_our_circular_from_reconcile_summary(self):
        run = self.root / "run"
        tsv = "barcode\tcircular\nbc\tyes\n"
        _write(run / "08_reconcile" / "reconcile_summary.tsv", tsv)
        self.assertEqual(benchmark._our_circular(run, "bc"), "yes")

    def test_our_circular_delivered_genbank_fallback(self):
        run = self.root / "run"
        _write(run / "bc_bc" / "bc.final.fasta", ">x\nACGT\n")
        _write(
            run / "bc_bc" / "bc.annotations.gbk",
            "LOCUS       bc  5000 bp  DNA  circular  SYN  01-JAN-2026\n//\n",
        )
        self.assertEqual(benchmark._our_circular(run, "bc"), "yes")

    def test_our_circular_delivered_genbank_linear(self):
        run = self.root / "run"
        _write(run / "bc_bc" / "bc.final.fasta", ">x\nACGT\n")
        _write(
            run / "bc_bc" / "bc.annotations.gbk",
            "LOCUS       bc  5000 bp  DNA  linear  SYN  01-JAN-2026\n//\n",
        )
        self.assertEqual(benchmark._our_circular(run, "bc"), "no")

    def test_our_circular_reconcile_barcode_not_found_is_empty(self):
        run = self.root / "run"
        # reconcile_summary.tsv exists but carries only a DIFFERENT barcode -> "" (not
        # a default 'yes'/'no'); pins the no-matching-row branch of the tsv path.
        tsv = "barcode\tcircular\nother\tyes\n"
        _write(run / "08_reconcile" / "reconcile_summary.tsv", tsv)
        self.assertEqual(benchmark._our_circular(run, "bc"), "")


def _rand(n, seed):
    import random
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


class TestStrictScoring(unittest.TestCase):
    """Real mappy alignments: bases missing from the assembly must count as differences.

    Before this, an assembly 1-4 bp shorter than the design (bases lost at the seam)
    scored as an exact match, and as CLEANER than EPI2ME in the head-to-head."""

    def setUp(self):
        try:
            import mappy  # noqa: F401
        except ImportError:
            self.skipTest("mappy not installed")
        self.design = _rand(5000, 1)

    def test_seam_truncation_is_missing_not_a_match(self):
        ours = self.design[:-2]                   # lost 2 bp at the seam
        d = compare_detail(ours, self.design, want_msa=True)
        self.assertEqual(d["missing_bp"], 2)
        self.assertEqual(d["indel_bp"], 2)
        self.assertEqual([v["kind"] for v in d["variants"]], ["DEL"])
        self.assertEqual(d["variants"][0]["ref"], self.design[-2:])
        self.assertIn(self.design[-2:], d["msa"]["ref"])
        self.assertFalse(benchmark.exact_match(ours, self.design))

    def test_rotated_reverse_complement_is_exact(self):
        from validation_engine.steps.reorient import revcomp
        ours = revcomp(self.design[1234:] + self.design[:1234])
        d = compare_detail(ours, self.design, want_msa=False)
        self.assertEqual((d["snps"], d["indel_bp"], d["unaligned_bp"], d["missing_bp"]), (0, 0, 0, 0))
        self.assertTrue(benchmark.exact_match(ours, self.design))

    def test_terminal_redundancy_is_not_exact(self):
        ours = self.design + self.design[:60]     # duplicated 60 bp seam
        self.assertFalse(benchmark.exact_match(ours, self.design))

    def test_case_insensitive(self):
        self.assertTrue(benchmark.exact_match(self.design.lower(), self.design))
        d = compare_detail(self.design[:2500].lower() + self.design[2500:], self.design,
                           want_msa=False)
        self.assertEqual(d["snps"], 0)

    def test_head_to_head_truncation_differs(self):
        epi = self.design
        ours = self.design[:-3]
        row = SampleRow(barcode="b", alias="a", expected_size=None, our_produced=True,
                        our_len=len(ours), epi_len=len(epi))
        m = compare_sequences(ours, epi)
        row.snps, row.indel_bp, row.unaligned_bp = m["snps"], m["indel_bp"], m["unaligned_bp"]
        self.assertEqual(m["unaligned_bp"], 3)
        self.assertEqual(_verdict(row), "DIFFERS")

    def test_head_to_head_epi_redundancy_is_cleaner(self):
        epi = self.design + self.design[:80]      # EPI2ME kept an 80 bp duplicated seam
        ours = self.design
        row = SampleRow(barcode="b", alias="a", expected_size=None, our_produced=True,
                        our_len=len(ours), epi_len=len(epi))
        m = compare_sequences(ours, epi)
        row.snps, row.indel_bp, row.unaligned_bp = m["snps"], m["indel_bp"], m["unaligned_bp"]
        self.assertEqual(m["unaligned_bp"], 0)
        self.assertEqual(_verdict(row), "CLEANER")


class TestMissingEndIsWhole(unittest.TestCase):
    """A reference end the assembly lacks was cut from the doubled reference past its end
    when the hit sat in the second copy: the DEL's bases came out short or empty, and the
    portal's alignment view drew a short reference row."""

    def test_the_missing_stretch_is_read_round_the_circle(self):
        import random
        from validation_engine.benchmark import compare_detail
        rng = random.Random(7)
        ref = "".join(rng.choice("ACGT") for _ in range(5000))
        for _ in range(40):
            s, e = rng.randint(1, 900), rng.randint(4100, 4999)
            d = compare_detail(ref[s:e], ref)            # both ends cut off
            dels = [v for v in d["variants"] if v["kind"] == "DEL"]
            self.assertTrue(dels, (s, e))
            self.assertEqual([len(v["ref"]) for v in dels], [v["len"] for v in dels], (s, e))
            self.assertEqual(len(d["msa"]["ref"]), len(d["msa"]["qry"]), (s, e))


if __name__ == "__main__":
    unittest.main(verbosity=2)
