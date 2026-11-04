"""Unit tests for the per-barcode pipeline finalisation helpers.

These cover the pure filesystem / parsing seams of ``validation_engine.pipeline``
that need no bio tools: the summary-TSV merge, the final-stats reader (final
FASTA length + circularity + agreement from the reconcile summary), the QC-config
writer, the FASTQ presence probe, and ``publish`` (which collects isolated
per-barcode subtrees back into the canonical top-level layout). Every fixture is
built in a tmpdir and the target functions are called directly; the bio-tool
orchestration (``run_barcode`` / ``_run_barcode_task``) is intentionally out of
scope because it imports the real step modules directly.

Run:  python -m unittest tests.test_pipeline -v
"""

from __future__ import annotations

import json
import random
import shutil
import tempfile
import unittest
from pathlib import Path

from validation_engine.config import PipelineConfig
from validation_engine.pipeline import (
    _final_stats,
    _has_fastq,
    _merge_tsv,
    _write_qc_config,
    publish,
)

RND = random.Random(1234)


def _seq(n: int) -> str:
    """Deterministic DNA string of exactly *n* bases."""
    return "".join(RND.choice("ACGT") for _ in range(n))


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _fasta(path: Path, name: str, seq: str) -> Path:
    return _write(path, f">{name}\n{seq}\n")


class _TmpCase(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = Path(tempfile.mkdtemp(prefix="plasval_pipeline_"))

    def tearDown(self) -> None:
        shutil.rmtree(self.tmp, ignore_errors=True)


class TestMergeTsv(_TmpCase):
    def test_concatenates_shared_header_once_missing_skipped(self):
        a = _write(self.tmp / "a.tsv", "h1\th2\n1\t2")          # no trailing newline
        b = _write(self.tmp / "b.tsv", "h1\th2\n3\t4\n")        # trailing newline
        missing = self.tmp / "nope.tsv"                         # does not exist
        dest = self.tmp / "out" / "merged.tsv"

        _merge_tsv([a, b, missing], dest)

        # header written once, both data rows kept, blank trailing line dropped.
        self.assertEqual(dest.read_text(encoding="utf-8"), "h1\th2\n1\t2\n3\t4\n")

    def test_embedded_blank_data_line_dropped(self):
        # an interior blank line (not just a trailing one) must be dropped by the
        # `if line.strip()` guard, not carried through into the merged body.
        src = _write(self.tmp / "c.tsv", "h1\th2\n1\t2\n\n3\t4\n")
        dest = self.tmp / "out" / "merged.tsv"

        _merge_tsv([src], dest)

        self.assertEqual(dest.read_text(encoding="utf-8"), "h1\th2\n1\t2\n3\t4\n")

    def test_all_sources_missing_is_noop(self):
        dest = self.tmp / "out" / "merged.tsv"
        _merge_tsv([self.tmp / "x.tsv", self.tmp / "y.tsv"], dest)
        # early return: destination file is never created.
        self.assertFalse(dest.exists())
        self.assertFalse(dest.parent.exists())


class TestFinalStats(_TmpCase):
    def _reconcile(self, subtree: Path, agreement: str, circular: str, barcode: str = "bc"):
        _write(
            subtree / "08_reconcile" / "reconcile_summary.tsv",
            f"barcode\tagreement\tcircular\n{barcode}\t{agreement}\t{circular}\n",
        )

    def test_happy_path_polish_only(self):
        subtree = self.tmp / "bc"
        _fasta(subtree / "09_polish" / "bc.fasta", "bc", _seq(8))
        self._reconcile(subtree, agreement="4/9", circular="yes")

        self.assertEqual(_final_stats(subtree, "bc"), (True, 8, True, "4/9"))

    def test_repolish_wins_and_circular_no(self):
        subtree = self.tmp / "bc"
        _fasta(subtree / "09_polish" / "bc.fasta", "bc", _seq(8))
        _fasta(subtree / "10b_polish" / "bc.fasta", "bc", _seq(12))   # higher priority
        self._reconcile(subtree, agreement="7/9", circular="no")

        # 10b_polish (12 bp) wins over 09_polish (8 bp); circular=no -> False.
        self.assertEqual(_final_stats(subtree, "bc"), (True, 12, False, "7/9"))

    def test_reads_across_the_ends_decide_circularity_as_in_qc(self):
        # the CLI printed "non-circular" beside a QC that said circular (bench barcode35)
        subtree = self.tmp / "bc"
        _fasta(subtree / "09_polish" / "bc.fasta", "bc", _seq(8))
        self._reconcile(subtree, agreement="4/9", circular="no")
        _write(subtree / "15_structural" / "structural_summary.tsv",
               "barcode\tverdict\tseam_reads\tmean_depth\tcircular\nbc\tclean\t70\t80\tyes\n")
        self.assertEqual(_final_stats(subtree, "bc"), (True, 8, True, "4/9"))
        _write(subtree / "15_structural" / "structural_summary.tsv",
               "barcode\tverdict\tseam_reads\tmean_depth\tcircular\nbc\tclean\t1\t2\t\n")
        self.assertEqual(_final_stats(subtree, "bc")[2], False)     # too few reads: the flag

    def test_reorient_middle_tier_wins_over_polish(self):
        subtree = self.tmp / "bc"
        _fasta(subtree / "09_polish" / "bc.fasta", "bc", _seq(8))
        _fasta(subtree / "10_reorient" / "bc.fasta", "bc", _seq(15))  # middle tier
        self._reconcile(subtree, agreement="5/9", circular="yes")

        # 10_reorient is checked before 09_polish, so its (rotated) length wins
        # even with no repolish output present.
        self.assertEqual(_final_stats(subtree, "bc"), (True, 15, True, "5/9"))

    def test_final_fasta_suffix_fallback(self):
        # a .fa file (no .fasta present) is found via the suffix fallback loop.
        fa_tree = self.tmp / "fa_bc"
        _fasta(fa_tree / "09_polish" / "bc.fa", "bc", _seq(11))
        self._reconcile(fa_tree, agreement="6/9", circular="no")
        self.assertEqual(_final_stats(fa_tree, "bc"), (True, 11, False, "6/9"))

        # a .fna file (last suffix) is likewise found.
        fna_tree = self.tmp / "fna_bc"
        _fasta(fna_tree / "10b_polish" / "bc.fna", "bc", _seq(14))
        self._reconcile(fna_tree, agreement="8/9", circular="yes")
        self.assertEqual(_final_stats(fna_tree, "bc"), (True, 14, True, "8/9"))

    def test_selects_matching_barcode_row(self):
        # reconcile_summary can carry multiple barcodes; the queried barcode's row
        # must be selected regardless of position (not "first data row" / "last row").
        for i, rows in enumerate((
            "other\t9/9\tno\nbc\t4/9\tyes\n",   # bc is the SECOND data row
            "bc\t4/9\tyes\nother\t9/9\tno\n",   # bc is the FIRST data row
        )):
            subtree = self.tmp / f"bc{i}"
            _fasta(subtree / "09_polish" / "bc.fasta", "bc", _seq(8))
            _write(
                subtree / "08_reconcile" / "reconcile_summary.tsv",
                "barcode\tagreement\tcircular\n" + rows,
            )
            # picks bc's row (4/9, yes) — never the 'other' row (9/9, no).
            self.assertEqual(_final_stats(subtree, "bc"), (True, 8, True, "4/9"))

    def test_no_assembly_uses_reconcile_values(self):
        subtree = self.tmp / "bc"
        self._reconcile(subtree, agreement="2/9", circular="yes")

        # No final FASTA anywhere -> produced False, length None, but tsv values kept.
        self.assertEqual(_final_stats(subtree, "bc"), (False, None, True, "2/9"))

    def test_no_assembly_and_no_reconcile(self):
        subtree = self.tmp / "bc"
        subtree.mkdir(parents=True, exist_ok=True)   # empty subtree, no summary at all

        self.assertEqual(_final_stats(subtree, "bc"), (False, None, False, ""))


class TestWriteQcConfig(_TmpCase):
    def test_writes_documented_keys_and_values(self):
        cfg = PipelineConfig(target_coverage=42.0, report_assembly=False)
        _write_qc_config(self.tmp, cfg)

        payload = json.loads((self.tmp / "qc_config.json").read_text(encoding="utf-8"))

        # values reflect the (possibly overridden) config.
        self.assertEqual(payload["target_coverage"], 42.0)
        self.assertIs(payload["report_assembly"], False)
        # untouched defaults carried through verbatim.
        self.assertEqual(payload["qc_size_window_lo"], 0.8)
        self.assertEqual(payload["qc_size_window_hi"], 1.5)
        self.assertEqual(payload["min_quality"], 9.0)
        self.assertEqual(payload["refine_min_agreement"], 0.7)
        # which reads refine took, for the report's section subtitle
        self.assertEqual((payload["refine_selection"], payload["refine_strand_x"]), ("v3", 600.0))
        self.assertIs(payload["report_read_qc"], True)
        # every setting that changes QC, for the report's non-default note
        self.assertEqual(payload["qc_settings"]["target_coverage"], 42.0)
        self.assertEqual(payload["qc_settings"]["support_min_identity"], 0.7)

        # the full documented key set is present.
        self.assertEqual(
            set(payload),
            {
                "qc_predict_size_warn",
                "qc_size_window_lo",
                "qc_size_window_hi",
                "qc_min_agree_columns",
                "target_coverage",
                "min_quality",
                "refine_min_agreement",
                "refine_selection",
                "refine_strand_x",
                "refine_max_coverage",
                "qc_disable_tandem_fail",
                "qc_min_consensus_depth",
                "qc_settings",
                "preset",       # 1.3.1: the preset, and the checks it didn't run
                "not_run",
                "report_read_qc",
                "report_assembly",
                "report_annotation",
                "report_base_support",
            },
        )


class TestHasFastq(_TmpCase):
    def test_empty_dir_false_and_with_fastq_true(self):
        empty = self.tmp / "empty"
        empty.mkdir()
        self.assertFalse(_has_fastq(empty))

        with_fq = self.tmp / "reads"
        with_fq.mkdir()
        _write(with_fq / "x.fastq", "@r\nACGT\n+\n####\n")
        self.assertTrue(_has_fastq(with_fq))

    def test_missing_directory_false(self):
        self.assertFalse(_has_fastq(self.tmp / "does_not_exist"))


class TestPublish(_TmpCase):
    def test_merges_summaries_and_copies_artifacts(self):
        out = self.tmp / "out"
        bc1 = out / "barcodes" / "bc1"
        bc2 = out / "barcodes" / "bc2"

        # distinct per-barcode stats rows under a shared header.
        _write(bc1 / "03_trim" / "stats.tsv", "barcode\treads\nbc1\t100\n")
        _write(bc2 / "03_trim" / "stats.tsv", "barcode\treads\nbc2\t200\n")

        # both barcodes carry a polish_summary (merged in step 1); bc1 also has a
        # polished FASTA artifact (copied in step 2) alongside its summary (excluded).
        _write(bc1 / "09_polish" / "polish_summary.tsv", "barcode\tlen\nbc1\t8\n")
        _write(bc2 / "09_polish" / "polish_summary.tsv", "barcode\tlen\nbc2\t9\n")
        _fasta(bc1 / "09_polish" / "bc1.fasta", "bc1", _seq(8))

        publish(out)

        # summary merged: one header, both barcodes' rows (bc1 sorts before bc2).
        self.assertEqual(
            (out / "03_trim" / "stats.tsv").read_text(encoding="utf-8"),
            "barcode\treads\nbc1\t100\nbc2\t200\n",
        )
        # the non-summary artifact is copied up; the summary TSV is not copied as an artifact.
        self.assertTrue((out / "09_polish" / "bc1.fasta").is_file())
        self.assertEqual(
            (out / "09_polish" / "bc1.fasta").read_text(encoding="utf-8"),
            (bc1 / "09_polish" / "bc1.fasta").read_text(encoding="utf-8"),
        )
        # the _KNOWN_SUMMARIES exclusion held: the merged two-row summary survives,
        # i.e. no per-barcode raw polish_summary.tsv was copied over it in step 2.
        self.assertEqual(
            (out / "09_polish" / "polish_summary.tsv").read_text(encoding="utf-8"),
            "barcode\tlen\nbc1\t8\nbc2\t9\n",
        )

    def test_no_barcodes_dir_is_noop(self):
        out = self.tmp / "out"
        out.mkdir()
        publish(out)
        # nothing created when there is no barcodes/ subtree.
        self.assertEqual(list(out.iterdir()), [])


if __name__ == "__main__":
    unittest.main(verbosity=2)
