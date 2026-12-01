"""QC says why a barcode has no sequence, and warns about what it could not check.

Errored barcodes vanished from qc_summary.tsv; a barcode the draw refused only said "no
assembly produced"; a reference supplied but not found for a barcode, or unusable, was
silently not checked; a damaged read file that was partly salvaged went unmentioned; and a
sample sheet written 'Barcode01' did not match the barcode01 folder in QC.

Run:  python -m unittest tests.test_qc_reasons -v
"""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from validation_engine import qc


def _published_run() -> Path:
    """A published run layout with no stage summaries yet."""
    d = Path(tempfile.mkdtemp())
    for sub in ("04_predict", "05_subsample", "08_reconcile", "09_polish", "12_variants",
                "14_heterogeneity"):
        (d / sub).mkdir()
    return d


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


class TestUnprocessedBarcodes(unittest.TestCase):
    def test_an_errored_barcode_is_listed_with_its_error(self):
        d = _published_run()
        _write(d / "barcodes" / "barcode07" / "_error.json",
               json.dumps({"error": "NoReadsError: only .bam files", "stage": "concat"}))
        rec = {r.barcode: r for r in qc.run(d)}["barcode07"]
        self.assertEqual(rec.verdict, "FAIL")
        self.assertTrue(any("concat" in r and "NoReadsError" in r for r in rec.reasons),
                        rec.reasons)

    def test_a_barcode_that_errors_after_polishing_fails(self):
        # it assembled, but annotate (or variants, support, ...) crashed, so the checks after
        # it never ran: judged on the partial outputs it passed with no reasons
        d = _assembled_run()
        _write(d / "barcodes" / "barcode01" / "_error.json",
               json.dumps({"error": "RuntimeError: plannotate not found", "stage": "annotate"}))
        rec = qc.run(d)[0]
        self.assertEqual(rec.verdict, "FAIL")
        self.assertTrue(any("annotate" in r and "plannotate not found" in r
                            for r in rec.reasons), rec.reasons)

    def test_a_low_coverage_barcode_says_so(self):
        d = _published_run()
        _write(d / "05_subsample" / "subsample_summary.tsv",
               "barcode\tpredicted_size\treads_in\tavailable_coverage\tstatus\n"
               "barcode09\t6361\t15\t12.4\tlow_coverage\n")
        rec = qc.run(d)[0]
        self.assertEqual(rec.verdict, "FAIL")
        self.assertTrue(any("too few reads" in r for r in rec.reasons), rec.reasons)

    def test_a_too_small_barcode_says_so(self):
        d = _published_run()
        _write(d / "05_subsample" / "subsample_summary.tsv",
               "barcode\tpredicted_size\treads_in\tavailable_coverage\tstatus\n"
               "barcode91\t900\t4000\t500\ttoo_small\n")
        rec = qc.run(d)[0]
        self.assertTrue(any("below the minimum plasmid size" in r for r in rec.reasons),
                        rec.reasons)
        # a fragment-heavy library lands here too: say what that usually means
        self.assertTrue(any("over-fragmented or very dilute" in r for r in rec.reasons),
                        rec.reasons)
        # and what to do: given the size, such a library can still assemble (a dilute Tn5
        # library of a 15.6 kb plasmid came out exact from 6 full-length reads once sized)
        self.assertTrue(any("give the expected size" in r for r in rec.reasons), rec.reasons)


def _assembled_run(extra_variant_status: str | None = None) -> Path:
    d = _published_run()
    _write(d / "04_predict" / "predicted_sizes.tsv",
           "barcode\tpredicted_size\tread_estimate\tsource\nbarcode01\t6361\t6361\treads\n")
    _write(d / "05_subsample" / "subsample_summary.tsv",
           "barcode\tachieved_coverage\tunique_coverage\tstatus\nbarcode01\t60\t150\tok\n")
    _write(d / "08_reconcile" / "reconcile_summary.tsv",
           "barcode\tconsensus_length\tcircular\tstatus\nbarcode01\t6361\tyes\tok\n")
    _write(d / "09_polish" / "polish_summary.tsv",
           "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\nbarcode01\t6361\t0\tok\t\n")
    _write(d / "09_polish" / "barcode01.fasta", ">barcode01\n" + "ACGTTGCAAG" * 636 + "A\n")
    if extra_variant_status:
        _write(d / "12_variants" / "variant_summary.tsv",
               "barcode\tstatus\tidentity\tn_snp\tn_ins\tn_del\n"
               f"barcode01\t{extra_variant_status}\t0\t0\t0\t0\n")
    return d


class TestWarnings(unittest.TestCase):
    # 1.3.5: a design asked for and not used is the sample's Validation, NOT COMPARED, with
    # why; it is no longer a QC warning
    def test_a_reference_not_found_is_not_compared(self):
        rec = qc.run(_assembled_run("reference_not_found"))[0]
        self.assertFalse(any("not checked against it" in r for r in rec.reasons), rec.reasons)
        self.assertEqual(rec.validation, "NOT_COMPARED")
        self.assertIn("no design matched this sample's name", rec.validation_reason)

    def test_an_unusable_reference_is_not_compared(self):
        rec = qc.run(_assembled_run("reference_unusable"))[0]
        self.assertFalse(any("could not be used" in r for r in rec.reasons), rec.reasons)
        self.assertEqual(rec.validation, "NOT_COMPARED")
        self.assertIn("could not be used", rec.validation_reason)

    def test_salvaged_chunks_are_named(self):
        d = _assembled_run()
        _write(d / "barcodes" / "barcode01" / "01_concat" / "salvaged_chunks.tsv",
               "chunk\treads_kept\terror\nchunk_3.fastq.gz\t2136\tEOFError: truncated\n")
        rec = qc.run(d)[0]
        self.assertTrue(any("chunk_3.fastq.gz" in r and "2136" in r for r in rec.reasons),
                        rec.reasons)


_HET_HDR = ("barcode\tverdict\tminority_fraction\tpurity\tn_variable\treads_phased\tn_peaks\t"
            "status\tsecond_species_share\treads_informative\treads_explained\t"
            "foreign_coherent\n")


class TestTooFewReadsToCheckForAMixture(unittest.TestCase):
    """A mixture check that had too few reads to decide used to fall through to PASS."""

    def _run(self, row):
        d = _assembled_run()
        _write(d / "14_heterogeneity" / "heterogeneity_summary.tsv", _HET_HDR + row + "\n")
        return qc.run(d)[0]

    def test_no_reads_for_the_mixed_clone_check(self):
        rec = self._run("barcode01\tundetermined\t\t\t0\t0\t1\tno_reads\t\t\t\t")
        self.assertTrue(any("could not check for a mixed clone" in r for r in rec.reasons),
                        rec.reasons)

    def test_too_few_reads_across_the_varying_positions(self):
        rec = self._run("barcode01\thomogeneous\t0.1\t0.9\t5\t31\t1\tok\t0.0\t400\t400\t")
        self.assertTrue(any("31 reads" in r and "mixed clone" in r for r in rec.reasons),
                        rec.reasons)

    def test_too_few_plasmid_length_reads_for_a_second_plasmid(self):
        rec = self._run("barcode01\thomogeneous\t0\t1\t0\t0\t1\tok\t0.3\t22\t15\t")
        self.assertTrue(any("22 plasmid-length reads" in r and "second plasmid" in r
                            for r in rec.reasons), rec.reasons)

    def test_a_clear_second_plasmid_is_called_from_25_reads(self):
        # barcode17 at 30x: 8 of 30 plasmid-length reads from another molecule
        rec = self._run("barcode01\thomogeneous\t0\t1\t0\t0\t1\tok\t0.2667\t30\t22\t")
        self.assertTrue(any("not a single plasmid" in r for r in rec.reasons), rec.reasons)

    def test_a_share_near_the_line_is_a_warning_not_a_fail(self):
        # barcode26 FBC24981 at 30x: 4 of 32 (13%), but 7.8% at full coverage: too few reads
        # to FAIL on, and it passed without a word (final scan item 4)
        rec = self._run("barcode01\thomogeneous\t0\t1\t0\t0\t1\tok\t0.125\t32\t28\t")
        self.assertFalse(any("not a single plasmid" in r for r in rec.reasons), rec.reasons)
        self.assertIn("possible second plasmid: about 12% of 32 plasmid-length reads come from "
                      "a different molecule, too few reads to be sure", rec.reasons)

    def test_no_share_above_the_line_passes_at_any_read_count(self):
        for n in (1, 10, 24, 25, 30, 40, 49, 50, 200):
            for share in (0.11, 0.15, 0.24, 0.5):
                k = max(1, round(share * n))
                rec = self._run(f"barcode01\thomogeneous\t0\t1\t0\t0\t1\tok\t{k / n}\t{n}\t"
                                f"{n - k}\t")
                if k / n > 0.10:
                    self.assertTrue(any("plasmid" in r for r in rec.reasons), (n, k, rec.reasons))

    def test_the_same_share_from_many_reads_is_still_a_warning(self):
        # 1.2 #24: 12.5% of 320 reads has a 95% interval reaching below 10%
        rec = self._run("barcode01\thomogeneous\t0\t1\t0\t0\t1\tok\t0.125\t320\t280\t")
        self.assertFalse(any("not a single plasmid" in r for r in rec.reasons), rec.reasons)
        self.assertIn("possible second plasmid: about 12% of 320 plasmid-length reads come from "
                      "a different molecule, too close to the 10% line to be sure", rec.reasons)

    def test_a_clear_share_from_many_reads_fails(self):
        rec = self._run("barcode01\thomogeneous\t0\t1\t0\t0\t1\tok\t0.2\t320\t256\t")
        self.assertTrue(any("not a single plasmid" in r for r in rec.reasons), rec.reasons)

    def test_a_clean_30x_sample_is_not_warned(self):
        rec = self._run("barcode01\thomogeneous\t0\t1\t0\t0\t1\tok\t0.0\t34\t34\t")
        self.assertFalse(any("second plasmid" in r for r in rec.reasons), rec.reasons)

    def test_the_confidence_bound(self):
        self.assertAlmostEqual(qc._lower_bound(8, 30), 0.123, places=3)
        self.assertAlmostEqual(qc._lower_bound(4, 32), 0.035, places=3)
        self.assertEqual(qc._lower_bound(0, 30), 0.0)

    def test_a_clean_clone_with_nothing_varying_is_not_warned(self):
        # no candidate positions is a negative result, not an undetermined one
        rec = self._run("barcode01\thomogeneous\t0\t1\t0\t0\t1\tok\t0.0\t400\t400\t")
        self.assertFalse(any("mixed clone" in r or "second plasmid" in r for r in rec.reasons),
                         rec.reasons)


_SV_HDR = ("barcode\tverdict\tn_events\ttop_kind\ttop_pos\ttop_len\ttop_fraction\tstatus\t"
           "seam_reads\tmean_depth\tcircular\tseam_at\tfull_span_reads\ttop_confident\t"
           "any_confident\n")


class TestTooFewReadsForTheStructuralCheck(unittest.TestCase):
    """A structural check with too few reads to judge said nothing, so the sample passed as
    if it had been checked (1.0 re-scan E1)."""

    def _run(self, row):
        d = _assembled_run()
        _write(d / "15_structural" / "structural_summary.tsv", _SV_HDR + row + "\n")
        return qc.run(d)[0]

    def test_below_the_depth_floor(self):
        rec = self._run("barcode01\tundetermined\t0\t\t\t\t\tlow_depth\t1\t2.4\t\t1\t0\t\t")
        self.assertIn("could not check for structural variants: only 2x of reads aligned to "
                      "the sequence", rec.reasons)
        self.assertNotEqual(rec.verdict, "PASS")

    def test_no_reads_aligned(self):
        rec = self._run("barcode01\tclean\t0\t\t\t\t\tno_reads\t0\t0.0\t\t1\t0\t\t")
        self.assertIn("could not check for structural variants: no reads aligned to the "
                      "sequence", rec.reasons)

    def test_a_checked_sample_is_not_warned(self):
        rec = self._run("barcode01\tclean\t0\t\t\t\t\tok\t150\t200.0\tyes\t1\t120\t\t")
        self.assertFalse(any("structural" in r for r in rec.reasons), rec.reasons)


class TestChecksSwitchedOff(unittest.TestCase):
    """Turning the mixed-clone or the structural check off in a configuration removed their
    FAILs and WARNs, and the sample could PASS without saying so (final scan item 9)."""

    def _run(self, **settings):
        d = _assembled_run()
        from validation_engine.config import PipelineConfig, QC_SETTINGS
        qs = {k: getattr(PipelineConfig(), k) for k in QC_SETTINGS}
        qs.update(settings)
        _write(d / "qc_config.json", json.dumps({"target_coverage": 60, "qc_settings": qs}))
        return qc.run(d)[0]

    def test_the_mixed_clone_check_off_is_said(self):
        rec = self._run(het_enabled=False)
        self.assertIn("the mixed-clone and second-plasmid checks were switched off in this "
                      "run's settings", rec.reasons)

    def test_the_structural_check_off_is_said(self):
        rec = self._run(structural_enabled=False)
        self.assertIn("the structural-variant and read-based circularity checks were switched "
                      "off in this run's settings", rec.reasons)

    def test_the_tandem_check_off_is_said(self):
        # the only setting that otherwise lets a doubled or collapsed repeat PASS unremarked
        d = _assembled_run()
        from validation_engine.config import PipelineConfig, QC_SETTINGS
        qs = {k: getattr(PipelineConfig(), k) for k in QC_SETTINGS}
        _write(d / "qc_config.json", json.dumps({"target_coverage": 60, "qc_settings": qs,
                                                 "qc_disable_tandem_fail": True}))
        rec = qc.run(d)[0]
        self.assertIn("the tandem-repeat (concatemer and duplicate) check was switched off in "
                      "this run's settings", rec.reasons)
        self.assertNotEqual(rec.verdict, "PASS")

    def test_defaults_say_nothing(self):
        rec = self._run()
        self.assertFalse(any("switched off" in r for r in rec.reasons), rec.reasons)

    def test_the_consensus_read_filters_count_as_qc_settings(self):
        from validation_engine.config import QC_SETTINGS
        for key in ("align_min_mapq", "align_min_identity", "align_min_read_frac",
                    "refine_use_all_reads", "refine_max_coverage"):
            self.assertIn(key, QC_SETTINGS)


class TestDefaultMedakaModel(unittest.TestCase):
    """Reads whose headers don't name their basecaller model are polished with the R10.4.1
    bacterial model by default; the report said nothing about it."""

    def _run(self, model):
        d = _assembled_run()
        _write(d / "09_polish" / "polish_summary.tsv",
               "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\tmodel\n"
               f"barcode01\t6361\t0\tok\t\t{model}\n")
        return qc.run(d)[0]

    def test_a_model_chosen_by_default_is_a_warning(self):
        from validation_engine.steps.polish import _BACTERIAL_MODEL
        rec = self._run(f"bacterial methylation ({_BACTERIAL_MODEL})")
        self.assertTrue(any(_BACTERIAL_MODEL in r and "don't name" in r for r in rec.reasons),
                        rec.reasons)

    def test_r9_reads_say_so(self):
        from validation_engine.steps.polish import _BACTERIAL_MODEL
        rec = self._run(f"bacterial methylation ({_BACTERIAL_MODEL}) on R9 reads")
        self.assertTrue(any("R9-chemistry reads" in r and "may introduce errors" in r
                            for r in rec.reasons), rec.reasons)

    def test_a_model_the_reads_name_is_not(self):
        rec = self._run("bacterial methylation (--bacteria)")
        self.assertFalse(any("Medaka" in r or "model" in r for r in rec.reasons), rec.reasons)


class TestR9Reads(unittest.TestCase):
    def test_r9_headers_are_noticed(self):
        from validation_engine.steps.polish import _r9_note
        d = Path(tempfile.mkdtemp())
        r9, r10 = d / "r9.fastq", d / "r10.fastq"
        r9.write_text("@a basecall_model_version_id=dna_r9.4.1_450bps_hac\nACGT\n+\nIIII\n")
        r10.write_text("@a basecall_model_version_id=dna_r10.4.1_e8.2_400bps_sup@v5.0.0\n"
                       "ACGT\n+\nIIII\n")
        self.assertEqual((_r9_note(r9), _r9_note(r10)), (" on R9 reads", ""))


class TestSampleSheetMatching(unittest.TestCase):
    def test_sheet_barcodes_match_folders_ignoring_case_and_padding(self):
        d = _assembled_run()
        sheet = d / "sheet.csv"
        sheet.write_text("barcode,alias,approx_size\nBarcode1,pUC-test,6361\n")
        rec = qc.run(d, sheet)[0]
        self.assertEqual((rec.barcode, rec.alias, rec.expected_size), ("barcode01", "pUC-test", 6361))


class TestNoEmDashes(unittest.TestCase):
    def test_reasons_use_plain_punctuation(self):
        recs = [
            qc.QCRecord("b", assembled=True, length=5000, read_estimate=2000, expected_size=5000,
                        tandem_copies=2, tandem_unit=2500, features=0, coverage=10,
                        unique_coverage=11, target_coverage=60, consensus_depth=5,
                        agree_columns=100, low_agree_columns=50, polish_failed=True),
        ]
        for r in recs:
            qc.evaluate(r)
            for reason in r.reasons:
                self.assertNotIn("—", reason, reason)


if __name__ == "__main__":
    unittest.main()
