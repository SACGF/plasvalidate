"""What the report says must match what the run did.

Each case below was a report reading something other than the run's own summaries:
  * with annotation switched off the report never finished and showed a red
    "Genes annotated: none found" while QC passed;
  * the checklist said "3/3 agreement" for every circular plasmid;
  * "Length agreement" counted only the assemblies that produced a contig, so 2 of 6
    attempts read as "2/2";
  * the headline "Sequencing depth" was the per-subsample draw (~60x), not the sample's
    depth, and the depth check compared that draw with the target it was drawn to;
  * a primary miniasm assembly was labelled "(fallback)", the read-guided consensus showed
    its internal name "read-poa", and the methods text named Flye whatever ran.

The fixture rows are copied from a real run (bench_mini FBC24981 barcode01) and edited
per case. Tool-free: generate_report.extract only needs validation_engine.qc.

Run:  python -m unittest tests.test_wsf_report_text -v
"""

from __future__ import annotations

import json
import random
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from plasvalidate.report import generate_report as gr

BC = "barcode01"

_TRIM = ("barcode\treads_in\treads_out\tfrac_kept\tbases_in\tbases_out\tmean_len_in\t"
         "mean_len_out\tmean_q_in\tmean_q_out\n"
         f"{BC}\t13468\t13211\t0.9809\t56584433\t56333570\t4201.4\t4264.1\t23.28\t23.59\n")
_PREDICT = ("barcode\tpredicted_size\tpeak_count\ttotal_reads\tmultimer\tsource\tread_estimate\n"
            f"{BC}\t6346\t6314\t11816\tno\treads\t6346\n")
_SUB_HDR = ("barcode\tpredicted_size\treads_in\treads_windowed\twindowed\tavailable_coverage\t"
            "status\tn_subsamples\treads_per_subsample\tachieved_coverage\tunique_coverage\t"
            "unique_reads\n")
_RECON_HDR = ("barcode\tsubsample_lengths\tconsensus_length\tcircular\tagreement\tstatus\t"
              "subsample_names\tassembler\n")
_REFINE = ("barcode\tdraft_length\tlength\treads_in_window\treads_used\tmean_agreement\t"
           "min_agreement\tmean_depth\tsubs\tinserted_bp\tdeleted_bp\ttrimmed\tlow_agreement\t"
           "covered\tstatus\n"
           f"{BC}\t6361\t6361\t1552\t1357\t0.9968\t0.9418\t995.7\t0\t0\t0\t0\t0\t6361\tok\n")
_POLISH_HDR = "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\tmodel\treads_sampled\n"


def _build(tmp: Path, *, annotation=True, annotated=True, n_features=5, support=True,
           read_qc=True, assembly=True, base_support=True,
           lengths="6361,6361,6361,6361", agreement="4/4",
           names=f"{BC}.sub10,{BC}.sub11,{BC}.sub1,{BC}.sub4", assembler="miniasm",
           available_coverage="8877.0", achieved="60.5", reorient_status="no_gene",
           provenance=None, stages=True, seq=None, het=False, split_sites="",
           het_verdict="homogeneous", finished=True, second_plasmid="",
           qc_settings=None, het_informative=400, het_phased=200, recon_status="ok",
           repeat_collapse=None, polish_model="bacterial methylation (--bacteria)",
           ref_status=None, approx=None, extra_config=None, salvaged=None) -> Path:
    run = tmp / BC
    run.mkdir(parents=True)
    if finished:                       # the pipeline writes it when the barcode is over
        (run / "_timings.json").write_text('{"spans": []}')
    (run / "qc_config.json").write_text(json.dumps({
        "target_coverage": 60.0, "min_quality": 9.0, "refine_min_agreement": 0.7,
        "report_read_qc": read_qc, "report_assembly": assembly,
        "report_annotation": annotation, "report_base_support": base_support,
        **({"qc_settings": qc_settings} if qc_settings is not None else {}),
        **(extra_config or {})}))
    (run / "01_concat").mkdir()
    (run / "01_concat" / "freed_summary.tsv").write_text("barcode\tfiles_freed\tbytes_freed\n")
    if salvaged:
        (run / "01_concat" / "salvaged_chunks.tsv").write_text(
            "barcode\tchunk\treads_kept\n" + "".join(f"{BC}\t{name}\t{n}\n"
                                                     for name, n in salvaged))
    (run / "03_trim").mkdir()
    (run / "03_trim" / "stats.tsv").write_text(_TRIM)
    (run / "04_predict").mkdir()
    (run / "04_predict" / "predicted_sizes.tsv").write_text(_PREDICT)
    if provenance is not None:
        (run / "provenance.json").write_text(json.dumps(provenance))
    if not stages:
        return run
    (run / "05_subsample").mkdir()
    (run / "05_subsample" / "subsample_summary.tsv").write_text(
        _SUB_HDR + f"{BC}\t6346\t13211\t13211\tno\t{available_coverage}\tok\t12\t"
        f"93,87,87,90\t{achieved}\t695.1\t1024\n")
    (run / "06_assemble").mkdir()
    (run / "06_assemble" / "assembly_summary.tsv").write_text(
        "barcode\tn_contigs\tlength\tcircular\n" f"{BC}.sub10\t1\t6361\tyes\n")
    (run / "08_reconcile").mkdir()
    (run / "08_reconcile" / "reconcile_summary.tsv").write_text(
        _RECON_HDR.rstrip("\n") + ("\trepeat_collapse\n" if repeat_collapse else "\n")
        + f"{BC}\t{lengths}\t6361\tyes\t{agreement}\t{recon_status}\t{names}\t{assembler}"
        + (f"\t{repeat_collapse}\n" if repeat_collapse else "\n"))
    (run / "08b_refine").mkdir()
    (run / "08b_refine" / "refine_summary.tsv").write_text(_REFINE)
    (run / "09_polish").mkdir()
    if seq is None:
        rnd = random.Random(1)
        seq = "".join(rnd.choice("ACGT") for _ in range(6361))
    (run / "09_polish" / "polish_summary.tsv").write_text(
        _POLISH_HDR + f"{BC}\t{len(seq)}\t0\tok\t\t{polish_model}\t575\n")
    (run / "09_polish" / f"{BC}.fasta").write_text(f">{BC}\n{seq}\n")
    (run / "10_reorient").mkdir()
    (run / "10_reorient" / "reorient_summary.tsv").write_text(
        "barcode\tlength\tref_coverage\tstatus\n" f"{BC}\t6361\t0.00\t{reorient_status}\n")
    if annotation and annotated:
        ann = run / "11_annotate"
        ann.mkdir()
        (ann / "annotation_summary.tsv").write_text(
            "barcode\tn_features\tgbk\thtml\tstatus\n"
            f"{BC}\t{n_features}\t{BC}_pLann.gbk\t{BC}_pLann.html\tok\n")
        rows = "".join(f"f{i},CDS,{i * 100 + 1},{i * 100 + 50},1,100.0,,50,100.0\n"
                       for i in range(n_features))
        (ann / f"{BC}_pLann.csv").write_text(
            "Feature,Type,start location,end location,strand,percent identity,Description,"
            "length of found feature,percent match length\n" + rows)
        (ann / f"{BC}_pLann.gbk").write_text("LOCUS x\n")
        (ann / f"{BC}_pLann.html").write_text("<html></html>\n")
    if support:
        sup = run / "13_support"
        sup.mkdir()
        (sup / "support_summary.tsv").write_text(
            "barcode\tlength\treads_total\treads_used\tmean_depth\tstatus\treads_sampled\t"
            "max_depth\tsplit_sites\n"
            f"{BC}\t6361\t13211\t2333\t1741.4\tok\t2643\t2000\t{split_sites}\n")
        (sup / f"{BC}.base_support.tsv").write_text(
            "pos\tbase\tdepth\tA\tC\tG\tT\tmd\n" + "".join(
                f"{i}\t{b}\t10\t{10 if b == 'A' else 0}\t{10 if b == 'C' else 0}\t"
                f"{10 if b == 'G' else 0}\t{10 if b == 'T' else 0}\t0\n"
                for i, b in enumerate(seq)))
    if ref_status:
        (run / "12_variants").mkdir()
        (run / "12_variants" / "variant_summary.tsv").write_text(
            f"barcode\tstatus\n{BC}\t{ref_status}\n")
    if het:
        (run / "14_heterogeneity").mkdir()
        (run / "14_heterogeneity" / "heterogeneity_summary.tsv").write_text(
            "barcode\tverdict\tminority_fraction\tpurity\tn_variable\treads_phased\tn_peaks\t"
            "status\tsecond_species_share\treads_informative\treads_explained\t"
            "foreign_coherent\n" f"{BC}\t{het_verdict}\t"
            f"{'0.3' if het_verdict == 'mixed' else '0.0'}\t1.0\t4\t{het_phased}\t1\tok\t"
            f"{second_plasmid or '0.0'}\t{het_informative}\t300\t\n")
    return run


def _extract(**kw):
    approx = kw.pop("approx", None)
    tmp = Path(tempfile.mkdtemp())
    run = _build(tmp, **kw)
    sheet = None
    if approx:
        sheet = tmp / "sheet.csv"
        sheet.write_text(f"barcode,alias,approx_size\n{BC},{BC},{approx}\n")
    return gr.extract(run, BC, sheet)


def _check(data, label):
    for item in data["checks"]["items"]:
        if item[0] == label:
            return item
    return None


class AnnotationOffTest(unittest.TestCase):
    def test_report_completes_when_annotation_is_off(self):
        d = _extract(annotation=False)
        self.assertTrue(d["_done"])
        self.assertNotIn("Annotate", [s["label"] for s in d["progress"]])

    def test_no_failing_genes_row_when_annotation_is_off(self):
        d = _extract(annotation=False)
        self.assertIsNone(_check(d, "Genes annotated"))

    def test_deliverables_are_only_the_files_that_exist(self):
        d = _extract(annotation=False)
        self.assertTrue(d["deliverables"]["ready"])
        # the dot plot is drawn from the sequence, so export writes it as a file too (1.3.2, #49)
        self.assertEqual([f["ext"] for f in d["deliverables"]["files"]], ["FASTA", "FASTQ", "SVG"])

    def test_the_untested_size_warn_is_listed_under_other_warnings(self):
        # 1.3.1 (7b): no check row claims it, so the safety net lists it
        from unittest import mock
        from validation_engine import qc
        with mock.patch.object(qc, "UNTESTED_ABOVE_BP", 6000):
            d = _extract(annotation=False)
        other = _check(d, "Other warnings")
        self.assertIsNotNone(other)
        self.assertIn("6,361 bp is larger than any plasmid PlasValidate has been tested on",
                      other[1])
        self.assertEqual(d["verdict"]["status"], "WARN")

    def test_read_support_quality_and_its_fastq(self):
        # 1.3.1 (F4): every base at 10 reads, all agreeing: Q = round(10 log10 12) = Q11
        d = _extract(annotation=False)
        self.assertEqual(d["read_support_quality"], 11.0)
        fq = d["deliverables"]["files"][1]
        self.assertEqual((fq["name"], fq["desc"]), (f"{BC}.final.fastq",
                                                    "per-base read-support quality, mean Q11.0"))
        # no support step, no number and no file
        d = _extract(annotation=False, support=False)
        self.assertIsNone(d.get("read_support_quality"))
        self.assertNotIn("FASTQ", [f["ext"] for f in (d["deliverables"].get("files") or [])])

    def test_the_provenance_file_is_listed_when_the_run_wrote_one(self):
        # 1.3.1 (P1a): export copies it as <stem>.provenance.json
        d = _extract(annotation=False, provenance={"schema_version": 1, "barcode": BC})
        files = d["deliverables"]["files"]
        self.assertEqual([f["ext"] for f in files], ["FASTA", "FASTQ", "JSON", "SVG"])
        self.assertEqual(files[2]["name"], f"{BC}.provenance.json")
        self.assertEqual(files[2]["desc"], "what produced it: versions and settings")

    def test_genes_row_waits_while_annotation_is_still_running(self):
        d = _extract(annotation=True, annotated=False, support=False, finished=False)
        self.assertFalse(d["_done"])
        genes = _check(d, "Genes annotated")
        self.assertTrue(genes is None or genes[2] != "fail", genes)

    def test_a_finished_empty_annotation_warns(self):
        d = _extract(n_features=0)
        self.assertEqual(_check(d, "Genes annotated")[2], "warn")

    def test_a_barcode_too_thin_to_assemble_finishes(self):
        # it never writes the later stage markers; its report said "Processing" for good
        d = _extract(stages=False, support=False)
        self.assertTrue(d["_done"])

    def test_the_support_track_alone_does_not_end_the_run(self):
        # the mixed-clone and structural checks finish seconds after it; the live view
        # stopped polling on a PASS they then turned into a FAIL
        d = _extract(finished=False)
        self.assertFalse(d["_done"])

    def test_read_qc_only_run_completes_without_assembly_stages(self):
        d = _extract(assembly=False, annotation=False, base_support=False, stages=False,
                     support=False)
        self.assertTrue(d["_done"])
        self.assertEqual([s["label"] for s in d["progress"]],
                         ["Concatenate", "Read QC", "Size"])


class SplitSiteRowTest(unittest.TestCase):
    """A position where a share of the reads carries another base turns the single-clone row
    amber, naming where; otherwise the row is unchanged."""

    def test_a_split_site_makes_the_single_clone_row_warn(self):
        d = _extract(het=True, split_sites="1681-1681:A>G:0.310")
        row = _check(d, "Single clone (not mixed)")
        self.assertEqual(row[2], "warn", row)
        self.assertIn("1,681", row[1])

    def test_a_mixed_clone_makes_the_row_fail(self):
        d = _extract(het=True, het_verdict="mixed")
        self.assertEqual(_check(d, "Single clone (not mixed)")[2], "fail")

    def test_the_row_shows_with_the_mixed_clone_check_off(self):
        d = _extract(het=False, split_sites="1681-1681:A>G:0.310")
        self.assertEqual(_check(d, "Single clone (not mixed)")[2], "warn")

    def test_without_one_the_row_is_one_population(self):
        d = _extract(het=True)
        self.assertEqual(_check(d, "Single clone (not mixed)")[1:], ["one population", "pass"])


class SingleCloneWarnTest(unittest.TestCase):
    """A mixed-clone or second-plasmid WARN in QC turns the single-clone row amber with a short
    form of the reason. The row read green "one population" while the verdict warned about
    the same check."""

    def _row(self, **kw):
        d = _extract(het=True, **kw)
        self.assertEqual(d["verdict"]["status"], "WARN", d["verdict"]["reasons"])
        return _check(d, "Single clone (not mixed)")

    def test_a_possible_second_plasmid_warns(self):
        # 30 reads, 15% foreign: above the line, too few reads to call it
        row = self._row(second_plasmid="0.15", het_informative=30)
        self.assertEqual(row[1:], ["possible second plasmid in ~15% of 30 plasmid-length "
                                   "reads, too few to be sure", "warn"])

    def test_too_few_plasmid_length_reads_warns(self):
        row = self._row(het_informative=12)
        self.assertEqual(row[1:], ["only 12 plasmid-length reads, too few to check for a "
                                   "second plasmid", "warn"])

    def test_a_mixture_check_with_no_reads_warns(self):
        row = self._row(het_verdict="undetermined")
        self.assertEqual(row[1:], ["could not check: no reads aligned to the sequence",
                                   "warn"])

    def test_too_few_reads_across_the_varying_positions_warns(self):
        row = self._row(het_phased=8)
        self.assertEqual(row[1:], ["only 8 reads span the positions that vary, too few to "
                                   "tell", "warn"])

    def test_a_split_site_and_a_warning_are_both_named(self):
        row = self._row(split_sites="1681-1681:A>G:0.310", het_phased=8)
        self.assertEqual(row[2], "warn")
        self.assertIn("1,681", row[1])
        self.assertIn("only 8 reads span", row[1])


class BannerOnlyWarningRowTest(unittest.TestCase):
    """A WARN with no checklist row read "WARN · 14/14 QC checks": the header counted every
    check as passed while the banner warned. Each now has a row, amber, so the count shows it."""

    def _warn_row(self, label, **kw):
        d = _extract(**kw)
        self.assertEqual(d["verdict"]["status"], "WARN", d["verdict"]["reasons"])
        row = _check(d, label)
        self.assertIsNotNone(row, [i[0] for i in d["checks"]["items"]])
        self.assertEqual(row[2], "warn", row)
        passed = sum(1 for i in d["checks"]["items"] if i[2] == "pass")
        self.assertLess(passed, len(d["checks"]["items"]))
        return row

    def test_a_size_conflict_has_a_row(self):
        row = self._warn_row("Replicates settle on one size", recon_status="size_conflict")
        self.assertEqual(row[1], "the replicate assemblies did not settle on the size the "
                                 "reads indicate (~6,346 bp)")

    def test_a_size_conflict_against_the_expected_size_names_it(self):
        row = self._warn_row("Replicates settle on one size", recon_status="size_conflict",
                             approx=6300)
        self.assertEqual(row[1], "the replicate assemblies did not settle on the expected "
                                 "size (6,300 bp)")

    def test_an_unrescued_repeat_collapse_has_a_row(self):
        row = self._warn_row("Replicates settle on one size", repeat_collapse="unrescued")
        self.assertEqual(row[1], "most replicate assemblies collapsed a long repeat, and the "
                                 "read-guided consensus did not replace them")

    def test_the_default_medaka_model_turns_the_polish_row_amber(self):
        row = self._warn_row("Consensus polished", polish_model=(
            "bacterial methylation (r1041_e82_400bps_bacterial_methylation)"))
        self.assertEqual(row[1], "polished with Medaka's default model: the reads' headers "
                                 "don't name their basecaller model")

    def test_the_default_model_on_r9_reads_says_so(self):
        row = self._warn_row("Consensus polished", polish_model=(
            "bacterial methylation (r1041_e82_400bps_bacterial_methylation) on R9 reads"))
        self.assertEqual(row[1], "Medaka's R10.4.1 bacterial model was applied to R9 reads")

    # 1.3.5: a design asked for and not used is the Validation's NOT COMPARED, not a QC row
    def test_a_reference_not_found_is_not_compared(self):
        d = _extract(ref_status="reference_not_found")
        self.assertIsNone(_check(d, "Matches the reference"))
        self.assertEqual(d["verdict"]["status"], "PASS", d["verdict"]["reasons"])
        self.assertEqual(d["reference"]["validation"]["state"], "NOT_COMPARED")

    def test_a_reference_not_found_is_said_in_the_methods(self):
        d = _extract(ref_status="reference_not_found")
        self.assertIn("A reference was supplied, but none matched this barcode's name or alias",
                      d["methods"]["text"])
        self.assertNotIn("No reference sequence was supplied", d["methods"]["text"])
        self.assertNotIn("_reference_note", d)

    def test_an_unusable_reference_is_not_compared(self):
        d = _extract(ref_status="reference_unusable")
        self.assertIsNone(_check(d, "Matches the reference"))
        self.assertEqual(d["reference"]["validation"]["reason"], "the design could not be used")

    def test_none_of_them_on_a_clean_sample(self):
        d = _extract()
        labels = [i[0] for i in d["checks"]["items"]]
        self.assertNotIn("Replicates settle on one size", labels)
        self.assertNotIn("Matches the reference", labels)
        self.assertEqual(_check(d, "Consensus polished")[1:],
                         ["Medaka-polished consensus", "pass"])


class SwitchedOffAndOtherWarningRowTest(unittest.TestCase):
    """A check switched off in the settings, or a damaged read file, warned only in the banner:
    the header read "WARN · 13/13 QC checks" with every row green (and with the mixed-clone
    check off, the Single clone row vanished). Each now has an amber row, and any WARN or FAIL
    whose reasons no row shows gets an "Other warnings" row, so the header never counts every
    check as passed beside a WARN or FAIL."""

    OFF = "not checked: switched off in this run's settings"

    def _warn(self, **kw):
        d = _extract(**kw)
        self.assertEqual(d["verdict"]["status"], "WARN", d["verdict"]["reasons"])
        items = d["checks"]["items"]
        self.assertLess(sum(1 for i in items if i[2] == "pass"), len(items))
        return d

    def test_the_mixed_clone_check_off_shows_the_single_clone_row(self):
        for het in (False, True):            # with or without a heterogeneity summary
            with self.subTest(het=het):
                d = self._warn(het=het, qc_settings={"het_enabled": False})
                self.assertEqual(_check(d, "Single clone (not mixed)")[1:], [self.OFF, "warn"])

    def test_the_mixed_clone_check_off_still_names_a_split_site(self):
        d = self._warn(split_sites="1681-1681:A>G:0.310", qc_settings={"het_enabled": False})
        row = _check(d, "Single clone (not mixed)")
        self.assertEqual(row[2], "warn")
        self.assertTrue(row[1].startswith(self.OFF), row)
        self.assertIn("1,681", row[1])

    def test_the_structural_check_off_has_a_row(self):
        d = self._warn(qc_settings={"structural_enabled": False})
        self.assertEqual(_check(d, "No structural variants")[1:], [self.OFF, "warn"])

    def test_the_tandem_check_off_does_not_read_unique_sequence(self):
        d = self._warn(extra_config={"qc_disable_tandem_fail": True})
        self.assertEqual(_check(d, "Not a tandem duplication")[1:], [self.OFF, "warn"])

    def test_a_damaged_read_file_has_a_row(self):
        d = self._warn(salvaged=[("reads_3.fastq.gz", 12)])
        self.assertEqual(_check(d, "Read files intact")[1:],
                         ["1 damaged file only partly read: reads_3.fastq.gz (12 complete "
                          "reads kept)", "warn"])

    def test_a_warning_no_row_shows_gets_an_other_warnings_row(self):
        real = gr.qc_mod.run

        def run(*a, **k):
            recs = real(*a, **k)
            for r in recs:
                r.warnings = r.warnings + ["something no row covers"]
                r.reasons = r.failures + r.warnings
                r.verdict = "WARN"
            return recs
        with mock.patch.object(gr.qc_mod, "run", run):
            d = self._warn(het=True)
        self.assertEqual(_check(d, "Other warnings")[1:], ["something no row covers", "warn"])

    def test_a_failure_no_row_shows_gets_a_red_row(self):
        real = gr.qc_mod.run

        def run(*a, **k):
            recs = real(*a, **k)
            for r in recs:
                r.failures = r.failures + ["something no row covers"]
                r.reasons = r.failures + r.warnings
                r.verdict = "FAIL"
            return recs
        with mock.patch.object(gr.qc_mod, "run", run):
            d = _extract(het=True)
        self.assertEqual(_check(d, "Other failures")[1:], ["something no row covers", "fail"])

    def test_a_warning_no_row_shows_is_listed_beside_another_amber_row(self):
        # keyed on the verdict alone, the extra reason went unlisted once any row was amber
        real = gr.qc_mod.run

        def run(*a, **k):
            recs = real(*a, **k)
            for r in recs:
                r.warnings = r.warnings + ["something no row covers"]
                r.reasons = r.failures + r.warnings
            return recs
        with mock.patch.object(gr.qc_mod, "run", run):
            d = self._warn(salvaged=[("reads_3.fastq.gz", 12)])
        self.assertEqual(_check(d, "Read files intact")[2], "warn")
        self.assertEqual(_check(d, "Other warnings")[1:], ["something no row covers", "warn"])

    def test_a_failure_no_row_shows_is_listed_beside_another_red_row(self):
        real = gr.qc_mod.run

        def run(*a, **k):
            recs = real(*a, **k)
            for r in recs:
                r.failures = r.failures + ["not a single plasmid: a second plasmid",
                                           "something no row covers"]
                r.reasons = r.failures + r.warnings
                r.verdict = "FAIL"
            return recs
        with mock.patch.object(gr.qc_mod, "run", run):
            d = _extract(het=True)
        self.assertEqual(_check(d, "Single clone (not mixed)")[2], "fail")
        self.assertEqual(_check(d, "Other failures")[1:], ["something no row covers", "fail"])

    def test_a_warning_a_row_already_shows_adds_no_other_row(self):
        d = self._warn(salvaged=[("reads_3.fastq.gz", 12)])
        self.assertIsNone(_check(d, "Other warnings"))

    def test_none_of_them_on_a_clean_sample(self):
        d = _extract(het=True)
        self.assertEqual(d["verdict"]["status"], "PASS", d["verdict"]["reasons"])
        labels = [i[0] for i in d["checks"]["items"]]
        for label in ("Read files intact", "Other warnings", "Other failures",
                      "No structural variants"):
            self.assertNotIn(label, labels)
        self.assertTrue(all(i[2] == "pass" for i in d["checks"]["items"]))


class SecondPlasmidTest(unittest.TestCase):
    """A second, different plasmid FAILs the sample; the report showed the FAIL chip with
    every check passing and no reason anywhere."""

    def test_the_single_clone_row_fails(self):
        d = _extract(het=True, second_plasmid="0.65")
        self.assertEqual(d["verdict"]["status"], "FAIL")
        row = _check(d, "Single clone (not mixed)")
        self.assertEqual(row[2], "fail")
        self.assertIn("second plasmid", row[1])

    def test_the_reasons_are_in_the_verdict(self):
        d = _extract(het=True, second_plasmid="0.65")
        self.assertTrue(any("not a single plasmid" in r for r in d["verdict"]["reasons"]))


class SettingsNoteTest(unittest.TestCase):
    """Reports are shared by link, and whoever reads one never saw the settings page: a
    verdict reached with non-default QC settings says so."""

    def test_non_default_qc_settings_are_named(self):
        from validation_engine.config import PipelineConfig, QC_SETTINGS
        settings = {k: getattr(PipelineConfig(), k) for k in QC_SETTINGS}
        settings.update(support_min_identity=0.5, het_enabled=False)
        d = _extract(qc_settings=settings)
        self.assertEqual(d["verdict"]["settings_note"],
                         "Verdict computed with non-default QC settings: Mixed-clone detection "
                         "off (default on); Read-check min identity 0.5 (default 0.7)")

    def test_defaults_say_nothing(self):
        from validation_engine.config import PipelineConfig, QC_SETTINGS
        d = _extract(qc_settings={k: getattr(PipelineConfig(), k) for k in QC_SETTINGS})
        self.assertEqual(d["verdict"].get("settings_note", ""), "")

    def test_an_older_run_without_the_record_says_nothing(self):
        self.assertEqual(_extract()["verdict"].get("settings_note", ""), "")


class AgreementTest(unittest.TestCase):
    def test_circular_row_does_not_claim_3_of_3(self):
        d = _extract(lengths="6361,-,-,6361,-,-", agreement="2/2")
        detail = _check(d, "Circular topology")[1]
        self.assertNotIn("3/3", detail)
        self.assertIn("2 of 6", detail)

    def test_agreement_counts_the_attempts_that_failed(self):
        d = _extract(lengths="6361,-,-,6361,-,-", agreement="2/2",
                     names=",".join(f"{BC}.sub{i}" for i in range(1, 7)))
        text = d["assembly"]["agreement_text"]
        self.assertIn("2 of 6", text)
        self.assertIn("4 produced no contig", text)

    def test_failed_attempts_are_shown_as_such(self):
        d = _extract(lengths="6361,-,-,6361,-,-", agreement="2/2",
                     names=",".join(f"{BC}.sub{i}" for i in range(1, 7)))
        self.assertEqual(d["assembly"]["sub_lengths"], ["6361", None, None, "6361", None, None])

    def test_the_read_guided_consensus_is_not_counted_as_an_assembly(self):
        d = _extract(lengths="2345,2345,4690,2345,4691", agreement="2/5", assembler="read-poa",
                     names=f"{BC}.sub10,{BC}.sub1,{BC}.sub7,{BC}.sub12,{BC}.readpoa")
        text = d["assembly"]["agreement_text"]
        self.assertIn("4 assemblies", text)
        self.assertIn("read-guided consensus", text)
        self.assertEqual(d["params"]["n_subsamples"], 4)


class DuplicationRowTest(unittest.TestCase):
    """The checklist row must agree with the QC verdict for both kinds of duplication."""

    def _doubled(self):
        rnd = random.Random(7)
        unit = "".join(rnd.choice("ACGT") for _ in range(3180))
        s = list(unit + unit)
        for p in (300, 4100):                     # polishing noise between the copies
            s[p] = {"A": "C", "C": "G", "G": "T", "T": "A"}[s[p]]
        return "".join(s)

    def test_a_duplicate_with_reads_at_full_length_fails_the_row(self):
        d = _extract(seq=self._doubled())             # reads peak at 6,346: whole molecules
        self.assertEqual(d["verdict"]["status"], "FAIL")
        row = _check(d, "Not a tandem duplication")
        self.assertEqual(row[2], "fail")
        self.assertIn("near-identical copies", row[1])
        self.assertIsNone(d["tandem"])                # no re-run at the unit size is offered

    def test_a_unique_sequence_passes_the_row(self):
        row = _check(_extract(), "Not a tandem duplication")
        self.assertEqual((row[1], row[2]), ("unique sequence", "pass"))


class MissingSummaryTest(unittest.TestCase):
    def test_a_polished_run_without_a_reconcile_summary_still_renders(self):
        import shutil
        run = _build(Path(tempfile.mkdtemp()))
        shutil.rmtree(run / "08_reconcile")
        d = gr.extract(run, BC)
        self.assertTrue(d["assembly"]["ready"])
        self.assertEqual(d["assembly"]["sub_lengths"], [])


class DepthTest(unittest.TestCase):
    def test_headline_depth_is_the_samples_depth(self):
        d = _extract()
        self.assertAlmostEqual(d["glance"]["depth"], 8877.0)

    def test_headline_depth_falls_back_to_bases_over_length(self):
        d = _extract(available_coverage="")
        self.assertAlmostEqual(d["glance"]["depth"], 56333570 / 6361, places=0)

    def test_depth_row_says_what_it_checks(self):
        d = _extract()
        self.assertIsNone(_check(d, "Depth ≥ target"))
        row = _check(d, "Reads reach target depth")
        self.assertIsNotNone(row)
        self.assertIn("60× per subsample", row[1])
        self.assertIn("60× target", row[1])
        self.assertIn("8,877×", row[1])

    def test_shallow_sample_warns(self):
        d = _extract(available_coverage="35.0", achieved="35.0")
        self.assertEqual(_check(d, "Reads reach target depth")[2], "warn")


class ProvenanceTest(unittest.TestCase):
    def test_a_primary_miniasm_assembly_is_not_called_a_fallback(self):
        self.assertEqual(_extract(assembler="miniasm")["assembler"], "miniasm + minipolish")

    def test_the_read_guided_consensus_is_named_in_words(self):
        label = _extract(assembler="read-poa")["assembler"]
        self.assertNotIn("read-poa", label)
        self.assertIn("read-guided consensus", label)

    def test_a_fallback_is_labelled_when_the_run_records_its_primary(self):
        d = _extract(assembler="miniasm", provenance={"plasvalidate": "1.0.0",
                                                      "config": {"assembler": "flye"}})
        self.assertEqual(d["assembler"], "miniasm + minipolish (fallback)")

    def test_assembly_hint_names_the_assembler_that_ran(self):
        hint = _extract(assembler="miniasm")["assembly"]["method"]
        self.assertIn("miniasm", hint)
        self.assertNotIn("Flye", hint)

    def test_methods_text_covers_refine_and_orientation(self):
        text = _extract(assembler="miniasm")["methods"]["text"]
        self.assertIn("read-anchored consensus", text)
        self.assertIn("start", text)            # where the published sequence starts
        self.assertNotIn("Flye", text)

    def test_orientation_basis_is_stated(self):
        self.assertIn("supplied reference",
                      _extract(reorient_status="ok")["methods"]["text"])

    def test_methods_text_claims_nothing_for_a_barcode_that_did_not_assemble(self):
        # the footer said "assembled with Flye ... polished with Medaka ... annotated with
        # pLannotate" beside a FAIL for no assembly
        run = _build(Path(tempfile.mkdtemp()))
        (run / "08_reconcile" / "reconcile_summary.tsv").write_text(
            _RECON_HDR + f"{BC}\t-,-,-,-\t\tno\t0/4\tno_assembly\t\tflye\n")
        (run / "09_polish" / "polish_summary.tsv").write_text(_POLISH_HDR)
        (run / "09_polish" / f"{BC}.fasta").unlink()
        (run / "10_reorient" / "reorient_summary.tsv").write_text(
            "barcode\tlength\tref_coverage\tstatus\n")
        ann = run / "11_annotate"
        for f in ann.iterdir():
            f.unlink()
        (ann / "annotation_summary.tsv").write_text("barcode\tn_features\tgbk\thtml\tstatus\n")
        m = gr.extract(run, BC)["methods"]
        for word in ("assembled with", "Medaka", "pLannotate", "rotated"):
            self.assertNotIn(word, m["text"])
        self.assertEqual([r[0] for r in m["rows"] if r[0] in ("Assembler", "Polisher",
                                                              "Annotation")], [])

    def test_methods_text_skips_annotation_when_it_did_not_run(self):
        text = _extract(annotation=False)["methods"]["text"]
        self.assertNotIn("pLannotate", text)

    def test_verification_wording_matches_who_can_run_it(self):
        text = _extract()["methods"]["text"]
        self.assertNotIn("on request", text)
        self.assertIn("--references", text)
        # a no-login sample can be compared with a design too, not only a signed-in one
        self.assertNotIn("signed-in", text)
        self.assertIn("compare it with a design from the sample's run page", text)

    def test_versions_are_shown_when_recorded(self):
        d = _extract(provenance={"plasvalidate": "1.0.0", "python": "3.10.20",
                                 "tools": {"medaka": "2.2.2", "minimap2": "2.31"}})
        self.assertEqual(d["provenance"]["plasvalidate"], "1.0.0")
        rows = dict(d["methods"]["rows"])
        self.assertEqual(rows["Pipeline"], "PlasValidate 1.0.0")
        self.assertIn("medaka 2.2.2", rows["Tool versions"])
        self.assertIn("minimap2 2.31", rows["Tool versions"])

    def test_versions_are_omitted_for_older_runs(self):
        d = _extract()
        self.assertIsNone(d["provenance"])
        rows = dict(d["methods"]["rows"])
        self.assertEqual(rows["Pipeline"], "PlasValidate")
        self.assertNotIn("Tool versions", rows)


if __name__ == "__main__":
    unittest.main()
