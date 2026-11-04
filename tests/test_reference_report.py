"""The report shows each difference from the reference, not only a count.

The verification panel used to say "1 difference(s) from design" and point at the VCF. It now
lists each one: where it is on the plasmid, the change, how many reads carry each version,
the feature it falls in, and what the reads suggest. A reference covering only part of the
plasmid (an insert) says how much it covers and the identity within it.

Tool-free: generate_report.extract() reads the run folder's small files.

Run:  python -m unittest tests.test_reference_report -v
"""

from __future__ import annotations

import unittest

from plasvalidate.report import generate_report as gr
from tests.test_report_depth_agreement_fail import _build_run

_SUMMARY = ("barcode\tref_len\tasm_len\tn_snp\tn_ins\tn_del\ttotal\tlikely_artifact\t"
            "identity_pct\tstatus\tref_covered_pct\tplasmid_covered_pct\n")
_DIFFS = "ref_pos\tplasmid_pos\tkind\tref\talt\tcontext\tlikely_artifact\tfeature\tframe\n"


def _with_reference(summary_row: str, diffs: list[str], snp_pos: int | None = None):
    run = _build_run(achieved_cov=60, mean_depth=500, covered=4990, low_agree=10,
                     reads_in=400, reads_used=380)
    (run / "12_variants").mkdir()
    (run / "12_variants" / "variant_summary.tsv").write_text(_SUMMARY + summary_row + "\n")
    (run / "12_variants" / "barcode01.differences.tsv").write_text(
        _DIFFS + "".join(d + "\n" for d in diffs))
    seq = "".join(l for l in (run / "09_polish" / "barcode01.fasta").read_text().splitlines()
                  if not l.startswith(">"))
    (run / "13_support").mkdir()
    lines = ["pos\tbase\tdepth\tA\tC\tG\tT\tmd\tins"]
    for i, b in enumerate(seq):
        c = {"A": 0, "C": 0, "G": 0, "T": 0, b: 1000}
        if snp_pos is not None and i == snp_pos - 1:
            other = next(x for x in "ACGT" if x != b)
            c = {"A": 0, "C": 0, "G": 0, "T": 0, b: 995, other: 5}
        lines.append(f"{i}\t{b}\t1000\t{c['A']}\t{c['C']}\t{c['G']}\t{c['T']}\t0\t0")
    (run / "13_support" / "barcode01.base_support.tsv").write_text("\n".join(lines) + "\n")
    return run, seq


class TestDifferencesInTheReport(unittest.TestCase):
    def test_each_difference_is_listed_with_its_reads(self):
        run, seq = _with_reference("barcode01\t5000\t5000\t1\t0\t0\t1\t0\t99.980\tok\t100.0\t100.0",
                                   [], snp_pos=None)
        other = next(x for x in "ACGT" if x != seq[1385])
        (run / "12_variants" / "barcode01.differences.tsv").write_text(
            _DIFFS + f"1386\t1386\tSNP\t{other}\t{seq[1385]}\t\tno\tAmpR\t\n")
        data = gr.extract(run, "barcode01")
        (d,) = data["verification"]["differences"]
        self.assertEqual(d["plasmid_pos"], 1386)
        self.assertEqual(d["change"], f"{seq[1385]} here, {other} in the reference")
        self.assertEqual(d["feature"], "AmpR")
        self.assertAlmostEqual(d["plasmid_share"], 1.0)
        self.assertTrue(d["reading"].startswith("The reads agree"))
        # primers either side of it and the digest (#14), worked out on the delivered plasmid
        aid = d["confirm"]
        self.assertTrue(aid["worked_out"])
        self.assertTrue(aid["primers_text"].startswith("Primers either side (product "))
        self.assertEqual(aid["primers"]["forward"]["seq"],
                         seq[aid["primers"]["forward"]["from"] - 1:aid["primers"]["forward"]["to"]])
        rows = {i[0]: i for i in data["checks"]["items"]}
        # one difference is one failed check, the identity said in the same row (1.2: the
        # separate green "Identity >= 99%" row beside a failed match is gone)
        self.assertEqual(rows["Matches the reference"][1], "1 difference · identity 99.98%")
        self.assertEqual(rows["Matches the reference"][2], "fail")
        self.assertNotIn("Identity ≥ 99%", rows)

    def test_the_identity_is_said_in_the_match_row(self):
        for ident in ("97.500", "93.000"):
            run, _ = _with_reference(
                f"barcode01\t5000\t5000\t3\t0\t0\t3\t0\t{ident}\tok\t100.0\t100.0", [])
            rows = {i[0]: i for i in gr.extract(run, "barcode01")["checks"]["items"]}
            self.assertEqual(rows["Matches the reference"][1:],
                             [f"3 differences · identity {float(ident):.2f}%", "fail"], ident)

    def test_a_size_conflict_does_not_colour_the_read_length_row(self):
        # the replicates disagreeing with the reads' size is not the reads disagreeing with
        # the expected size, but both reasons say "the reads indicate"
        run, _ = _with_reference("barcode01\t5000\t5000\t0\t0\t0\t0\t0\t100.000\tidentical\t100.0\t100.0",
                                 [])
        (run / "08_reconcile" / "reconcile_summary.tsv").write_text(
            "barcode\tconsensus_length\tcircular\tstatus\tassembler\n"
            "barcode01\t5000\tyes\tsize_conflict\tflye\n")
        rows = {i[0]: i for i in gr.extract(run, "barcode01")["checks"]["items"]}
        self.assertEqual(rows["Read length supports size"][2], "pass")

    def test_reads_off_the_expected_size_still_colour_it(self):
        # and the sheet's barcode is matched as QC matches it, ignoring case and padding
        run, _ = _with_reference("barcode01\t5000\t5000\t0\t0\t0\t0\t0\t100.000\tidentical\t100.0\t100.0",
                                 [])
        sheet = run / "sheet.csv"
        sheet.write_text("barcode,alias,approx_size\nBarcode1,pMyClone,8000\n")
        data = gr.extract(run, "barcode01", sheet)
        rows = {i[0]: i for i in data["checks"]["items"]}
        self.assertEqual(rows["Read length supports size"][1:],
                         ["reads ~4,950 bp vs expected 8,000 bp", "fail"])

    def test_a_short_reference_says_what_it_covers(self):
        run, _ = _with_reference("barcode01\t316\t5000\t0\t0\t0\t0\t0\t100.000\tregion\t100.0\t6.3",
                                 [])
        data = gr.extract(run, "barcode01")
        v = data["verification"]
        self.assertTrue(v["has_reference"])
        self.assertTrue(v["region"])
        self.assertAlmostEqual(v["plasmid_covered"], 0.063)
        self.assertEqual(v["ref_len"], 316)
        rows = {i[0]: i for i in data["checks"]["items"]}
        self.assertEqual(rows["Matches the reference"][1],
                         "identical over the 316 bp it covers (6% of the plasmid)")
        self.assertEqual(rows["Matches the reference"][2], "warn")

    def test_a_reference_covering_part_of_the_plasmid_says_so(self):
        run, _ = _with_reference("barcode01\t3000\t5000\t0\t0\t0\t0\t0\t100.000\tpartial\t100.0\t60.0",
                                 [])
        data = gr.extract(run, "barcode01")
        v = data["verification"]
        self.assertTrue(v["extra_plasmid"])
        rows = {i[0]: i for i in data["checks"]["items"]}
        self.assertEqual(rows["Matches the reference"][1:],
                         ["the reference covers only 60% of the plasmid", "fail"])

    def test_an_identical_full_reference_passes(self):
        run, _ = _with_reference("barcode01\t5000\t5000\t0\t0\t0\t0\t0\t100.000\tidentical\t100.0\t100.0",
                                 [])
        data = gr.extract(run, "barcode01")
        rows = {i[0]: i for i in data["checks"]["items"]}
        self.assertEqual(rows["Matches the reference"][1:], ["identical", "pass"])
        self.assertEqual(data["verification"]["differences"], [])


if __name__ == "__main__":
    unittest.main()
