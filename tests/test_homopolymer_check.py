"""A homopolymer whose length the reads don't back is said, not passed.

On hac reads a consensus can come out one base off in a long run, and the reads share the
miscount, so read agreement can't see it. The support step measures every run of 4 or more in
every read, alone and with two bases either side. A run is flagged when a longer length has 0.7
times the delivered length's reads or more, or a shorter one 0.9 times (reads undercount runs).
Set in 1.3.3 (#8) on one-base errors planted in the benchmark's runs, tuned on half of the
designs and tested once on the other half (scripts/benchmark/homopolymer/README.md). It can only
warn: at the engine's own errors the reads are split (barcode18 on hac: 560 reads show 9 C and
560 show 10), so they can't correct it.

Run:  python -m unittest tests.test_homopolymer_check -v
"""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from validation_engine import qc

_HDR = "start\tend\tbase\tlength\treads\tlengths\n"


def _run(rows: str) -> Path:
    from tests.test_qc_reasons import _assembled_run, _write
    d = _assembled_run()
    _write(d / "barcodes" / "barcode01" / "13_support" / "barcode01.homopolymers.tsv",
           _HDR + rows)
    return d


class TestUncertainRuns(unittest.TestCase):
    def test_a_run_most_reads_call_one_shorter_is_named(self):
        # barcode22 on sup: a 9 C run, 50% of reads show 8, 28% show 9
        rows = qc.uncertain_homopolymers([{"start": "1358", "end": "1366", "base": "C",
                                           "length": "9", "reads": "1000",
                                           "lengths": "7:80;8:500;9:280;10:140"}])
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0].label(), "base 1,358: the sequence has 9 C, but the reads "
                                           "disagree (50% show 8, 28% show 9)")

    def test_a_run_the_reads_back_is_not(self):
        rows = qc.uncertain_homopolymers([{"start": "10", "end": "16", "base": "T",
                                           "length": "7", "reads": "1510",
                                           "lengths": "5:42;6:90;7:1236;8:116"}])
        self.assertEqual(rows, [])

    def test_a_longer_length_needs_seven_tenths_of_the_reads(self):
        base = {"start": "10", "end": "18", "base": "G", "length": "9", "reads": "300"}
        at = qc.uncertain_homopolymers([dict(base, lengths="8:30;9:100;10:70")])
        below = qc.uncertain_homopolymers([dict(base, lengths="8:31;9:100;10:69")])
        self.assertEqual((len(at), len(below)), (1, 0))
        self.assertEqual(at[0].alt_length, 10)

    def test_a_shorter_length_needs_nine_tenths(self):
        # reads undercount runs: 1.3.2 flagged 8:70 against 9:100, a right run on hac
        base = {"start": "10", "end": "18", "base": "G", "length": "9", "reads": "300"}
        at = qc.uncertain_homopolymers([dict(base, lengths="8:90;9:100;10:10")])
        below = qc.uncertain_homopolymers([dict(base, lengths="8:89;9:100;10:11")])
        self.assertEqual((len(at), len(below)), (1, 0))
        self.assertEqual(at[0].alt_length, 8)

    def test_a_run_of_four_is_judged(self):
        # a run of 5 delivered a base short: the reads all but agree on 5
        rows = qc.uncertain_homopolymers([{"start": "40", "end": "43", "base": "T",
                                           "length": "4", "reads": "2000",
                                           "lengths": "4:84;5:1913"}])
        self.assertEqual([(u.length, u.alt_length) for u in rows], [(4, 5)])

    def test_the_bases_around_a_run_are_judged_too(self):
        # FBC27737 barcode90 (1.3.2's dropped draw-order change): ATCTCCCCCC delivered as
        # ATTCCCCCC passed; the 6 C run alone looks right, the 10 bases around it don't
        row = {"start": "2336", "end": "2341", "base": "C", "length": "6", "reads": "2097",
               "lengths": "4:20;5:122;6:1611;7:191;8:127",
               "wide_start": "2334", "wide_end": "2343", "wide_reads": "2057",
               "wide_lengths": "8:30;9:154;10:691;11:922;12:189;13:71"}
        (u,) = qc.uncertain_homopolymers([row], 5164)
        self.assertEqual((u.wide, u.alt_length), (10, 11))
        self.assertEqual(u.label(), "base 2,336: the sequence has 6 C, but the reads disagree "
                                    "on the bases around it (45% show the 10 bases from 2,334 "
                                    "as 11, 34% as 10)")
        # the stretch must lie inside the sequence: at its last base it isn't judged
        self.assertEqual(qc.uncertain_homopolymers([row], 2343), [])

    def test_a_run_flagged_alone_is_listed_once(self):
        row = {"start": "10", "end": "18", "base": "G", "length": "9", "reads": "300",
               "lengths": "8:200;9:100", "wide_start": "8", "wide_end": "20",
               "wide_reads": "300", "wide_lengths": "12:200;13:100"}
        (u,) = qc.uncertain_homopolymers([row], 5000)
        self.assertEqual(u.wide, 0)

    def test_tables_from_before_the_wide_columns_still_read(self):
        row = {"start": "10", "end": "16", "base": "T", "length": "7", "reads": "1510",
               "lengths": "5:42;6:90;7:1236;8:116"}
        self.assertEqual(qc.uncertain_homopolymers([row], 5000), [])

    def test_too_few_reads_to_judge(self):
        rows = qc.uncertain_homopolymers([{"start": "10", "end": "18", "base": "G",
                                           "length": "9", "reads": "12",
                                           "lengths": "8:8;9:4"}])
        self.assertEqual(rows, [])


class TestQcWarns(unittest.TestCase):
    ONE = "1358\t1366\tC\t9\t1000\t7:80;8:500;9:280;10:140\n"

    def test_one_uncertain_run_is_a_warning_in_the_approved_words(self):
        rec = qc.run(_run(self.ONE))[0]
        self.assertIn("homopolymer length uncertain at base 1,358: the sequence has 9 C, but "
                      "the reads disagree (50% show 8, 28% show 9); nanopore reads often "
                      "miscount runs this long", rec.reasons)
        self.assertNotEqual(rec.verdict, "PASS")

    def test_several_are_grouped_three_shown(self):
        rows = "".join(f"{p}\t{p + 8}\tG\t9\t500\t8:300;9:200\n" for p in (100, 900, 2000, 3100))
        rec = qc.run(_run(rows))[0]
        (reason,) = [r for r in rec.reasons if "homopolymer" in r]
        self.assertTrue(reason.startswith("4 homopolymer lengths uncertain: base 100 (9 G; 60% "
                                          "of reads show 8, 40% show 9)"), reason)
        self.assertIn("and 1 more", reason)
        self.assertEqual(len(rec.uncertain_homopolymers), 4)      # all of them for the report

    def test_the_report_lists_every_one(self):
        from plasvalidate.report import generate_report as gr
        rows = "".join(f"{p}\t{p + 8}\tG\t9\t500\t8:300;9:200\n" for p in (100, 900, 2000, 3100))
        data = gr.extract(_run(rows), "barcode01")
        self.assertEqual(len(data["homopolymers"]), 4)
        self.assertTrue(data["homopolymers"][3].startswith("base 3,100: the sequence has 9 G"))
        row = next(i for i in data["checks"]["items"] if i[0] == "Homopolymer lengths")
        self.assertEqual(row[1:], ["4 not backed by the reads", "warn"])

    def test_a_backed_run_says_nothing(self):
        rec = qc.run(_run("10\t16\tT\t7\t1510\t5:42;6:90;7:1236;8:116\n"))[0]
        self.assertFalse(any("homopolymer" in r for r in rec.reasons), rec.reasons)

    def test_the_bases_around_a_run_warn_in_a_run_of_the_new_table(self):
        from tests.test_qc_reasons import _assembled_run, _write
        d = _assembled_run()
        _write(d / "barcodes" / "barcode01" / "13_support" / "barcode01.homopolymers.tsv",
               "start\tend\tbase\tlength\treads\tlengths\twide_start\twide_end\twide_reads"
               "\twide_lengths\n"
               "2336\t2341\tC\t6\t2097\t5:122;6:1784;7:191\t2334\t2343\t2057"
               "\t9:154;10:691;11:922;12:290\n"
               "6359\t6360\tA\t2\t100\t2:100\t6357\t6362\t100\t6:10;7:90\n")
        rec = qc.run(d)[0]
        (reason,) = [r for r in rec.reasons if "homopolymer" in r]
        self.assertEqual(reason, "homopolymer length uncertain at base 2,336: the sequence has "
                                 "6 C, but the reads disagree on the bases around it (45% show "
                                 "the 10 bases from 2,334 as 11, 34% as 10); nanopore reads "
                                 "often miscount runs this long")
        self.assertNotEqual(rec.verdict, "PASS")


if __name__ == "__main__":
    unittest.main()
