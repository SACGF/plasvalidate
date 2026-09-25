"""A homopolymer whose length the reads don't back is said, not passed.

On hac reads a consensus can come out one base off in a long run (49 runs in 35 of the 384
hac clones), and the reads share the miscount, so read agreement can't see it. The support
step measures every run of 6 or more in every read. Calibrated on 384 sup and 384 hac clones:
flagging a run when another length has at least 0.7 times the reads of the delivered length
catches all 49 wrong hac runs, and warns on 26 of the 349 correct hac clones and 23 of the
384 sup clones. It can only warn: sup reads undercount long runs too (barcode22: 50% of reads
show 8 of a 9 C run), so the reads can't correct it.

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

    def test_the_line_is_seven_tenths_of_the_delivered_length(self):
        base = {"start": "10", "end": "18", "base": "G", "length": "9", "reads": "300"}
        at = qc.uncertain_homopolymers([dict(base, lengths="8:70;9:100;10:30")])
        below = qc.uncertain_homopolymers([dict(base, lengths="8:69;9:100;10:31")])
        self.assertEqual((len(at), len(below)), (1, 0))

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


if __name__ == "__main__":
    unittest.main()
