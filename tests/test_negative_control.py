"""A blank well: the sample sheet's ``type`` column marks a negative control (1.2 #42).

What must hold: EPI2ME's ``type`` values are read (negative_control and no_template_control are
blanks, anything else a sample) and survive the sheet copy the command line writes; a blank is
not assembled, its reads are counted and its long ones kept for the run-level check, the same
ones in any file order; a blank is left out of the run's bleed level; its verdict is FAIL when
one of the run's plasmids makes up 25 of its reads and 5% of a typical sample's, WARN when
stray reads add up to that without one plasmid doing so or when reads match none of the run's
plasmids, PASS otherwise, and a WARN when the run-level check did not run.

Run:  python -m unittest tests.test_negative_control -v
"""

from __future__ import annotations

import gzip
import json
import random
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest import mock

from validation_engine import crosscheck, pipeline, qc, samplesheet
from validation_engine.config import PipelineConfig
from validation_engine.crosscheck import Source
from validation_engine.steps import control

from tests._support import requires_mappy, temp_dir

try:
    from test_wsb_pipeline_wiring import BC, FakeStages
except ImportError:
    from tests.test_wsb_pipeline_wiring import BC, FakeStages


def _rand(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


class TestTheSheet(unittest.TestCase):
    def test_epi2me_types(self):
        for raw, want in (("negative_control", samplesheet.ROLE_NEGATIVE),
                          ("No_Template_Control", samplesheet.ROLE_NEGATIVE),
                          ("negative control", samplesheet.ROLE_NEGATIVE),
                          ("test_sample", ""), ("positive_control", ""), ("", "")):
            with self.subTest(raw=raw):
                self.assertEqual(samplesheet.parse_role(raw), want)

    def test_an_unknown_word_is_a_sample_with_a_warning(self):
        with self.assertLogs("validation_engine.samplesheet", "WARNING"):
            self.assertEqual(samplesheet.parse_role("blank"), "")

    def test_the_column_is_read_and_the_copy_keeps_it(self):
        tmp = temp_dir(self)
        sheet = tmp / "s.csv"
        sheet.write_text("barcode,alias,type,approx_size,reference\n"
                         "Barcode1,pA,test_sample,5000,designA\n"
                         "barcode2,water,no_template_control,,\n")
        entries = samplesheet.load_sample_sheet(sheet, ["barcode01", "barcode02"])
        self.assertEqual([(e.barcode, e.role) for e in entries],
                         [("barcode01", ""), ("barcode02", samplesheet.ROLE_NEGATIVE)])
        copy = tmp / "used.csv"
        samplesheet.write_sample_sheet(copy, entries)
        again = samplesheet.load_sample_sheet(copy)
        self.assertEqual(again, entries)          # the reference and type survive the copy
        self.assertEqual(samplesheet.read_roles(copy),
                         {"barcode02": samplesheet.ROLE_NEGATIVE})


class TestTheStep(unittest.TestCase):
    def _reads(self, path: Path, reads):
        with gzip.open(path, "wt") as fh:
            for name, seq in reads:
                fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")

    def test_counts_and_keeps_the_long_reads_in_hash_order(self):
        tmp = temp_dir(self)
        reads = [(f"r{i}", _rand(1200 + i, i)) for i in range(12)]
        reads += [(f"s{i}", _rand(400, 100 + i)) for i in range(5)]
        a, b = tmp / "a.fastq.gz", tmp / "b.fastq.gz"
        self._reads(a, reads)
        self._reads(b, reads[::-1])
        with mock.patch.object(control, "MAX_KEPT", 5):
            ra = control.run("bc", a, tmp / "oa")
            rb = control.run("bc", b, tmp / "ob")
        self.assertEqual((ra.reads, ra.reads_long, ra.reads_kept), (17, 12, 5))
        sa = crosscheck.load_sample(tmp / "oa", "bc", "")
        sb = crosscheck.load_sample(tmp / "ob", "bc", "")
        self.assertEqual(sa.reads, sb.reads)
        self.assertTrue(sa.control)
        self.assertEqual((sa.unexplained, sa.informative), (12, 12))
        self.assertEqual(control.read_summary(tmp / "oa" / control.SUMMARY_FILENAME)["bc"], ra)

    def test_no_reads(self):
        tmp = temp_dir(self)
        res = control.run("bc", None, tmp / "o")
        self.assertEqual((res.reads, res.reads_long), (0, 0))
        meta = json.loads((tmp / "o" / "bc.unexplained.json").read_text())
        self.assertTrue(meta["control"])


class TestThePipeline(unittest.TestCase):
    def test_a_blank_is_counted_not_assembled(self):
        stages = FakeStages()
        raw = temp_dir(self) / "raw"
        raw.mkdir()
        with ExitStack() as stack:
            for patch in stages.patches():
                stack.enter_context(patch)
            res = pipeline.run_barcode(BC, raw, raw.parent / "subtree", PipelineConfig(),
                                       role=samplesheet.ROLE_NEGATIVE)
        self.assertEqual(res.status, "ok", res.error)
        self.assertTrue(res.control)
        self.assertFalse(res.produced)
        self.assertEqual(stages.names(), ["concat", "trim"])
        summary = raw.parent / "subtree" / "14_heterogeneity" / control.SUMMARY_FILENAME
        self.assertEqual(control.read_summary(summary)[BC].reads, 1)

    def test_a_sample_still_runs_every_stage(self):
        stages = FakeStages()
        raw = temp_dir(self) / "raw"
        raw.mkdir()
        with ExitStack() as stack:
            for patch in stages.patches():
                stack.enter_context(patch)
            res = pipeline.run_barcode(BC, raw, raw.parent / "subtree", PipelineConfig())
        self.assertFalse(res.control)
        self.assertIn("assemble", stages.names())


class TestTheVerdict(unittest.TestCase):
    def test_clean(self):
        v, note = crosscheck.control_verdict(40, [Source(("bc24",), 3, 3 / 40, "low")], 1000)
        self.assertEqual(v, "PASS")
        self.assertEqual(note, "negative control: clean (40 reads of 1 kb or more, 3 of them "
                               "from the run's plasmids, under the 50 that would mean "
                               "contamination)")

    def test_one_plasmid_over_both_lines_fails(self):
        v, note = crosscheck.control_verdict(
            500, [Source(("barcode24",), 400, 0.8, "mix")], 1000, {"barcode24": "pB"})
        self.assertEqual(v, "FAIL")
        self.assertEqual(note, "negative control: 400 reads of 1 kb or more are barcode24's "
                               "plasmid (pB), equal to 40% of a typical sample's plasmid-length "
                               "reads, so the blank is contaminated")

    def test_the_line_grows_with_the_run(self):
        src = [Source(("barcode24",), 60, 1.0, "mix")]
        self.assertEqual(crosscheck.control_verdict(60, src, 1000)[0], "FAIL")     # line 50
        v, note = crosscheck.control_verdict(60, src, 4000)                        # line 200
        self.assertEqual(v, "PASS")
        self.assertTrue(note.endswith("60 of them from the run's plasmids, under the 200 that "
                                      "would mean contamination)"))
        self.assertEqual(crosscheck.control_verdict(24, [Source(("b",), 24, 1.0, "mix")],
                                                    None)[0], "PASS")             # line 25

    def test_strays_from_many_plasmids_warn(self):
        srcs = [Source((f"bc{i}",), 10, 0.1, "low") for i in range(6)]
        v, note = crosscheck.control_verdict(100, srcs, 200)
        self.assertEqual(v, "WARN")
        self.assertIn("60 reads of 1 kb or more match 6 of the run's plasmids", note)

    def test_reads_matching_nothing_warn(self):
        v, note = crosscheck.control_verdict(300, [], 1000)
        self.assertEqual(v, "WARN")
        self.assertIn("300 reads of 1 kb or more match none of the run's plasmids", note)

    def test_reads_matching_nothing_say_how_many_are_e_coli(self):
        v, note = crosscheck.control_verdict(300, [], 1000, ecoli=120)
        self.assertEqual(v, "WARN")                   # host DNA or another plasmid: a WARN
        self.assertIn("match none of the run's plasmids (120 of them E. coli, 180 not)", note)

    def test_qc_unjudged_without_the_run_check(self):
        rec = qc.QCRecord(barcode="bc", control=True, control_reads=50, control_reads_long=30)
        out = qc.evaluate_control(rec, None, 1000)
        self.assertEqual(out.verdict, "WARN")
        self.assertIn("not judged", out.reasons[0])

    def test_qc_pass_keeps_its_words_out_of_the_reasons(self):
        rec = qc.QCRecord(barcode="bc", control=True, control_reads=50, control_reads_long=30)
        out = qc.evaluate_control(rec, [], 1000)
        self.assertEqual((out.verdict, out.reasons), ("PASS", []))
        self.assertEqual(out.control_note, "negative control: clean (30 reads of 1 kb or more, "
                                           "0 of them from the run's plasmids)")


@requires_mappy
class TestEColi(unittest.TestCase):
    def test_reads_of_the_genome_are_counted(self):
        tmp = temp_dir(self)
        genome = _rand(30000, 77)
        (tmp / "eco.fasta").write_text(f">eco\n{genome}\n")
        reads = [(f"e{i}", genome[i * 2000:i * 2000 + 1500]) for i in range(6)]
        reads += [(f"p{i}", _rand(1500, 300 + i)) for i in range(4)]
        TestTheStep._reads(None, tmp / "r.fastq.gz", reads)
        res = control.run("bc", tmp / "r.fastq.gz", tmp / "o", ecoli_fasta=str(tmp / "eco.fasta"))
        self.assertEqual((res.reads_long, res.reads_ecoli), (10, 6))
        self.assertEqual(crosscheck.load_sample(tmp / "o", "bc", "").ecoli, 6)
        self.assertEqual(control.read_summary(tmp / "o" / control.SUMMARY_FILENAME)["bc"], res)


@requires_mappy
class TestTheRunCheck(unittest.TestCase):
    def test_a_blank_is_left_out_of_the_bleed_level(self):
        plasmids = {f"bc{i}": _rand(4000, 10 + i) for i in range(6)}
        samples = [crosscheck.Sample(bc, seq, [plasmids["bc0"][:2000]] * 2 if bc != "bc0"
                                     else [], unexplained=2, informative=100)
                   for bc, seq in plasmids.items()]
        blank = crosscheck.Sample("blank", "", [plasmids["bc1"][500:2500]] * 40,
                                  unexplained=40, informative=40, control=True)
        with_blank = crosscheck.match(samples + [blank])
        without = crosscheck.match(samples)
        self.assertEqual(with_blank["bc2"].bleed_cut, without["bc2"].bleed_cut)
        src = with_blank["blank"].sources
        self.assertEqual([(s.barcodes, s.reads, s.share) for s in src], [(("bc1",), 40, 1.0)])


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
