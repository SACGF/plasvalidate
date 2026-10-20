"""Long homopolymers read by read, the sizes they allow, and the reverse-complement files.

A user's clones of one plasmid came out with different recovered sizes because a 24-A tail
was called anywhere from 22 to 28. The reads can't settle a run that long, but the report can
show it: each long run's length here, what the reads show, the reference's length, whether
the reads back it, and the sizes the plasmid could be if the runs are miscounted. A difference
inside a run says the reference's length and the reads' range. Separately, users of free
SnapGene asked for the sequence the other way round: the FASTA, GenBank and feature table are
turned round as they download, features kept.

Run:  python -m unittest tests.test_homopolymer_runs -v
"""

from __future__ import annotations

import io
import unittest

from validation_engine import homopolymers as hp
from validation_engine import revcomp
from validation_engine.reference_support import describe_differences, interpret

from tests._support import temp_dir
from tests.test_reference_support import SEQ, _run

_HP = "start\tend\tbase\tlength\treads\tlengths\n"


def _with_runs(test, rows: list[str]):
    run = _run(temp_dir(test), SEQ, [], {})
    (run / "13_support" / "bc.homopolymers.tsv").write_text(_HP + "".join(r + "\n" for r in rows))
    return run


class TableTest(unittest.TestCase):
    def test_a_poly_a_tail_read_over_several_lengths(self):
        run = _with_runs(self, ["300\t323\tA\t24\t200\t22:20;23:40;24:70;25:40;26:20;28:10",
                          "500\t506\tC\t7\t200\t7:200"])
        (t,) = hp.table(run, "bc")                       # 8 or more: the tail only
        self.assertEqual((t["start"], t["base"], t["length"], t["reads"]), (300, "A", 24, 200))
        self.assertEqual((t["mode"], round(t["mode_share"], 2)), (24, 0.35))
        self.assertEqual((t["lo"], t["hi"]), (23, 25))    # each shown by 15% of reads or more
        self.assertTrue(t["backed"])
        self.assertIsNone(t["reference"])

    def test_a_run_the_reads_dont_back(self):
        run = _with_runs(self, ["300\t312\tT\t13\t100\t12:60;13:40"])
        (t,) = hp.table(run, "bc")
        self.assertFalse(t["backed"])
        self.assertEqual((t["lo"], t["hi"]), (12, 13))

    def test_the_reference_length_with_a_difference_in_the_run(self):
        run = _with_runs(self, ["300\t322\tA\t23\t200\t23:120;24:80"])
        diffs = [{"plasmid_pos": 322, "kind": "DEL", "plasmid": "", "design": "A"}]
        (t,) = hp.table(run, "bc", differences=diffs, span=(1, 1000))
        self.assertEqual(t["reference"], 24)
        (t,) = hp.table(run, "bc", differences=diffs, span=(400, 1000))
        self.assertIsNone(t["reference"], "the reference didn't cover the run")
        other = [{"plasmid_pos": 322, "kind": "DEL", "plasmid": "", "design": "G"}]
        (t,) = hp.table(run, "bc", differences=other, span=(1, 1000))
        self.assertEqual(t["reference"], 23, "a deleted G isn't this run's length")

    def test_the_sizes_the_runs_allow(self):
        runs = [{"length": 24, "lo": 23, "hi": 26}, {"length": 9, "lo": 9, "hi": 9},
                {"length": 12, "lo": 11, "hi": 12}]
        self.assertEqual(hp.size_range(6512, runs), (6510, 6514))
        self.assertIsNone(hp.size_range(6512, [{"length": 9, "lo": 9, "hi": 9}]))
        self.assertIsNone(hp.size_range(None, runs))


class RunWordingTest(unittest.TestCase):
    def test_a_difference_in_a_run_names_the_reference_length_and_the_reads_range(self):
        start = 202                                      # the run of 6 A: positions 202-207
        run = _run(temp_dir(self), SEQ,
                   [f"500\t{start - 1}\tDEL\tGA\tG\tin a run of 7 A\tyes\t\t"], {})
        (run / "13_support" / "bc.indel_runs.tsv").write_text(
            "start\tend\treads\tlengths\n202\t207\t1000\t4:20;5:100;6:500;7:330;8:50\n")
        (d,) = describe_differences(run, "bc")
        self.assertEqual((d["run_base"], d["run_here"], d["run_reference"]), ("A", 6, 7))
        self.assertIn("The reference has 7 A here and this sequence 6; the reads show 5 to 8, "
                      "most often 6 (50%).", interpret(d))


class RevcompTest(unittest.TestCase):
    def test_fasta(self):
        out = revcomp.fasta(">pX design\nAACGTN\nGG\n")
        self.assertEqual(out, ">pX design reverse complement\nCCNACGTT\n")
        self.assertEqual(revcomp.sequence_length(out), 8)

    def test_genbank_keeps_its_features_on_the_other_strand(self):
        from Bio import SeqIO
        from Bio.Seq import Seq
        from Bio.SeqFeature import FeatureLocation, SeqFeature
        from Bio.SeqRecord import SeqRecord
        seq = "ATGAAACCCGGGTTTTAA" + "C" * 82                 # 100 bp, a CDS at 1-18
        rec = SeqRecord(Seq(seq), id="pX", name="pX", description="test",
                        annotations={"molecule_type": "DNA", "topology": "circular"})
        rec.features.append(SeqFeature(FeatureLocation(0, 18, strand=1), type="CDS",
                                       qualifiers={"label": ["orf"]}))
        buf = io.StringIO()
        SeqIO.write(rec, buf, "genbank")
        (rc,) = SeqIO.parse(io.StringIO(revcomp.genbank(buf.getvalue())), "genbank")
        self.assertEqual(str(rc.seq), revcomp.revcomp(seq))
        (f,) = rc.features
        self.assertEqual((int(f.location.start), int(f.location.end), f.location.strand),
                         (82, 100, -1))
        self.assertEqual(f.qualifiers["label"], ["orf"])
        self.assertEqual(str(f.extract(rc.seq)), seq[:18])    # the same gene, read the same
        self.assertEqual(rc.annotations["topology"], "circular")

    def test_the_feature_table(self):
        csv_text = ("sseqid,start location,end location,strand,Feature\n"
                    "ori,0,546,1,p15A ori\nampR,5285,6146,-1,AmpR\n")
        out = revcomp.plannotate_csv(csv_text, 6361)
        self.assertEqual(out.splitlines()[1:], ["ori,5815,6361,-1,p15A ori",
                                                "ampR,215,1076,1,AmpR"])
        self.assertEqual(revcomp.plannotate_csv(out, 6361), csv_text)


if __name__ == "__main__":
    unittest.main()
