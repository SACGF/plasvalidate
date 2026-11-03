"""How many reads back each difference from the reference.

A difference means different things depending on the reads. barcode02: 99.7% of reads carry
the plasmid's base, so the clone really differs from its design. barcode51: 31% carry the
design's base, so the sample holds both versions. A one-base-short homopolymer: the reads
can share nanopore's miscount. So each difference is described with the share of reads that
carry the plasmid's version and the share that carry the reference's: base counts from the
support track for a substitution, and for an insertion or deletion the length of the stretch
it sits in (its homopolymer run) measured in every read by the support step. Summing gaps over
a noisy run double-counts reads that miss two bases: on hac barcode18 that read as 0% / 100%
where the reads were really about 20% / 50%.

Run:  python -m unittest tests.test_reference_support -v
"""

from __future__ import annotations

import unittest
from pathlib import Path

from validation_engine.reference_support import brief, briefs, describe_differences, signature
from tests._support import temp_dir

_HDR = "ref_pos\tplasmid_pos\tkind\tref\talt\tcontext\tlikely_artifact\tfeature\tframe\n"


def _run(tmp: Path, seq: str, diffs: list[str], support: dict[int, dict],
         header: str = _HDR) -> Path:
    """A barcode folder: the plasmid, its differences and a support track where every
    position has 1000 reads agreeing, except the positions given in *support* (1-based)."""
    (tmp / "09_polish").mkdir()
    (tmp / "09_polish" / "bc.fasta").write_text(f">bc\n{seq}\n")
    (tmp / "12_variants").mkdir()
    (tmp / "12_variants" / "bc.differences.tsv").write_text(header + "".join(d + "\n" for d in diffs))
    (tmp / "13_support").mkdir()
    lines = ["pos\tbase\tdepth\tA\tC\tG\tT\tmd\tins"]
    for i, b in enumerate(seq):
        row = {"A": 0, "C": 0, "G": 0, "T": 0, "ins": 0, "dels": 0}
        row[b] = 1000
        row.update(support.get(i + 1, {}))
        depth = row["A"] + row["C"] + row["G"] + row["T"] + row["dels"]
        lines.append(f"{i}\t{b}\t{depth}\t{row['A']}\t{row['C']}\t{row['G']}\t{row['T']}\t0\t"
                     f"{row['ins']}")
    (tmp / "13_support" / "bc.base_support.tsv").write_text("\n".join(lines) + "\n")
    return tmp


SEQ = "ACGTTGCAAC" * 20 + "G" + "A" * 6 + "C" + "TGCATGCAAC" * 20


class TestReadSupport(unittest.TestCase):
    def test_a_substitution_the_reads_agree_with(self):
        p = 15                                       # SEQ[14] is T
        run = _run(temp_dir(self), SEQ, [f"15\t{p}\tSNP\tG\tT\t\tno\tAmpR\t"],
                   {p: {"T": 997, "G": 3}})
        (d,) = describe_differences(run, "bc")
        self.assertAlmostEqual(d["plasmid_share"], 0.997)
        self.assertAlmostEqual(d["reference_share"], 0.003)
        self.assertEqual(d["change"], "T here, G in the reference")
        self.assertEqual(d["feature"], "AmpR")

    def test_a_substitution_on_the_other_strand(self):
        p = 15                                       # the design is the reverse strand: its
        run = _run(temp_dir(self), SEQ,              # A>C reads here as T>G
                   [f"900\t{p}\tSNP\tC\tA\t\tno\t\t"], {p: {"T": 690, "G": 310}})
        (d,) = describe_differences(run, "bc")
        self.assertAlmostEqual(d["plasmid_share"], 0.69)
        self.assertAlmostEqual(d["reference_share"], 0.31)
        self.assertEqual(d["change"], "T here, G in the reference")

    def test_a_run_one_short_uses_the_run_lengths_measured_in_the_reads(self):
        start = 202                                  # the run of 6 A: positions 202-207
        run = _run(temp_dir(self), SEQ,
                   [f"500\t{start - 1}\tDEL\tGA\tG\tin a run of 7 A\tyes\t\t"], {})
        (run / "13_support" / "bc.indel_runs.tsv").write_text(
            "start\tend\treads\tlengths\n202\t207\t1000\t5:10;6:980;7:10\n")
        (d,) = describe_differences(run, "bc")
        self.assertAlmostEqual(d["plasmid_share"], 0.98)
        self.assertAlmostEqual(d["reference_share"], 0.01)
        self.assertEqual(d["change"], "1 base (A) missing here that the reference has")
        self.assertEqual(d["context"], "in a run of 7 A")

    def test_an_extra_base_uses_the_measured_lengths_too(self):
        p = 15                                       # SEQ[13:15] is TT; one T extra here
        run = _run(temp_dir(self), SEQ, [f"15\t{p}\tINS\tG\tGT\t\tno\tKanR\tframeshift"], {})
        (run / "13_support" / "bc.indel_runs.tsv").write_text(
            "start\tend\treads\tlengths\n14\t15\t500\t1:20;2:480\n")
        (d,) = describe_differences(run, "bc")
        self.assertAlmostEqual(d["plasmid_share"], 0.96)
        self.assertAlmostEqual(d["reference_share"], 0.04)
        self.assertEqual(d["change"], "1 extra base (T) here that the reference lacks")
        self.assertEqual(d["frame"], "frameshift")

    def test_a_run_one_short_on_the_other_strand(self):
        # the reference reads the plasmid's other strand: its missing A is a missing T here
        seq = "ACGTTGCAAC" * 20 + "G" + "T" * 6 + "C" + "TGCATGCAAC" * 20
        run = _run(temp_dir(self), seq,
                   [f"500\t201\tDEL\tGA\tG\tin a run of 7 A\tyes\t\t\t-"], {},
                   header=_HDR.rstrip("\n") + "\tstrand\n")
        (run / "13_support" / "bc.indel_runs.tsv").write_text(
            "start\tend\treads\tlengths\n202\t207\t1000\t5:10;6:980;7:10\n")
        (d,) = describe_differences(run, "bc")
        self.assertAlmostEqual(d["plasmid_share"], 0.98)
        self.assertEqual(d["change"], "1 base (T) missing here that the reference has")

    def test_an_indel_without_measured_lengths_gives_no_shares(self):
        # the base-count track can't count a run's reads fairly, so no guess is shown
        run = _run(temp_dir(self), SEQ, ["500\t201\tDEL\tGA\tG\t\tyes\t\t"],
                   {202: {"ins": 40}})
        (d,) = describe_differences(run, "bc")
        self.assertIsNone(d["plasmid_share"])

    def test_the_spans_to_measure_come_from_the_differences(self):
        from validation_engine.reference_support import indel_spans
        rows = [{"kind": "DEL", "plasmid_pos": "201", "ref": "GA", "alt": "G"},
                {"kind": "INS", "plasmid_pos": "15", "ref": "G", "alt": "GT"},
                {"kind": "SNP", "plasmid_pos": "30", "ref": "A", "alt": "C"}]
        self.assertEqual(indel_spans(SEQ, rows), [(201, 206), (13, 14)])

    def test_no_track_means_no_shares(self):
        run = _run(temp_dir(self), SEQ, ["15\t15\tSNP\tG\tT\t\tno\t\t"], {})
        (run / "13_support" / "bc.base_support.tsv").unlink()
        (d,) = describe_differences(run, "bc")
        self.assertIsNone(d["plasmid_share"])


class TestReading(unittest.TestCase):
    """What the reads say about a difference, in words for the report."""

    def _read(self, **kw):
        from validation_engine.reference_support import interpret
        d = {"plasmid_share": None, "reference_share": None, "likely_artifact": False,
             "context": ""}
        d.update(kw)
        return interpret(d)

    def test_the_reads_agree_with_the_clone(self):
        self.assertEqual(self._read(plasmid_share=0.995, reference_share=0.001),
                         "The reads agree with the delivered sequence: the clone carries this.")

    def test_a_share_carries_the_reference(self):
        self.assertEqual(self._read(plasmid_share=0.68, reference_share=0.31),
                         "31% of reads carry the reference's version: the sample may hold both.")

    def test_most_reads_carry_the_reference(self):
        self.assertEqual(self._read(plasmid_share=0.19, reference_share=0.46),
                         "More reads carry the reference's version (46%) than the delivered "
                         "one (19%): the delivered sequence may be wrong here.")

    def test_a_homopolymer_adds_a_caution(self):
        self.assertEqual(
            self._read(plasmid_share=0.974, reference_share=0.016, likely_artifact=True,
                       context="in a run of 7 T"),
            "The reads agree with the delivered sequence: the clone carries this. It is in a "
            "run of 7 T, where nanopore reads can miscount the length.")

    def test_reads_spread_over_a_long_run_do_not_settle_it(self):
        # hac barcode18, base 3,180: 29% of reads with the plasmid's 10 G, 29% with the
        # design's 9, the rest spread over other lengths. That is not a mixture.
        self.assertEqual(
            self._read(kind="DEL", plasmid_share=0.294, reference_share=0.29, likely_artifact=True,
                       context="in a run of 9 G"),
            "The reads are spread over several lengths of this run (29% as here, 29% as the "
            "reference), as nanopore reads often are in long runs, so they don't settle it. "
            "It is in a run of 9 G, where nanopore reads can miscount the length.")

    def test_beside_a_run_is_worded_as_such(self):
        self.assertEqual(
            self._read(plasmid_share=0.99, reference_share=0.005, likely_artifact=True,
                       context="beside a run of 5 G"),
            "The reads agree with the delivered sequence: the clone carries this. It is beside "
            "a run of 5 G, where nanopore reads can go wrong.")

    def test_a_substitution_beside_a_run_split_evenly_may_be_both(self):
        # the spread-over-lengths reading is about a run's length, which a substitution
        # doesn't change: 48% / 45% here is two versions of the base
        self.assertEqual(
            self._read(kind="SNP", plasmid_share=0.48, reference_share=0.45,
                       likely_artifact=True, context="beside a run of 5 G"),
            "45% of reads carry the reference's version: the sample may hold both. It is "
            "beside a run of 5 G, where nanopore reads can go wrong.")

    def test_no_reads_no_reading(self):
        self.assertEqual(self._read(), "")


class TestInWords(unittest.TestCase):
    """The run page's few words per difference, and the key that groups clones alike."""

    SNP = {"kind": "SNP", "plasmid_pos": 1093, "ref_pos": 1093, "plasmid": "G", "design": "T",
           "feature": "MYB", "frame": "nonsense Tyr10*"}
    RUN = {"kind": "INS", "plasmid_pos": 4175, "ref_pos": 4174, "plasmid": "A", "design": "",
           "run_base": "A", "run_reference": 25, "run_here": 26}
    SHIFT = {"kind": "DEL", "plasmid_pos": 5902, "ref_pos": 5902, "plasmid": "",
             "design": "TACTGCAACG", "feature": "AmpR", "frame": "frameshift"}
    ORI = {"kind": "SNP", "plasmid_pos": 353, "ref_pos": 353, "plasmid": "C", "design": "A",
           "feature": "p15A ori"}

    def test_each_in_a_few_words(self):
        self.assertEqual(brief(self.SNP), "MYB nonsense Tyr10* (T\u2192G)")
        self.assertEqual(brief(self.RUN), "+A at 4,175 in a run of 25 A")
        self.assertEqual(brief(self.SHIFT), "AmpR frameshift: \u221210 bp at 5,902")
        self.assertEqual(brief(self.ORI), "A\u2192C at 353 in p15A ori")
        self.assertEqual(brief({"kind": "DEL", "plasmid_pos": 3001, "ref_pos": 3001,
                                "plasmid": "", "design": "AAT"}), "\u2212AAT at 3,001")

    def test_the_bases_and_the_reads_behind_it(self):
        self.assertEqual(brief(dict(self.SNP, plasmid_share=0.993)),
                         "MYB nonsense Tyr10* (T\u2192G, 99.3%)")
        self.assertEqual(brief(dict(self.SNP, plasmid_share=0.55)),           # a mixed clone
                         "MYB nonsense Tyr10* (T\u2192G, 55.0%)")
        self.assertEqual(brief(dict(self.ORI, plasmid_share=0.998)), "A\u2192C at 353 in p15A ori (99.8%)")
        self.assertEqual(brief(dict(self.RUN, plasmid_share=0.104, likely_artifact=True)),
                         "+A at 4,175 in a run of 25 A (10.4%) (may be a read error)")
        self.assertEqual(brief(self.SHIFT), "AmpR frameshift: \u221210 bp at 5,902")   # not measured

    def test_most_serious_first(self):
        self.assertEqual(briefs([self.RUN, self.ORI, self.SHIFT, self.SNP]),
                         ["MYB nonsense Tyr10* (T\u2192G)", "AmpR frameshift: \u221210 bp at 5,902",
                          "A\u2192C at 353 in p15A ori", "+A at 4,175 in a run of 25 A"])

    def test_a_possible_read_error_says_so(self):
        doubtful = dict(self.RUN, likely_artifact=True)
        self.assertEqual(brief(doubtful), "+A at 4,175 in a run of 25 A (may be a read error)")
        self.assertEqual(briefs([doubtful, self.SNP])[0], "MYB nonsense Tyr10* (T\u2192G)")
        # a clone alike but for a miscounted run groups with the others; alone, "~"
        self.assertEqual(signature([self.SNP, doubtful]), signature([self.SNP]))
        self.assertEqual(signature([doubtful]), "~")
        # a stretch is never put down to the reads, whatever sits at its edge
        long_del = dict(self.SHIFT, likely_artifact=True)
        self.assertNotIn("read error", brief(long_del))

    def test_the_same_changes_give_the_same_key(self):
        rotated = dict(self.SNP, plasmid_pos=93)        # the same change, the plasmid turned
        self.assertEqual(signature([self.SNP, self.RUN]), signature([self.RUN, rotated]))
        self.assertNotEqual(signature([self.SNP]), signature([self.SNP, self.RUN]))
        self.assertEqual(signature([]), "")


if __name__ == "__main__":
    unittest.main()
