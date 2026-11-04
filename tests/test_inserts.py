"""--primers: the insert between a pair of primers, found on the circular final sequence.

Synthetic fixtures only (EPI2ME's own are under the ONT Public Licence). Checks the primers
file's rules, both strands, a site and an insert across base 1, mismatches up to the limit
and not past it, IUPAC primers against N on the plasmid, a pair binding twice (the two
shortest inserts, not four), one primer missing, primers not facing, and the FASTA and table
the step writes.

Run:  python -m unittest tests.test_inserts -v
"""

from __future__ import annotations

import random
import unittest
from pathlib import Path

from tests._support import requires_numpy, temp_dir

from validation_engine.confirm import revcomp

F = "CAGGAAACAGCTATGAC"            # M13 reverse (the 5' primer)
R = "TGTAAAACGACGGCCAGT"           # M13 forward (-20), the 3' primer as ordered


def _rnd(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _plasmid(seed: int = 1, insert: str | None = None):
    """backbone + F + insert + revcomp(R) + backbone; returns (plasmid, amplicon, start0)."""
    a, b = _rnd(1500, seed), _rnd(1500, seed + 1)
    ins = insert or _rnd(800, seed + 2)
    amplicon = F + ins + revcomp(R)
    return a + amplicon + b, amplicon, len(a)


@requires_numpy
class TestPrimersFile(unittest.TestCase):
    def _parse(self, text):
        from validation_engine.inserts import parse_primers
        return parse_primers(text)

    def test_epi2me_layout_with_trailing_tabs_crlf_comments(self):
        pairs = self._parse(f"# my primers\r\nm13\t{F}\t{R}\t\t\t\t\r\n\r\nT7\t{R}\t{F}\n")
        self.assertEqual([(p.name, p.five, p.three) for p in pairs],
                         [("m13", F, R), ("T7", R, F)])

    def test_header_line_refused_naming_line_1(self):
        from validation_engine.inserts import PrimerFileError
        with self.assertRaisesRegex(PrimerFileError, r"^line 1: .*no header line"):
            self._parse(f"name\tforward\treverse\nm13\t{F}\t{R}\n")

    def test_refusals_name_the_line(self):
        from validation_engine.inserts import PrimerFileError
        for text, msg in ((f"m13\t{F}\t{R}\nbad\t{F}\tACGTXX{R}\n", r"line 2: .*not a DNA"),
                          (f"m13\t{F}\t{R}\nm13\t{R}\t{F}\n", r"line 2: .*used twice"),
                          (f"short\tACGTACGTACGT\t{R}\n", r"line 1: .*12 nt.*at least 15"),
                          (f"m13\t{F}\n", r"line 1: expected 3"),
                          ("\n# nothing\n", r"no primer pair")):
            with self.subTest(text=text), self.assertRaisesRegex(PrimerFileError, msg):
                self._parse(text)

    def test_read_primers_from_a_file(self):
        from validation_engine.inserts import read_primers
        p = temp_dir(self) / "p.tsv"
        p.write_bytes(f"m13\t{F}\t{R}\n".encode())
        self.assertEqual(read_primers(p)[0].name, "m13")


@requires_numpy
class TestFind(unittest.TestCase):
    def setUp(self):
        from validation_engine.inserts import PrimerPair
        self.pair = PrimerPair("m13", F, R)

    def _find(self, seq, mm=2):
        from validation_engine.inserts import find
        return find(seq, self.pair, mm)

    def test_forward_strand(self):
        seq, amp, s0 = _plasmid()
        status, found = self._find(seq)
        self.assertEqual(status, "found")
        x = found[0]
        self.assertEqual((x.start, x.end, x.length, x.strand), (s0 + 1, s0 + len(amp), len(amp), "+"))
        self.assertEqual(x.seq, amp)
        self.assertTrue(x.seq.startswith(F))
        self.assertFalse(x.crosses_origin)

    def test_other_strand_is_written_5_primer_first(self):
        seq, amp, s0 = _plasmid()
        rc = revcomp(seq)
        status, found = self._find(rc)
        self.assertEqual(status, "found")
        x = found[0]
        self.assertEqual(x.strand, "-")
        self.assertEqual(x.seq, amp)
        self.assertTrue(x.seq.startswith(F))
        L = len(rc)
        self.assertEqual((x.start, x.end), (L - (s0 + len(amp)) + 1, L - s0))

    def test_insert_and_a_primer_site_across_base_1(self):
        seq, amp, s0 = _plasmid()
        for cut in (s0 + 5, s0 + 300):           # inside the 5' primer, inside the insert
            with self.subTest(cut=cut):
                rot = seq[cut:] + seq[:cut]
                status, found = self._find(rot)
                self.assertEqual(status, "found")
                x = found[0]
                self.assertEqual(x.seq, amp)
                self.assertTrue(x.crosses_origin)
                self.assertGreater(x.start, x.end)
                self.assertEqual(x.length, len(amp))

    def test_mismatches_up_to_the_limit_and_not_past_it(self):
        seq, amp, s0 = _plasmid()
        for k in range(4):
            with self.subTest(mismatches=k):
                s = list(seq)
                for i in range(k):                  # change k bases of the 5' primer site
                    j = s0 + 2 + 5 * i
                    s[j] = "A" if s[j] != "A" else "C"
                status, found = self._find("".join(s), 2)
                if k <= 2:
                    self.assertEqual(status, "found")
                    self.assertEqual(found[0].mismatches_5, k)
                else:
                    self.assertEqual(status, "only_3_primer")

    def test_iupac_primer_and_n_on_the_plasmid(self):
        from validation_engine.inserts import PrimerPair, find
        seq, amp, s0 = _plasmid()
        deg = PrimerPair("deg", "N" + F[1:5] + "R" + F[6:], R)   # N and R (A/G) in the primer
        self.assertEqual(find(seq, deg, 0)[0], "found")
        s = list(seq)
        s[s0 + 3] = "N"                           # an N on the plasmid never matches
        self.assertEqual(find("".join(s), self.pair, 0)[0], "only_3_primer")
        self.assertEqual(find("".join(s), self.pair, 1)[1][0].mismatches_5, 1)

    def test_a_pair_binding_twice_gives_the_two_shortest_inserts(self):
        a, b, c = _rnd(1200, 7), _rnd(1300, 8), _rnd(1100, 9)
        i1, i2 = _rnd(300, 10), _rnd(320, 11)
        seq = a + F + i1 + revcomp(R) + b + F + i2 + revcomp(R) + c
        status, found = self._find(seq)
        self.assertEqual(status, "found_more_than_once")
        self.assertEqual(sorted(x.seq for x in found),
                         sorted([F + i1 + revcomp(R), F + i2 + revcomp(R)]))

    def test_one_primer_missing_neither_and_not_facing(self):
        seq, amp, s0 = _plasmid()
        no_three = seq.replace(revcomp(R), _rnd(len(R), 20))
        self.assertEqual(self._find(no_three)[0], "only_5_primer")
        no_five = seq.replace(F, _rnd(len(F), 21))
        self.assertEqual(self._find(no_five)[0], "only_3_primer")
        self.assertEqual(self._find(_rnd(3000, 22)) [0], "not_found")
        same_way = seq.replace(revcomp(R), R)     # both primers read along one strand
        self.assertEqual(self._find(same_way)[0], "primers_not_facing")

    def test_shorter_than_the_primers(self):
        from validation_engine.inserts import sites
        self.assertEqual(sites("ACGT", F), [])
        self.assertEqual(self._find("")[0], "no_sequence")


@requires_numpy
class TestStep(unittest.TestCase):
    def test_writes_the_fasta_and_the_table(self):
        from validation_engine.steps import inserts as step
        tmp = temp_dir(self)
        seq, amp, s0 = _plasmid()
        cut = s0 + 300
        rot = revcomp(seq[cut:] + seq[:cut])
        final = tmp / "barcode07.fasta"
        final.write_text(">barcode07\n" + rot + "\n")
        primers = tmp / "p.tsv"
        primers.write_text(f"m13\t{F}\t{R}\nother\t{_rnd(18, 30)}\t{_rnd(18, 31)}\n")
        rows = step.run(final, tmp / "12b", primers, barcode="barcode07", alias="s7")
        self.assertEqual([r["status"] for r in rows], ["found", "not_found"])
        text = (tmp / "12b" / "barcode07.insert.fasta").read_text()
        head, body = text.split("\n", 1)
        r = rows[0]
        # one record in all (the other pair found nothing): named after the sample alone
        self.assertEqual(head, f">barcode07 primers=m13 {r['start']}-{r['end']} strand=- "
                               f"length={len(amp)}")
        self.assertEqual(body.replace("\n", ""), amp)
        self.assertTrue(all(len(x) <= 60 for x in body.splitlines()))
        got = step.read_summary(tmp / "12b" / step.SUMMARY)
        self.assertEqual(list(got[0]), list(step.COLUMNS))
        self.assertEqual(got[0]["crosses_origin"], "yes")

    def test_one_insert_in_all_is_named_after_the_barcode(self):
        from validation_engine.steps import inserts as step
        tmp = temp_dir(self)
        seq, amp, _ = _plasmid()
        (tmp / "bc.fasta").write_text(">bc\n" + seq + "\n")
        (tmp / "p.tsv").write_text(f"m13\t{F}\t{R}\n")
        step.run(tmp / "bc.fasta", tmp / "o", tmp / "p.tsv", barcode="bc")
        self.assertTrue((tmp / "o" / "bc.insert.fasta").read_text().startswith(">bc primers=m13 "))

    def test_several_records_are_named_by_set_and_candidate(self):
        from validation_engine.steps import inserts as step
        tmp = temp_dir(self)
        a, b, c = _rnd(1200, 7), _rnd(1300, 8), _rnd(1100, 9)
        twice = a + F + _rnd(300, 10) + revcomp(R) + b + F + _rnd(320, 11) + revcomp(R) + c
        (tmp / "bc.fasta").write_text(">bc\n" + twice + "\n")
        (tmp / "p.tsv").write_text(f"m13\t{F}\t{R}\nm13b\t{F}\t{R}\n")
        step.run(tmp / "bc.fasta", tmp / "o", tmp / "p.tsv", barcode="bc")
        ids = [ln[1:].split()[0] for ln in (tmp / "o" / "bc.insert.fasta").read_text().splitlines()
               if ln.startswith(">")]
        self.assertEqual(ids, ["bc.m13.1", "bc.m13.2", "bc.m13b.1", "bc.m13b.2"])

    def test_no_sequence_writes_a_row_and_no_fasta(self):
        from validation_engine.steps import inserts as step
        tmp = temp_dir(self)
        (tmp / "p.tsv").write_text(f"m13\t{F}\t{R}\n")
        rows = step.run(tmp / "missing.fasta", tmp / "o", tmp / "p.tsv", barcode="bc")
        self.assertEqual(rows[0]["status"], "no_sequence")
        self.assertFalse((tmp / "o" / "bc.insert.fasta").exists())

    def test_the_design_as_an_insert_gives_its_span(self):
        from validation_engine.steps import inserts as step
        tmp = temp_dir(self)
        seq, amp, s0 = _plasmid()
        (tmp / "bc.fasta").write_text(">bc\n" + seq + "\n")
        (tmp / "p.tsv").write_text(f"m13\t{F}\t{R}\n")
        v = tmp / "12_variants"
        v.mkdir()
        (v / "variant_summary.tsv").write_text(
            "barcode\tref_len\tasm_len\tn_snp\tn_ins\tn_del\ttotal\tlikely_artifact\tidentity_pct\t"
            "status\tref_covered_pct\tplasmid_covered_pct\tref_name\tinsert\tplasmid_span\n"
            f"bc\t{len(amp)}\t{len(seq)}\t0\t0\t0\t0\t0\t100.000\tregion\t100.0\t20.0\tpIns\tyes\t"
            f"{s0 + 1}-{s0 + len(amp)}\n")
        rows = step.run(tmp / "bc.fasta", tmp / "o", tmp / "p.tsv", barcode="bc", variants_dir=v)
        self.assertEqual((rows[0]["insert_reference"], rows[0]["reference_span"],
                          rows[0]["reference_differences"]),
                         ("pIns", f"{s0 + 1}-{s0 + len(amp)}", "0"))


class TestExportNames(unittest.TestCase):
    def test_ids_take_the_sample_name(self):
        from validation_engine.export import insert_fasta_named
        text = ">barcode07 primers=m13 1-9 strand=+ length=9\nACGT\n>barcode07.T7.2 primers=T7\nAC\n"
        self.assertEqual(insert_fasta_named(text, "barcode07", "sample_07"),
                         ">sample_07 primers=m13 1-9 strand=+ length=9\nACGT\n"
                         ">sample_07.T7.2 primers=T7\nAC\n")


class TestQcReadsNoneOfIt(unittest.TestCase):
    def test_qc_does_not_read_the_new_outputs(self):
        src = (Path(__file__).resolve().parents[1] / "validation_engine" / "qc.py").read_text()
        for word in ("12b_inserts", "lineup", "dotplot"):
            self.assertNotIn(word, src)


if __name__ == "__main__":
    unittest.main()
