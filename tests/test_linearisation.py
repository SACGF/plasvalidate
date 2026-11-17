"""Linearisation efficiency at a cut site, from where the plasmid reads end (#43).

A lab that cuts a plasmid once, to use it as an in-vitro transcription template, wants to know
how much of it was cut. Given a cut site (an enzyme's name or EPI2ME's 5-30 bases), the support
step counts the reads it piles up: ends at the site (two per cut molecule, whatever the kit)
against reads running through it (one per uncut molecule). The site is found on the delivered
sequence, both strands and across base 1; absent or repeated, there is no number. Information
only, and nothing changes without a cut site.

Run:  python -m unittest tests.test_linearisation -v
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import random
import unittest
from pathlib import Path

from tests._support import requires_mappy, temp_dir
from validation_engine import linearisation as lin

_COMP = str.maketrans("ACGT", "TGCA")


def _rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


def _body(n: int, seed: int = 5, avoid: tuple = ("GAATTC", "GGTCTC", "GAGACC")) -> str:
    """Random bases holding none of *avoid*, not even across base 1."""
    rng = random.Random(seed)
    while True:
        s = "".join(rng.choice("ACGT") for _ in range(n))
        if not any(a in s + s[:10] for a in avoid):
            return s


class CutSiteTest(unittest.TestCase):
    def test_a_sequence_as_epi2me_takes_it(self):
        c = lin.parse_cut_site(" ggtctc ")
        self.assertEqual((c.site, c.enzyme), ("GGTCTC", ""))
        self.assertEqual(lin.parse_cut_site("ACGTA").site, "ACGTA")          # 5 bases
        self.assertEqual(len(lin.parse_cut_site("A" * 30).site), 30)        # 30 bases
        for bad in ("ACGT", "A" * 31, "GGTNTC", "GG TCTC", "GGTCTC1"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                lin.parse_cut_site(bad)

    def test_an_enzyme_by_name_is_its_site(self):
        for name in ("BsaI", "bsai", "BSAI", "BsaI-HFv2", "BsaI-HF"):
            with self.subTest(name=name):
                c = lin.parse_cut_site(name)
                self.assertEqual((c.site, c.enzyme, c.given), ("GGTCTC", "BsaI", name))
        self.assertEqual(lin.parse_cut_site("EcoRI").site, "GAATTC")
        self.assertEqual(lin.parse_cut_site("AlwNI").site, "CAGNNNCTG")    # IUPAC kept
        with self.assertRaises(ValueError):
            lin.parse_cut_site("FooI")

    def test_none_given_is_none(self):
        for empty in ("", "  ", None):
            self.assertIsNone(lin.parse_cut_site(empty))
            self.assertEqual(lin.check_cut_site(empty), "")


class FindSitesTest(unittest.TestCase):
    def test_on_the_top_strand(self):
        seq = _body(600) [:300] + "GGTCTC" + _body(600)[300:]
        (s,) = lin.find_sites(seq, "GGTCTC")
        self.assertEqual((s.start, s.length, s.strand), (300, 6, "+"))
        self.assertEqual(s.span(len(seq)), "301-306:+")

    def test_on_the_bottom_strand(self):
        body = _body(600)
        seq = body[:200] + _rc("GGTCTC") + body[200:]
        (s,) = lin.find_sites(seq, "GGTCTC")
        self.assertEqual((s.start, s.strand), (200, "-"))
        (e,) = lin.find_sites(seq, lin.parse_cut_site("bsai").site)       # by name too
        self.assertEqual(e, s)

    def test_across_the_origin(self):
        body = _body(600)
        seq = "TCTC" + body + "GG"            # GG at the end, TCTC at the start
        (s,) = lin.find_sites(seq, "GGTCTC")
        self.assertEqual((s.start, s.strand), (len(seq) - 2, "+"))
        self.assertEqual(s.span(len(seq)), f"{len(seq) - 1}-4:+")       # its end before its start

    def test_absent_twice_and_a_palindrome(self):
        body = _body(900)
        self.assertEqual(lin.find_sites(body, "GGTCTC"), [])
        twice = body[:300] + "GGTCTC" + body[300:600] + _rc("GGTCTC") + body[600:]
        self.assertEqual([(s.start, s.strand) for s in lin.find_sites(twice, "GGTCTC")],
                         [(300, "+"), (606, "-")])
        eco = body[:400] + "GAATTC" + body[400:]
        (s,) = lin.find_sites(eco, "GAATTC")          # reads the same on both strands: once
        self.assertEqual((s.start, s.strand), (400, "both"))


class ClassifyTest(unittest.TestCase):
    """One alignment at a time: (read ends at the site, runs through it)."""

    def setUp(self):
        self.t = lin.Tally(1000, lin.Site(500, 6, "+"))       # the site is bases 500-505

    def test_an_end_at_the_site(self):
        self.assertEqual(self.t.classify(506, 394), (1, False))     # starts just after it
        self.assertEqual(self.t.classify(300, 200), (1, False))     # ends at its first base
        self.assertEqual(self.t.classify(300, 216), (1, False))     # 10 past: within
        self.assertEqual(self.t.classify(300, 217), (0, False))     # 11 past: not, nor through
        self.assertEqual(self.t.classify(1490, 300), (1, False))    # on the second copy

    def test_through_it_with_the_margin(self):
        self.assertEqual(self.t.classify(400, 200), (0, True))
        self.assertEqual(self.t.classify(450, 106), (0, True))      # 50 either side exactly
        self.assertEqual(self.t.classify(451, 106), (0, False))     # 49 before it
        self.assertEqual(self.t.classify(1300, 400), (0, True))     # on the second copy

    def test_a_whole_molecule_cut_there_ends_there_twice(self):
        self.assertEqual(self.t.classify(503, 1000), (2, False))    # ligation: both ends
        self.assertEqual(self.t.classify(498, 1004), (2, False))
        self.assertEqual(self.t.classify(100, 1000), (0, True))     # uncut, broken elsewhere

    def test_a_site_across_the_origin(self):
        t = lin.Tally(1000, lin.Site(997, 6, "+"))                  # bases 997-999 and 0-2
        self.assertEqual(t.classify(3, 400), (1, False))
        self.assertEqual(t.classify(600, 397), (1, False))
        self.assertEqual(t.classify(900, 200), (0, True))           # through base 1
        self.assertEqual(t.classify(100, 300), (0, False))


def _cigar(n):
    return [(n, 0)]


class TallyTest(unittest.TestCase):
    def test_counts_and_the_estimate(self):
        L = 1000
        t = lin.Tally(L, lin.Site(500, 6, "+"))
        aln = []
        for i in range(30):                    # rapid kit: a cut molecule as two reads
            q = 100 + i * 5
            aln += [(q, 1, _cigar(503 - q)), (503, -1, _cigar(L - 503 + q))]
        aln += [(503, 1, _cigar(L))] * 20       # ligation kit: one read, both ends there
        aln += [(i * 7, 1, _cigar(800)) for i in range(50)]      # 0-343 to 800-1143: through
        aln += [(600, 1, _cigar(200))] * 10                     # elsewhere
        t.add(aln)
        row = lin.Result("bc", lin.parse_cut_site("BsaI"), sites=[t.site], length=L,
                         tally=t).as_row()
        self.assertEqual(row["reads_used"], "140")
        self.assertEqual(row["read_ends_at_site"], "100")       # 60 + 2 x 20
        self.assertEqual((row["reads_ending_at_site"], row["reads_both_ends_at_site"]),
                         ("80", "20"))
        self.assertEqual((row["reads_through"], row["reads_elsewhere"]), ("50", "10"))
        self.assertEqual((row["cut_molecules"], row["uncut_molecules"]), ("50", "50"))
        self.assertEqual(row["linearised"], "0.5000")
        lo, hi = lin.wilson(50, 100)
        self.assertEqual((row["ci_low"], row["ci_high"]), (f"{lo:.4f}", f"{hi:.4f}"))
        # the read ends peak in the site's bin
        ends = [int(x) for x in row["read_ends_by_bin"].split(",")]
        self.assertEqual(sum(ends), 2 * 140)
        self.assertEqual(ends.index(max(ends)), 503 // int(row["end_bin_bp"]))

    def test_the_two_kits_give_the_same_share(self):
        rapid = lin.estimate(ends=2 * 70, through=30)          # 70 cut molecules as 140 reads
        ligation = lin.estimate(ends=2 * 70, through=30)       # 70 reads with both ends
        self.assertEqual(rapid, ligation)
        self.assertAlmostEqual(rapid[0], 0.7)

    def test_the_estimator_and_its_interval(self):
        share, lo, hi = lin.estimate(200, 100)
        self.assertAlmostEqual(share, 0.5)
        self.assertAlmostEqual(lo, 0.4314, places=4)
        self.assertAlmostEqual(hi, 0.5686, places=4)
        self.assertEqual(lin.estimate(0, 50)[:2], (0.0, 0.0))
        self.assertEqual(lin.estimate(80, 0)[0::2], (1.0, 1.0))
        self.assertAlmostEqual(lin.estimate(3, 1)[0], 0.6)          # an odd number of ends
        self.assertIsNone(lin.estimate(0, 0))


class MeasureTest(unittest.TestCase):
    def test_absent_repeated_and_the_design(self):
        body = _body(900)
        cut = lin.parse_cut_site("BsaI")
        absent = lin.measure("bc", body, cut, design_seq=body[:300] + "GGTCTC" + body[300:])
        self.assertEqual((absent.status, absent.tally, absent.design_sites), ("absent", None, 1))
        twice = lin.measure("bc", body[:300] + "GGTCTC" + body[300:600] + "GGTCTC"
                            + body[600:], cut)
        self.assertEqual((twice.status, len(twice.sites), twice.design_sites),
                         ("repeated", 2, None))
        row = twice.as_row()
        self.assertEqual((row["linearised"], row["reads_used"], row["sites"]), ("", "", "2"))
        self.assertEqual(row["positions"], "301-306:+;607-612:+")
        self.assertEqual(lin.percent(lin.record(row)), "site found 2 times")
        self.assertEqual(lin.percent(lin.record(absent.as_row())), "site not found")

    def test_no_reads_at_the_site(self):
        res = lin.measure("bc", _body(400) + "GGTCTC" + _body(400, seed=9), lin.parse_cut_site("BsaI"))
        res.tally.add([(0, 1, _cigar(200))])
        self.assertEqual(lin.finish(res).status, "no_reads")

    def test_the_table_and_its_record(self):
        d = temp_dir(self)
        t = lin.Tally(1000, lin.Site(500, 6, "+"))
        t.add([(503, 1, _cigar(1000))] * 3 + [(300, 1, _cigar(400))])
        res = lin.finish(lin.Result("barcode01", lin.parse_cut_site("BsaI"), sites=[t.site],
                                    length=1000, tally=t))
        path = lin.write(lin.path_for(d, "barcode01"), res)
        self.assertEqual(path.name, "barcode01.linearisation.tsv")
        rec = lin.record(lin.read(path))
        self.assertEqual((rec["status"], rec["read_ends_at_site"], rec["reads_through"]),
                         ("ok", 6, 1))
        self.assertAlmostEqual(rec["linearised"], 0.75)
        self.assertTrue(rec["information_only"])
        self.assertNotIn("read_ends_by_bin", rec)
        self.assertEqual(lin.percent(rec), "75% (95% CI 30-95%)")
        json.dumps(rec)                                         # JSON's own types
        self.assertIsNone(lin.read(d / "none.tsv"))


@requires_mappy
class PileupTest(unittest.TestCase):
    """The support step counts its own reads, and nothing changes without a cut site."""

    def _sample(self, d: Path, seq: str, cut_at: int, share: float, kit: str, n: int = 300):
        from validation_engine.fastq import FastqRecord, open_text, write_record
        rng = random.Random(11)
        L = len(seq)
        with open_text(d / "reads.fastq", "wt") as fh:
            k = 0
            for i in range(n):
                if rng.random() < share:                   # a cut molecule
                    lin_mol = seq[cut_at:] + seq[:cut_at]
                    if kit == "ligation":
                        reads = [lin_mol]
                    else:                                  # the transposase breaks it once
                        q = rng.randrange(300, L - 300)
                        reads = [lin_mol[:q], lin_mol[q:]]
                else:                                      # broken once at random
                    p = rng.randrange(L)
                    while abs(p - cut_at) < 80:
                        p = rng.randrange(L)
                    reads = [seq[p:] + seq[:p]]
                for r in reads:
                    if rng.random() < 0.5:
                        r = _rc(r)
                    write_record(fh, FastqRecord(f"@r{k}", r, "+", "I" * len(r)))
                    k += 1

    def test_the_share_on_each_kit_and_identity_without_a_site(self):
        from validation_engine.steps import support
        body = _body(3000, seed=21)
        seq = body[:1700] + "GAATTC" + body[1700:]
        d = temp_dir(self)
        (d / "final.fasta").write_text(f">bc\n{seq}\n")
        for kit in ("rapid", "ligation"):
            with self.subTest(kit=kit):
                self._sample(d, seq, 1701, 0.7, kit)
                plain, cut = d / f"{kit}_plain", d / f"{kit}_cut"
                support.pileup_barcode("bc", d / "final.fasta", d / "reads.fastq", plain,
                                       min_mapq=0)
                support.pileup_barcode("bc", d / "final.fasta", d / "reads.fastq", cut,
                                       min_mapq=0, cut_site="EcoRI")
                self.assertFalse(lin.path_for(plain, "bc").exists())
                for f in sorted(p.name for p in plain.iterdir()):
                    if f.endswith(".gz"):
                        continue
                    self.assertEqual((plain / f).read_bytes(), (cut / f).read_bytes(), f)
                rec = lin.record(lin.read(lin.path_for(cut, "bc")))
                self.assertEqual((rec["status"], rec["positions"], rec["enzyme"]),
                                 ("ok", "1701-1706:both", "EcoRI"))
                self.assertLessEqual(rec["ci_low"], 0.7)
                self.assertGreaterEqual(rec["ci_high"], 0.7)
                self.assertAlmostEqual(rec["linearised"], 0.7, delta=0.08)
                if kit == "ligation":
                    self.assertEqual(rec["reads_both_ends_at_site"], rec["reads_ending_at_site"])
                else:
                    self.assertEqual(rec["reads_both_ends_at_site"], 0)

    def test_a_cut_site_it_cannot_read_never_fails_the_sample(self):
        # checked wherever it is given; one that slips through measures nothing
        from validation_engine.steps import support
        seq = _body(3000, seed=21)
        d = temp_dir(self)
        (d / "final.fasta").write_text(f">bc\n{seq}\n")
        self._sample(d, seq, 1701, 0.0, "rapid", n=20)
        with self.assertLogs("validation_engine.steps.support", "WARNING"):
            res = support.pileup_barcode("bc", d / "final.fasta", d / "reads.fastq", d / "out",
                                         min_mapq=0, cut_site="GGTC")
        self.assertEqual(res.status, "ok")
        self.assertFalse(lin.path_for(d / "out", "bc").exists())

    def test_a_site_missing_from_the_sequence_but_in_the_design(self):
        from validation_engine.steps import support
        seq = _body(3000, seed=21)
        d = temp_dir(self)
        (d / "final.fasta").write_text(f">bc\n{seq}\n")
        (d / "design.fasta").write_text(f">design\n{seq[:1700]}GAATTC{seq[1700:]}\n")
        self._sample(d, seq, 1701, 0.0, "rapid", n=40)
        support.pileup_barcode("bc", d / "final.fasta", d / "reads.fastq", d / "out",
                               min_mapq=0, cut_site="GAATTC",
                               design_fasta=d / "design.fasta")
        rec = lin.record(lin.read(lin.path_for(d / "out", "bc")))
        self.assertEqual((rec["status"], rec["sites"], rec["design_sites"], rec["linearised"]),
                         ("absent", 0, 1, None))


class SheetTest(unittest.TestCase):
    def write(self, text: str) -> Path:
        p = temp_dir(self) / "sheet.csv"
        p.write_text(text, encoding="utf-8")
        return p

    def test_the_cut_site_column_is_read(self):
        from validation_engine import samplesheet as S
        sheet = self.write("barcode,alias,cut_site,regions_bedfile\n"
                           "barcode01,a,GGTCTC,x.bed\nbarcode02,b,EcoRI,\nbarcode03,c,,\n")
        cuts, problems = S.sheet_cut_sites(sheet)
        self.assertEqual((cuts, problems), ({"barcode01": "GGTCTC", "barcode02": "EcoRI"}, []))
        self.assertEqual(S.unused_columns(sheet), {"regions_bedfile": 1})
        self.assertEqual(S.sheet_cut_sites(sheet, ["barcode02"])[0], {"barcode02": "EcoRI"})

    def test_a_bad_cell_is_named(self):
        from validation_engine import samplesheet as S
        sheet = self.write("barcode,cut_site\nbarcode01,GGTC\nbarcode2,BsaI\n")
        cuts, problems = S.sheet_cut_sites(sheet, ["barcode01", "barcode02"])
        self.assertEqual(cuts, {"barcode02": "BsaI"})             # barcode2 is barcode02
        self.assertEqual(len(problems), 1)
        self.assertIn("barcode01's cut site 'GGTC' is neither", problems[0])

    def test_written_back_only_when_a_row_has_one(self):
        from validation_engine import samplesheet as S
        d = temp_dir(self)
        e = S.SampleEntry("barcode01", "a", None)
        S.write_sample_sheet(d / "plain.csv", [e])
        self.assertNotIn("cut_site", (d / "plain.csv").read_text())
        S.write_sample_sheet(d / "cut.csv", [e, S.SampleEntry("barcode02", "b", None,
                                                              cut_site="EcoRI")])
        lines = (d / "cut.csv").read_text().splitlines()
        self.assertEqual(lines[0], "barcode,alias,approx_size,reference,type,cut_site")
        self.assertEqual(lines[2], "barcode02,b,,,test_sample,EcoRI")


class CommandLineTest(unittest.TestCase):
    def test_the_flag_on_both_commands(self):
        from validation_engine import cli
        from validation_engine.config import PipelineConfig
        for argv in (["auto", "reads", "-o", "out"], ["run-barcode", "barcode01", "-o", "out"]):
            with self.subTest(command=argv[0]):
                args = cli.build_parser().parse_args(argv + ["--cut-site", "BsaI-HFv2"])
                self.assertEqual(PipelineConfig.from_args(args).cut_site, "BsaI-HFv2")
                self.assertEqual(PipelineConfig.from_args(
                    cli.build_parser().parse_args(argv)).cut_site, "")
                err = io.StringIO()
                with contextlib.redirect_stderr(err), self.assertRaises(SystemExit):
                    cli.build_parser().parse_args(argv + ["--cut-site", "GGTC"])
                self.assertIn("neither an enzyme PlasValidate knows", err.getvalue())

    def test_the_sheet_wins_for_its_barcode(self):
        from validation_engine import cli
        from validation_engine.config import PipelineConfig
        base = PipelineConfig(cut_site="BsaI")
        self.assertIs(cli._cut_site_config(base, None), base)
        self.assertIs(cli._cut_site_config(base, "BsaI"), base)
        self.assertEqual(cli._cut_site_config(base, "EcoRI").cut_site, "EcoRI")
        sheet = temp_dir(self) / "s.csv"
        sheet.write_text("barcode,cut_site\nbarcode01,EcoRI\nbarcode02,\n", encoding="utf-8")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cuts = cli._sheet_cut_sites(sheet, ["barcode01", "barcode02"], base)
        self.assertEqual(cuts, {"barcode01": "EcoRI"})
        self.assertIn("not --cut-site: barcode01", out.getvalue())
        sheet.write_text("barcode,cut_site\nbarcode01,NotAnEnzyme\n", encoding="utf-8")
        with self.assertRaises(ValueError) as cm:
            cli._sheet_cut_sites(sheet, ["barcode01"], base)
        self.assertIn("barcode01's cut site 'NotAnEnzyme'", str(cm.exception))


class ProvenanceTest(unittest.TestCase):
    def test_the_setting_is_written_only_when_set(self):
        from validation_engine import pipeline
        from validation_engine.config import PipelineConfig
        self.assertNotIn("cut_site", pipeline.provenance_settings(PipelineConfig()))
        self.assertEqual(pipeline.provenance_settings(PipelineConfig(cut_site="BsaI"))["cut_site"],
                         "BsaI")

    def test_the_result_is_added_as_a_key_of_its_own(self):
        from validation_engine import pipeline
        from validation_engine.config import PipelineConfig
        d = temp_dir(self)
        pipeline._write_provenance(d, False, None, PipelineConfig(cut_site="EcoRI"), "bc")
        before = json.loads((d / "provenance.json").read_text())
        (d / "13_support").mkdir()
        t = lin.Tally(1000, lin.Site(500, 6, "both"))
        t.add([(503, 1, _cigar(1000))])
        lin.write(lin.path_for(d / "13_support", "bc"),
                  lin.Result("bc", lin.parse_cut_site("EcoRI"), sites=[t.site], length=1000,
                             tally=t))
        pipeline._record_linearisation(d, "bc", d / "13_support")
        after = json.loads((d / "provenance.json").read_text())
        self.assertEqual({k: v for k, v in after.items() if k != "linearisation"}, before)
        self.assertEqual(after["linearisation"]["cut_site"], "EcoRI")
        self.assertEqual(after["linearisation"]["linearised"], 1.0)
        self.assertEqual(after["schema_version"], 1)


if __name__ == "__main__":
    unittest.main()
