"""Every report states what the reads are made of: plasmid purity and non-plasmid reads.

Other plasmid tools report purity or contamination as a number, not only as a flag: a Bayesian
estimate from clipped and unmapped bases (PMID 35695379), the share of pseudopaired reads with a
90% cut (36964503), a plasmid:chromosome read ratio, with host DNA at 28-72% of reads in their
preps (42507747). PlasValidate had the counts, from the mixed-clone pass, but only used them for
the second-plasmid check. Now:

- plasmid purity = the share of plasmid-length reads the delivered sequence explains end to end;
- non-plasmid reads = the share of all reads the pass saw that barely align to it at all (host
  DNA, debris, other molecules).

Both are informative only: no verdict changes. The non-plasmid share is also split into E. coli
(mapped to the bundled K-12 MG1655 genome, NC_000913.3) and other DNA, unless switched off.

Run:  python -m unittest tests.test_read_makeup -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from tests._support import requires_mappy
from validation_engine import qc
from validation_engine.steps import heterogeneity as H


def _plain(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


@requires_mappy
class TestCounts(unittest.TestCase):
    def test_non_plasmid_reads_are_counted(self):
        plasmid = _plain(4000, 1)
        rng = random.Random(2)
        d = Path(tempfile.mkdtemp())
        (d / "bc.fasta").write_text(f">bc\n{plasmid}\n")
        with open(d / "bc.fastq", "w") as fh:
            for i in range(220):
                if i >= 200:                                  # a quarter plasmid, the rest not
                    k = rng.randrange(len(plasmid) - 1000)
                    r = plasmid[k:k + 1000] + _plain(3000, 5000 + i)
                elif i % 10 < 3:                             # 30%: another genome
                    r = _plain(rng.randrange(1500, 5000), 1000 + i)
                else:
                    k = rng.randrange(len(plasmid))
                    r = (plasmid[k:] + plasmid[:k])[:rng.choice((4000, 2500, 1200))]
                fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
        res = H.analyze_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "out")
        self.assertEqual(res.reads_seen, 220)
        self.assertEqual(res.reads_nonplasmid, 80)
        self.assertGreater(res.reads_explained, 0)


def _ecoli_fragments(n: int, seed: int) -> list[str]:
    import gzip
    from validation_engine.steps.heterogeneity import ECOLI_FASTA
    with gzip.open(ECOLI_FASTA, "rt") as fh:
        genome = "".join(ln.strip() for ln in fh if not ln.startswith(">"))
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        k = rng.randrange(len(genome) - 5000)
        out.append(genome[k:k + rng.randrange(800, 4000)])
    return out


@requires_mappy
class TestEcoliSplit(unittest.TestCase):
    def _run(self, **kw):
        plasmid = _plain(4000, 31)
        d = Path(tempfile.mkdtemp())
        (d / "bc.fasta").write_text(f">bc\n{plasmid}\n")
        reads = ([(plasmid * 2)[i * 37:i * 37 + 4000] for i in range(100)]
                 + _ecoli_fragments(40, 32) + [_plain(2000, 700 + i) for i in range(10)]
                 # other DNA carrying a short piece of E. coli is not E. coli
                 + [e[:400] + _plain(3000, 800 + i)
                    for i, e in enumerate(_ecoli_fragments(10, 34))])
        random.Random(33).shuffle(reads)             # the sample is the first reads in the file
        with open(d / "bc.fastq", "w") as fh:
            for i, r in enumerate(reads):
                fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
        return H.analyze_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "out",
                                 H.HetParams(**kw))

    def test_non_plasmid_reads_from_e_coli_are_counted(self):
        res = self._run()
        self.assertEqual((res.reads_nonplasmid, res.reads_ecoli), (60, 40))

    def test_a_sample_of_them_is_scaled_to_all(self):
        res = self._run(nonplasmid_sample=25)
        self.assertEqual(res.reads_nonplasmid, 60)
        self.assertAlmostEqual(res.reads_ecoli, 40, delta=10)

    def test_switched_off_there_is_no_split(self):
        self.assertIsNone(self._run(ecoli_fasta=None).reads_ecoli)

    def test_the_genome_is_bundled(self):
        from validation_engine.steps.heterogeneity import ECOLI_FASTA
        self.assertTrue(Path(ECOLI_FASTA).is_file())


class TestQcColumns(unittest.TestCase):
    def test_purity_and_non_plasmid_share_are_in_the_summary(self):
        rec = qc.QCRecord("bc01", assembled=True, length=4000)
        rec.reads_informative, rec.reads_explained = 1000, 989
        rec.reads_seen, rec.reads_nonplasmid, rec.reads_ecoli = 2000, 240, 200
        self.assertAlmostEqual(rec.plasmid_purity, 0.989)
        self.assertAlmostEqual(rec.nonplasmid_share, 0.12)
        self.assertAlmostEqual(rec.ecoli_share, 0.10)
        d = Path(tempfile.mkdtemp())
        qc.write_tsv(d / "qc.tsv", [rec])
        head, row = (d / "qc.tsv").read_text().splitlines()[:2]
        cols = dict(zip(head.split("\t"), row.split("\t")))
        self.assertEqual((cols["plasmid_purity"], cols["non_plasmid_reads"], cols["ecoli_reads"]),
                         ("0.989", "0.120", "0.100"))

    def test_no_counts_means_blank_columns(self):
        rec = qc.QCRecord("bc01", assembled=True, length=4000)
        self.assertIsNone(rec.plasmid_purity)
        d = Path(tempfile.mkdtemp())
        qc.write_tsv(d / "qc.tsv", [rec])
        head, row = (d / "qc.tsv").read_text().splitlines()[:2]
        cols = dict(zip(head.split("\t"), row.split("\t")))
        self.assertEqual((cols["plasmid_purity"], cols["non_plasmid_reads"], cols["ecoli_reads"]),
                         ("", "", ""))


class TestQcReadsTheCounts(unittest.TestCase):
    def test_qc_takes_the_counts_from_the_mixed_clone_summary(self):
        from tests.test_qc_reasons import _assembled_run, _write
        d = _assembled_run()
        _write(d / "14_heterogeneity" / "heterogeneity_summary.tsv",
               "barcode\tverdict\tsecond_species_share\treads_informative\treads_explained\t"
               "reads_seen\treads_nonplasmid\treads_ecoli\n"
               "barcode01\thomogeneous\t0.0\t800\t792\t1600\t96\t80\n")
        rec = qc.run(d)[0]
        self.assertAlmostEqual(rec.plasmid_purity, 0.99)
        self.assertAlmostEqual(rec.nonplasmid_share, 0.06)
        self.assertAlmostEqual(rec.ecoli_share, 0.05)


class TestReport(unittest.TestCase):
    def test_the_report_template_shows_both(self):
        from plasvalidate.report import generate_report as gr
        tpl = (Path(gr.__file__).parent / "report_template.html").read_text(encoding="utf-8")
        self.assertIn("Plasmid purity", tpl)
        self.assertIn("Non-plasmid reads", tpl)
        self.assertIn("E. coli", tpl)


class TestSwitch(unittest.TestCase):
    def test_on_by_default_and_off_from_the_command_line(self):
        import argparse
        from validation_engine.config import PipelineConfig
        self.assertTrue(PipelineConfig().ecoli_split)
        from validation_engine import cli
        args = cli.build_parser().parse_args(["auto", "reads", "-o", "out", "--no-ecoli-split"])
        self.assertFalse(PipelineConfig.from_args(args).ecoli_split)
        self.assertIsInstance(args, argparse.Namespace)


if __name__ == "__main__":
    unittest.main()
