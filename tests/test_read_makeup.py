"""Every report states what the reads are made of: plasmid purity and non-plasmid reads.

Other plasmid tools report purity or contamination as a number, not only as a flag: a Bayesian
estimate from clipped and unmapped bases (PMID 35695379), the share of pseudopaired reads with a
90% cut (36964503), a plasmid:chromosome read ratio, with host DNA at 28-72% of reads in their
preps (42507747). PlasValidate had the counts, from the mixed-clone pass, but only used them for
the second-plasmid check. Now:

- plasmid purity = the share of plasmid-length reads the delivered sequence explains end to end;
- non-plasmid reads = the share of all reads the pass saw that barely align to it at all (host
  DNA, debris, other molecules).

Both are informative only: no verdict changes.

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


class TestQcColumns(unittest.TestCase):
    def test_purity_and_non_plasmid_share_are_in_the_summary(self):
        rec = qc.QCRecord("bc01", assembled=True, length=4000)
        rec.reads_informative, rec.reads_explained = 1000, 989
        rec.reads_seen, rec.reads_nonplasmid = 2000, 240
        self.assertAlmostEqual(rec.plasmid_purity, 0.989)
        self.assertAlmostEqual(rec.nonplasmid_share, 0.12)
        d = Path(tempfile.mkdtemp())
        qc.write_tsv(d / "qc.tsv", [rec])
        head, row = (d / "qc.tsv").read_text().splitlines()[:2]
        cols = dict(zip(head.split("\t"), row.split("\t")))
        self.assertEqual((cols["plasmid_purity"], cols["non_plasmid_reads"]), ("0.989", "0.120"))

    def test_no_counts_means_blank_columns(self):
        rec = qc.QCRecord("bc01", assembled=True, length=4000)
        self.assertIsNone(rec.plasmid_purity)
        d = Path(tempfile.mkdtemp())
        qc.write_tsv(d / "qc.tsv", [rec])
        head, row = (d / "qc.tsv").read_text().splitlines()[:2]
        cols = dict(zip(head.split("\t"), row.split("\t")))
        self.assertEqual((cols["plasmid_purity"], cols["non_plasmid_reads"]), ("", ""))


class TestQcReadsTheCounts(unittest.TestCase):
    def test_qc_takes_the_counts_from_the_mixed_clone_summary(self):
        from tests.test_qc_reasons import _assembled_run, _write
        d = _assembled_run()
        _write(d / "14_heterogeneity" / "heterogeneity_summary.tsv",
               "barcode\tverdict\tsecond_species_share\treads_informative\treads_explained\t"
               "reads_seen\treads_nonplasmid\n"
               "barcode01\thomogeneous\t0.0\t800\t792\t1600\t96\n")
        rec = qc.run(d)[0]
        self.assertAlmostEqual(rec.plasmid_purity, 0.99)
        self.assertAlmostEqual(rec.nonplasmid_share, 0.06)


class TestReport(unittest.TestCase):
    def test_the_report_template_shows_both(self):
        from plasvalidate.report import generate_report as gr
        tpl = (Path(gr.__file__).parent / "report_template.html").read_text(encoding="utf-8")
        self.assertIn("Plasmid purity", tpl)
        self.assertIn("Non-plasmid reads", tpl)


if __name__ == "__main__":
    unittest.main()
