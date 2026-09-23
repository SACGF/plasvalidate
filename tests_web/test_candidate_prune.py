"""A finished candidate size keeps its results, not its bulk.

The multi-size fan-out runs the whole pipeline once per candidate (up to 4) and used to hold
every candidate's reads, subsample draws and assembler working dirs - in tmpfs, i.e. RAM -
until the job ended. Everything after the bake reads only summary TSVs and FASTAs.

Run (web env, repo root):  python -m unittest tests_web.test_candidate_prune -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports

import tempfile
import unittest
from pathlib import Path

from plasvalidate.jobs import _prune_candidate_scratch


class CandidatePruneTest(unittest.TestCase):
    def _subtree(self) -> Path:
        d = Path(tempfile.mkdtemp()) / "barcode01"
        files = {
            "01_concat/barcode01.fastq": 1000,
            "03_trim/barcode01.fastq": 900,
            "03_trim/stats.tsv": 10,
            "03_trim/length_hist.tsv": 10,
            "05_subsample/barcode01.sub1.fastq.gz": 500,
            "05_subsample/subsample_summary.tsv": 10,
            "06_assemble/barcode01.sub1/assembly.fasta": 400,
            "06_assemble/barcode01.sub1/assembly_graph.gfa": 300,
            "06_assemble/assembly_summary.tsv": 10,
            "08_reconcile/barcode01.fasta": 200,
            "08_reconcile/reconcile_summary.tsv": 10,
            "09_polish/barcode01.fasta": 200,
            "10_reorient/barcode01.fasta": 200,
            "11_annotate/barcode01_pLann.gbk": 50,
            "13_support/barcode01.base_support.tsv": 80,
        }
        for rel, n in files.items():
            p = d / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(b"x" * n)
        return d

    def test_bulk_goes_results_stay(self):
        d = self._subtree()
        freed = _prune_candidate_scratch(d)
        self.assertGreater(freed, 2000)
        gone = ["01_concat/barcode01.fastq", "03_trim/barcode01.fastq",
                "05_subsample/barcode01.sub1.fastq.gz",
                "06_assemble/barcode01.sub1/assembly.fasta",
                "06_assemble/barcode01.sub1/assembly_graph.gfa"]
        kept = ["03_trim/stats.tsv", "03_trim/length_hist.tsv",
                "05_subsample/subsample_summary.tsv", "06_assemble/assembly_summary.tsv",
                "08_reconcile/barcode01.fasta", "08_reconcile/reconcile_summary.tsv",
                "09_polish/barcode01.fasta", "10_reorient/barcode01.fasta",
                "11_annotate/barcode01_pLann.gbk", "13_support/barcode01.base_support.tsv"]
        for rel in gone:
            self.assertFalse((d / rel).exists(), rel)
        for rel in kept:
            self.assertTrue((d / rel).exists(), rel)

    def test_missing_stages_are_harmless(self):
        d = Path(tempfile.mkdtemp())
        self.assertEqual(_prune_candidate_scratch(d), 0)
