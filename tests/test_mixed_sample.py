"""A sample that is not a single plasmid must not PASS as one.

barcode11 and barcode17 in the benchmark are mixtures on every flow cell (barcode17: 67% its
own plasmid, 31% sample_24's; barcode11: three species), and one flow cell shipped the OTHER
plasmid as barcode11 with a PASS. The mixed-clone check only phased reads that already align
to the consensus, so a second plasmid's reads were never seen. Now every informative read
(>= 0.3 x the plasmid length) is placed on the delivered sequence: reads it explains end to
end count for it; reads it mostly does not explain are foreign, and foreign reads that overlap
each other (a second molecule at plasmid depth) count against it. Scattered host DNA almost
never overlaps itself, so it is left out. QC fails a sample when more than 10% of the
plasmid reads come from another molecule (the delivered sequence explains under 90%).

Run:  python -m unittest tests.test_mixed_sample -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

try:
    import mappy  # noqa: F401
    HAVE_MAPPY = True
except ImportError:            # CI without the bioinformatics stack
    HAVE_MAPPY = False

from validation_engine import qc
from validation_engine.steps import heterogeneity as H

RND = random.Random(1117)


def _rand(n: int) -> str:
    return "".join(RND.choice("ACGT") for _ in range(n))


def _noisy(seq: str, rate: float = 0.02) -> str:
    out = []
    for b in seq:
        r = RND.random()
        if r < rate / 2:
            out.append(RND.choice("ACGT"))
        elif r < rate:
            continue
        else:
            out.append(b)
    return "".join(out)


def _reads(plasmid: str, n: int, full: bool = True) -> list[str]:
    """Full-length rotations (rapid-kit reads of a circle) or fragments of >= 60%."""
    L = len(plasmid)
    out = []
    for _ in range(n):
        k = RND.randrange(L)
        rot = plasmid[k:] + plasmid[:k]
        out.append(_noisy(rot if full else rot[:RND.randrange(int(0.6 * L), L)]))
    return out


BACKBONE = _rand(1500)
PLASMID_A = BACKBONE + _rand(3500)            # 5 kb
PLASMID_B = BACKBONE + _rand(3500)            # 5 kb, same backbone, different insert


def _write(path: Path, reads: list[str]) -> Path:
    with open(path, "w") as fh:
        for i, s in enumerate(reads):
            fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")
    return path


@unittest.skipUnless(HAVE_MAPPY, "needs mappy")
class TestSecondSpeciesShare(unittest.TestCase):
    def _analyse(self, reads):
        d = Path(tempfile.mkdtemp())
        fa = d / "bc01.fasta"
        fa.write_text(f">bc01\n{PLASMID_A}\n")
        fq = _write(d / "bc01.fastq", reads)
        return H.analyze_barcode("bc01", fa, fq, d / "out")

    def test_a_30_percent_second_plasmid_is_measured(self):
        reads = _reads(PLASMID_A, 140) + _reads(PLASMID_B, 60)
        RND.shuffle(reads)
        res = self._analyse(reads)
        self.assertAlmostEqual(res.second_species_share, 0.30, delta=0.06)
        self.assertGreaterEqual(res.reads_explained, 120)

    def test_scattered_foreign_dna_is_not_a_second_species(self):
        # 40 unrelated 5 kb fragments (host DNA from a large genome): none overlaps another
        reads = _reads(PLASMID_A, 160) + [_rand(5000) for _ in range(40)]
        RND.shuffle(reads)
        res = self._analyse(reads)
        self.assertLess(res.second_species_share, 0.02)

    def test_a_low_level_second_plasmid_is_measured(self):
        reads = _reads(PLASMID_A, 190) + _reads(PLASMID_B, 10)
        RND.shuffle(reads)
        res = self._analyse(reads)
        self.assertAlmostEqual(res.second_species_share, 0.05, delta=0.025)

    def test_a_clean_plasmid_with_fragments_is_single(self):
        reads = _reads(PLASMID_A, 150) + _reads(PLASMID_A, 60, full=False)
        res = self._analyse(reads)
        self.assertEqual(res.second_species_share, 0.0)
        self.assertEqual(res.verdict, "homogeneous")

    def test_reads_across_the_origin_count_at_the_origin(self):
        # the mixed-clone phasing used to align to the linear sequence, so reads running
        # across the origin lost depth there; on the doubled sequence they keep it
        reads = _reads(PLASMID_A, 150)
        d = Path(tempfile.mkdtemp())
        fa = d / "bc01.fasta"
        fa.write_text(f">bc01\n{PLASMID_A}\n")
        counts, _reads_out = H._pileup(PLASMID_A, _write(d / "bc01.fastq", reads), H.HetParams())[:2]
        depth = [sum(c.values()) for c in counts]
        mid = sum(depth[2400:2600]) / 200
        edge = (sum(depth[:100]) + sum(depth[-100:])) / 200
        self.assertGreater(edge, 0.8 * mid)

    def test_summary_carries_the_share(self):
        reads = _reads(PLASMID_A, 140) + _reads(PLASMID_B, 60)
        d = Path(tempfile.mkdtemp())
        (d / "final").mkdir()
        (d / "final" / "bc01.fasta").write_text(f">bc01\n{PLASMID_A}\n")
        (d / "reads").mkdir()
        _write(d / "reads" / "bc01.fastq", reads)
        H.run(d / "final", d / "reads", d / "out")
        header, row = (d / "out" / H.SUMMARY_FILENAME).read_text().splitlines()[:2]
        rec = dict(zip(header.split("\t"), row.split("\t")))
        self.assertGreater(float(rec["second_species_share"]), 0.2)
        self.assertTrue(int(rec["reads_informative"]) >= 150)


def _qc_run_dir(share: str | None, informative: int = 400) -> Path:
    seq = PLASMID_A
    d = Path(tempfile.mkdtemp())
    for sub in ("04_predict", "05_subsample", "08_reconcile", "09_polish", "14_heterogeneity"):
        (d / sub).mkdir()
    (d / "04_predict" / "predicted_sizes.tsv").write_text(
        "barcode\tpredicted_size\tread_estimate\tsource\nbc01\t5000\t5000\treads\n")
    (d / "05_subsample" / "subsample_summary.tsv").write_text(
        "barcode\tachieved_coverage\tunique_coverage\nbc01\t60\t150\n")
    (d / "08_reconcile" / "reconcile_summary.tsv").write_text(
        "barcode\tconsensus_length\tcircular\tstatus\nbc01\t5000\tyes\tok\n")
    (d / "09_polish" / "polish_summary.tsv").write_text(
        "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\nbc01\t5000\t0\tok\t\n")
    (d / "09_polish" / "bc01.fasta").write_text(f">bc01\n{seq}\n")
    if share is None:
        het = ("barcode\tverdict\tminority_fraction\tpurity\tn_variable\treads_phased\tn_peaks\t"
               "status\nbc01\thomogeneous\t0.0\t1.0\t0\t300\t1\tok\n")
    else:
        het = ("barcode\tverdict\tminority_fraction\tpurity\tn_variable\treads_phased\tn_peaks\t"
               "status\tsecond_species_share\treads_informative\treads_explained\t"
               "foreign_coherent\n"
               f"bc01\thomogeneous\t0.0\t1.0\t0\t300\t1\tok\t{share}\t{informative}\t300\t40\n")
    (d / "14_heterogeneity" / "heterogeneity_summary.tsv").write_text(het)
    return d


class TestQcFailsAMixture(unittest.TestCase):
    def test_a_30_percent_second_species_fails(self):
        rec = qc.run(_qc_run_dir("0.301"))[0]
        self.assertEqual(rec.verdict, "FAIL")
        self.assertTrue(any("not a single plasmid" in r for r in rec.reasons), rec.reasons)

    def test_under_10_percent_does_not_fail(self):
        rec = qc.run(_qc_run_dir("0.085"))[0]
        self.assertNotEqual(rec.verdict, "FAIL")
        self.assertFalse(any("not a single plasmid" in r for r in rec.reasons))

    def test_too_few_informative_reads_makes_no_call(self):
        rec = qc.run(_qc_run_dir("0.5", informative=20))[0]
        self.assertFalse(any("not a single plasmid" in r for r in rec.reasons))

    def test_older_runs_without_the_column_are_unaffected(self):
        rec = qc.run(_qc_run_dir(None))[0]
        self.assertFalse(any("not a single plasmid" in r for r in rec.reasons))


if __name__ == "__main__":
    unittest.main()
