"""The QC read checks give the same answer whatever order the reads are in.

They took the first reads in the file (heterogeneity's 300x, structural's 200x) or every k-th
(support's 2,000x), and the bounded samples behind the second-plasmid test were the first N
foreign reads, so the same reads in another order could give another verdict: FBC24981
barcode68's second-version WARN came in file order and in 0 of 6 shuffles; FBC27737
barcode26's second-plasmid share was 6-9% over random orders and 58% longest-first. Each read
is now kept or not by the md5 of its ID (as refine orders its reads), against the fraction the
depth cap needs, and the bounded samples keep the reads with the smallest hashes.

Run:  python -m unittest tests.test_read_order -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from tests._support import requires_mappy
from validation_engine import fastq


def _plain(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _noisy(rng, s: str, e: float = 0.04) -> str:
    out = []
    for b in s:
        x = rng.random()
        if x < e / 3:
            continue
        if x < 2 * e / 3:
            out.append(rng.choice("ACGT"))
        elif x < e:
            out.append(rng.choice("ACGT"))
            continue
        out.append(b)
    return "".join(out)


def _write(path: Path, reads):
    with open(path, "w") as fh:
        for name, s in reads:
            fh.write(f"@{name} extra=1\n{s}\n+\n{'I' * len(s)}\n")


class TestIdSample(unittest.TestCase):
    def test_the_same_reads_are_kept_in_any_order(self):
        d = Path(tempfile.mkdtemp())
        reads = [(f"r{i}", "ACGT" * 250) for i in range(2000)]
        _write(d / "a.fastq", reads)
        random.Random(3).shuffle(reads)
        _write(d / "b.fastq", reads)
        kept = []
        for f in ("a.fastq", "b.fastq"):
            keep, total = fastq.id_sample(d / f, 1000, 400)      # 400x of 1 kb of 2 Mb
            self.assertEqual(total, 2000)
            kept.append({r.header for r in fastq.iter_records(d / f) if keep(r)})
        self.assertEqual(kept[0], kept[1])
        self.assertAlmostEqual(len(kept[0]), 400, delta=60)

    def test_no_cap_or_too_few_reads_keeps_everything(self):
        d = Path(tempfile.mkdtemp())
        _write(d / "a.fastq", [(f"r{i}", "ACGT" * 25) for i in range(50)])
        for cap in (0, 1000):
            keep, _ = fastq.id_sample(d / "a.fastq", 1000, cap)
            self.assertTrue(all(keep(r) for r in fastq.iter_records(d / "a.fastq")))

    def test_the_ordered_sample_is_the_same_list_in_any_order(self):
        d = Path(tempfile.mkdtemp())
        reads = [(f"r{i}", "ACGT" * 250) for i in range(500)]
        _write(d / "a.fastq", reads)
        random.Random(9).shuffle(reads)
        _write(d / "b.fastq", reads)
        a = [r.header for r in fastq.hash_ordered_sample(d / "a.fastq", 1000, 100)]
        b = [r.header for r in fastq.hash_ordered_sample(d / "b.fastq", 1000, 100)]
        self.assertEqual(a, b)
        self.assertEqual(a, sorted(a, key=lambda h: fastq.read_hash(
            fastq.FastqRecord(h, "", "+", ""))))

    def test_the_hash_is_refines(self):
        import hashlib
        rec = fastq.FastqRecord("@abc-123 runid=x", "A", "+", "I")
        h = int.from_bytes(hashlib.md5(b"abc-123").digest()[:8], "big") / 2 ** 64
        self.assertEqual(fastq.read_hash(rec), h)


@requires_mappy
class TestStagesIgnoreReadOrder(unittest.TestCase):
    """Each QC stage on the same reads, in file order and shuffled, with caps low enough that
    only part of the reads is used."""

    @classmethod
    def setUpClass(cls):
        rng = random.Random(11)
        cls.plasmid = _plain(3000, 21)
        second = _plain(3000, 22)
        deleted = cls.plasmid[:1000] + cls.plasmid[1500:]
        reads = []
        for i in range(900):
            src = second if i % 10 == 0 else deleted if i % 10 == 1 else cls.plasmid
            k = rng.randrange(len(src))
            s = _noisy(rng, src[k:] + src[:k])
            if i % 2:
                s = s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            reads.append((f"read{i:04d}", s))
        cls.d = Path(tempfile.mkdtemp())
        (cls.d / "bc.fasta").write_text(f">bc\n{cls.plasmid}\n")
        _write(cls.d / "a.fastq", reads)
        shuffled = list(reads)
        random.Random(5).shuffle(shuffled)
        _write(cls.d / "b.fastq", shuffled)

    def test_heterogeneity(self):
        from validation_engine.steps import heterogeneity as H
        p = H.HetParams(max_coverage=150.0)
        a = H.analyze_barcode("bc", self.d / "bc.fasta", self.d / "a.fastq", self.d / "ha", p)
        b = H.analyze_barcode("bc", self.d / "bc.fasta", self.d / "b.fastq", self.d / "hb", p)
        self.assertGreater(a.reads_informative, 0)
        self.assertLess(a.reads_informative, 900)                 # only part of the reads
        for f in ("second_species_share", "reads_informative", "reads_explained",
                  "foreign_coherent", "verdict", "n_variable"):
            self.assertEqual(getattr(a, f), getattr(b, f), f)
        self.assertEqual((self.d / "ha" / "bc.unexplained.fasta.gz").exists(),
                         (self.d / "hb" / "bc.unexplained.fasta.gz").exists())

    def test_structural(self):
        from validation_engine.steps import structural as S
        p = S.StructuralParams(max_coverage=150.0)
        a = S.analyze_barcode("bc", self.d / "bc.fasta", self.d / "a.fastq", self.d / "sa", p)
        b = S.analyze_barcode("bc", self.d / "bc.fasta", self.d / "b.fastq", self.d / "sb", p)
        self.assertEqual([(e.kind, e.pos, e.length, e.support) for e in a.events],
                         [(e.kind, e.pos, e.length, e.support) for e in b.events])
        self.assertEqual((a.seam_reads, a.mean_depth, a.full_span_reads),
                         (b.seam_reads, b.mean_depth, b.full_span_reads))

    def test_support(self):
        from validation_engine.steps import support
        a = support.pileup_barcode("bc", self.d / "bc.fasta", self.d / "a.fastq", self.d / "pa",
                                   min_mapq=0, max_depth=150.0)
        b = support.pileup_barcode("bc", self.d / "bc.fasta", self.d / "b.fastq", self.d / "pb",
                                   min_mapq=0, max_depth=150.0)
        self.assertLess(a.reads_used, 900)
        self.assertEqual((a.reads_used, a.mean_depth), (b.reads_used, b.mean_depth))
        self.assertEqual((self.d / "pa" / "bc.base_support.tsv").read_text(),
                         (self.d / "pb" / "bc.base_support.tsv").read_text())


if __name__ == "__main__":
    unittest.main(verbosity=2)
