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


class TestHashOrderedReads(unittest.TestCase):
    def _passes(self, path, L, cap, take=None):
        """The reads hash_ordered_reads gives (the first *take*) and the passes it made."""
        from unittest import mock
        passes = []
        real = fastq.iter_records

        def counting(p):
            passes.append(p)
            return real(p)
        with mock.patch.object(fastq, "iter_records", counting):
            out = []
            for rec in fastq.hash_ordered_reads(path, L, cap):
                out.append(rec.header)
                if take is not None and len(out) >= take:
                    break
        return out, len(passes) - 1                 # less the counting pass (no stats.tsv)

    def test_every_read_in_hash_order_in_any_file_order(self):
        from unittest import mock
        d = Path(tempfile.mkdtemp())
        reads = [(f"r{i}", "ACGT" * 250) for i in range(500)]
        _write(d / "a.fastq", reads)
        random.Random(9).shuffle(reads)
        _write(d / "b.fastq", reads)
        want = sorted((f"@{n} extra=1" for n, _ in reads),
                      key=lambda h: fastq.read_hash(fastq.FastqRecord(h, "", "+", "")))
        for limit in (fastq.WALK_BATCH_BASES, 30_000):       # one batch; many batches
            with mock.patch.object(fastq, "WALK_BATCH_BASES", limit):
                for f in ("a.fastq", "b.fastq"):
                    got = [r.header for r in fastq.hash_ordered_reads(d / f, 1000, 100)]
                    self.assertEqual(got, want)

    def test_an_empty_file_gives_nothing(self):
        d = Path(tempfile.mkdtemp())
        (d / "a.fastq").write_text("")
        self.assertEqual(list(fastq.hash_ordered_reads(d / "a.fastq", 1000, 100)), [])

    def test_a_read_whose_hash_rounds_to_one_is_met(self):
        # (2**64 - 1) / 2**64 is 1.0 as a float: the last batch has no upper bound
        from unittest import mock
        d = Path(tempfile.mkdtemp())
        _write(d / "a.fastq", [(f"r{i}", "ACGT" * 250) for i in range(100)])
        real = fastq.read_hash
        with mock.patch.object(fastq, "read_hash",
                               lambda rec: 1.0 if rec.header.startswith("@r7 ") else real(rec)), \
                mock.patch.object(fastq, "WALK_BATCH_BASES", 25_000):   # the last ends at 1.0
            got = [r.header for r in fastq.hash_ordered_reads(d / "a.fastq", 1000, 0)]
        self.assertEqual(len(got), 100)
        self.assertEqual(got[-1], "@r7 extra=1")

    def test_batches_start_at_twice_the_cap_and_double(self):
        from unittest import mock
        d = Path(tempfile.mkdtemp())
        _write(d / "a.fastq", [(f"r{i}", "ACGT" * 250) for i in range(1000)])   # 1 Mb
        # 10x of 1 kb: the first batch is ~2% of the reads (~20), so the first 10 take one pass
        out, passes = self._passes(d / "a.fastq", 1000, 10, take=10)
        self.assertEqual(passes, 1)
        # 2% + 4% + 8% + 16% + 32% + the rest: six passes for the whole file
        out, passes = self._passes(d / "a.fastq", 1000, 10)
        self.assertEqual((len(out), passes), (1000, 6))
        # a batch is never more than WALK_BATCH_BASES: 100 kb batches, ten passes
        with mock.patch.object(fastq, "WALK_BATCH_BASES", 100_000):
            out, passes = self._passes(d / "a.fastq", 1000, 0)
        self.assertEqual((len(out), passes), (1000, 10))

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


@requires_mappy
class TestHostDoesNotThinThePlasmid(unittest.TestCase):
    """The depth caps count the plasmid bases the reads align with, not every base in the
    file: sized from all the bases, half the bases from host DNA gave the read checks half
    their plasmid depth (a 500 bp deletion in 25% of molecules was caught 1 time in 3)."""

    CAP = 50.0

    @classmethod
    def setUpClass(cls):
        rng = random.Random(17)
        cls.plasmid = _plain(3000, 31)
        reads = []
        for i in range(400):                                   # ~400x of plasmid
            k = rng.randrange(3000)
            s = _noisy(rng, cls.plasmid[k:] + cls.plasmid[:k])
            if i % 2:
                s = s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            reads.append((f"plasmid{i:04d}", s))
        for i in range(400):                                   # as many bases of host DNA
            reads.append((f"host{i:04d}", _plain(3000, 1000 + i)))
        random.Random(2).shuffle(reads)
        cls.d = Path(tempfile.mkdtemp())
        (cls.d / "bc.fasta").write_text(f">bc\n{cls.plasmid}\n")
        _write(cls.d / "bc.fastq", reads)

    def test_structural(self):
        from validation_engine.steps import structural as S
        res = S.analyze_barcode("bc", self.d / "bc.fasta", self.d / "bc.fastq", self.d / "s",
                                S.StructuralParams(max_coverage=self.CAP))
        self.assertGreaterEqual(res.mean_depth, 0.9 * self.CAP)
        self.assertLess(res.mean_depth, 1.2 * self.CAP)

    def test_heterogeneity(self):
        from validation_engine.steps import heterogeneity as H
        counts = H._pileup(self.plasmid, self.d / "bc.fastq",
                           H.HetParams(max_coverage=self.CAP))[0]
        depth = sum(sum(c.values()) for c in counts) / len(self.plasmid)
        self.assertGreaterEqual(depth, 0.85 * self.CAP)        # matches only: ~4% errors
        self.assertLess(depth, 1.2 * self.CAP)

    def test_support(self):
        from validation_engine.steps import support
        got = []
        for threads in (1, 3):
            res = support.pileup_barcode("bc", self.d / "bc.fasta", self.d / "bc.fastq",
                                         self.d / f"p{threads}", min_mapq=0,
                                         max_depth=self.CAP, threads=threads)
            self.assertGreaterEqual(res.mean_depth, 0.9 * self.CAP)
            self.assertLess(res.mean_depth, 1.3 * self.CAP)
            self.assertEqual(res.reads_total, 800)
            got.append((res.reads_sampled, res.reads_used,
                        (self.d / f"p{threads}" / "bc.base_support.tsv").read_text()))
        self.assertEqual(got[0], got[1])                       # it stops at the same read


if __name__ == "__main__":
    unittest.main(verbosity=2)
