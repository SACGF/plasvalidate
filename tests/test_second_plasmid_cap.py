"""The second plasmid's read collection stops mapping to the delivered sequence at its cap.

collect_reads keeps the unexplained, not E. coli, reads of 1 kb or more lowest in hash order
up to MAX_DEPTH x the delivered length, and counts every unexplained read that maps to E. coli
(reads_ecoli in second_plasmid_summary.tsv). It mapped every read to the delivered sequence
first. With the reads in memory (fastq.shared_reads) it now walks them in the order the kept
ones are chosen in, and past the cap maps each to E. coli first, and to the delivered sequence
only when it is E. coli: the same reads kept, the same bases and the same E. coli count, from
far fewer alignments (barcode11: 6.2 ms a read to the plasmid, 0.26 ms to E. coli).

Run:  python -m unittest tests.test_second_plasmid_cap -v
"""

from __future__ import annotations

import gzip
import random
import unittest
from pathlib import Path

from tests._support import requires_mappy, temp_dir
from validation_engine import fastq

RND = random.Random(5150)


def _rand(n: int) -> str:
    return "".join(RND.choice("ACGT") for _ in range(n))


def _noisy(seq: str, rate: float = 0.03) -> str:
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


BACKBONE = _rand(1500)
PLASMID = BACKBONE + _rand(2500)
OTHER = BACKBONE + _rand(3200)
HOST = _rand(60_000)


def _piece(source: str, lo: int, hi: int) -> str:
    k = RND.randrange(len(source))
    rot = source[k:] + source[:k]
    return _noisy(rot[:RND.randrange(lo, min(hi, len(rot)))])


@requires_mappy
class TestCollectToCap(unittest.TestCase):
    def setUp(self):
        self.tmp = temp_dir(self)
        reads = ([_piece(PLASMID, 1500, 4000) for _ in range(150)]
                 + [_piece(OTHER, 1500, 4700) for _ in range(160)]
                 + [_piece(HOST, 1000, 4000) for _ in range(70)]
                 + [_rand(600) for _ in range(20)])                    # under 1 kb
        RND.shuffle(reads)
        self.trim = self.tmp / "trim"
        self.trim.mkdir()
        self.reads = self.trim / "bc.fastq"
        with open(self.reads, "w") as fh:
            for i, s in enumerate(reads):
                fh.write(f"@read{i} ch=1\n{s}\n+\n{'7' * len(s)}\n")
        self.host = self.tmp / "host.fasta"
        self.host.write_text(f">host\n{HOST}\n")

    def _collect(self, shared: bool, max_depth: float, ecoli: bool):
        from validation_engine.steps import heterogeneity, second_plasmid as S
        heterogeneity._genome_aligner.cache_clear()
        out = self.tmp / f"out_{shared}_{max_depth}_{ecoli}.fastq.gz"
        kw = dict(ecoli_fasta=str(self.host) if ecoli else None, max_depth=max_depth)
        if shared:
            with fastq.shared_reads(self.trim):
                self.assertIsNotNone(fastq.shared_records(self.reads))
                got = S.collect_reads(PLASMID, self.reads, out, **kw)
        else:
            got = S.collect_reads(PLASMID, self.reads, out, **kw)
        return got, gzip.decompress(out.read_bytes())

    def test_same_reads_bases_and_ecoli_count(self):
        for max_depth in (40, 1, 0):
            for ecoli in (True, False):
                with self.subTest(max_depth=max_depth, ecoli=ecoli):
                    old = self._collect(False, max_depth, ecoli)
                    new = self._collect(True, max_depth, ecoli)
                    self.assertEqual(new, old)
                    if ecoli:
                        self.assertGreater(old[0][2], 0)      # some host reads were dropped
                    self.assertGreater(old[0][0], 0)

    def test_past_the_cap_only_ecoli_reads_are_mapped_to_the_plasmid(self):
        from unittest import mock

        from validation_engine.steps import second_plasmid as S
        calls = {"plasmid": 0}
        real = S._explained

        def counting(*a, **k):
            calls["plasmid"] += 1
            return real(*a, **k)
        with mock.patch.object(S, "_explained", counting):
            self._collect(False, 15, True)
            every = calls["plasmid"]
            calls["plasmid"] = 0
            self._collect(True, 15, True)
            capped = calls["plasmid"]
        self.assertLess(capped, every / 2)


if __name__ == "__main__":
    unittest.main()
