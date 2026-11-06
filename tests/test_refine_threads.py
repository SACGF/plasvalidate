"""Refine maps its reads across --threads and gives the same consensus.

Refine was the largest serial block left at --threads 4 (FBC27737 barcode11: 21.4 s of wall
for 20.5 CPU-s). It now maps a batch of reads ahead across the threads, each with its own
mappy buffer, and takes them in the same order, stopping where it would have: every file it
writes and every number it returns are the same at any thread count.

Run:  python -m unittest tests.test_refine_threads -v
"""

from __future__ import annotations

import random
import unittest
from pathlib import Path

from tests._support import requires_mappy, temp_dir
from validation_engine.steps import refine

RND = random.Random(77)


def _rand(n):
    return "".join(RND.choice("ACGT") for _ in range(n))


def _noisy(seq, rate=0.04):
    out = []
    for b in seq:
        r = RND.random()
        if r < rate / 3:
            out.append(RND.choice("ACGT"))
        elif r < 2 * rate / 3:
            continue
        elif r < rate:
            out.append(b + RND.choice("ACGT"))
        else:
            out.append(b)
    return "".join(out)


def _rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


class TestPlacedOrder(unittest.TestCase):
    def test_same_order_any_threads(self):
        reads = list(range(200))
        for threads in (1, 2, 3, 8):
            got = list(refine._placed(iter(reads), lambda r, b: (r, r * r), None, threads))
            self.assertEqual(got, [(r, r * r) for r in reads], threads)

    def test_an_early_stop_maps_at_most_one_batch_more(self):
        mapped = []

        def place(r, b):
            mapped.append(r)
            return r
        threads = 4
        for r in refine._placed(iter(range(1000)), place, None, threads):
            if r == 100:
                break
        self.assertLessEqual(len(mapped), 101 + refine._BATCH_PER_THREAD * threads)
        self.assertEqual(sorted(mapped), list(range(len(mapped))))

    def test_each_thread_its_own_buffer(self):
        seen = {}

        def place(r, b):
            seen.setdefault(id(b), set()).add(r % 3)
            return r
        list(refine._placed(iter(range(300)), place, None, 3))
        self.assertEqual(len(seen), 3)                # three buffers, one per stripe
        self.assertTrue(all(len(v) == 1 for v in seen.values()))


@requires_mappy
class TestRefineThreads(unittest.TestCase):
    def setUp(self):
        self.d = temp_dir(self)
        draft = _rand(4000)
        truth = draft[:1500] + "ACGTT" + draft[1500:2600] + draft[2610:]   # an insertion, a deletion
        reads = []
        for i in range(260):
            k = RND.randrange(len(truth))
            r = _noisy(truth[k:] + truth[:k])
            if i % 5 == 0:
                r = r[:RND.randrange(800, 3000)]       # fragments, outside the window
            if i % 11 == 0:
                r = _rand(3500)                        # reads that do not align
            reads.append(_rc(r) if i % 2 else r)
        (self.d / "bc.fasta").write_text(f">bc\n{draft}\n")
        with open(self.d / "bc.fastq", "w") as fh:
            for i, s in enumerate(reads):
                fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")

    def _run(self, threads, **kw):
        out = self.d / f"out_{threads}_{len(list(self.d.iterdir()))}"
        res = refine.refine_barcode("bc", self.d / "bc.fasta", self.d / "bc.fastq", out,
                                    threads=threads, **kw)
        files = {p.name: p.read_bytes() for p in sorted(Path(out).iterdir()) if p.is_file()}
        return repr(res).replace(str(out), "OUT"), files

    def test_same_result_and_files(self):
        for kw in ({}, {"max_coverage": 12.0}, {"use_all_reads": False},
                   {"selection": "v3"}, {"selection": "v3", "strand_x": 5.0}):
            one = self._run(1, **kw)
            self.assertTrue(one[1])
            for threads in (2, 4):
                with self.subTest(kw=kw, threads=threads):
                    self.assertEqual(self._run(threads, **kw), one)


if __name__ == "__main__":
    unittest.main()
