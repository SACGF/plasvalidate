"""V3 refine: which reads, and the cleaner strand at a homopolymer (S4, off by default).

Refine took the first ~1000x of reads in the file, which is whatever order the basecaller wrote
them, and pooled both strands' votes. On the benchmark that decided knife-edge homopolymers by
luck: FBC27807 barcode20 needed G8 -> G9 and came out right only for the reads that happened to
come first, and FBC24981 barcode24 lost a correct A9 because the reverse strand under-reads
that run (T9 in 4% of those reads, A9 in 68% of the forward ones) and pooled, 61% of reads skip
a base.

V3: reads in a fixed pseudo-random order (a hash of the read ID), whole-plasmid reads first, up
to ~600x of aligned bases from each strand; the same pooled vote; then S4, which re-calls each
homopolymer's length from the strand whose per-read run lengths are most concentrated.

Run:  python -m unittest tests.test_refine_v3 -v
"""

from __future__ import annotations

import gzip
import hashlib
import random
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from tests._support import requires_mappy
from validation_engine.steps import refine


def _plain(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _rc(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


class TestV3Order(unittest.TestCase):
    def test_whole_plasmid_reads_come_first_in_a_fixed_order(self):
        L = 5000
        reads = [(f"r{i}", "A" * (L if i % 3 == 0 else 1200)) for i in range(30)]
        with tempfile.TemporaryDirectory() as tmp:
            def order(rs, name):
                path = Path(tmp) / name
                path.write_text("".join(f"@{n}\n{s}\n+\n{'I' * len(s)}\n" for n, s in rs))
                return [(r.header[1:], r.seq) for r in refine._v3_records(path, L)]
            a = order(reads, "a.fastq")
            b = order(list(reversed(reads)), "b.fastq")
        self.assertEqual([r[0] for r in a], [r[0] for r in b])        # input order doesn't matter
        whole = [len(r[1]) == L for r in a]
        self.assertEqual(whole, sorted(whole, reverse=True))          # whole-plasmid first
        self.assertNotEqual([r[0] for r in a if len(r[1]) == L],      # not just file order
                            [r[0] for r in reads if len(r[1]) == L])


def _old_v3_source(reads_path, L, pass_bp=None):
    """V3's read order as refine built it before streaming, holding every read in memory."""
    key = lambda rec: rec.header[1:].split()[0] if rec.header else ""
    ordered = sorted(refine.iter_records(reads_path),
                     key=lambda rec: hashlib.md5(key(rec).encode()).hexdigest())
    whole = [r for r in ordered if 0.9 * L <= r.length <= 1.1 * L]
    rest = [r for r in ordered if not 0.9 * L <= r.length <= 1.1 * L]
    return whole + rest


def _write_mixed_reads(path: Path, L: int, n: int, seed: int) -> None:
    """Reads of every length class (whole-plasmid, edge of the window, fragments, longer),
    with header comments and some repeated read IDs."""
    rng = random.Random(seed)
    lengths = [L, int(0.9 * L), int(1.1 * L), int(0.9 * L) - 1, int(1.1 * L) + 1, 300, 2 * L]
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt") as fh:
        for i in range(n):
            name = f"r{i % (n - 5)}"                    # the last 5 IDs repeat earlier ones
            seq = "".join(rng.choice("ACGT") for _ in range(rng.choice(lengths)))
            fh.write(f"@{name}\trunid=x ch={i}\n{seq}\n+\n{'I' * len(seq)}\n")


class TestV3Streams(unittest.TestCase):
    """V3 held every read to sort them (~2 bytes per base, ~2 GB for a 1 Gb barcode). It now
    keeps each read's hash and length, and reads the file again for the reads themselves."""

    def test_reads_come_in_exactly_the_old_order(self):
        L = 400
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("bc.fastq", "bc.fastq.gz"):
                path = Path(tmp) / name
                _write_mixed_reads(path, L, 300, seed=len(name))
                want = _old_v3_source(path, L)
                for pass_bp in (1, 5000, 40_000, 10 ** 9):
                    with self.subTest(file=name, pass_bp=pass_bp):
                        got = list(refine._v3_records(path, L, pass_bp=pass_bp))
                        self.assertEqual(got, want)

    def _by_hash(self, n=3):
        """n read IDs in V3 order (ascending MD5)."""
        names = [f"r{i}" for i in range(50)]
        return sorted(names, key=lambda s: hashlib.md5(s.encode()).hexdigest())[:n]

    def _passes(self, path, L, pass_bp):
        """The reads in order, and how many times the file had been opened after each."""
        calls, seen = [], []
        real = refine.iter_records
        with mock.patch.object(refine, "iter_records",
                               lambda p: calls.append(p) or real(p)):
            for rec in refine._v3_records(path, L, pass_bp=pass_bp):
                seen.append((rec.header[1:], len(calls)))
        return seen

    def test_a_read_after_one_let_go_is_not_held_out_of_order(self):
        # n2 is let go to make room for n1; n3 then fits the budget but comes after n2
        n1, n2, n3 = self._by_hash()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bc.fastq"
            path.write_text("".join(f"@{n}\n{'A' * k}\n+\n{'I' * k}\n"
                                    for n, k in ((n2, 1100), (n1, 1100), (n3, 900))))
            seen = self._passes(path, 1000, pass_bp=2000)
        self.assertEqual([s for s, _ in seen], [n1, n2, n3])

    def test_the_first_pass_holds_no_more_than_its_budget(self):
        # m1 arrives last and two reads must go to keep within 2,000 bp: only m1 is held,
        # so m2 needs the second pass
        m1, m2, m3 = self._by_hash()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bc.fastq"
            path.write_text("".join(f"@{n}\n{'A' * k}\n+\n{'I' * k}\n"
                                    for n, k in ((m2, 1000), (m3, 990), (m1, 1100))))
            seen = self._passes(path, 1000, pass_bp=2000)
        self.assertEqual(seen, [(m1, 1), (m2, 2), (m3, 2)])

    def test_an_empty_file_gives_no_reads(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bc.fastq"
            path.write_text("")
            self.assertEqual(list(refine._v3_records(path, 500)), [])

    def test_memory_does_not_grow_with_the_read_count(self):
        import tracemalloc

        L = 3000

        def peak(n):
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "bc.fastq"
                _write_mixed_reads(path, L, n, seed=n)
                tracemalloc.start()
                for _ in refine._v3_records(path, L, pass_bp=300_000):
                    pass
                top = tracemalloc.get_traced_memory()[1]
                tracemalloc.stop()
                return top

        small, big = peak(500), peak(2000)          # ~1.5 and ~6 Mb of reads
        # holding the reads costs over 2 bytes a base, ~9 MB more for the extra 1,500 reads;
        # a hash and a length per read cost under 0.2 MB
        self.assertLess(big - small, 1_000_000)
        self.assertLess(big, 3_000_000)

    def test_a_run_that_stops_within_the_first_reads_reads_the_file_once(self):
        L = 400
        calls = []
        real = refine.iter_records

        def counting(path):
            calls.append(path)
            return real(path)

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bc.fastq"
            _write_mixed_reads(path, L, 300, seed=4)
            want = _old_v3_source(path, L)
            with mock.patch.object(refine, "iter_records", counting):
                source = refine._v3_records(path, L, pass_bp=5000)
                first = [next(source) for _ in range(10)]          # ~4,000 bp of whole reads
                self.assertEqual(len(calls), 1)
                rest = list(source)                                # the rest needs more passes
        self.assertEqual(first + rest, want)
        # then a pass per further ~5,000 bp of reads in order, not one per read
        passes = 1 + -(-sum(r.length for r in want) // 5000)
        self.assertGreater(len(calls), 2)
        self.assertLessEqual(len(calls), passes + 1)


class TestCleanerStrand(unittest.TestCase):
    LEFT, RIGHT = "GATCCTAGCATGCTTG", "GAGGACACAATCTTCG"

    def _plasmid(self, run):
        return _plain(1500, 1) + self.LEFT + "A" * run + self.RIGHT + _plain(1500, 2)

    def _reads(self):
        # forward reads mostly A9; reverse reads smeared short, as barcode24's T run is
        reads = []
        for n, run in ((70, 9), (28, 8), (2, 10)):
            reads += [self._plasmid(run)] * n
        for n, run in ((32, 5), (25, 6), (6, 7), (31, 8), (4, 9)):
            reads += [_rc(self._plasmid(run))] * n
        return reads

    def test_a_run_is_recalled_from_the_cleaner_strand(self):
        cons, edits = refine._s4_cleaner_strand(self._plasmid(8), self._reads())
        self.assertEqual(cons, self._plasmid(9))
        self.assertEqual([(e[1], e[2]) for e in edits], [(8, 9)])

    def test_a_run_both_strands_agree_on_is_left_alone(self):
        reads = [self._plasmid(9)] * 60 + [_rc(self._plasmid(9))] * 60
        cons, edits = refine._s4_cleaner_strand(self._plasmid(9), reads)
        self.assertEqual((cons, edits), (self._plasmid(9), []))

    def test_too_few_reads_on_both_strands_changes_nothing(self):
        reads = [self._plasmid(9)] * 5 + [_rc(self._plasmid(5))] * 5
        cons, _ = refine._s4_cleaner_strand(self._plasmid(8), reads)
        self.assertEqual(cons, self._plasmid(8))


class TestCallsFollowTheEdit(unittest.TestCase):
    def test_positions_after_a_longer_run_shift_by_one(self):
        calls = [(i, 100, 1.0) for i in range(20)]
        out = refine._shift_calls(calls, [(5, 3, 4, 0.9)])     # run at 5..7 grows to 5..8
        self.assertEqual([p for p, _, _ in out][:9], [0, 1, 2, 3, 4, 5, 6, 7, 9])
        self.assertEqual(out[-1][0], 20)

    def test_positions_after_a_shorter_run_shift_back(self):
        calls = [(i, 100, 1.0) for i in range(20)]
        out = refine._shift_calls(calls, [(5, 4, 3, 0.9)])     # run at 5..8 shrinks to 5..7
        self.assertEqual([p for p, _, _ in out][:8], [0, 1, 2, 3, 4, 5, 6, 7])
        self.assertEqual(out[-1][0], 18)
        self.assertEqual(len(out), 19)                          # the dropped base's row goes


@requires_mappy
class TestRefineV3(unittest.TestCase):
    def test_each_strand_is_filled_to_its_share_and_no_further(self):
        # 300 forward and 60 reverse whole-plasmid reads; at 20x per strand V3 takes ~20 of
        # each and stops, not the first 40 forward reads or all 360
        truth = _plain(3000, 11)
        d = Path(tempfile.mkdtemp())
        (d / "bc.fasta").write_text(f">bc\n{truth}\n")
        rng = random.Random(12)
        with open(d / "bc.fastq", "w") as fh:
            for i in range(360):
                k = rng.randrange(len(truth))
                r = truth[k:] + truth[:k]
                if i >= 300:
                    r = _rc(r)
                fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
        res = refine.refine_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "out",
                                    selection="v3", strand_x=20.0)
        self.assertGreaterEqual(res.reads_used, 38)
        self.assertLessEqual(res.reads_used, 44)

    def test_streaming_writes_what_holding_every_read_wrote(self):
        truth = _plain(2500, 21)
        rng = random.Random(22)
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "bc.fasta").write_text(f">bc\n{truth}\n")
            with gzip.open(d / "bc.fastq.gz", "wt") as fh:
                for i in range(400):
                    k = rng.randrange(len(truth))
                    r = truth[k:] + truth[:k]
                    r = r[: rng.choice((len(r), len(r), 900))]          # some fragments
                    r = "".join(c if rng.random() > 0.03 else rng.choice("ACGT") for c in r)
                    if i % 3 == 0:
                        r = _rc(r)
                    fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
            outs, opened = {}, []
            real = refine.iter_records
            for label, source in (("held", _old_v3_source), ("streamed", refine._v3_records)):
                with mock.patch.object(refine, "_v3_records", source), \
                        mock.patch.object(refine, "_V3_PASS_BP", 50_000), \
                        mock.patch.object(refine, "iter_records",
                                          lambda p: opened.append(label) or real(p)):
                    res = refine.refine_barcode("bc", d / "bc.fasta", d / "bc.fastq.gz",
                                                d / label, selection="v3", strand_x=40.0,
                                                s4=True)
                outs[label] = (res.reads_used, res.reads_in_window,
                               *[(d / label / f"bc{s}").read_bytes()
                                 for s in (".fasta", ".agreement_track.tsv",
                                           ".base_calls.tsv")])
            self.assertGreater(outs["held"][0], 0)
            self.assertEqual(outs["streamed"], outs["held"])
            self.assertGreater(opened.count("streamed"), 2)     # it did walk in passes

    def test_refine_keeps_a_run_the_reverse_strand_under_reads(self):
        t = TestCleanerStrand()
        truth = t._plasmid(9)
        d = Path(tempfile.mkdtemp())
        (d / "bc.fasta").write_text(f">bc\n{truth}\n")
        rng = random.Random(3)
        with open(d / "bc.fastq", "w") as fh:
            for i, r in enumerate(t._reads() * 3):
                k = rng.randrange(len(r))
                rot = r[k:] + r[:k]
                fh.write(f"@r{i}\n{rot}\n+\n{'I' * len(rot)}\n")
        today = refine.refine_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "today")
        v3 = refine.refine_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "v3",
                                   selection="v3", s4=True)
        seq = lambda res: refine._load_single_fasta(res.output)[1]
        self.assertNotIn(truth, seq(today) + seq(today))       # pooled drops a base, as on bc24
        self.assertIn(seq(v3), truth + truth)                   # V3 keeps A9
        self.assertEqual(len(seq(v3)), len(truth))


if __name__ == "__main__":
    unittest.main()
