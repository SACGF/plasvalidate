"""The second plasmid's read collection stops mapping to the delivered sequence at its cap.

collect_reads keeps the unexplained, not E. coli, reads of 1 kb or more lowest in hash order
up to MAX_DEPTH x the delivered length, and counts every unexplained read that maps to E. coli
(reads_ecoli in second_plasmid_summary.tsv). It mapped every read to the delivered sequence
first. With the reads in memory (fastq.shared_reads) it now walks them in the order the kept
ones are chosen in, and past the cap maps each to E. coli first, and to the delivered sequence
only when it is E. coli: the same reads kept, the same bases and the same E. coli count, from
far fewer alignments (barcode11: 6.2 ms a read to the plasmid, 0.26 ms to E. coli).

1.3.2: reads not held in memory (over fastq.SHARED_READS_MAX_BASES) are walked the same way,
from disk in batches by hash range, where every one used to be mapped (about 95 CPU-s on a
50% mixture); and a read the support walk already placed on the same sequence
(second_plasmid.Placements) is not mapped again. Every way is held to 1.3.1's full walk, kept
below as the reference.

Run:  python -m unittest tests.test_second_plasmid_cap -v
"""

from __future__ import annotations

import gzip
import random
import unittest
from pathlib import Path
from unittest import mock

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


def _full_walk(consensus, reads_path, out_fastq, *, ecoli_fasta=None, max_depth=600.0,
               span_frac=0.9, identity=0.8):
    """1.3.1's collect_reads for reads not in memory: every read mapped, then capped."""
    import mappy

    from validation_engine.steps import second_plasmid as S
    L = len(consensus)
    aligner = mappy.Aligner(seq=consensus + consensus, preset="map-ont")
    eco = None
    if ecoli_fasta:
        from validation_engine.steps.heterogeneity import _genome_aligner
        eco = _genome_aligner(ecoli_fasta)
    buf = mappy.ThreadBuffer()
    cap = max_depth * L if max_depth and max_depth > 0 else None
    picked, dropped = [], 0
    for rec in fastq.iter_records(reads_path):
        q = rec.seq.upper()
        if len(q) < S.MIN_READ_LEN:
            continue
        if S._explained(list(aligner.map(q, buf=buf)), len(q), L, span_frac, identity):
            continue
        if eco is not None and S._is_ecoli(eco, q, buf):
            dropped += 1
            continue
        picked.append((fastq.read_hash(rec), rec.header.split()[0], len(q)))
    picked.sort()
    keep, bases = set(), 0
    for _, name, n in picked:
        if cap is not None and bases >= cap:
            break
        keep.add(name)
        bases += n
    S._write_kept(reads_path, out_fastq, keep)
    return len(keep), bases, dropped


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
        self.n = 0

    def _out(self):
        self.n += 1
        return self.tmp / f"out{self.n}.fastq.gz"

    def _reference(self, max_depth: float, ecoli: bool):
        from validation_engine.steps import heterogeneity
        heterogeneity._genome_aligner.cache_clear()
        out = self._out()
        got = _full_walk(PLASMID, self.reads, out, max_depth=max_depth,
                         ecoli_fasta=str(self.host) if ecoli else None)
        return got, gzip.decompress(out.read_bytes())

    def _collect(self, shared: bool, max_depth: float, ecoli: bool, placements=None):
        from validation_engine.steps import heterogeneity, second_plasmid as S
        heterogeneity._genome_aligner.cache_clear()
        out = self._out()
        kw = dict(ecoli_fasta=str(self.host) if ecoli else None, max_depth=max_depth,
                  placements=placements)
        if shared:
            with fastq.shared_reads(self.trim):
                self.assertIsNotNone(fastq.shared_records(self.reads))
                got = S.collect_reads(PLASMID, self.reads, out, **kw)
        else:
            self.assertIsNone(fastq.shared_records(self.reads))
            got = S.collect_reads(PLASMID, self.reads, out, **kw)
        return got, gzip.decompress(out.read_bytes())

    def _placements(self, consensus=PLASMID, depth=0.0):
        """The support walk's placements of the reads on *consensus* (its pileup capped at
        *depth* x, 0 = every read)."""
        from validation_engine.steps import second_plasmid as S, support
        fa = self.tmp / f"final{self.n}.fasta"
        fa.write_text(f">bc\n{consensus}\n")
        pl = S.Placements(consensus)
        support.pileup_barcode("bc", fa, self.reads, self.tmp / f"sup{self.n}",
                               max_depth=depth, observers=[pl])
        self.n += 1
        return pl

    def test_same_reads_bases_and_ecoli_count(self):
        for max_depth in (40, 1, 0):
            for ecoli in (True, False):
                with self.subTest(max_depth=max_depth, ecoli=ecoli):
                    old = self._reference(max_depth, ecoli)
                    self.assertEqual(self._collect(True, max_depth, ecoli), old)
                    self.assertEqual(self._collect(False, max_depth, ecoli), old)
                    if ecoli:
                        self.assertGreater(old[0][2], 0)      # some host reads were dropped
                    self.assertGreater(old[0][0], 0)

    def test_from_disk_in_many_small_batches(self):
        from validation_engine.steps import second_plasmid as S
        total = sum(len(r.seq) for r in fastq.iter_records(self.reads))
        for max_depth in (40, 3):
            old = self._reference(max_depth, True)
            # batches of about a fiftieth of the reads: many passes, the same walk
            with mock.patch.object(S, "WALK_BATCH_BASES", total // 50):
                self.assertEqual(self._collect(False, max_depth, True), old)

    def test_disk_walk_gives_the_in_memory_order(self):
        from validation_engine.steps import second_plasmid as S
        records = list(fastq.iter_records(self.reads))
        want = sorted((fastq.read_hash(r), r.header.split()[0], len(r.seq), i)
                      for i, r in enumerate(records) if len(r.seq) >= S.MIN_READ_LEN)
        total = sum(len(r.seq) for r in records)
        with mock.patch.object(S, "WALK_BATCH_BASES", total // 7):
            got = [key for key, seq in S._disk_order(self.reads, 4000.0)]
        self.assertEqual(got, want)
        rest = [key for key, _ in S._disk_rest(self.reads, want[100])]
        self.assertEqual(sorted(rest), want[100:])

    def test_past_the_cap_only_ecoli_reads_are_mapped_to_the_plasmid(self):
        from validation_engine.steps import second_plasmid as S
        calls = {"plasmid": 0}
        real = S._longest

        def counting(*a, **k):
            calls["plasmid"] += 1
            return real(*a, **k)
        with mock.patch.object(S, "_longest", counting):
            self._collect(False, 0, True)                 # no cap: every read is mapped
            every = calls["plasmid"]
            for shared in (True, False):
                calls["plasmid"] = 0
                self._collect(shared, 15, True)
                self.assertLess(calls["plasmid"], every / 2, shared)

    def test_placements_from_the_support_walk(self):
        from validation_engine.steps import second_plasmid as S
        for depth in (0.0, 30.0):                         # the walk met every read, or some
            pl = self._placements(depth=depth)
            self.assertTrue(pl.longest)
            for shared in (True, False):
                for max_depth in (40, 0):
                    with self.subTest(depth=depth, shared=shared, max_depth=max_depth):
                        old = self._reference(max_depth, True)
                        calls = {"n": 0}
                        real = S._longest

                        def counting(*a, **k):
                            calls["n"] += 1
                            return real(*a, **k)
                        with mock.patch.object(S, "_longest", counting):
                            got = self._collect(shared, max_depth, True, placements=pl)
                        self.assertEqual(got, old)
                        if depth == 0.0 and max_depth:
                            self.assertEqual(calls["n"], 0)   # every read already placed

    def test_placements_on_another_sequence_are_not_used(self):
        from validation_engine.steps import second_plasmid as S
        pl = self._placements(consensus=OTHER)
        old = self._reference(40, True)
        self.assertEqual(self._collect(True, 40, True, placements=pl), old)
        # placed on this sequence but wrong: they would be used (so the guard is the sequence)
        bogus = S.Placements(PLASMID.lower())
        bogus.longest = {k: None for k in pl.longest}
        self.assertNotEqual(self._collect(True, 40, True, placements=bogus), old)

    def test_a_read_is_known_by_id_and_sequence(self):
        from validation_engine.steps import second_plasmid as S
        pl = S.Placements(PLASMID)

        class Hit:
            q_st, q_en, mlen, blen = 0, 1500, 1400, 1500
        rec = fastq.FastqRecord("@r1 ch=1", "ACGT" * 400, "+", "")
        pl(rec, rec.seq, [Hit()])
        pl(fastq.FastqRecord("@short", "ACGT" * 10, "+", ""), "ACGT" * 10, [Hit()])
        self.assertEqual(pl.longest, {S._read_key("@r1", "ACGT" * 400): (1500, 1400, 1500)})
        self.assertNotIn(S._read_key("@r1", "TGCA" * 400), pl.longest)


@requires_mappy
class TestSupportObservers(unittest.TestCase):
    """An observer sees the walk's reads and changes nothing the pileup or its passes do."""

    def test_pileup_and_passes_unchanged_and_every_read_seen(self):
        from validation_engine.steps import heterogeneity as H, second_plasmid as S, support
        tmp = temp_dir(self)
        reads = [_piece(PLASMID, 1500, 4000) for _ in range(80)] + [
            _piece(OTHER, 1500, 4700) for _ in range(60)] + [_rand(700) for _ in range(10)]
        path = tmp / "bc.fastq"
        with open(path, "w") as fh:
            for i, q in enumerate(reads):
                fh.write(f"@read{i}\n{q}\n+\n{'7' * len(q)}\n")
        fa = tmp / "bc.fasta"
        fa.write_text(f">bc\n{PLASMID}\n")
        seen, plain = {}, None
        for threads in (1, 3):
            for observe in (False, True):
                out = tmp / f"o{threads}{observe}"
                hp = H.HetPass(PLASMID, H.HetParams(ecoli_fasta=None))
                pl = S.Placements(PLASMID)
                r = support.pileup_barcode("bc", fa, path, out, threads=threads, max_depth=20,
                                           passes=[hp], observers=[pl] if observe else [])
                got = (r.reads_used, r.reads_sampled, r.mean_depth,
                       (out / f"bc.{support.TRACK_SUFFIX}").read_text(), repr(hp.result()))
                if observe:
                    seen[threads] = pl.longest
                    self.assertEqual(got, plain)
                else:
                    plain = got
        self.assertTrue(seen[1])
        self.assertEqual(seen[1], seen[3])


if __name__ == "__main__":
    unittest.main()
