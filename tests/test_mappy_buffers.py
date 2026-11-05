"""Reads mapped one by one are mapped with a reused mappy buffer, and give the same results.

mappy's ``Aligner.map(seq)`` without ``buf=`` makes and frees a thread buffer for every
call: about 2.9 ms on a 7 kb read, half as much again as the alignment (FBC27737 barcode11,
1,000 reads: 8.65 s without, 5.78 s with one reused buffer, the same hits). The support
pileup at one thread with no read checks (every second plasmid's own run), the structural
walk and its clipped ends, the strand hybrid, host filtering, blank wells and the read
consensus now each map with one buffer.

Every test runs the step twice on the same reads, once with mappy as it is and once with
mappy wrapped so each ``map`` call is recorded: the results must be the same, and every
call must have had a buffer.

Run:  python -m unittest tests.test_mappy_buffers -v
"""

from __future__ import annotations

import random
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

try:
    import mappy
    HAVE_MAPPY = True
except ImportError:            # CI without the bioinformatics stack
    HAVE_MAPPY = False

RND = random.Random(2024)


def _rand(n):
    return "".join(RND.choice("ACGT") for _ in range(n))


def _noisy(seq, rate=0.03):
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
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _reads(plasmid, n, junk=0):
    L = len(plasmid)
    out = []
    for i in range(n):
        k = RND.randrange(L)
        r = _noisy(plasmid[k:] + plasmid[:k])
        if i % 7 == 3:                                # a deletion carried by a few reads
            r = r[:1000] + r[1600:]
        out.append(_rc(r) if i % 2 else r)
    out += [_rand(3000) for _ in range(junk)]
    return out


def _write(path, reads):
    with open(path, "w") as fh:
        for i, s in enumerate(reads):
            fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")
    return path


class _Recorder:
    """mappy, with every Aligner's map() calls recorded: did each have a buffer?"""

    def __init__(self):
        self.calls = []
        rec = self

        class Aligner:
            def __init__(self, *a, **kw):
                self._a = mappy.Aligner(*a, **kw)

            def __bool__(self):
                return bool(self._a)

            def __getattr__(self, name):
                return getattr(self._a, name)

            def map(self, seq, *a, buf=None, **kw):
                rec.calls.append(buf is not None)
                return self._a.map(seq, *a, buf=buf, **kw)

        self.module = types.ModuleType("mappy")
        for name in dir(mappy):
            if not name.startswith("__"):
                setattr(self.module, name, getattr(mappy, name))
        self.module.Aligner = Aligner

    def __enter__(self):
        self._patch = mock.patch.dict(sys.modules, {"mappy": self.module})
        self._patch.start()
        return self

    def __exit__(self, *exc):
        self._patch.stop()
        return False


PLASMID = _rand(5000)


@unittest.skipUnless(HAVE_MAPPY, "needs mappy")
class BufferedMappingTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.fasta = cls.tmp / "bc.fasta"
        cls.fasta.write_text(f">bc\n{PLASMID}\n")
        cls.reads = _write(cls.tmp / "bc.fastq", _reads(PLASMID, 60, junk=5))

    def _both(self, fn):
        """fn() with mappy as it is, then recorded: (plain result, recorded result, calls)."""
        plain = fn("plain")
        with _Recorder() as rec:
            recorded = fn("recorded")
        self.assertTrue(rec.calls, "nothing was mapped")
        return plain, recorded, rec.calls

    def test_support_one_thread_no_read_checks(self):
        from validation_engine.steps import support

        def go(tag):
            out = self.tmp / f"support_{tag}"
            r = support.pileup_barcode("bc", self.fasta, self.reads, out, threads=1)
            return (r.reads_used, r.reads_sampled, r.mean_depth,
                    (out / f"bc.{support.TRACK_SUFFIX}").read_text())
        plain, recorded, calls = self._both(go)
        self.assertEqual(plain, recorded)
        self.assertTrue(all(calls))

    def test_structural_walk_and_clipped_ends(self):
        from validation_engine.steps import structural

        def go(tag):
            r = structural.analyze_barcode("bc", self.fasta, self.reads, self.tmp / f"sv_{tag}")
            return repr(r)
        plain, recorded, calls = self._both(go)
        self.assertEqual(plain, recorded)
        self.assertTrue(all(calls))
        self.assertGreater(len(calls), 60)            # the clipped ends were mapped too

    def test_strand_hybrid_segments(self):
        from validation_engine.steps import strand_hybrid

        def go(tag):
            return strand_hybrid.segments(PLASMID, self.reads, [(100, 140), (2500, 2540)])
        plain, recorded, calls = self._both(go)
        self.assertEqual(plain, recorded)
        self.assertTrue(all(calls))

    def test_host_filter(self):
        from validation_engine.steps import hostfilter

        def go(tag):
            host = self.tmp / "host.fasta"
            host.write_text(f">host\n{PLASMID[:3000]}\n")
            aligner = hostfilter.build_aligner(host)
            out = self.tmp / f"host_{tag}.fastq"
            r = hostfilter.hostfilter_barcode("bc", self.reads, out, aligner, min_coverage=0.5)
            return r.reads_in, r.reads_kept, out.read_text()
        plain, recorded, calls = self._both(go)
        self.assertEqual(plain, recorded)
        self.assertTrue(all(calls))

    def test_host_read_without_a_buffer_still_works(self):
        from validation_engine.steps import hostfilter
        host = self.tmp / "host2.fasta"
        host.write_text(f">host\n{PLASMID}\n")
        aligner = hostfilter.build_aligner(host)
        q = PLASMID[1000:3000]
        self.assertEqual(hostfilter.is_host_read(aligner, q, 0.5),
                         hostfilter.is_host_read(aligner, q, 0.5, mappy.ThreadBuffer()))

    def test_blank_well_ecoli_count(self):
        from validation_engine.steps import control

        def go(tag):
            # a stand-in "genome" (a path of its own per run: the aligner is cached by path)
            eco = self.tmp / f"eco_{tag}.fasta"
            eco.write_text(f">eco\n{PLASMID}\n")
            r = control.run("bc", self.reads, self.tmp / f"ctl_{tag}", ecoli_fasta=str(eco))
            return r.reads, r.reads_long, r.reads_kept, r.reads_ecoli
        plain, recorded, calls = self._both(go)
        self.assertEqual(plain, recorded)
        self.assertGreater(plain[3], 0)
        self.assertTrue(all(calls))

    def test_read_consensus_orient_and_windows(self):
        from validation_engine.steps import read_consensus as RC
        reads = [(f"r{i}", s) for i, s in enumerate(_reads(PLASMID, 12))]

        def poa(pieces):
            return pieces[0]                          # the seed's piece: no abPOA needed

        def go(tag):
            offsets: list = []
            oriented = RC.orient_reads(reads, PLASMID, RC.ReadConsensusParams(),
                                       offsets_out=offsets)
            return oriented, offsets, RC.window_consensus(oriented, 0, poa=poa)
        plain, recorded, calls = self._both(go)
        self.assertEqual(plain, recorded)
        self.assertTrue(all(calls))


if __name__ == "__main__":
    unittest.main()
