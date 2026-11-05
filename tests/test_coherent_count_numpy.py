"""The mixed-clone check's k-mer overlap count, in numpy, gives the Python loop's numbers.

The overlap test (heterogeneity._coherent_count) samples each foreign read's canonical 15-mers
by crc32 and counts, for every pair of reads, the k-mers they share. It was a Python loop over
every read's k-mers and every other read holding each one: 4.3 s on a 50/50 mixture
(FBC27737 barcode11). Both the sampling and the count are now numpy. These tests hold the
new code to the old one, kept here as the reference: the same k-mers per read, the same
shared counts per pair, the same coherent count, including reads with an N in them.

Run:  python -m unittest tests.test_coherent_count_numpy -v
"""

from __future__ import annotations

import random
import unittest
from collections import Counter, defaultdict

from validation_engine.steps import heterogeneity as H


def _reference_count(foreign, p):
    """1.3.1's _coherent_count, verbatim."""
    if len(foreign) <= p.coherent_partners:
        return 0
    need = max(10, p.coherent_overlap // 32)
    kmers = [H._sampled_kmers(s) for s in foreign]
    index: dict = defaultdict(list)
    for i, ks in enumerate(kmers):
        for k in ks:
            index[k].append(i)
    n = 0
    for i, ks in enumerate(kmers):
        shared = Counter()
        for k in ks:
            for j in index[k]:
                if j != i:
                    shared[j] += 1
        n += sum(1 for c in shared.values() if c >= need) >= p.coherent_partners
    return n


def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _noisy(seq, rng, err=0.03):
    out = []
    for ch in seq:
        r = rng.random()
        if r < err / 3:
            continue                                   # deletion
        if r < 2 * err / 3:
            out.append(rng.choice("ACGT"))             # substitution
        elif r < err:
            out.append(ch + rng.choice("ACGT"))        # insertion
        else:
            out.append(ch)
    return "".join(out)


def _revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _reads_of(molecule, n, rng, lo=1200, hi=4000):
    out = []
    L = len(molecule)
    for _ in range(n):
        start, ln = rng.randrange(L), rng.randrange(lo, hi)
        piece = (molecule + molecule)[start:start + ln]
        piece = _noisy(piece, rng)
        out.append(_revcomp(piece) if rng.random() < 0.5 else piece)
    return out


class SampledKmersTest(unittest.TestCase):
    def test_same_kmers_as_the_python_sampler(self):
        rng = random.Random(7)
        for n in (0, 1, 14, 15, 16, 40, 1000, 5000):
            seq = _rand(n, rng)
            want = sorted(H._code_of(k) for k in H._sampled_kmers(seq))
            self.assertEqual(H._sampled_ids(seq, {}).tolist(), want, n)

    def test_low_complexity_and_palindromes(self):
        for seq in ("A" * 300, "AC" * 200, "GAATTC" * 60, "ACGT" * 100,
                    "AAAAAAAAAAAAAAATTTTTTTTTTTTTTT" * 5):
            want = sorted(H._code_of(k) for k in H._sampled_kmers(seq))
            self.assertEqual(H._sampled_ids(seq, {}).tolist(), want, seq[:12])

    def test_a_read_with_other_letters_falls_back(self):
        rng = random.Random(3)
        seq = _rand(800, rng) + "N" + _rand(800, rng) + "R" + _rand(400, rng)
        self.assertIsNone(H._canonical_codes(seq))
        other: dict = {}
        ids = H._sampled_ids(seq, other)
        ref = H._sampled_kmers(seq)
        self.assertEqual(len(ids), len(ref))
        acgt = {H._code_of(k) for k in ref if all(c in b"ACGT" for c in k)}
        self.assertTrue(acgt <= set(ids.tolist()))
        # k-mers holding the other letters get ids above every code, one per k-mer
        self.assertTrue(all(v >= 1 << 30 for v in other.values()))
        self.assertEqual(len(set(other.values())), len(other))


class SharedCountsTest(unittest.TestCase):
    def test_every_pair_as_the_python_loop(self):
        rng = random.Random(11)
        a, b = _rand(6000, rng), _rand(5000, rng)
        reads = _reads_of(a, 40, rng) + _reads_of(b, 25, rng) + [_rand(2000, rng)
                                                                 for _ in range(10)]
        rng.shuffle(reads)
        kmers = [H._sampled_kmers(s) for s in reads]
        got = H._shared_counts([H._sampled_ids(s, {}) for s in reads])
        for i in range(len(reads)):
            for j in range(len(reads)):
                want = 0 if i == j else len(kmers[i] & kmers[j])
                self.assertEqual(int(got[i, j]), want, (i, j))

    def test_identical_and_unrelated_reads(self):
        rng = random.Random(5)
        one, other = _rand(3000, rng), _rand(3000, rng)
        ids = [H._sampled_ids(s, {}) for s in (one, one, other, _revcomp(one))]
        got = H._shared_counts(ids)
        k = len(ids[0])
        self.assertEqual(got[0].tolist(), [0, k, 0, k])     # a reverse complement: canonical
        self.assertEqual(got[2].tolist(), [0, 0, 0, 0])

    def test_no_kmers(self):
        self.assertEqual(H._shared_counts([]).shape, (0, 0))
        got = H._shared_counts([H._sampled_ids("", {}), H._sampled_ids("ACG", {})])
        self.assertEqual(got.tolist(), [[0, 0], [0, 0]])


class CoherentCountTest(unittest.TestCase):
    def test_same_count_as_the_python_loop(self):
        p = H.HetParams()
        for seed in range(6):
            rng = random.Random(seed)
            mol = _rand(rng.randrange(3000, 9000), rng)
            n_mol = rng.choice([0, 3, 4, 20, 120])
            reads = _reads_of(mol, n_mol, rng) + [_rand(rng.randrange(1000, 6000), rng)
                                                  for _ in range(rng.choice([2, 30, 80]))]
            if seed == 4:                     # a read with an N in it, among the others
                reads[0] = reads[0][:500] + "N" + reads[0][501:]
            rng.shuffle(reads)
            reads = reads[:p.foreign_sample]
            self.assertEqual(H._coherent_count(reads, p), _reference_count(reads, p), seed)

    def test_other_thresholds(self):
        rng = random.Random(21)
        reads = _reads_of(_rand(5000, rng), 60, rng, lo=800, hi=2500)
        for partners, overlap in ((1, 320), (3, 1000), (5, 1500), (10, 640)):
            p = H.HetParams(coherent_partners=partners, coherent_overlap=overlap)
            self.assertEqual(H._coherent_count(reads, p), _reference_count(reads, p),
                             (partners, overlap))

    def test_too_few_reads(self):
        p = H.HetParams()
        self.assertEqual(H._coherent_count(["ACGT" * 400] * p.coherent_partners, p), 0)


if __name__ == "__main__":
    unittest.main()
