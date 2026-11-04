"""The support pileup, the mixed-clone check and the structural check share one alignment pass.

All three walk the reads in hash order against the same doubled final sequence with the same
``map-ont`` aligner, each to a depth of its own (support 2,000x, the mixed-clone check 300x,
the structural check 200x). The pileup now maps each read once and hands its hits to the two
checks while they still take reads (``support.pileup_barcode``'s ``passes``), walking on past
its own cap when a check wants more. These run the three the old way, each with its own pass,
and the new way, on simulated reads with a second plasmid and a subpopulation deletion, and
compare every file they write, byte for byte (gzip ones by their contents, as gzip stamps the
time), and count the reads mapped.

Run:  python -m unittest tests.test_one_alignment_pass -v
"""

from __future__ import annotations

import gzip
import random
import unittest
from pathlib import Path
from unittest import mock

from tests._support import requires_mappy, requires_numpy, temp_dir

RND = random.Random(424242)


def _rand(n: int) -> str:
    return "".join(RND.choice("ACGT") for _ in range(n))


def _noisy(seq: str, rate: float = 0.03) -> str:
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


def _snps(seq: str, every: int) -> str:
    out = list(seq)
    for i in range(every // 2, len(out), every):
        out[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[out[i]]
    return "".join(out)


BACKBONE = _rand(1800)
PLASMID = BACKBONE + _rand(2400)                      # the delivered sequence, 4.2 kb
VARIANT = _snps(PLASMID, 150)                         # a second clone, a SNP every 150 bp
DELETED = PLASMID[:2500] + PLASMID[2900:]             # 400 bp missing from some molecules
OTHER = BACKBONE + _rand(3000)                        # a second plasmid on the same backbone


def _reads() -> list[str]:
    out = []
    for source, n in ((PLASMID, 300), (VARIANT, 90), (DELETED, 70), (OTHER, 80)):
        L = len(source)
        for _ in range(n):
            k = RND.randrange(L)
            rot = source[k:] + source[:k]
            if RND.random() < 0.3:
                rot = rot[:RND.randrange(int(0.4 * L), L)]
            if RND.random() < 0.5:
                rot = rot[::-1].translate(str.maketrans("ACGT", "TGCA"))
            out.append(_noisy(rot))
    out += [_rand(RND.randrange(800, 3000)) for _ in range(40)]       # unrelated DNA
    RND.shuffle(out)
    return out


READS = _reads()


def _contents(folder: Path) -> dict[str, bytes]:
    out = {}
    for p in sorted(folder.rglob("*")):
        if p.is_file():
            data = p.read_bytes()
            out[str(p.relative_to(folder))] = gzip.decompress(data) if p.suffix == ".gz" else data
    return out


class _CountingAligner:
    """mappy.Aligner, counting the reads mapped to the doubled sequence (not to E. coli, nor
    the clipped ends to the structural check's sensitive aligner)."""

    mapped: list = []

    def __init__(self, *args, **kw):
        self._real = _REAL_ALIGNER(*args, **kw)
        self._counted = "seq" in kw and "k" not in kw

    def __bool__(self):
        return bool(self._real)

    def map(self, seq, *args, **kw):
        if self._counted:
            _CountingAligner.mapped.append(seq)
        return self._real.map(seq, *args, **kw)


_REAL_ALIGNER = None


@requires_mappy
@requires_numpy
class TestOneAlignmentPass(unittest.TestCase):
    def setUp(self):
        global _REAL_ALIGNER
        import mappy
        _REAL_ALIGNER = mappy.Aligner
        self.tmp = temp_dir(self)
        self.final = self.tmp / "final"
        self.final.mkdir()
        (self.final / "bc.fasta").write_text(f">bc\n{PLASMID}\n")
        self.polish = self.tmp / "polish"
        self.polish.mkdir()
        k = 1234
        (self.polish / "bc.fasta").write_text(f">bc\n{PLASMID[k:] + PLASMID[:k]}\n")
        self.trim = self.tmp / "trim"
        self.trim.mkdir()
        with open(self.trim / "bc.fastq", "w") as fh:
            for i, s in enumerate(READS):
                fh.write(f"@read{i} runid=x\n{s}\n+\n{'5' * len(s)}\n")

    def _params(self):
        from validation_engine.steps import heterogeneity as H
        from validation_engine.steps import structural as S
        # coseg_test off: its exact test is a pure function of what the pass returns, compared
        # directly in test_the_passes_return_what_their_own_walks_do, and slow on these reads
        return (H.HetParams(min_mapq=20, min_identity=0.9, min_read_frac=0.8, coseg_test=False),
                S.StructuralParams(min_mapq=20, min_identity=0.9, min_read_frac=0.8))

    def _run(self, out: Path, shared: bool, max_depth: float, threads: int):
        from validation_engine.steps import heterogeneity as H
        from validation_engine.steps import structural as S
        from validation_engine.steps import support

        hp, sp = self._params()
        het_walks, sv_walks = {}, {}

        def passes_for(bc, fasta):
            seq = support._load_single_fasta(fasta)
            het_walks[bc] = H.HetPass(seq, hp)
            sv_walks[bc] = S.StructuralPass(seq, sp, S._draft_of(self.polish / fasta.name))
            return [het_walks[bc], sv_walks[bc]]

        _CountingAligner.mapped = []
        with mock.patch("mappy.Aligner", _CountingAligner):
            support.run(self.final, self.trim, out / "support", min_mapq=20, min_identity=0.9,
                        min_read_frac=0.8, threads=threads, max_depth=max_depth,
                        passes_for=passes_for if shared else None)
            het = H.run(self.final, self.trim, out / "het", params=hp,
                        walked=het_walks if shared else None)
            S.run(self.final, self.trim, out / "sv", params=sp, draft_dir=self.polish,
                  walked=sv_walks if shared else None)
        if shared:
            self.assertTrue(all(w.finished for w in (*het_walks.values(), *sv_walks.values())))
        return het, list(_CountingAligner.mapped)

    def _same(self, max_depth: float, threads: int = 1):
        old, old_maps = self._run(self.tmp / f"old{max_depth}{threads}", False, max_depth, threads)
        new, new_maps = self._run(self.tmp / f"new{max_depth}{threads}", True, max_depth, threads)
        a = _contents(self.tmp / f"old{max_depth}{threads}")
        b = _contents(self.tmp / f"new{max_depth}{threads}")
        self.assertEqual(sorted(a), sorted(b))
        for name in a:
            self.assertEqual(a[name], b[name], name)
        # each read mapped once: as many maps as the longest of the three walks
        self.assertEqual(len(new_maps), len(set(new_maps)))
        self.assertLess(len(new_maps), len(old_maps))
        return a, old[0]

    def test_capped_pileup_deeper_than_the_checks(self):
        a, het = self._same(max_depth=60)
        self.assertEqual(het.verdict, "mixed")             # the checks had something to find
        self.assertIn(b"structural_variant", a["sv/structural_summary.tsv"])

    def test_pileup_stops_before_the_checks_do(self):
        # the checks take more reads than the pileup: the walk goes on past its cap
        self._same(max_depth=5)

    def test_every_read_in_the_pileup(self):
        self._same(max_depth=0)

    def test_threads(self):
        self._same(max_depth=60, threads=3)
        self._same(max_depth=0, threads=2)

    def test_the_passes_return_what_their_own_walks_do(self):
        from validation_engine.steps import heterogeneity as H
        from validation_engine.steps import structural as S
        from validation_engine.steps import support

        hp, sp = self._params()
        draft = S._draft_of(self.polish / "bc.fasta")
        for depth in (60, 5, 0):
            het_walk, sv_walk = H.HetPass(PLASMID, hp), S.StructuralPass(PLASMID, sp, draft)
            support.pileup_barcode("bc", self.final / "bc.fasta", self.trim / "bc.fastq",
                                   self.tmp / f"s{depth}", min_mapq=20, min_identity=0.9,
                                   min_read_frac=0.8, max_depth=depth,
                                   passes=[het_walk, sv_walk])
            self.assertEqual(het_walk.result(), H._pileup(PLASMID, self.trim / "bc.fastq", hp))
            self.assertEqual(sv_walk.result("bc"), S.analyze_barcode(
                "bc", self.final / "bc.fasta", self.trim / "bc.fastq", self.tmp / "sv",
                sp, draft_fasta=self.polish / "bc.fasta"))
            self.assertTrue(het_walk.reads and len(set(het_walk.strands)) == 2)

    def test_cs_tags_leave_the_alignment_as_it_was(self):
        import mappy
        al = mappy.Aligner(seq=PLASMID + PLASMID, preset="map-ont")
        fields = ("ctg", "r_st", "r_en", "q_st", "q_en", "strand", "mapq", "mlen", "blen",
                  "NM", "is_primary", "cigar", "trans_strand", "read_num")
        for read in READS[:150]:
            plain = [tuple(getattr(h, f) for f in fields) for h in al.map(read)]
            tagged = [tuple(getattr(h, f) for f in fields) for h in al.map(read, cs=True)]
            self.assertEqual(plain, tagged)

    def test_a_pass_not_walked_to_the_end_is_not_used(self):
        from validation_engine.steps import heterogeneity as H
        from validation_engine.steps import structural as S
        hp, sp = self._params()
        het_walk = H.HetPass(PLASMID, hp)
        sv_walk = S.StructuralPass(PLASMID, sp, None)
        for w in (het_walk, sv_walk):
            w.feed(READS[0], [])                   # fed something, never marked finished
        with mock.patch.object(H, "_pileup", wraps=H._pileup) as pileup:
            H.run(self.final, self.trim, self.tmp / "h", params=hp, walked={"bc": het_walk})
        pileup.assert_called_once()
        a = S.run(self.final, self.trim, self.tmp / "s", params=sp, draft_dir=self.polish,
                  walked={"bc": sv_walk})
        b = S.run(self.final, self.trim, self.tmp / "s2", params=sp, draft_dir=self.polish)
        self.assertEqual(a, b)


class TestPipelineWalksOnce(unittest.TestCase):
    def test_run_barcode_hands_the_passes_to_support(self):
        import inspect

        from validation_engine import pipeline
        src = inspect.getsource(pipeline.run_barcode)
        self.assertIn("passes_for=read_check_passes", src)
        self.assertIn("walked=het_walks", src)
        self.assertIn("walked=sv_walks", src)


if __name__ == "__main__":
    unittest.main()
