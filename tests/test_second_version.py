"""The second version of a mixed clone (1.3.4), built from the reads that carry it.

Simulated reads: a random plasmid with no homopolymer of 4 or more (and no Dam or Dcm site,
which the split-site check excuses), full-length reads from random starts on both strands with
about 5% nanopore-like errors, mixed 70:30 with a second version that differs by (a) one
substitution, (b) a 3 bp deletion, (c) a 10 bp deletion, (d) three co-segregating
substitutions, (e) a 12 bp insertion, and 50:50 with (f) one extra or one missing 240 bp
tandem unit. The checks that find the sites run on the reads as the pipeline runs them (the
support pileup's split sites, the mixed-clone and structural passes); refine is the engine's
own and Medaka is faked (the draft comes back as polished). The second version must be the
planted one exactly, compared round the circle: the delivered sequence starts elsewhere. A
clean sample builds nothing.

One extra unit of an exact tandem array is the one the checks don't flag: a read that starts
inside the array is explained end to end by the doubled sequence (its units either side of the
join), and the rest show the 240 bp at any of the units, so no place reaches the structural
check's share. That case is given the site as the structural check reports such an event.

Run:  python -m unittest tests.test_second_version -v
"""

from __future__ import annotations

import random
import unittest
from pathlib import Path
from unittest import mock

from tests._support import requires_mappy, temp_dir

MOTIFS = ("GATC", "CCAGG", "CCTGG")
COMP = str.maketrans("ACGT", "TGCA")


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def clean(seq: str) -> bool:
    """No homopolymer of 4 or more and no methylation site, round the circle."""
    w = seq + seq[:6]
    return not any(b * 4 in w for b in "ACGT") and not any(m in w for m in MOTIFS)


def plasmid(rng: random.Random, n: int) -> str:
    while True:
        out: list[str] = []
        while len(out) < n:
            b = rng.choice("ACGT")
            if len(out) >= 3 and out[-1] == out[-2] == out[-3] == b:
                continue
            out.append(b)
            if any(m in "".join(out[-5:]) for m in MOTIFS):
                out.pop()
        s = "".join(out)
        if clean(s):
            return s


def noisy(seq: str, rng: random.Random) -> str:
    """*seq* read with about 5% errors: 1.7% deletions, 1.7% insertions, 1.6% substitutions."""
    out = []
    for b in seq:
        x = rng.random()
        if x < 0.017:
            continue
        if x < 0.034:
            out.append(rng.choice("ACGT"))
        elif x < 0.05:
            out.append(rng.choice("ACGT"))
            continue
        out.append(b)
    return "".join(out)


def simulate(versions: list[str], counts: list[int], seed: int) -> list[tuple[str, str]]:
    """Full-length reads of each version (its count of them) from random starts, either
    strand, shuffled."""
    rng = random.Random(seed)
    reads = []
    for v, n in zip(versions, counts):
        for _ in range(n):
            start = rng.randrange(len(v))
            r = v[start:] + v[:start]
            reads.append(rc(r) if rng.random() < 0.5 else r)
    rng.shuffle(reads)
    return [(f"read{i}", noisy(r, rng)) for i, r in enumerate(reads)]


def edited(base: str, rng: random.Random, make) -> str:
    """``make(base, position)`` at the first random position that keeps the version clean."""
    for _ in range(500):
        p = rng.randrange(300, len(base) - 300)
        v = make(base, p)
        if v and clean(v):
            return v
    raise AssertionError("no clean edit")


def substitute(base: str, ps: list[int]) -> str:
    out = list(base)
    for p in ps:
        out[p] = next(b for b in "ACGT" if b not in (base[p], base[p - 1], base[p + 1]))
    return "".join(out)


def _same_circle(a: str, b: str) -> bool:
    return len(a) == len(b) and (b in a + a or rc(b) in a + a)


def _fake_polish(barcode, draft_path, reads_path, out_dir, **kw):
    """Medaka, faked: the draft is delivered as polished."""
    from validation_engine.steps.polish import PolishResult
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    seq = "".join(ln.strip() for ln in Path(draft_path).read_text().splitlines()
                  if not ln.startswith(">"))
    (out / f"{barcode}.fasta").write_text(f">{barcode}\n{seq}\n")
    return PolishResult(barcode, out / f"{barcode}.fasta", len(seq), "ok", model="faked")


def build(test: unittest.TestCase, delivered: str, reads: list[tuple[str, str]], given=None):
    """Run the checks that find the sites, as the pipeline does, then the step (with the
    sites *given* when the checks flag none). Returns ``(sites, result, its folder)``."""
    from validation_engine.config import HET_MIN_SITES, PipelineConfig
    from validation_engine.pipeline import qc_pileup_depth
    from validation_engine.steps import heterogeneity, second_version, structural, support

    cfg = PipelineConfig(threads=1)
    tmp = temp_dir(test)
    final_dir, reads_dir = tmp / "final", tmp / "reads"
    final_dir.mkdir()
    reads_dir.mkdir()
    (final_dir / "barcode01.fasta").write_text(f">barcode01\n{delivered}\n")
    fq = reads_dir / "barcode01.fastq"
    with open(fq, "w") as fh:
        for name, s in reads:
            fh.write(f"@{name}\n{s}\n+\n{'5' * len(s)}\n")
    hp = heterogeneity.HetParams(
        min_variable=max(cfg.het_min_variable, HET_MIN_SITES), minor_lo=cfg.het_minor_lo,
        minor_hi=cfg.het_minor_hi, min_fraction=round(max(0.0, 1.0 - cfg.het_purity), 4),
        min_mapq=cfg.align_min_mapq, min_identity=cfg.support_min_identity,
        min_read_frac=cfg.support_min_read_frac, coseg_test=cfg.het_coseg, ecoli_fasta=None)
    sp = structural.StructuralParams(
        min_sv_len=cfg.structural_min_len, min_fraction=cfg.structural_min_fraction,
        min_mapq=cfg.align_min_mapq, min_identity=cfg.support_min_identity,
        min_read_frac=cfg.support_min_read_frac)
    depth = qc_pileup_depth(cfg.support_max_depth, cfg.support_check_depth)
    sup = support.run(final_dir, reads_dir, tmp / "support", min_mapq=cfg.align_min_mapq,
                      min_identity=cfg.support_min_identity,
                      min_read_frac=cfg.support_min_read_frac, threads=1, max_depth=depth)
    het = heterogeneity.run(final_dir, reads_dir, tmp / "het", params=hp)
    sv = structural.run(final_dir, reads_dir, tmp / "sv", params=sp)
    sites = second_version.sites_from(delivered, sup[0].split_sites, het=het[0],
                                      het_params=hp, reads_path=fq, structural=sv[0])
    sites = sites or list(given or [])
    out = tmp / "second"
    res = None
    if sites:
        with mock.patch("validation_engine.steps.polish.polish_barcode", _fake_polish):
            res = second_version.run("barcode01", final_dir / "barcode01.fasta", fq, out, cfg,
                                     sites=sites, max_depth=depth, sv_params=sp)
    return sites, res, out


@requires_mappy
class PlantedVersionTest(unittest.TestCase):
    """Each kind of second version, planted in 30% of the molecules (50% for a tandem unit),
    comes back exactly from its reads."""

    def check(self, base: str, other: str, *, share: float = 0.3, n: int = 200, seed: int = 1,
              rotate: int = 1000, given=None):
        from validation_engine.steps import second_version as V
        minor = round(n * share)
        reads = simulate([base, other], [n - minor, minor], seed)
        delivered = base[rotate:] + base[:rotate]
        sites, res, out = build(self, delivered, reads, given)
        self.assertTrue(sites, "the checks flagged nothing")
        self.assertEqual(res.status, "built", res.note)
        fa = out / f"barcode01{V.FASTA_SUFFIX}"
        lines = fa.read_text().splitlines()
        seq = "".join(ln.strip() for ln in lines if not ln.startswith(">"))
        self.assertTrue(_same_circle(seq, other),
                        f"built {len(seq)} bp, planted {len(other)} bp: not the same")
        self.assertAlmostEqual(res.share, share, delta=0.1)
        self.assertIn(f"{res.share * 100:.0f}% of the reads", lines[0])
        self.assertGreater(res.differences, 0)
        rows = V.read_summary(out / V.SUMMARY_FILENAME)
        self.assertEqual(rows["barcode01"]["status"], "built")
        return sites, res, out

    def test_a_one_substitution(self):
        rng = random.Random(11)
        base = plasmid(rng, 3000)
        self.check(base, edited(base, rng, lambda b, p: substitute(b, [p])))

    def test_b_a_3_bp_deletion(self):
        rng = random.Random(12)
        base = plasmid(rng, 3000)
        self.check(base, edited(base, rng, lambda b, p: b[:p] + b[p + 3:]))

    def test_c_a_10_bp_deletion(self):
        rng = random.Random(13)
        base = plasmid(rng, 3000)
        self.check(base, edited(base, rng, lambda b, p: b[:p] + b[p + 10:]))

    def test_d_three_co_segregating_substitutions(self):
        rng = random.Random(14)
        base = plasmid(rng, 3000)
        other = edited(base, rng, lambda b, p: substitute(b, [p - 200, p, p + 200]))
        sites, res, _ = self.check(base, other)
        self.assertEqual(res.differences, 3)

    def test_e_a_12_bp_insertion(self):
        rng = random.Random(15)
        base = plasmid(rng, 3000)
        ins = plasmid(random.Random(5), 12)
        self.check(base, edited(base, rng, lambda b, p: b[:p] + ins + b[p:]))

    def _tandem(self, seed: int) -> tuple[str, str, str]:
        rng = random.Random(seed)
        unit = plasmid(rng, 240)
        head, tail = plasmid(rng, 1500), plasmid(rng, 1200)
        for _ in range(200):
            if all(clean(head + unit * k + tail) for k in (2, 3, 4)):
                break
            unit = plasmid(rng, 240)
        return head + unit * 3 + tail, head + unit * 4 + tail, head + unit * 2 + tail

    def test_f_one_extra_240_bp_unit_at_50_50(self):
        from validation_engine.steps.second_version import Site
        three, four, _ = self._tandem(16)
        # the structural check's event, were it flagged: an insertion of a unit at the array
        # (1,500 bp in, less the delivered sequence's turn of 1,000)
        self.check(three, four, share=0.5,
                   given=[Site("SV_INS", 500, 500, length=240, source="structural")])

    def test_f_one_missing_240_bp_unit_at_50_50(self):
        three, _, two = self._tandem(17)
        self.check(three, two, share=0.5)


@requires_mappy
class CleanSampleTest(unittest.TestCase):
    def test_a_clean_sample_builds_nothing(self):
        rng = random.Random(21)
        base = plasmid(rng, 3000)
        sites, res, out = build(self, base[500:] + base[:500], simulate([base], [200], 3))
        self.assertEqual(sites, [])
        self.assertIsNone(res)
        self.assertFalse(out.exists())


class PiecesTest(unittest.TestCase):
    """The pure parts: the sites read off the checks, the draft's edits, the summary."""

    def test_split_sites_become_sites(self):
        from validation_engine.split_sites import SplitSite
        from validation_engine.steps.second_version import sites_from
        seq = "ACGT" * 50
        sites = sites_from(seq, [SplitSite(9, 9, "C", "T", 0.29, 0.30),
                                 SplitSite(19, 21, "TAC", "-", 0.3, 0.31),
                                 SplitSite(39, 39, "T", "+", 0.6, 0.6)])
        self.assertEqual([(s.kind, s.start, s.end, s.source) for s in sites],
                         [("SNP", 9, 9, "split"), ("DEL", 19, 21, "split"),
                          ("INS", 39, 39, "disagree")])
        self.assertEqual([s.label() for s in sites],
                         ["base 10 C>T", "bases 20-22 missing", "extra bases after base 40"])

    def test_nothing_flagged_is_no_sites(self):
        from validation_engine.steps.second_version import sites_from
        self.assertEqual(sites_from("ACGT" * 50, ()), [])

    def test_edits_one_change_seen_twice_is_made_once(self):
        from validation_engine.steps.second_version import apply_edits
        seq = "".join(random.Random(2).choice("ACGT") for _ in range(400))
        # a small insertion the pileup placed, and the same one as the structural check saw it
        out = apply_edits(seq, [(100, 100, "GGGTT"), (120, 120, "GGGTTA")], [3, 50])
        self.assertEqual(out, seq[:100] + "GGGTT" + seq[100:])
        out = apply_edits(seq, [(10, 11, "A"), (300, 310, "")])
        self.assertEqual(out, seq[:10] + "A" + seq[11:300] + seq[310:])

    def test_an_edit_across_the_origin_turns_the_circle(self):
        from validation_engine.steps.second_version import apply_edits
        seq = "".join(random.Random(3).choice("ACGT") for _ in range(400))
        out = apply_edits(seq, [(395, 405, "")])            # the last 5 and the first 5
        self.assertEqual(out, seq[5:395])

    def test_summary_round_trip_and_header(self):
        from validation_engine.steps import second_version as V
        tmp = temp_dir(self)
        res = V.VersionResult("barcode51", status="built", sites=["base 1,681 A>G"],
                              reads_used=178, length=2882, share=0.2908, reads_second=575,
                              reads_delivered=1402, differences=1, model="bacterial")
        V.write_summary(tmp / V.SUMMARY_FILENAME, [res])
        row = V.read_summary(tmp / V.SUMMARY_FILENAME)["barcode51"]
        self.assertEqual((row["status"], row["sites"], row["share"], row["reads_used"]),
                         ("built", "base 1,681 A>G", "0.2908", "178"))
        self.assertEqual(V.header("s1.second_version", res),
                         "s1.second_version second version, 29% of the reads (575 of the "
                         "1,977 that match one version better)")


if __name__ == "__main__":
    unittest.main()
