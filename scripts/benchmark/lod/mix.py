"""Mixtures of real reads with a known share of something else, for the limits of detection.

Each run builds one sample from the real FBC24981 reads of a clean clone A (exact and PASS on
every flow cell, sup and hac) and admixes a share x of something else:

  plasmid  x of the reads are a different, unrelated clone B (a second plasmid)
  shared   the same with a partner sharing 74% of its sequence (barcode55 + barcode60 only)
  snp      x of the reads covering one position carry a one-base substitution (second version)
  del10    x of the reads covering it lack 10 bases (second version, an indel)
  mixed3   x of the molecules carry substitutions at three positions (mixed clone): x of the
           reads covering any of the three are edited at every site they cover
  sv500    x of the reads covering it lack a 500 bp stretch (a structural subpopulation)
  ins1k    x of the reads covering it carry a 1,300 bp insertion (an IS-element-sized one)
  control  nothing admixed (0%)

The edits are made in the reads themselves (bases and qualities), so their error profile is
real, and a read from the reverse strand is edited in the design's orientation and turned
back. x is the share of reads (plasmid and shared: of all the reads drawn; the others: of the
reads covering the site).

Ported from the F3 harness behind the paper's Table 3 (995edd2) with its random seeds kept
exactly: a run's draw is seeded by the md5 of its id, the insertion by ``ins-<clone>`` and the
insertion's read errors by the read's name. The same run id gives the same reads whatever the
engine, so a rerun on another engine differs only in the engine. Call :func:`configure` with
the dataset root before anything else.
"""

from __future__ import annotations

import csv
import glob
import gzip
import hashlib
import random
from functools import lru_cache
from pathlib import Path

FC = "FBC24981"
# the least related clean clone for each (share of the partner aligning to the clone: 0%, 17%,
# 11%); plus one partner sharing 74% of its sequence (backbone), to measure that blind spot:
# the second-plasmid check counts a read as foreign only when under half of it aligns
PARTNER = {"barcode55": "barcode01", "barcode88": "barcode43", "barcode09": "barcode43"}
SHARED = {"barcode55": "barcode60"}
FRACS = [0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50]
DEPTHS = [100, 500, 2000]
KINDS = ["plasmid", "snp", "del10", "mixed3", "sv500", "ins1k"]
EDITED = ("snp", "del10", "mixed3", "sv500", "ins1k")
INS_LEN = 1300
TYPES = ["sup", "hac"]
SEEDS = range(5)
# the refinement shares, between the first grid's points, where each limit falls
EXTRA = {"plasmid": [0.07, 0.12], "shared": [0.40], "snp": [0.22, 0.25], "del10": [0.22, 0.25],
         "mixed3": [0.22, 0.25], "sv500": [0.25, 0.40], "ins1k": [0.25, 0.40]}
COMP = str.maketrans("ACGTN", "TGCAN")

_DATA: Path | None = None


def configure(data: Path) -> None:
    """Point the harness at the plasmid_2025.04 dataset root (and forget cached inputs)."""
    global _DATA
    _DATA = Path(data)
    for f in (alias_of, design, pool, aligner, sites, insert_seq):
        f.cache_clear()


def data_root() -> Path:
    if _DATA is None:
        raise RuntimeError("mix.configure(data) has not been called")
    return _DATA


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


# --- inputs ----------------------------------------------------------------------------
@lru_cache(maxsize=None)
def alias_of() -> dict[str, str]:
    with open(data_root() / "analysis/inputs/sample_sheet.csv", newline="") as fh:
        return {r["barcode"]: r["alias"] for r in csv.DictReader(fh)}


@lru_cache(maxsize=None)
def design(bc: str) -> str:
    p = (data_root() / "analysis/inputs/references/full_reference"
         / f"{alias_of()[bc]}.full_reference.fasta")
    with open(p) as fh:
        return "".join(ln.strip() for ln in fh if not ln.startswith(">")).upper()


@lru_cache(maxsize=2)          # ~250 MB each
def pool(bc: str, kind: str) -> list[tuple[str, str, str]]:
    """All reads of *bc* on FC for basecall *kind*: [(header, seq, qual)]. The whole header is
    kept: it names the basecalling model, which Medaka and the hac polish read."""
    recs = []
    for f in sorted(glob.glob(str(data_root() / f"basecalls/{kind}/{FC}/{bc}/*"))):
        op = gzip.open if f.endswith(".gz") else open
        with op(f, "rt") as fh:
            while True:
                h = fh.readline()
                if not h:
                    break
                s = fh.readline().strip()
                fh.readline()
                q = fh.readline().strip()
                recs.append((h[1:].rstrip("\n"), s, q))
    return recs


@lru_cache(maxsize=4)
def aligner(bc: str):
    import mappy
    d = design(bc)
    return mappy.Aligner(seq=d + d, preset="map-ont")


def _plain_site(d: str, p: int, span: int = 1) -> bool:
    """True when [p, p+span) sits away from homopolymers (>=4) and Dam/Dcm motifs."""
    L = len(d)
    w = "".join(d[(p + i) % L] for i in range(-6, span + 6))
    if any(b * 4 in w for b in "ACGT"):
        return False
    return not any(m in w for m in ("GATC", "CCAGG", "CCTGG"))


@lru_cache(maxsize=None)
def sites(bc: str) -> dict[str, list[int]]:
    """Fixed edit positions per clone (independent of seed and share)."""
    d = design(bc)
    return sites_of(d, bc)


def sites_of(d: str, name: str = "design") -> dict[str, list[int]]:
    L = len(d)

    def near(frac, span=1):
        start = int(frac * L)
        for off in range(0, L // 4):
            for p in (start + off, start - off):
                if 700 < p < L - 700 - span and _plain_site(d, p, span):
                    return p
        raise RuntimeError(f"no plain site in {name}")
    return {"snp": [near(0.40)], "del10": [near(0.30, 10)],
            "mixed3": [near(0.25), near(0.50), near(0.75)], "sv500": [near(0.55, 1)],
            "ins1k": [near(0.65, 1)]}


@lru_cache(maxsize=None)
def insert_seq(bc: str) -> str:
    """The inserted element for *bc*: fixed per clone, random, no homopolymer of 4 or more."""
    rng = random.Random(f"ins-{bc}")
    out: list[str] = []
    while len(out) < INS_LEN:
        b = rng.choice("ACGT")
        if len(out) >= 3 and out[-1] == out[-2] == out[-3] == b:
            continue
        out.append(b)
    return "".join(out)


def _noisy(seq: str, name: str) -> str:
    """*seq* with ~5% nanopore-like errors, fixed per read name (the inserted bases are not
    real reads, so they must not be cleaner than the rest of the read)."""
    rng = random.Random(name)
    out = []
    for b in seq:
        x = rng.random()
        if x < 0.017:
            continue                                     # deletion
        if x < 0.034:
            out.append(rng.choice("ACGT"))               # insertion before
        elif x < 0.05:
            out.append(rng.choice("ACGT"))               # substitution
            continue
        out.append(b)
    return "".join(out)


def alt_base(d: str, p: int) -> str:
    for b in "ACGT":
        if b != d[p] and b != d[p - 1] and b != d[(p + 1) % len(d)]:
            return b
    return "T" if d[p] != "T" else "A"


def apply_edit(d: str, kind: str, ps: list[int], ins: str = "") -> str:
    """The design *d* as the edited molecule reads."""
    if kind in ("snp", "mixed3"):
        out = list(d)
        for p in ps:
            out[p] = alt_base(d, p)
        return "".join(out)
    if kind == "ins1k":
        return d[:ps[0]] + ins + d[ps[0]:]
    k = 10 if kind == "del10" else 500
    return d[:ps[0]] + d[ps[0] + k:]


def variant(bc: str, kind: str) -> str:
    """The design as the edited molecule reads (to tell a flipped delivery from A)."""
    return apply_edit(design(bc), kind, sites(bc)[kind],
                      insert_seq(bc) if kind == "ins1k" else "")


def _qpos(h, p: int, L: int):
    """Query index aligned to reference position p (or p + L on the doubled design)."""
    for target in (p, p + L):
        if not (h.r_st <= target < h.r_en):
            continue
        r, q = h.r_st, h.q_st
        for length, op in h.cigar:
            if op == 0:
                if r <= target < r + length:
                    return q + (target - r)
                r += length
                q += length
            elif op == 1:
                q += length
            elif op in (2, 3):
                if r <= target < r + length:
                    return None
                r += length
    return None


def edit(bc: str, kind: str, rec, buf):
    """``((name, seq, qual), was_reverse)`` with the edit applied, or None when the read
    doesn't cover the site(s) cleanly."""
    return edit_read(aligner(bc), design(bc), sites(bc)[kind], kind, rec, buf,
                     insert_seq(bc) if kind == "ins1k" else "")


def edit_read(a, d: str, ps: list[int], kind: str, rec, buf, ins: str = ""):
    name, s, q = rec
    hits = [h for h in a.map(s, buf=buf) if h.is_primary]
    if not hits:
        return None
    h = max(hits, key=lambda h: h.mlen)
    flipped = h.strand == -1
    if flipped:                   # edit in the design's orientation, then turn the read back
        s, q = rc(s), q[::-1]
        hits = [x for x in a.map(s, buf=buf) if x.is_primary and x.strand == 1]
        if not hits:
            return None
        h = max(hits, key=lambda h: h.mlen)

    def back(e):                                  # (read, was reverse)
        return e if e is None else ((e[0], rc(e[1]), e[2][::-1]) if flipped else e, flipped)
    L = len(d)
    if kind in ("snp", "mixed3"):
        qs = [_qpos(h, p, L) for p in ps]
        if all(x is None for x in qs) or (kind == "snp" and qs[0] is None):
            return None
        s = list(s)
        for p, x in zip(ps, qs):
            if x is not None:                 # a read from a variant molecule: every site it covers
                s[x] = alt_base(d, p)
        return back((name, "".join(s), q))
    if kind == "ins1k":
        q0 = _qpos(h, ps[0], L)
        if q0 is None or q0 < 200 or len(s) - q0 < 200:
            return None
        noisy = _noisy(ins, name)
        return back((name, s[:q0] + noisy + s[q0:], q[:q0] + q[q0] * len(noisy) + q[q0:]))
    k = 10 if kind == "del10" else 500
    q0, q1 = _qpos(h, ps[0], L), _qpos(h, ps[0] + k, L)
    if q0 is None or q1 is None or q1 <= q0:
        return None
    # the read must reach 200 bp either side, or it isn't evidence of the event
    if q0 < 200 or len(s) - q1 < 200:
        return None
    return back((name, s[:q0] + s[q1:], q[:q0] + q[q1:]))


# --- one run's reads ---------------------------------------------------------------------
def run_id(p: dict) -> str:
    return "{clone}-{kind}-{frac}-{depth}-{type}-{seed}".format(**p)


def build(p: dict):
    """The mixed reads for run *p*, and what was actually admixed."""
    import mappy
    rng = random.Random(int(hashlib.md5(run_id(p).encode()).hexdigest(), 16))
    A = pool(p["clone"], p["type"])
    L = len(design(p["clone"]))
    target = p["depth"] * L
    reads, got = [], 0
    if p["kind"] in ("plasmid", "shared") and p["frac"] > 0:
        B = pool((PARTNER if p["kind"] == "plasmid" else SHARED)[p["clone"]], p["type"])
        while got < target:
            r = rng.choice(B) if rng.random() < p["frac"] else rng.choice(A)
            reads.append(r)
            got += len(r[1])
        b_names = {r[0].split()[0] for r in B}
        n_b = sum(r[0].split()[0] in b_names for r in reads)
        return reads, {"admixed": n_b, "of": len(reads)}
    while got < target:
        r = rng.choice(A)
        reads.append(r)
        got += len(r[1])
    if p["kind"] in ("plasmid", "shared") or p["frac"] == 0:
        return reads, {"admixed": 0, "of": len(reads)}
    buf = mappy.ThreadBuffer()
    covering = []
    edited, reverse = {}, {}
    for i, r in enumerate(reads):
        e = edit(p["clone"], p["kind"], r, buf)
        if e is not None:
            covering.append(i)
            edited[i], reverse[i] = e
    n = round(p["frac"] * len(covering))
    chosen = rng.sample(covering, n) if n else []
    for i in chosen:
        reads[i] = edited[i]
    # both strands carry the edit, as a real molecule's reads do
    return reads, {"admixed": n, "of": len(covering),
                   "admixed_reverse": sum(reverse[i] for i in chosen)}


# --- the grid ----------------------------------------------------------------------------
def grid(seeds=SEEDS) -> list[dict]:
    """The first grid: every kind at every share, plus the controls, shuffled (seed 7) so
    partial results cover the whole grid evenly."""
    jobs = []
    for clone in PARTNER:
        for t in TYPES:
            for depth in DEPTHS:
                for seed in seeds:
                    jobs.append(dict(clone=clone, kind="control", frac=0.0, depth=depth, type=t,
                                     seed=seed))
                    for kind in KINDS + (["shared"] if clone in SHARED else []):
                        for frac in FRACS:
                            jobs.append(dict(clone=clone, kind=kind, frac=frac, depth=depth,
                                             type=t, seed=seed))
    random.Random(7).shuffle(jobs)
    return jobs


def grid_extra(seeds=SEEDS) -> list[dict]:
    """The refinement shares (shuffled, seed 8)."""
    jobs = []
    for clone in PARTNER:
        for t in TYPES:
            for depth in DEPTHS:
                for seed in seeds:
                    for kind, fracs in EXTRA.items():
                        if kind == "shared" and clone not in SHARED:
                            continue
                        for frac in fracs:
                            jobs.append(dict(clone=clone, kind=kind, frac=frac, depth=depth,
                                             type=t, seed=seed))
    random.Random(8).shuffle(jobs)
    return jobs


def release_jobs(seeds=SEEDS) -> list[dict]:
    """The 4,410 runs behind Table 3: the clean controls, the five edited kinds and the
    shared partner from 10% up, and the unrelated second plasmid at every share."""
    out = []
    for j in grid(seeds) + grid_extra(seeds):
        if (j["kind"] in ("control", "plasmid")
                or (j["kind"] in ("shared", "sv500", "snp", "del10", "mixed3", "ins1k")
                    and j["frac"] >= 0.10)):
            out.append(j)
    return out


def extension_jobs(seeds=SEEDS) -> list[dict]:
    """The sub-10% extension: a second version (snp) and a mixed clone (mixed3) at 0.5-5%,
    where the co-segregation check works (720 runs)."""
    return [j for j in grid(seeds) if j["kind"] in ("snp", "mixed3") and j["frac"] < 0.10]
