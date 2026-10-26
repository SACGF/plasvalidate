"""Exact co-segregation test for a minority clone (issue #1). Shadow mode: reported, no verdict.

heterogeneity.classify sees a second clone only when 20-50% of the reads carry its bases at 3
or more positions. This test asks whether mismatches sit on the same reads more often than the
reads' and the sites' own error rates allow, which finds a few per cent.

Matrix: X[read, event] = 1 when the read carries the event's alternate base(s), over the
events the read covers. Null: mismatches are independent given a per-read and a per-site (per
strand) propensity, a Rasch model whose sufficient statistics are the row and column sums.
Conditional on those sums and on which cells each read covers, X is uniform over all matrices
with the same margins, so the test needs no error model. Statistic: the largest standardised
co-occurrence of two events, z = (O - e) / sqrt(e + 1), O = X^T X, e = n_jk p_j p_k.

Null samples come from Curveball trades between two reads of one strand (Strona et al. 2014;
Carstens 2016), and the p-value from Besag & Clifford's parallel method (1989): M trades from
the observed matrix to x*, then independent M-trade chains from x*. The observed matrix and
the samples are exchangeable under the null however the chain mixes, which also makes the
sequential stopping rule of Besag & Clifford (1991) exact: stop at the h-th sample at least as
large as the observed one (p = h / n), or after max_null samples (p = (1 + exceed) / (B + 1)).

Exact under that null, which real nanopore reads break in known ways. Three guards:
- positions in homopolymers and Dam/Dcm motifs are left out: slips and methylation miscalls
  (which can differ from molecule to molecule) put errors on the same reads;
- mismatches a few bases apart are one event: a misaligned indel shows as several of them;
- a candidate site must be carried by both strands: on the benchmark's hac reads every
  co-segregating pair at p <= 0.001 (10 flags, 6 on clones clean on sup) sat on one strand,
  in clusters of miscalls 6-10 bp apart that recur at the same positions across flow cells;
- a sample is flagged only when p <= alpha, at >= min_sites co-segregating events, with an
  estimated minority >= min_fraction (one test per barcode: a run must not flag ~5% by chance).
Columns are chosen from the margins and the consensus alone, which keeps the test exact (the
per-strand counts are margins too: trades stay within a strand).

Every mismatch (outside masked sites) is a column of the matrix the chain moves, but the
statistic looks only at the candidate events (enough reads carrying them). The background
columns matter: they give each read its own error count. With candidates alone, a clean
clone's minority reads would carry all of them and the rest none, the margins would fix the
matrix, and the test could never reject (a 5% clone at 3 sites came out p = 1)."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field

import numpy as np

from .variants import _in_dam_dcm, _in_homopolymer


@dataclass(frozen=True)
class CosegParams:
    min_alt_reads: int = 3        # a candidate event needs this many reads carrying it ...
    min_alt_frac: float = 0.02    # ... and this share of its depth
    max_events: int = 400         # keep the most-carried candidates (margins only: still exact)
    # both strands must carry a candidate: each strand with >= min_strand_depth reads has
    # >= min_strand_alt of them carrying it, at >= min_strand_ratio x the other strand's share.
    # hac reads miscall clusters of sites on one strand; a second clone is on both strands.
    min_strand_depth: int = 10
    min_strand_alt: int = 2
    min_strand_ratio: float = 0.25   # 0: either strand alone will do
    merge_gap: int = 5            # columns this close are one event (0: no merging)
    mask_homopolymer: int = 4     # leave out runs of at least this many (0: keep)
    mask_dam_dcm: bool = True     # leave out GATC / CCWGG
    min_events_per_read: int = 2  # a read covering fewer candidates carries no co-segregation
    stratify_strand: bool = True  # trade only within a strand (strand-linked miscalls)
    sweeps: int = 10              # chain length: sweeps x reads trades
    stop_after: int = 10          # sequential stop at this many null samples >= observed
    max_null: int = 999           # ... or this many samples (p resolution 1/1000)
    alpha: float = 0.001          # flag at p <= alpha ...
    site_z: float = 6.0           # ... with events in pairs at z >= site_z ...
    min_sites: int = 2            # ... at least this many of them ...
    min_fraction: float = 0.03    # ... and a minority of at least this share
    coseg: float = 0.8            # a minority read carries >= this share of those events
    seed: int = 0


@dataclass
class CosegResult:
    status: str = "ok"            # ok | too_few_sites | no_reads
    p_value: float = 1.0
    t_obs: float = 0.0
    n_events: int = 0             # candidate events (the statistic's columns)
    n_background: int = 0         # other mismatch columns (they set each read's error count)
    n_reads: int = 0
    n_null: int = 0
    sites: list = field(default_factory=list)   # first position of each co-segregating event
    fraction: float = 0.0         # estimated minority share among reads covering >= 2 sites
    flagged: bool = False


def merge_columns(cols, L: int, gap: int):
    """Sorted (pos, alt) columns within *gap* bp of each other become one event, joined
    across the origin. gap 0 still joins two alternates at the same position."""
    if not cols:
        return []
    cols = sorted(cols)
    events, cur = [], [cols[0]]
    for c in cols[1:]:
        if c[0] - cur[-1][0] <= gap:
            cur.append(c)
        else:
            events.append(cur)
            cur = [c]
    events.append(cur)
    if len(events) > 1 and events[0][0][0] + L - events[-1][-1][0] <= gap:
        events[0] = events.pop() + events[0]
    return events


def sequential_p(t_obs: float, draw_null, stop_after: int, max_null: int):
    """Besag & Clifford (1991). Returns (p, samples drawn)."""
    exceed = 0
    for n in range(1, max_null + 1):
        if draw_null() >= t_obs:
            exceed += 1
            if exceed == stop_after:
                return stop_after / n, n
    return (1 + exceed) / (max_null + 1), max_null


def _covered(L: int, st: int, en: int, pos: np.ndarray) -> np.ndarray:
    return ((pos >= st) & (pos < en)) | ((pos + L >= st) & (pos + L < en))


def _masked(consensus: str, pos: int, p: CosegParams) -> bool:
    if p.mask_homopolymer and _in_homopolymer(consensus, pos, p.mask_homopolymer):
        return True
    return p.mask_dam_dcm and _in_dam_dcm(consensus, pos)


def build_matrix(consensus: str, reads, strands, p: CosegParams):
    """(E carried, C covered, strand per kept read, candidate column indices, candidate events).
    Columns: the candidate events, then one background column per other mismatched position
    (any alternate base: a read holds one base per position). All from margins and the
    consensus only."""
    L = len(consensus)
    n = len(reads)
    strand = np.asarray(strands, dtype=np.int8) if strands is not None else np.zeros(n, np.int8)
    diff = np.zeros((2, L + 1), dtype=np.int64)
    alt = Counter()
    alt_s = (Counter(), Counter())
    for (st, en, mm), s_ in zip(reads, strand):
        d = diff[int(s_)]
        if en <= L:
            d[st] += 1
            d[en] -= 1
        else:
            d[st] += 1
            d[L] -= 1
            d[0] += 1
            d[en - L] -= 1
        for pos, b in mm.items():
            alt[(pos, b)] += 1
            alt_s[int(s_)][(pos, b)] += 1
    depth_s = np.cumsum(diff, axis=1)[:, :L]
    depth = depth_s.sum(0)
    masked = {pos for pos, _ in alt if _masked(consensus, pos, p)}

    def both_strands(c) -> bool:
        if p.min_strand_ratio <= 0:
            return True
        judged = [(alt_s[k][c], depth_s[k][c[0]]) for k in (0, 1)
                  if depth_s[k][c[0]] >= p.min_strand_depth]
        if len(judged) < 2:
            return True                  # one strand too thin to judge: it abstains
        if any(a < p.min_strand_alt for a, _ in judged):
            return False
        lo, hi = sorted(a / d for a, d in judged)
        return lo >= p.min_strand_ratio * hi

    cand = [c for c, k in alt.items()
            if c[0] not in masked and k >= p.min_alt_reads and k >= p.min_alt_frac * depth[c[0]]
            and both_strands(c)]
    if len(cand) > p.max_events:
        cand = sorted(cand, key=lambda c: (-alt[c], c))[:p.max_events]
    events = merge_columns(cand, L, p.merge_gap)
    in_event = {pos for ev in events for pos, _ in ev}
    background = sorted({pos for pos, _ in alt if pos not in masked and pos not in in_event})
    k_c, k = len(events), len(events) + len(background)
    first = np.array([ev[0][0] for ev in events] + background, dtype=np.int64)
    last = np.array([ev[-1][0] for ev in events] + background, dtype=np.int64)
    col_of = {c: j for j, ev in enumerate(events) for c in ev}
    bg_of = {pos: k_c + j for j, pos in enumerate(background)}
    E = np.zeros((n, k), dtype=bool)
    C = np.zeros((n, k), dtype=bool)
    for i, (st, en, mm) in enumerate(reads):
        C[i] = _covered(L, st, en, first) & _covered(L, st, en, last)
        for pos, b in mm.items():
            j = col_of.get((pos, b))
            if j is None:
                j = bg_of.get(pos)
            if j is not None:
                E[i, j] = True
    E &= C
    keep = C[:, :k_c].sum(1) >= p.min_events_per_read
    return E[keep], C[keep], strand[keep], np.arange(k_c), events


class _Statistic:
    """Largest standardised pairwise co-occurrence; the margin-only parts precomputed."""

    def __init__(self, E: np.ndarray, C: np.ndarray, cols: np.ndarray):
        self.cols = cols
        E, C = E[:, cols], C[:, cols]
        Cf = C.astype(np.float32)
        n_jk = Cf.T @ Cf
        pj = E.sum(0) / np.maximum(C.sum(0), 1)
        self.e = n_jk * np.outer(pj, pj)
        self.denom = np.sqrt(self.e + 1.0)
        self.mask = np.triu(np.ones_like(self.e, dtype=bool), 1)

    def z(self, E: np.ndarray) -> np.ndarray:
        X = E[:, self.cols].astype(np.float32)
        return (X.T @ X - self.e) / self.denom

    def z_cand(self, X: np.ndarray) -> np.ndarray:
        X = X.astype(np.float32)
        return (X.T @ X - self.e) / self.denom

    def __call__(self, E: np.ndarray) -> float:
        return float(self.z(E)[self.mask].max())


class _Chain:
    """Curveball trades between two reads of one strand: the events both cover where exactly
    one carries the alternate are pooled and dealt out again, each read keeping its count."""

    def __init__(self, E, C, strand, stratify: bool, rng):
        self.E, self.C, self.rng = E.copy(), C, rng
        groups = ([np.flatnonzero(strand == s) for s in np.unique(strand)] if stratify
                  else [np.arange(len(E))])
        self.groups = [g for g in groups if len(g) >= 2]
        sizes = np.array([len(g) * (len(g) - 1) for g in self.groups], dtype=float)
        self.gp = sizes / sizes.sum() if len(sizes) else sizes

    def run(self, steps: int) -> np.ndarray:
        E, C, rng = self.E, self.C, self.rng
        if not self.groups:
            return E
        gi = rng.choice(len(self.groups), size=steps, p=self.gp)
        for t in range(steps):
            g = self.groups[gi[t]]
            a, b = rng.choice(g, size=2, replace=False)
            both = C[a] & C[b]
            pa = E[a] & ~E[b] & both
            pb = E[b] & ~E[a] & both
            na = int(pa.sum())
            if na == 0 or not pb.any():
                continue
            pool = np.flatnonzero(pa | pb)
            rng.shuffle(pool)
            E[a, pool] = False
            E[b, pool] = False
            E[a, pool[:na]] = True
            E[b, pool[na:]] = True
        return E


def _sites_and_fraction(E, C, stat: _Statistic, events, p: CosegParams):
    E, C = E[:, stat.cols], C[:, stat.cols]
    z = stat.z_cand(E)
    z[~stat.mask] = -np.inf
    j, k = np.nonzero(z >= p.site_z)
    cols = np.unique(np.concatenate([j, k]))
    if len(cols) == 0:
        return [], 0.0
    cov = C[:, cols].sum(1)
    hit = E[:, cols].sum(1)
    ok = cov >= 2
    frac = float((hit[ok] >= p.coseg * cov[ok]).mean()) if ok.any() else 0.0
    return [int(min(c[0] for c in events[c_])) for c_ in cols], frac


def coseg_check(consensus: str, reads, strands, p: CosegParams = CosegParams()) -> CosegResult:
    """The test on one sample's pileup reads ((r_st, r_en, {pos: alt}) and their strands)."""
    if not reads:
        return CosegResult(status="no_reads")
    E, C, strand, cand, events = build_matrix(consensus, reads, strands, p)
    n, k = E.shape[0], len(cand)
    res = CosegResult(n_events=k, n_background=E.shape[1] - k, n_reads=n)
    if k < 2 or n < 2:
        res.status = "too_few_sites"
        return res
    rng = np.random.default_rng(p.seed)
    stat = _Statistic(E, C, cand)
    res.t_obs = round(stat(E), 3)
    steps = p.sweeps * n
    start = _Chain(E, C, strand, p.stratify_strand, rng).run(steps)   # reversible: forward = backward

    def draw():
        return stat(_Chain(start, C, strand, p.stratify_strand, rng).run(steps))

    pv, drawn = sequential_p(stat(E), draw, p.stop_after, p.max_null)
    res.p_value, res.n_null = round(pv, 4), drawn
    res.sites, frac = _sites_and_fraction(E, C, stat, events, p)
    res.fraction = round(frac, 3)
    res.flagged = (pv <= p.alpha and len(res.sites) >= p.min_sites
                   and frac >= p.min_fraction)
    return res
