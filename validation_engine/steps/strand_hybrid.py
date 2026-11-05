"""Combine two Medaka polishes of hac reads by strand.

On hac reads the hac model and the bacterial methylation model each get clones right the other
misses: the hac model long C/G runs less often, the bacterial model the Dam/Dcm sites. Where the
two polishes differ, the *full strand rule* decides from the reads, counted separately per strand:

- in a homopolymer length difference, take the bacterial version (B) only when it has more
  reads than the hac version (A) on each strand separately;
- elsewhere take the version the weaker strand supports more (maximin); a tie keeps A.

Ported unchanged from the best-of-both research (~/hac_inv/best_of_both: motif_hybrid.blocks,
r2_features.window/run_info, r2_pair.segments, r2_eval2's rule), where it was chosen on half the
benchmark's designs (+6/-0 of 180 hac clones against 1.0) and then scored once on the other half
(+3/-0 of 204). It fails on sup reads (both strands under-read some long runs there), so it is
used for hac reads only.
"""
from __future__ import annotations

from pathlib import Path

from ..fastq import iter_records

FLANK = 8
MIN_RUN = 3                # a length difference in a run of at least this is a homopolymer block
MAX_READS = 1200


def blocks(h: str, b: str) -> list[tuple[int, int, int, int]]:
    """Difference blocks between *h* (A) and *b* (B): (h0, h1, b0, b1), merged within 3 bases."""
    import edlib
    cig = edlib.align(b, h, mode="NW", task="path")["cigar"] or ""
    out, i, j, num = [], 0, 0, ""
    for ch in cig:
        if ch.isdigit():
            num += ch
            continue
        n, num = int(num), ""
        if ch == "=":
            i += n
            j += n
            continue
        hi, bj = i, j
        if ch == "X":
            i += n
            j += n
        elif ch == "I":             # in b only
            j += n
        elif ch == "D":             # in h only
            i += n
        if out and hi - out[-1][1] < 3:
            out[-1] = (out[-1][0], i, out[-1][2], j)
        else:
            out.append((hi, i, bj, j))
    return out


def window(h: str, h0: int, h1: int) -> tuple[int, int]:
    """[lo, hi) on h around a block, widened past any homopolymer touching it, plus FLANK."""
    lo, hi = h0, h1
    if lo > 0:
        c = h[lo - 1]
        while lo > 0 and h[lo - 1] == c:
            lo -= 1
    if hi < len(h):
        c = h[hi]
        while hi < len(h) and h[hi] == c:
            hi += 1
    return max(0, lo - FLANK), min(len(h), hi + FLANK)


def run_info(h, b, h0, h1, b0, b1):
    """(base, A run length, B run length) for a homopolymer length difference, else None."""
    diff = h[h0:h1] + b[b0:b1]
    if not diff or len(set(diff)) != 1 or (h1 > h0 and b1 > b0):
        return None
    x = diff[0]

    def runlen(s, p0, p1):
        lo, hi = p0, p1
        while lo > 0 and s[lo - 1] == x:
            lo -= 1
        while hi < len(s) and s[hi] == x:
            hi += 1
        return hi - lo
    return x, runlen(h, h0, h1), runlen(b, b0, b1)


def segments(ref: str, reads_path: Path, wins, maxreads: int = MAX_READS):
    """Each read's piece over every window of *ref*, by strand: {win: {'+': [...], '-': [...]}}.
    The first *maxreads* reads that align (in file order) are used, as in the research."""
    import mappy
    L = len(ref)
    al = mappy.Aligner(seq=ref + ref, preset="map-ont")
    out = {w: {"+": [], "-": []} for w in wins}
    n = 0
    buf = mappy.ThreadBuffer()            # one for every read (map() makes one per call without)
    for rec in iter_records(reads_path):
        if n >= maxreads:
            break
        hits = list(al.map(rec.seq, buf=buf))
        if not hits:
            continue
        hit = max(hits, key=lambda x: x.mlen)
        n += 1
        q = rec.seq if hit.strand == 1 else mappy.revcomp(rec.seq)
        qpos = hit.q_st if hit.strand == 1 else len(rec.seq) - hit.q_en
        rpos, r2q = hit.r_st, {}
        for length, op in hit.cigar:
            if op == 0:
                for k in range(length):
                    r2q[(rpos + k) % L] = qpos + k
                rpos += length
                qpos += length
            elif op == 1:
                qpos += length
            elif op == 2:
                rpos += length
        for (lo, hi) in wins:
            a0, b0 = lo % L, (hi - 1) % L
            if a0 in r2q and b0 in r2q and r2q[b0] >= r2q[a0]:
                out[(lo, hi)]["+" if hit.strand == 1 else "-"].append(q[r2q[a0]:r2q[b0] + 1])
    return out


def _maximin(v):
    share = {}
    for key, x in (("a", "h"), ("b", "b")):
        fr = []
        for s in "+-":
            tot = v[s]["h"] + v[s]["b"]
            fr.append(v[s][x] / tot if tot else 0.0)
        share[key] = min(fr)
    return None if share["a"] == share["b"] else max(share, key=share.get)


def _both_strands(v):
    w = {("b" if v[s]["b"] > v[s]["h"] else "a" if v[s]["h"] > v[s]["b"] else None) for s in "+-"}
    return w.pop() if len(w) == 1 else None


def choose(block) -> str:
    """'a' (hac polish) or 'b' (bacterial polish) for one block, by the full strand rule."""
    v, run = block["reads"], block["run"]
    if run is not None and max(run[1], run[2]) >= MIN_RUN:
        return "b" if _both_strands(v) == "b" else "a"
    return _maximin(v) or "a"


def build(a: str, b: str, bl, picks) -> str:
    out = a
    for (h0, h1, b0, b1), pick in sorted(zip(bl, picks), key=lambda x: -x[0][0]):
        if pick == "b":
            out = out[:h0] + b[b0:b1] + out[h1:]
    return out


def combine(a: str, b: str, reads_path: Path, maxreads: int = MAX_READS):
    """The hac polish *a* with the bacterial polish *b*'s version wherever the rule prefers it.
    Returns (sequence, {'blocks': n, 'switched': m})."""
    bl = blocks(a, b) if a and b and a != b else []
    if not bl:
        return a, {"blocks": 0, "switched": 0}
    wins = [window(a, h0, h1) for (h0, h1, b0, b1) in bl]
    segs = segments(a, reads_path, wins, maxreads)
    picks = []
    for (h0, h1, b0, b1), (lo, hi) in zip(bl, wins):
        av, bv = a[lo:hi], a[lo:h0] + b[b0:b1] + a[h1:hi]
        sg = segs[(lo, hi)]
        votes = {s: {"h": sum(x == av for x in sg[s]), "b": sum(x == bv for x in sg[s])} for s in "+-"}
        picks.append(choose({"reads": votes, "run": run_info(a, b, h0, h1, b0, b1)}))
    return build(a, b, bl, picks), {"blocks": len(bl), "switched": picks.count("b")}
