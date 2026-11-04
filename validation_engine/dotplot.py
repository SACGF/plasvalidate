"""The delivered sequence against itself, for the report's dot plot (Details section).

A repeat array, a duplicated stretch or an inverted repeat shows as a line off the main
diagonal. EPI2ME draws this from a LAST self-alignment; this is a small exact-match version
that needs no aligner:

1. Every 16-mer of the circular sequence is coded on the forward strand, with the code of its
   reverse complement. A 16-mer holding a base other than A, C, G or T is skipped.
2. Equal codes pair up: forward with forward is a direct repeat, forward with a reverse
   complement an inverted repeat. A 16-mer seen more than MAX_OCC times is dropped; over
   MAX_PAIRS pairs the search is tried again with 24-mers, and then given up.
3. Pairs on one diagonal join into a segment (a direct repeat keeps the offset between its
   copies, an inverted one the sum of their positions), across up to JOIN_GAP missing
   16-mers, so copies differing at a single base stay one segment.
4. Segments of at least MIN_SEGMENT bases are kept, longest first, at most MAX_SEGMENTS.

It draws; it checks nothing. repeats.py measures tandem arrays and QC judges them.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

K = 16
K_RETRY = 24
MAX_OCC = 200
MAX_PAIRS = 2_000_000
JOIN_GAP = 16
MIN_SEGMENT = 30
MAX_SEGMENTS = 400
LIST_LONGEST = 8
OPEN_INVERTED = 50           # an inverted repeat this long or longer opens the fold

_LUT = np.full(256, 255, dtype=np.uint8)
for _i, _c in enumerate("ACGT"):
    _LUT[ord(_c)] = _i
    _LUT[ord(_c.lower())] = _i


class TooRepetitive(ValueError):
    pass


def _codes(seq: str, k: int):
    """(forward codes, reverse-complement codes, usable) of each circular k-mer."""
    L = len(seq)
    a = _LUT[np.frombuffer((seq + seq[:k - 1]).encode("ascii", "replace"), dtype=np.uint8)]
    bad = a == 255
    a = np.where(bad, 0, a).astype(np.uint64)
    w = np.lib.stride_tricks.sliding_window_view(a, k)[:L]
    weights = np.uint64(4) ** np.arange(k - 1, -1, -1, dtype=np.uint64)
    fwd = (w * weights).sum(axis=1, dtype=np.uint64)
    rc = ((np.uint64(3) - w)[:, ::-1] * weights).sum(axis=1, dtype=np.uint64)
    usable = ~np.lib.stride_tricks.sliding_window_view(bad, k)[:L].any(axis=1)
    return fwd, rc, usable


def _pairs(fwd, rc, usable):
    """(i, j, inverted) arrays of every k-mer pair: fwd[i] == fwd[j] (i != j) or
    fwd[i] == rc[j]."""
    n = len(fwd)
    empty = (np.array([], np.int64), np.array([], np.int64), np.array([], bool))
    if not usable.any():
        return empty
    pos = np.arange(n, dtype=np.int64)
    codes = np.concatenate([fwd[usable], rc[usable]])
    where = np.concatenate([pos[usable], pos[usable]])
    src = np.concatenate([np.zeros(usable.sum(), np.int8), np.ones(usable.sum(), np.int8)])
    order = np.argsort(codes, kind="stable")
    codes, where, src = codes[order], where[order], src[order]
    starts = np.flatnonzero(np.r_[True, codes[1:] != codes[:-1]])
    sizes = np.diff(np.r_[starts, len(codes)])
    nf = np.add.reduceat((src == 0).astype(np.int64), starts)
    keep = (sizes >= 2) & (nf >= 1) & (sizes <= 2 * MAX_OCC)
    total = int((nf[keep] * sizes[keep]).sum()) if keep.any() else 0
    if total > MAX_PAIRS:
        raise TooRepetitive(total)
    I, J, V = [], [], []
    batches = []
    for g in np.unique(sizes[keep]).tolist():
        sel = starts[keep & (sizes == g)]
        per = max(1, 1_000_000 // (g * g))                    # a bounded batch of groups
        batches += [(g, sel[c:c + per]) for c in range(0, len(sel), per)]
    for g, sel in batches:
        idx = sel[:, None] + np.arange(g)[None, :]            # groups x g
        w, s = where[idx], src[idx]
        a = np.repeat(w[:, :, None], g, axis=2)               # first of the pair
        b = np.repeat(w[:, None, :], g, axis=1)               # second
        sa = np.repeat(s[:, :, None], g, axis=2)
        sb = np.repeat(s[:, None, :], g, axis=1)
        m = (sa == 0) & ~((sb == 0) & (a == b))
        I.append(a[m])
        J.append(b[m])
        V.append(sb[m] == 1)
    if not I:
        return empty
    return np.concatenate(I), np.concatenate(J), np.concatenate(V)


def _segments(I, J, L: int, k: int, inverted: bool) -> list[dict]:
    """Join pairs on one diagonal into segments: {"i", "j", "n"}, i and j 0-based where the
    first and second copy start (for an inverted repeat j is where the second copy ends,
    exclusive, reading back), n its length, one crossing base 1 kept whole."""
    if not len(I):
        return []
    if inverted:
        key = (I + J) % L
        keep = ((J - I) % L) <= L // 2              # each pair once
    else:
        key = (J - I) % L
        # each pair once: the copy that comes first going forward. Copies exactly half the
        # circle apart are kept both ways and the mirror segment dropped below.
        keep = (key > 0) & (2 * key <= L)
    I, J, key = I[keep], J[keep], key[keep]
    if not len(I):
        return []
    o = np.lexsort((I, key))
    I, J, key = I[o], J[o], key[o]
    brk = np.flatnonzero((np.diff(key) != 0) | (np.diff(I) > JOIN_GAP + 1)) + 1
    runs = [(int(key[s]), int(I[s]), int(I[e - 1]), int(J[s]))
            for s, e in zip(np.r_[0, brk], np.r_[brk, len(I)])]
    # a segment running across base 1 was cut at it: join its end to its start
    by_key: dict[int, list[list]] = {}
    for r in runs:
        by_key.setdefault(r[0], []).append([r[1], r[2], r[3]])
    segs = []
    for kk, rs in by_key.items():
        if len(rs) > 1 and rs[0][0] + L - rs[-1][1] <= JOIN_GAP + 1:
            first, last = rs.pop(0), rs[-1]
            last[1] = first[1] + L                  # it carries on past base 1
        for i0, i1, j0 in rs:
            n = i1 - i0 + k
            if inverted:
                segs.append({"i": i0 % L, "j": (j0 + k) % L or L, "n": n, "inv": True})
            else:
                segs.append({"i": i0 % L, "j": j0 % L, "n": n, "inv": False})
    if not inverted and L % 2 == 0:
        half = {(s["i"], s["j"], s["n"]) for s in segs if 2 * ((s["j"] - s["i"]) % L) == L}
        segs = [s for s in segs if 2 * ((s["j"] - s["i"]) % L) != L
                or not ((s["j"], s["i"], s["n"]) in half and s["j"] < s["i"])]
    return segs


def _pieces(s: dict, L: int) -> list[list[int]]:
    """A segment as [a, b, n, inv] pieces that stay inside the square, 1-based: a direct
    repeat's piece runs from (a, b) to (a+n-1, b+n-1), an inverted one's from (a, b) down to
    (a+n-1, b-n+1)."""
    out = []
    x, y, n = s["i"], s["j"], s["n"]
    while n > 0:
        room_x = L - x
        room_y = (L - y) if not s["inv"] else y
        step = max(1, min(n, room_x, room_y))
        if s["inv"]:
            out.append([x + 1, y, step, 1])
            y = (y - step) % L or L
        else:
            out.append([x + 1, y + 1, step, 0])
            y = (y + step) % L
        x = (x + step) % L
        n -= step
    return out


def _span(start0: int, n: int, L: int) -> list[int]:
    return [start0 % L + 1, (start0 + n - 1) % L + 1]


def self_matches(seq: str) -> dict:
    """The dot plot's data for *seq*: see the module docstring and for_report."""
    seq = seq.upper()
    L = len(seq)
    if L < K:
        return {"ready": False, "length": L, "why": "short"}
    for k in (K, K_RETRY):
        try:
            I, J, V = _pairs(*_codes(seq, k))
            break
        except TooRepetitive:
            continue
    else:
        return {"ready": False, "length": L, "why": "repetitive"}
    segs = (_segments(I[~V], J[~V], L, k, False) + _segments(I[V], J[V], L, k, True))
    segs = [s for s in segs if s["n"] >= MIN_SEGMENT]
    segs.sort(key=lambda s: (-s["n"], s["i"], s["j"], s["inv"]))
    total = len(segs)
    segs = segs[:MAX_SEGMENTS]
    pieces = [p for s in segs for p in _pieces(s, L)]
    longest = []
    for s in segs[:LIST_LONGEST]:
        two = (_span(s["j"] - s["n"], s["n"], L) if s["inv"] else _span(s["j"], s["n"], L))
        longest.append({"n": s["n"], "inv": s["inv"], "first": _span(s["i"], s["n"], L),
                        "second": two})
    inv = [s["n"] for s in segs if s["inv"]]
    return {"ready": True, "length": L, "k": k, "segments": pieces[:MAX_SEGMENTS * 2],
            "n_direct": sum(1 for s in segs if not s["inv"]), "n_inverted": len(inv),
            "n_total": total, "longest": longest,
            "longest_inverted": max(inv) if inv else 0}


def read_arrays(path: Path) -> list[dict]:
    """The tandem arrays repeats.py found (13_support/<barcode>.repeats.tsv), 1-based."""
    path = Path(path)
    if not path.is_file():
        return []
    out = []
    with open(path, encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            try:
                out.append({"start": int(row["start"]), "end": int(row["end"]),
                            "period": int(row["period"]), "copies": float(row["copies"])})
            except (KeyError, ValueError):
                continue
    return out


def for_report(seq: str, arrays: list[dict] | None = None) -> dict:
    """``data["dotplot"]``: the self-matches, the arrays (as bands), and whether the fold
    opens by itself (an array, or an inverted repeat of OPEN_INVERTED bases or more) with
    the reason in words."""
    d = self_matches(seq)
    d["arrays"] = arrays or []
    why = ""
    if d["arrays"]:
        a = max(d["arrays"], key=lambda x: x["end"] - x["start"])
        more = len(d["arrays"]) - 1
        why = (f"the sequence holds a repeat array at bases {a['start']:,} to {a['end']:,}, "
               f"{a['copies']:.0f} copies of about {a['period']:,} bp"
               + (f" (and {more} more array{'' if more == 1 else 's'})" if more else ""))
    elif d.get("ready") and d.get("longest_inverted", 0) >= OPEN_INVERTED:
        why = f"the sequence holds an inverted repeat of {d['longest_inverted']:,} bp"
    d["open"] = bool(why)
    d["open_why"] = why
    return d
