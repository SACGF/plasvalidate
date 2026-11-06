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


# -- the dot plot as a file (<alias>.dotplot.svg, export) ---------------------------------

_DIRECT = 'stroke="#0B6E64" stroke-width="1.6" stroke-linecap="round"'
_INVERTED = 'stroke="#B7791F" stroke-width="1.6" stroke-dasharray="4 2"'
_BAND = 'fill="#7A4FB0" fill-opacity="0.09"'
_FONT = 'font-family="Menlo, Consolas, monospace" font-size="9" fill="#5B6B67"'


def _k_label(v: int) -> str:
    """As the report labels its axes: 7.2k, or the number under 1,000."""
    return f"{int(v / 100 + 0.5) / 10:g}k" if v >= 1000 else str(int(v + 0.5))


def svg(d: dict, name: str = "") -> str | None:
    """*d* (for_report's) drawn as a standalone SVG, as the report draws it: the square of the
    sequence against itself, the repeat arrays as bands, a line for each repeat, and a key
    below. None when there is nothing to draw (too short, or too repetitive)."""
    if not d.get("ready"):
        return None
    from xml.sax.saxutils import escape
    L = d["length"]
    S, m = 320, 26
    w = S - m - 6
    sc = w / L
    xy = lambda v: f"{m + v * sc:.1f}"                       # noqa: E731
    arrays = d.get("arrays") or []
    key_h = 44 if arrays else 30                             # a second key row for the arrays
    nd, ni = d.get("n_direct", 0), d.get("n_inverted", 0)
    label = (f"Dot plot of the {L:,} bp sequence{' ' + name if name else ''} against itself: "
             f"{nd:,} direct repeat{'' if nd == 1 else 's'}, {ni:,} inverted repeat"
             f"{'' if ni == 1 else 's'}"
             + (f", {len(arrays):,} repeat array{'' if len(arrays) == 1 else 's'}" if arrays
                else ""))
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {S} {S + key_h}" '
         f'width="{S * 2}" height="{(S + key_h) * 2}" role="img" '
         f'aria-label="{escape(label, {chr(34): "&quot;"})}">',
         f"<title>{escape(label)}</title>",
         f'<rect width="{S}" height="{S + key_h}" fill="#fff"/>',
         f'<rect x="{m}" y="{m}" width="{w}" height="{w}" fill="#fff" stroke="#C7D6D2"/>']
    for a in arrays:
        x = xy(a["start"] - 1)
        wd = f"{max(1.0, (a['end'] - a['start'] + 1) * sc):.1f}"
        o.append(f'<rect x="{x}" y="{m}" width="{wd}" height="{w}" {_BAND}/>')
        o.append(f'<rect x="{m}" y="{x}" width="{w}" height="{wd}" {_BAND}/>')
    o.append(f'<line x1="{m}" y1="{m}" x2="{m + w}" y2="{m + w}" stroke="#C7D6D2" '
             'stroke-width="1.2"/>')
    for a, b, k, inv in (d.get("segments") or [])[:MAX_SEGMENTS]:
        a -= 1
        style = _INVERTED if inv else _DIRECT
        ends = (((a, b, a + k, b - k), (b, a, b - k, a + k)) if inv else
                ((a, b - 1, a + k, b - 1 + k), (b - 1, a, b - 1 + k, a + k)))
        for x1, y1, x2, y2 in ends:
            o.append(f'<line x1="{xy(x1)}" y1="{xy(y1)}" x2="{xy(x2)}" y2="{xy(y2)}" {style}/>')
    o.append(f'<text x="{xy(0)}" y="{m - 8}" text-anchor="start" {_FONT}>1</text>')
    o.append(f'<text x="{xy(L)}" y="{m - 8}" text-anchor="end" {_FONT}>{_k_label(L)}</text>')
    o.append(f'<text x="{m - 4}" y="{xy(L)}" text-anchor="end" {_FONT}>{_k_label(L)}</text>')
    # the key under the square: a mark, then its words (about 5.4 px a character), on a new
    # row when it would run past the edge
    ky, x = S + 12, m
    keys = [("line", _DIRECT, "direct repeat"), ("line", _INVERTED, "inverted repeat")]
    if arrays:
        keys.append(("band", _BAND, "repeat array"))
    for kind, style, words in keys:
        if x + 21 + len(words) * 5.4 > S - 4:
            ky, x = ky + 14, m
        if kind == "line":
            o.append(f'<line x1="{x}" y1="{ky}" x2="{x + 16}" y2="{ky}" {style}/>')
        else:
            o.append(f'<rect x="{x + 2}" y="{ky - 5}" width="12" height="10" {style} '
                     'stroke="#7A4FB0" stroke-opacity="0.4"/>')
        o.append(f'<text x="{x + 21}" y="{ky + 3}" {_FONT}>{words}</text>')
        x += 21 + round(len(words) * 5.4) + 14
    o.append("</svg>")
    return "\n".join(o) + "\n"
