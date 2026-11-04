"""Telling two versions of a difference apart: primers either side of it and a digest.

For each difference between a clone and its design (or between two clones) this works out
two things on the delivered plasmid:

* a primer pair either side, for Sanger reads across the difference: a 400 to 900 bp
  product, the difference at least 60 bp clear of each primer (a Sanger read is poor for
  its first bases), primers 18 to 25 nt with a melting temperature of 57 to 63 °C and within
  2 °C of each other, 40 to 60% GC, a G or C at the 3' end, no run of 4 or more of one base,
  and a 3' end (12 bases) found nowhere else on either strand. On a circular plasmid the
  pair may lie across base 1.
* enzymes from a table of common commercial Type II enzymes (IUPAC sites honoured) whose
  site the difference makes or breaks, so they cut one version there and not the other,
  with the fragments each version gives (a circular digest unless the plasmid is linear).

The other version is the delivered plasmid with only this difference put back as the other
sequence has it; with several differences the rest are as delivered. When no pair or no
enzyme meets the rules the result says so; the rules are never loosened.

Melting temperatures use the SantaLucia (1998) unified nearest-neighbour parameters, with
the entropy salt correction 0.368 x (N - 1) x ln[Na+] (50 mM Na+) and the primer (250 nM)
in excess over its template. Pure Python, no Biopython.

:func:`aids` works from a position and the bases either version has there;
:func:`for_difference` from a reference_support.describe dict; :func:`for_compare` from a
difference on the Compare page (plasvalidate.compare). :func:`table_fields` gives the
columns a differences table carries.
"""

from __future__ import annotations

import math
import re
from functools import lru_cache

# -- the rules ---------------------------------------------------------------------------
PRIMER_LEN = (18, 25)
TM_RANGE = (57.0, 63.0)
TM_TARGET = 60.0
TM_PAIR_MAX = 2.0              # most the two primers' Tm may differ by
GC_RANGE = (0.40, 0.60)
MAX_RUN = 3                    # no run of 4 or more of one base
PRODUCT = (400, 900)
CLEAR = 60                     # bases between a primer's 3' end and the difference, at least
THREE_PRIME = 12               # a primer's 3' end this long must be found once on the plasmid
NA_MM = 50.0
PRIMER_NM = 250.0
MAX_CUTS = 4                   # an enzyme cutting either version more often is not offered
MAX_ENZYMES = 3
MIN_FRAGMENT = 100             # a fragment told apart on a gel is at least this long

_COMP = str.maketrans("ACGTRYKMBDHVNSW", "TGCAYRMKVHDBNSW")


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


# -- melting temperature -----------------------------------------------------------------
# SantaLucia J Jr (1998) PNAS 95:1460-5, Table 2 (unified parameters): 5'-XY-3' paired with
# its complement, (dH kcal/mol, dS cal/K/mol). A step and its reverse complement are one
# duplex (CA/GT is TG/AC).
_NN_TABLE = {
    "AA": (-7.9, -22.2), "AT": (-7.2, -20.4), "TA": (-7.2, -21.3), "CA": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "CT": (-7.8, -21.0), "GA": (-8.2, -22.2), "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4), "GG": (-8.0, -19.9),
}
_NN = dict(_NN_TABLE)
for _k, _v in _NN_TABLE.items():
    _NN.setdefault(revcomp(_k), _v)
_INIT_GC = (0.1, -2.8)         # initiation with a terminal G.C pair
_INIT_AT = (2.3, 4.1)          # initiation with a terminal A.T pair
_SYMMETRY = (0.0, -1.4)        # a self-complementary duplex
_R = 1.987                     # cal/K/mol


def _init(base: str) -> tuple[float, float]:
    return _INIT_GC if base in "GC" else _INIT_AT


def _tm_from(dh: float, ds: float, n: int, self_comp: bool, na_mM: float, primer_nM: float,
             template_nM: float) -> float:
    ds += 0.368 * (n - 1) * math.log(na_mM / 1000.0)
    if self_comp:
        ds += _SYMMETRY[1]
        conc = primer_nM * 1e-9
    else:
        # the strand in excess, less half the other (Biopython's Tm_NN convention)
        conc = (primer_nM - template_nM / 2.0) * 1e-9
    return 1000.0 * dh / (ds + _R * math.log(conc)) - 273.15


def tm(seq: str, na_mM: float = NA_MM, primer_nM: float = PRIMER_NM,
       template_nM: float = 0.0) -> float:
    """The melting temperature (°C) of *seq* (A, C, G, T) on its perfect complement:
    SantaLucia (1998) nearest neighbours, *na_mM* Na+, *primer_nM* of it and *template_nM*
    of the complement. Raises ValueError for anything but A, C, G and T, or fewer than 2."""
    seq = seq.upper()
    if len(seq) < 2 or set(seq) - set("ACGT"):
        raise ValueError(f"not a primer: {seq!r}")
    dh = _init(seq[0])[0] + _init(seq[-1])[0]
    ds = _init(seq[0])[1] + _init(seq[-1])[1]
    for j in range(len(seq) - 1):
        h, s = _NN[seq[j:j + 2]]
        dh += h
        ds += s
    return _tm_from(dh, ds, len(seq), seq == revcomp(seq), na_mM, primer_nM, template_nM)


# -- the enzymes -------------------------------------------------------------------------
# (name, site 5'->3', top-strand cut, bottom-strand cut), the cuts counted from the site's
# first base on the top strand (EcoRI G^AATTC is 1, 5); a Type IIS enzyme cuts outside it.
ENZYMES = (
    ("AatII", "GACGTC", 5, 1), ("AccI", "GTMKAC", 2, 4), ("AflII", "CTTAAG", 1, 5),
    ("AgeI", "ACCGGT", 1, 5), ("AlwNI", "CAGNNNCTG", 6, 3), ("ApaI", "GGGCCC", 5, 1),
    ("ApaLI", "GTGCAC", 1, 5), ("AscI", "GGCGCGCC", 2, 6), ("AvaI", "CYCGRG", 1, 5),
    ("AvrII", "CCTAGG", 1, 5), ("BamHI", "GGATCC", 1, 5), ("BanII", "GRGCYC", 5, 1),
    ("BbsI", "GAAGAC", 8, 12), ("BglI", "GCCNNNNNGGC", 7, 4), ("BglII", "AGATCT", 1, 5),
    ("BsaI", "GGTCTC", 7, 11), ("BsiWI", "CGTACG", 1, 5), ("BsmBI", "CGTCTC", 7, 11),
    ("BspHI", "TCATGA", 1, 5), ("BsrGI", "TGTACA", 1, 5), ("BstBI", "TTCGAA", 2, 4),
    ("ClaI", "ATCGAT", 2, 4), ("DraI", "TTTAAA", 3, 3), ("EagI", "CGGCCG", 1, 5),
    ("EcoRI", "GAATTC", 1, 5), ("EcoRV", "GATATC", 3, 3), ("FseI", "GGCCGGCC", 6, 2),
    ("HincII", "GTYRAC", 3, 3), ("HindIII", "AAGCTT", 1, 5), ("HpaI", "GTTAAC", 3, 3),
    ("KpnI", "GGTACC", 5, 1), ("MfeI", "CAATTG", 1, 5), ("MluI", "ACGCGT", 1, 5),
    ("NcoI", "CCATGG", 1, 5), ("NdeI", "CATATG", 2, 4), ("NheI", "GCTAGC", 1, 5),
    ("NotI", "GCGGCCGC", 2, 6), ("NruI", "TCGCGA", 3, 3), ("NsiI", "ATGCAT", 5, 1),
    ("PacI", "TTAATTAA", 5, 3), ("PmeI", "GTTTAAAC", 4, 4), ("PstI", "CTGCAG", 5, 1),
    ("PvuI", "CGATCG", 4, 2), ("PvuII", "CAGCTG", 3, 3), ("SacI", "GAGCTC", 5, 1),
    ("SacII", "CCGCGG", 4, 2), ("SalI", "GTCGAC", 1, 5), ("SapI", "GCTCTTC", 8, 11),
    ("SbfI", "CCTGCAGG", 6, 2), ("ScaI", "AGTACT", 3, 3), ("SfiI", "GGCCNNNNNGGCC", 8, 5),
    ("SmaI", "CCCGGG", 3, 3), ("SpeI", "ACTAGT", 1, 5), ("SphI", "GCATGC", 5, 1),
    ("SspI", "AATATT", 3, 3), ("StuI", "AGGCCT", 3, 3), ("StyI", "CCWWGG", 1, 5),
    ("SwaI", "ATTTAAAT", 4, 4), ("XbaI", "TCTAGA", 1, 5), ("XhoI", "CTCGAG", 1, 5),
    ("XmnI", "GAANNNNTTC", 5, 5),
)
_IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[CG]",
          "W": "[AT]", "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]",
          "V": "[ACG]", "N": "[ACGT]"}


@lru_cache(maxsize=None)
def _patterns(site: str) -> tuple:
    """The site's pattern on the top strand, and on the bottom when it differs (a
    non-palindromic site), as compiled lookaheads that find overlapping sites."""
    def rx(s):
        return re.compile("(?=" + "".join(_IUPAC[b] for b in s) + ")")
    rc = revcomp(site)
    return (rx(site), None if rc == site else rx(rc))


def _cuts(seq: str, enzyme: tuple, circular: bool, lo: int = 0, hi: int | None = None) -> list:
    """Top-strand cut positions (a cut at x falls between bases x - 1 and x) of *enzyme* in
    *seq*, for sites starting in lo..hi (all of them by default). Sorted, each once."""
    _name, site, top, bottom = enzyme
    n, k = len(seq), len(site)
    text = seq + seq[:k - 1] if circular else seq
    hi = n - 1 if hi is None else hi
    fwd, rev = _patterns(site)
    out = set()
    # a window holding every site that starts in lo..hi
    a, b = max(0, lo), min(len(text), hi + k)
    window = text[a:b]
    for m in fwd.finditer(window):
        out.add(a + m.start() + top)
    if rev is not None:
        for m in rev.finditer(window):
            out.add(a + m.start() + k - bottom)
    if circular:
        return sorted({x % n for x in out})
    return sorted(x for x in out if 0 < x < n)


def _fragments(cuts: list, n: int, circular: bool) -> list:
    """Fragment lengths, longest first; a circle with no cut is []."""
    if not cuts:
        return [] if circular else [n]
    if circular:
        sizes = [b - a for a, b in zip(cuts, cuts[1:])] + [n - cuts[-1] + cuts[0]]
    else:
        edges = [0] + cuts + [n]
        sizes = [b - a for a, b in zip(edges, edges[1:])]
    return sorted((s for s in sizes if s > 0), reverse=True)


@lru_cache(maxsize=8)
def _all_cuts(seq: str, circular: bool) -> dict:
    return {e[0]: _cuts(seq, e, circular) for e in ENZYMES}


def _apart(fa: list, fb: list) -> bool:
    """A fragment of at least MIN_FRAGMENT bp in one digest that no fragment of the other
    comes within 5% (and 20 bp) of: the two show as different bands."""
    for one, other in ((fa, fb), (fb, fa)):
        for x in one:
            if x >= MIN_FRAGMENT and all(abs(x - y) > max(20, 0.05 * x) for y in other):
                return True
    return False


def _times(k: int) -> str:
    return {1: "once", 2: "twice"}.get(k, f"{k} times")


def _sizes(frags: list, n: int, circular: bool) -> str:
    """A digest in words: "3,101 + 1,950 bp"; a circle cut once is "5,051 bp linear", one
    not cut "5,051 bp uncut"."""
    if not frags:
        return f"{n:,} bp uncut"
    if circular and len(frags) == 1:
        return f"{frags[0]:,} bp linear"
    return " + ".join(f"{x:,}" for x in frags) + " bp"


def _digest(clone: str, other: str, regions: tuple, circular: bool, full_clone: str,
            names: tuple) -> list:
    """The enzymes whose site the difference makes or breaks, best first: cutting one
    version not at all, then the fewest cuts."""
    (clo, chi), (olo, ohi) = regions
    clone_all = _all_cuts(full_clone, circular)
    found = []
    for e in ENZYMES:
        k = len(e[1])
        here = _cuts(clone, e, circular, clo - k + 1, chi)
        there = _cuts(other, e, circular, olo - k + 1, ohi)
        if len(here) == len(there):
            continue
        cuts_clone = clone_all[e[0]]
        cuts_other = _cuts(other, e, circular)
        nc, no = len(cuts_clone), len(cuts_other)
        if nc == no or max(nc, no) > MAX_CUTS:
            continue
        fc = _fragments(cuts_clone, len(full_clone), circular)
        fo = _fragments(cuts_other, len(other), circular)
        if not _apart(fc, fo):
            continue
        found.append((min(nc, no) > 0, max(nc, no), e, nc, no, fc, fo))
    found.sort(key=lambda t: (t[0], t[1], t[2][0]))
    clone_name, other_name = names
    out = []
    for _, _, e, nc, no, fc, fo in found[:MAX_ENZYMES]:
        clone_side = (clone_name, nc, fc, len(full_clone))
        other_side = (other_name, no, fo, len(other))
        # the version cut more often first
        (n1, k1, f1, l1), (n2, k2, f2, l2) = ((other_side, clone_side) if no > nc
                                              else (clone_side, other_side))
        how = f"cuts {n1}, not {n2}" if k2 == 0 else f"cuts {n1} {_times(k1)}, {n2} {_times(k2)}"
        out.append({
            "name": e[0], "site": e[1], "cuts_clone": nc, "cuts_design": no,
            "fragments_clone": fc, "fragments_design": fo,
            "text": f"{e[0]} {how}: {_sizes(f1, l1, circular)} vs {_sizes(f2, l2, circular)}"})
    return out


# -- the primers -------------------------------------------------------------------------
@lru_cache(maxsize=8)
def _kmers(seq: str, circular: bool) -> dict:
    """How often each THREE_PRIME-mer is found on either strand of *seq*."""
    k = THREE_PRIME
    counts: dict = {}
    for strand in (seq, revcomp(seq)):
        text = strand + strand[:k - 1] if circular else strand
        for j in range(len(text) - k + 1):
            km = text[j:j + k]
            counts[km] = counts.get(km, 0) + 1
    return counts


class _Frame:
    """A stretch of plasmid with the window sums the primer search reads in O(1)."""

    def __init__(self, s: str):
        self.s = s
        n = len(s)
        r = MAX_RUN + 1
        # dh[j], ds[j]: the nearest-neighbour steps before base j (pairs k, k + 1 with k < j)
        dh, ds = [0.0] * max(n, 1), [0.0] * max(n, 1)
        gc, run, odd = [0] * (n + 1), [0] * (n + 1), [0] * (n + 1)
        for j in range(n):
            gc[j + 1] = gc[j] + (s[j] in "GC")
            odd[j + 1] = odd[j] + (s[j] not in "ACGT")              # not A, C, G or T
            run[j + 1] = run[j] + (j + r <= n and len(set(s[j:j + r])) == 1)   # a run starts
            if j + 1 < n:
                h, e = _NN.get(s[j:j + 2], (0.0, 0.0))
                dh[j + 1], ds[j + 1] = dh[j] + h, ds[j] + e
        self.dh, self.ds, self.gc, self.run, self.odd = dh, ds, gc, run, odd

    def window(self, a: int, n: int) -> float | None:
        """The Tm of s[a:a+n] if it passes every rule but the 3' end's, else None."""
        b = a + n
        s = self.s
        if a < 0 or b > len(s) or self.odd[b] - self.odd[a]:
            return None
        g = (self.gc[b] - self.gc[a]) / n
        if not GC_RANGE[0] <= g <= GC_RANGE[1]:
            return None
        if self.run[b - MAX_RUN] - self.run[a]:
            return None
        dh = self.dh[b - 1] - self.dh[a] + _init(s[a])[0] + _init(s[b - 1])[0]
        ds = self.ds[b - 1] - self.ds[a] + _init(s[a])[1] + _init(s[b - 1])[1]
        if s[a:b] == revcomp(s[a:b]):                 # a primer that pairs with itself
            return None
        t = _tm_from(dh, ds, n, False, NA_MM, PRIMER_NM, 0.0)
        return t if TM_RANGE[0] <= t <= TM_RANGE[1] else None


def _distance_penalty(d: int) -> float:
    # a Sanger read is at its best some 80 to 400 bases from the primer
    return max(0, 80 - d) / 20 + max(0, d - 400) / 100


def _primers(s: str, lo: int, hi: int, kmers: dict) -> tuple | None:
    """The best pair in the frame *s* either side of s[lo..hi]: ((a, n, tm), (c, m, tm),
    product), the forward primer s[a:a+n] and the reverse the complement of s[c:c+m]."""
    # only the stretch a product can reach is read
    w0 = max(0, lo - PRODUCT[1] - 10)
    pair = _primers_in(s[w0:hi + PRODUCT[1] + 10], lo - w0, hi - w0, kmers)
    if pair is None:
        return None
    (a, n, tf), (c, m, tr), prod = pair
    return (a + w0, n, tf), (c + w0, m, tr), prod


def _primers_in(s: str, lo: int, hi: int, kmers: dict) -> tuple | None:
    fr = _Frame(s)
    pmin, pmax = PRODUCT
    lmin, lmax = PRIMER_LEN
    fwd, rev = [], []
    # forward: 3' end e = a + n - 1 at most lo - CLEAR - 1, the product at most pmax long
    e_hi = lo - CLEAR - 1
    e_lo = hi + CLEAR + lmin - pmax + lmin - 1
    for e in range(max(lmin - 1, e_lo), e_hi + 1):
        if s[e] not in "GC":
            continue
        km = s[e - THREE_PRIME + 1:e + 1]
        if len(km) < THREE_PRIME or kmers.get(km, 0) != 1:
            continue
        for n in range(lmin, lmax + 1):
            t = fr.window(e - n + 1, n)
            if t is not None:
                fwd.append((abs(t - TM_TARGET) + _distance_penalty(lo - e - 1), e - n + 1, n, t))
    # reverse: its 3' end at c, at least hi + CLEAR + 1
    c_lo = hi + CLEAR + 1
    c_hi = lo - CLEAR - lmin + pmax - lmin + 1
    for c in range(c_lo, min(c_hi, len(s) - lmin) + 1):
        if s[c] not in "GC":
            continue
        km = s[c:c + THREE_PRIME]
        if len(km) < THREE_PRIME or kmers.get(km, 0) != 1:
            continue
        for m in range(lmin, lmax + 1):
            t = fr.window(c, m)
            if t is not None:
                rev.append((abs(t - TM_TARGET) + _distance_penalty(c - hi - 1), c, m, t))
    if not fwd or not rev:
        return None
    fwd.sort()
    rev.sort()

    def best(fs, rs):
        top = None
        for pf, a, n, tf in fs:
            for pr, c, m, tr in rs:
                prod = c + m - a
                if not pmin <= prod <= pmax or abs(tf - tr) > TM_PAIR_MAX:
                    continue
                score = pf + pr + abs(tf - tr) + abs(prod - 600) / 300
                if top is None or score < top[0]:
                    top = (score, (a, n, tf), (c, m, tr), prod)
        return top

    top = best(fwd[:60], rev[:60]) or best(fwd, rev)
    return top[1:] if top else None


# -- the two versions --------------------------------------------------------------------
@lru_cache(maxsize=8)
def _design_text(design: str) -> tuple:
    return design + design, revcomp(design + design)


def _in_design(window: str, design: str | None) -> bool:
    if not design:
        return False
    a, b = _design_text(design)
    return window in a or window in b


def _versions(s: str, i: int, ref: str, alt: str, kind: str, design: str | None):
    """The other version of frame *s* at *i*: (other sequence, (clone region), (other
    region)) with the regions the difference touches (0-based, inclusive, an indel's with a
    base either side), or None when the bases don't fit the sequence there."""
    n = len(s)
    cands = []
    if kind == "SNP":
        if len(alt) != 1 or len(ref) != 1 or not 0 <= i < n:
            return None
        for a, r in ((alt, ref), (alt.translate(_COMP), ref.translate(_COMP))):
            if s[i] == a:
                cands.append((s[:i] + r + s[i + 1:], (i, i), (i, i)))
    elif kind == "INS":
        k = len(alt)
        if not k:
            return None
        seen = set()
        for b, starts in ((alt, (i, i - 1, i + 1)), (revcomp(alt), (i - k + 1, i - k, i - k + 2)),
                          (alt, range(i - k - 1, i + 2)), (revcomp(alt), range(i - k - 1, i + 2))):
            for j in starts:
                if j < 1 or j + k > n - 1 or (b, j) in seen or s[j:j + k] != b:
                    continue
                seen.add((b, j))
                cands.append((s[:j] + s[j + k:], (j - 1, j + k), (j - 1, j)))
    elif kind == "DEL":
        k = len(ref)
        if not k:
            return None
        for b, at in ((ref, i + 1), (revcomp(ref), i), (ref, i), (revcomp(ref), i + 1),
                      (ref, i + 2), (revcomp(ref), i - 1)):
            if 1 <= at <= n - 1:
                cands.append((s[:at] + b + s[at:], (at - 1, at), (at - 1, at + k)))
    if not cands:
        return None
    if design:
        for flank in (20, 8):
            for other, creg, oreg in cands:
                w = other[max(0, oreg[0] - flank):oreg[1] + 1 + flank]
                if _in_design(w, design):
                    return other, creg, oreg
    return cands[0]


def _primer_dict(seq: str, start: int, end: int, t: float, L: int, off: int,
                 circular: bool) -> dict:
    """A primer, its 5'-3' sequence and where it sits on the plasmid, 1-based (*start* and
    *end* in the frame, *off* where the frame starts)."""
    def at(x):
        return ((x + off) % L if circular else x) + 1
    gc = sum(b in "GC" for b in seq) / len(seq)
    return {"seq": seq, "tm": round(t, 1), "length": len(seq), "gc": round(gc * 100),
            "from": at(start), "to": at(end)}


def _rule_text() -> str:
    return (f"a {PRODUCT[0]} to {PRODUCT[1]} bp product with the difference {CLEAR} bp clear "
            f"of each primer")


def aids(seq: str, pos: int, ref: str, alt: str, kind: str, circular: bool = True, *,
         design: str | None = None, names: tuple = ("this clone", "the design")) -> dict:
    """Primers either side of a difference and enzymes that tell its versions apart.

    *seq* is the delivered plasmid (the clone), *pos* the difference's 1-based position on
    it (reference_support.describe's ``plasmid_pos``), *kind* SNP, INS (the clone has bases
    the design lacks) or DEL (it lacks bases the design has), *ref* the design's bases there
    and *alt* the clone's (describe's ``design`` and ``plasmid``: a substitution's one base
    each, an insertion's added bases as *alt*, a deletion's missing bases as *ref*). With
    *design* (the design's whole sequence) the bases may be on either strand: the version
    that matches the design is taken. *names* name the clone and the other version in the
    words.

    Returns ``primers`` (``forward`` and ``reverse``: ``seq`` 5'-3', ``tm``, ``length``,
    ``gc``, ``from`` and ``to`` on the plasmid; ``product`` in bp, ``product_design`` the
    other version's) or None, ``primers_text`` (the pair in words, or why there is none),
    ``enzymes`` (each: ``name``, ``site``, ``cuts_clone``, ``cuts_design``,
    ``fragments_clone``, ``fragments_design`` longest first, an uncut circle as [], and
    ``text``), ``enzymes_text`` (why there are none, else empty) and ``worked_out``
    (False when the bases given don't fit the sequence, with the reason in both texts)."""
    seq = (seq or "").upper()
    ref, alt = (ref or "").upper(), (alt or "").upper()
    kind = (kind or "").upper()
    design = (design or "").upper() or None
    L = len(seq)
    out = {"primers": None, "primers_text": "", "enzymes": [], "enzymes_text": "",
           "worked_out": False}
    if not seq or not pos or not 1 <= pos <= L or kind not in ("SNP", "INS", "DEL"):
        out["primers_text"] = out["enzymes_text"] = "Not worked out: no position on the plasmid."
        return out
    # the frame: a circular plasmid turned so the difference sits in the middle, so neither
    # the primers nor a site across base 1 is missed
    off = (pos - 1 - L // 2) % L if circular else 0
    s = seq[off:] + seq[:off] if off else seq
    i = (pos - 1 - off) % L
    v = _versions(s, i, ref, alt, kind, design)
    if v is None:
        out["primers_text"] = out["enzymes_text"] = (
            "Not worked out: the bases given aren't at this position.")
        return out
    other, (clo, chi), oreg = v
    out["worked_out"] = True
    clone_name, other_name = names

    # primers on the clone, either side of the bases the difference touches
    # (an insertion's own bases; a deletion's the two bases either side of the gap)
    lo, hi = (clo + 1, chi - 1) if kind == "INS" else (clo, chi)
    span = hi - lo + 1
    room = PRODUCT[1] - 2 * (CLEAR + PRIMER_LEN[0])
    if span > room:
        out["primers_text"] = (f"No primer pair: the difference covers {span:,} bp, more than "
                               f"{_rule_text()} can hold.")
    elif L < PRODUCT[0]:
        out["primers_text"] = (f"No primer pair: the plasmid ({L:,} bp) is shorter than a "
                               f"{PRODUCT[0]} bp product.")
    else:
        pair = _primers(s, lo, hi, _kmers(seq, circular))
        if pair is None:
            out["primers_text"] = (
                f"No primer pair meets the rules for {_rule_text()}: {PRIMER_LEN[0]} to "
                f"{PRIMER_LEN[1]} nt, Tm {TM_RANGE[0]:.0f} to {TM_RANGE[1]:.0f} °C and within "
                f"{TM_PAIR_MAX:.0f} °C of each other, GC {GC_RANGE[0] * 100:.0f} to "
                f"{GC_RANGE[1] * 100:.0f}%, a G or C at the 3′ end, no run of "
                f"{MAX_RUN + 1} of one base, a 3′ end found once on the plasmid.")
        else:
            (a, n, tf), (c, m, tr), prod = pair
            other_prod = prod + len(other) - L
            out["primers"] = {
                "forward": _primer_dict(s[a:a + n], a, a + n - 1, tf, L, off, circular),
                "reverse": _primer_dict(revcomp(s[c:c + m]), c + m - 1, c, tr, L, off, circular),
                "product": prod, "product_design": other_prod}
            out["primers_text"] = (f"Primers either side (product {prod:,} bp"
                                   + (f"; {other_name}'s {other_prod:,} bp" if other_prod != prod
                                      else "") + ")")

    out["enzymes"] = _digest(s, other, ((clo, chi), oreg), circular, seq, names)
    if not out["enzymes"]:
        out["enzymes_text"] = (f"No enzyme in the table cuts one version here and not the "
                               f"other, with {MAX_CUTS} cuts or fewer and bands that differ.")
    return out


def for_difference(seq: str, d: dict, *, design: str | None = None, circular: bool = True,
                   names: tuple = ("this clone", "the design")) -> dict:
    """:func:`aids` for a reference_support.describe dict *d* on the delivered plasmid
    *seq*: its ``plasmid_pos``, ``kind``, ``design`` bases and ``plasmid`` bases."""
    return aids(seq, d.get("plasmid_pos"), d.get("design") or "", d.get("plasmid") or "",
                d.get("kind") or "", circular, design=design, names=names)


def for_compare(seq_a: str, seq_b: str, d: dict, name_a: str, name_b: str,
                circular: bool = True) -> dict:
    """:func:`aids` for a difference on the Compare page (a ``differences`` entry of
    plasvalidate.compare): the primers sit on *seq_b*, the second clone, by ``pos_b``, and
    the enzymes tell it from *seq_a*, the first, whose bases at the difference are ``a``
    (B's are ``b``, as A reads them; either strand will do)."""
    return aids(seq_b, d.get("pos_b"), d.get("a") or "", d.get("b") or "", d.get("kind") or "",
                circular, design=seq_a, names=(name_b, name_a))


# a clone this far from its design is another plasmid: the aids are worked out for the first
MAX_DIFFERENCES = 50


def add_to(diffs: list, seq: str, *, design: str | None = None, circular: bool = True) -> None:
    """Each reference_support.describe dict in *diffs* gets ``confirm`` (:func:`for_difference`
    on the delivered plasmid *seq*), the first MAX_DIFFERENCES of them; the rest, and any
    that couldn't be worked out, None."""
    for j, d in enumerate(diffs):
        d["confirm"] = None
        if seq and j < MAX_DIFFERENCES:
            try:
                d["confirm"] = for_difference(seq, d, design=design, circular=circular)
            except Exception:             # the aids inform; never lose the differences to them
                d["confirm"] = None


TABLE_COLUMNS = ("primers", "forward_primer", "forward_primer_tm", "reverse_primer",
                 "reverse_primer_tm", "product_bp", "digest")


def table_fields(aid: dict | None) -> dict:
    """:data:`TABLE_COLUMNS` for a differences table from an :func:`aids` result (all empty
    for None)."""
    if not aid:
        return {k: "" for k in TABLE_COLUMNS}
    p = aid.get("primers") or {}
    f, r = p.get("forward") or {}, p.get("reverse") or {}
    return {"primers": aid.get("primers_text", ""),
            "forward_primer": f.get("seq", ""),
            "forward_primer_tm": f"{f['tm']:.1f}" if f else "",
            "reverse_primer": r.get("seq", ""),
            "reverse_primer_tm": f"{r['tm']:.1f}" if r else "",
            "product_bp": str(p["product"]) if p else "",
            "digest": "; ".join(e["text"] for e in aid.get("enzymes") or ())
            or aid.get("enzymes_text", "")}
