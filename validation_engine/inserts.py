"""The insert between a pair of primers, found on the delivered plasmid (``--primers``).

EPI2ME wf-clone-validation finds each sample's insert from a primer pair, with no reference:
the stretch from the 5' primer to the 3' primer, primers included, written as its own FASTA.
This does the same on PlasValidate's final sequence, read as the circle it is:

* Each base is a 4-bit mask (A=1, C=2, G=4, T=8; an IUPAC code is the OR of its bases), so a
  primer with N or another degenerate code matches what it stands for. A base on the plasmid
  that isn't A, C, G or T is 0 and never matches.
* Each primer is looked for on both strands, in a window that runs on past the last base into
  the first, so a site can cross base 1. A site is a window with at most ``max_mismatches``
  bases that don't match (no insertions or deletions).
* A 5' primer site and a 3' primer site on the other strand, facing each other, bound an
  insert. Only the shortest products count: a pair with another site of either primer inside
  it is the outer product of a nested pair and is left out, so a primer pair binding twice
  gives the two inserts it binds, not four.

It labels only: nothing here is read by QC, and no verdict changes.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .confirm import revcomp

# A shorter primer matches by chance: with 2 mismatches a 12-mer has about 1.9 chance sites on
# 25 kb, a 17-mer 0.004.
MIN_PRIMER = 15
MAX_PAIRS = 50
MAX_FILE_BYTES = 64 * 1024

_BITS = {"A": 1, "C": 2, "G": 4, "T": 8, "U": 8, "R": 5, "Y": 10, "S": 6, "W": 9, "K": 12,
         "M": 3, "B": 14, "D": 13, "H": 11, "V": 7, "N": 15}
_IUPAC = re.compile(r"^[ACGTURYSWKMBDHVN]+$")
_LUT = np.zeros(256, dtype=np.uint8)
for _c in "ACGT":
    _LUT[ord(_c)] = _BITS[_c]
    _LUT[ord(_c.lower())] = _BITS[_c]

# the statuses of inserts.tsv
FOUND = "found"
FOUND_MORE = "found_more_than_once"
NOT_FOUND = "not_found"
ONLY_5 = "only_5_primer"
ONLY_3 = "only_3_primer"
NOT_FACING = "primers_not_facing"
NO_SEQUENCE = "no_sequence"


class PrimerFileError(ValueError):
    """A primers file that can't be used, with the line it is about."""


@dataclass(frozen=True)
class PrimerPair:
    name: str
    five: str          # the 5' primer, as ordered (5' to 3')
    three: str         # the 3' primer, as ordered (5' to 3'): it binds the other strand


@dataclass(frozen=True)
class Site:
    start: int         # 0-based, on the forward strand of the plasmid, where the match begins
    strand: str        # "+": the primer reads along the forward strand; "-": the other strand
    mismatches: int
    length: int


@dataclass
class Insert:
    start: int         # 1-based, inclusive, on the forward strand; start > end across base 1
    end: int
    length: int
    strand: str        # "+": as delivered; "-": the insert reads along the other strand
    mismatches_5: int
    mismatches_3: int
    crosses_origin: bool
    seq: str = field(repr=False, default="")   # written 5' primer first


def _parse_lines(text: str) -> list[PrimerPair]:
    pairs: list[PrimerPair] = []
    names: set[str] = set()
    for no, raw in enumerate(text.splitlines(), 1):
        line = raw.rstrip("\r")
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        cells = [c.strip() for c in line.split("\t")]
        while cells and not cells[-1]:          # EPI2ME's own file has trailing tabs
            cells.pop()
        if len(cells) != 3:
            raise PrimerFileError(
                f"line {no}: expected 3 tab-separated columns (name, 5' primer, 3' primer), "
                f"found {len(cells)}")
        name, five, three = cells[0], cells[1].upper(), cells[2].upper()
        if not name:
            raise PrimerFileError(f"line {no}: the primer pair has no name")
        for which, seq, raw in (("5'", five, cells[1]), ("3'", three, cells[2])):
            if not _IUPAC.match(seq):
                if not pairs:                   # the first pair: most likely a header line
                    raise PrimerFileError(
                        f"line {no}: {raw or 'an empty cell'} is not a DNA sequence; the file "
                        f"has no header line, so line {no} is the first primer pair")
                raise PrimerFileError(
                    f"line {no}: the {which} primer of {name} is not a DNA sequence "
                    "(A, C, G, T or IUPAC codes)")
            if len(seq) < MIN_PRIMER:
                raise PrimerFileError(
                    f"line {no}: the {which} primer of {name} is {len(seq)} nt; primers must "
                    f"be at least {MIN_PRIMER} nt, as a shorter one matches by chance")
        if name in names:
            raise PrimerFileError(f"line {no}: the name {name} is used twice")
        names.add(name)
        pairs.append(PrimerPair(name, five.replace("U", "T"), three.replace("U", "T")))
        if len(pairs) > MAX_PAIRS:
            raise PrimerFileError(f"line {no}: at most {MAX_PAIRS} primer pairs")
    if not pairs:
        raise PrimerFileError("the primers file holds no primer pair")
    return pairs


def parse_primers(text: str) -> list[PrimerPair]:
    """The primer pairs in a primers file's *text* (see read_primers)."""
    return _parse_lines(text.lstrip("﻿"))


def read_primers(path: Path) -> list[PrimerPair]:
    """The primer pairs of a tab-separated file of name, 5' primer and 3' primer, no header,
    as EPI2ME wf-clone-validation reads. Blank lines, ``#`` comments, CRLF line ends and empty
    trailing columns are allowed. Raises PrimerFileError naming the line for anything else."""
    path = Path(path)
    try:
        data = path.read_bytes()
    except OSError as exc:
        raise PrimerFileError(f"the primers file {path} can't be read: {exc}") from exc
    if len(data) > MAX_FILE_BYTES:
        raise PrimerFileError(f"the primers file is over {MAX_FILE_BYTES // 1024} KB")
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise PrimerFileError("the primers file is not text") from exc
    return parse_primers(text)


def _encode(seq: str) -> np.ndarray:
    return _LUT[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]


def _primer_bits(primer: str) -> np.ndarray:
    return np.array([_BITS.get(c, 15) for c in primer.upper()], dtype=np.uint8)


def sites(seq: str, primer: str, max_mismatches: int = 2) -> list[Site]:
    """Where *primer* matches the circular *seq* on either strand with at most
    *max_mismatches* mismatched bases. Overlapping matches of one primer on one strand count
    once, at the best of them (fewest mismatches, then the first)."""
    L, p = len(seq), len(primer)
    if L < p or p == 0:
        return []
    text = _encode(seq + seq[:p - 1])
    windows = np.lib.stride_tricks.sliding_window_view(text, p)[:L]
    out: list[Site] = []
    for strand, pr in (("+", primer), ("-", revcomp(primer.upper()))):
        mm = ((windows & _primer_bits(pr)) == 0).sum(axis=1)
        hits = np.flatnonzero(mm <= max_mismatches)
        kept: list[Site] = []
        for i in hits.tolist():
            s = Site(i, strand, int(mm[i]), p)
            if kept and (i - kept[-1].start) < p:            # overlaps the previous match
                if s.mismatches < kept[-1].mismatches:
                    kept[-1] = s
                continue
            kept.append(s)
        # a match at the end that overlaps the first one, across base 1
        if len(kept) > 1 and (kept[0].start + L - kept[-1].start) < p:
            last = kept.pop()
            if last.mismatches < kept[0].mismatches:
                kept[0] = last
        out += kept
    return out


def _arc(a: int, b: int, L: int) -> int:
    """Bases from a forward to b on a circle of L."""
    return (b - a) % L


def _minimal(left: list[Site], right: list[Site], L: int) -> list[tuple[Site, Site]]:
    """(left, right) pairs where *right* is the first right site after *left* going forward
    and *left* the last left site before it: no other site of either kind inside."""
    pairs = []
    for a in left:
        after = [b for b in right if _arc(a.start, b.start, L) > 0]
        if not after:
            continue
        b = min(after, key=lambda x: (_arc(a.start, x.start, L), x.start))
        d = _arc(a.start, b.start, L)
        if any(0 < _arc(a.start, o.start, L) < d for o in left if o is not a):
            continue
        if d + b.length > L:                       # longer than the plasmid: no product
            continue
        pairs.append((a, b))
    return pairs


def find(seq: str, pair: PrimerPair, max_mismatches: int = 2) -> tuple[str, list[Insert]]:
    """(status, inserts) for *pair* on the circular *seq*: see the module docstring."""
    seq = seq.upper()
    L = len(seq)
    if not L:
        return NO_SEQUENCE, []
    five = sites(seq, pair.five, max_mismatches)
    three = sites(seq, pair.three, max_mismatches)
    doubled = seq + seq
    found: list[Insert] = []
    # as delivered: the 5' primer reads along the forward strand, the 3' primer the other
    for a, b in _minimal([s for s in five if s.strand == "+"],
                         [s for s in three if s.strand == "-"], L):
        length = _arc(a.start, b.start, L) + b.length
        found.append(Insert(a.start + 1, (a.start + length - 1) % L + 1, length, "+",
                            a.mismatches, b.mismatches, a.start + length > L,
                            doubled[a.start:a.start + length]))
    # on the other strand: the 3' primer reads along the forward strand, then the 5' primer
    for b, a in _minimal([s for s in three if s.strand == "+"],
                         [s for s in five if s.strand == "-"], L):
        length = _arc(b.start, a.start, L) + a.length
        found.append(Insert(b.start + 1, (b.start + length - 1) % L + 1, length, "-",
                            a.mismatches, b.mismatches, b.start + length > L,
                            revcomp(doubled[b.start:b.start + length])))
    found.sort(key=lambda x: (x.start, x.strand))
    if len(found) == 1:
        return FOUND, found
    if found:
        return FOUND_MORE, found
    if not five and not three:
        return NOT_FOUND, []
    if not three:
        return ONLY_5, []
    if not five:
        return ONLY_3, []
    return NOT_FACING, []


def site_span(s: Site, L: int) -> tuple[int, int]:
    """A site's bases, 1-based and inclusive on the forward strand (start > end across 1)."""
    return s.start + 1, (s.start + s.length - 1) % L + 1
