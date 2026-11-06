"""Tandem repeat arrays in the delivered sequence, and their copy number read by read (1.2 #7).

An array of near-identical units (an ELP repeat plasmid, a gRNA or TALE array, lacO) is where
an assembly most easily gains or loses whole units, and per-base support can't see it: every
read agrees with every unit it covers. Whole reads can: the read's length between the array's
unique flanks gives its copy number. The support pileup measures that for each array found
here (as it does homopolymers); QC warns when most reads carry another number of copies than
the sequence, or when too few reads span the array to tell.

An array: one period of 30-1000 bp, repeated at least 3 times, each base matching the base one
period on in at least MATCH_SHARE of a sliding window (units may differ in a few bases, as
codon-varied ELP units do). QC warns when fewer than SAME_MIN of the whole reads carry the
sequence's copy number. Pure Python.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass

MIN_PERIOD = 30
MAX_PERIOD = 1000
MIN_COPIES = 3
MATCH_SHARE = 0.9
WINDOW = 50
_K = 15                     # k-mer for proposing periods
MIN_SPANNING = 10           # fewer whole reads across an array: copy number not checked
# Warn when fewer than this share of the whole reads carry the sequence's copy number. Not "the
# commonest number differs": over a long array reads run short (an exact 76-copy ELP, p12, had
# 34% of its reads one copy short and 24% at its number), while a sequence one copy off (p10)
# had none of its reads at its number.
SAME_MIN = 0.2


@dataclass
class Array:
    start: int              # 0-based, inclusive, on the delivered sequence
    end: int                # inclusive
    period: int

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    @property
    def copies(self) -> float:
        return self.length / self.period


def _periods(seq: str, limit: int = 12) -> list[int]:
    """Candidate periods: the commonest distances between neighbouring copies of a repeated
    k-mer."""
    L = len(seq)
    pos = defaultdict(list)
    s2 = seq + seq[:_K - 1]
    for i in range(L):
        pos[s2[i:i + _K]].append(i)
    votes: Counter = Counter()
    for ps in pos.values():
        if len(ps) < MIN_COPIES:
            continue
        for a, b in zip(ps, ps[1:]):
            if MIN_PERIOD <= b - a <= MAX_PERIOD:
                votes[b - a] += 1
    return [p for p, n in votes.most_common(limit) if n >= (MIN_COPIES - 1) * 10]


def _regions(seq: str, p: int) -> list[tuple[int, int]]:
    """Stretches where each base matches the one *p* on in MATCH_SHARE of a window: as
    (start, end) of the bases whose next unit matches; the array runs one period past it."""
    L = len(seq)
    if L < MIN_COPIES * p:
        return []
    match = [seq[i] == seq[i + p] for i in range(L - p)]      # no wrap: an array across the
    out, run_start, total = [], None, sum(match[:WINDOW])    # origin is rare and split in two
    for i in range(len(match) - WINDOW + 1):
        if i:
            total += match[i + WINDOW - 1] - match[i - 1]
        good = total >= MATCH_SHARE * WINDOW
        if good and run_start is None:
            run_start = i
        elif not good and run_start is not None:
            out.append((run_start, i + WINDOW - 2))
            run_start = None
    if run_start is not None:
        out.append((run_start, len(match) - 1))
    return out


def find_arrays(seq: str) -> list[Array]:
    """Tandem arrays of *seq*, shortest period first, without overlaps."""
    seq = seq.upper()
    found: list[Array] = []
    for p in sorted(_periods(seq)):
        for a, b in _regions(seq, p):
            arr = Array(a, min(b + p, len(seq) - 1), p)
            if arr.copies < MIN_COPIES:
                continue
            if any(min(arr.end, f.end) - max(arr.start, f.start) > 0.5 * min(arr.length, f.length)
                   for f in found):
                continue                          # a multiple of a period already found
            found.append(arr)
    return sorted(found, key=lambda x: x.start)


@dataclass
class ArrayCheck:
    array: Array
    reads: int              # whole reads across it
    modal_diff: int         # the commonest difference in copies, read minus sequence
    modal_share: float      # share of the reads with that difference
    same_share: float       # share of the reads with the sequence's copy number

    def problem(self) -> str | None:
        a = self.array
        where = (f"repeat array at bases {a.start + 1:,}-{a.end + 1:,} "
                 f"({a.copies:.0f} copies of ~{a.period} bp)")
        if self.reads < MIN_SPANNING:
            return (f"{where}: only {self.reads} whole reads span it, too few to check its "
                    f"copy number")
        if self.same_share < SAME_MIN:
            more = "more" if self.modal_diff > 0 else "fewer"
            n = abs(self.modal_diff)
            # no ";" inside a reason: QC joins the reasons with "; "
            # and the number they carry, with its share (#10)
            return (f"{where}: most reads ({self.modal_share * 100:.0f}% of the {self.reads} "
                    f"whole reads across it) carry {n} {more} cop{'y' if n == 1 else 'ies'} "
                    f"than the sequence, {self.supported_copies} copies (only "
                    f"{self.same_share * 100:.0f}% carry its number)")
        return None

    @property
    def supported_copies(self) -> int:
        """The copy number most whole reads across the array carry: the sequence's, as its
        WARN counts it, plus the commonest difference. A label: it changes no verdict."""
        return round(self.array.copies) + self.modal_diff


def check(array: Array, lengths: Counter) -> ArrayCheck:
    """Copy number read by read from the reads' lengths of the array (*lengths*: length -> reads)."""
    diffs: Counter = Counter()
    for length, n in lengths.items():
        diffs[round((length - array.length) / array.period)] += n
    total = sum(diffs.values())
    if not total:
        return ArrayCheck(array, 0, 0, 0.0, 0.0)
    d, n = max(diffs.items(), key=lambda kv: (kv[1], -abs(kv[0])))
    return ArrayCheck(array, total, d, n / total, diffs.get(0, 0) / total)
