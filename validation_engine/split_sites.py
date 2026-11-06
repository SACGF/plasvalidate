"""Positions where a share of the reads carries another base: a possible second version.

The mixed-clone check needs at least 3 co-segregating positions, so two versions of a plasmid
that differ at one base, or by one small deletion, went unreported. The support pileup reports
every position where at least ``SPLIT_MIN_FRACTION`` of the reads carry another base or a
deletion, except where nanopore reads go wrong on their own: in or beside a homopolymer of
``HOMOPOLYMER_MIN`` or more, or inside a Dam (GATC) or Dcm (CCWGG) methylation site. A run of
adjacent deleted positions is one site.

On the benchmark (768 runs) that leaves barcode51 (a single-base variant, 29-32% of reads),
barcode69 (a 10 bp deletion, 29-31%) and barcode30 (a 3 bp deletion, 27-28%) on every run,
each the same on both strands, and no clean clone (all 13% or less). barcode68 carries
barcode69's deletion at 16-20%, so it sits on the line.

Reads with extra bases after a position count too (alt "+"): the pileup counted them, but
nothing read them, so a second version with a short insertion went unseen. On the 768 runs
this adds one site, hac FBC27848 barcode11 base 2,062 (70% of reads), in the sample that
already fails as a second plasmid.

A site where more than ``MOST_READS`` of the reads carry the other base is not a second
version: the consensus is meant to follow the reads, so the sequence is wrong there (barcode34
at 100x kept 27 bases that 89-91% of its reads lack). QC fails those and warns about the rest.

A methylation site exempts only what methylation does to reads: a single-base miscall, or a
1-2 base slip. An insertion or deletion of ``BIG_INDEL`` bases or more at one counts: in the
limits-of-detection mixtures a 50:50 mix of a design and its 10 bp deletion came out as a 9 bp
deletion (neither version) that forms a GATC, and the skipped site let the wrong sequence pass.

A homopolymer exempts only what a run does to reads: it reads too short or too long, often in
most of them (on the 384 hac and 384 sup clones, correct runs of 8-10 C or G lack a base in
50-65% of the reads, and a run of 9 lacks three in 28%), and the base beside it is miscalled
in a share of them. So a deletion near a run counts only at ``BIG_INDEL`` bases or more and
reaching outside the run, an insertion only at ``BIG_INDEL`` bases or more, and a substitution
only where more than ``MOST_READS`` of the reads carry it. Positions in or beside a run of 4 or
more are about a tenth of a plasmid; before, nothing there counted, so a 12 bp insertion in
90% of the reads right after AAAA went unreported. A site that counts only for its large
insertions takes the strand vote on large insertions too.

Whether a deletion is long enough to count there is decided on the whole deleted run, though
the run is reported in pieces where its share crosses ``MOST_READS``: a 4 bp deletion over
GATC at 51/49/51/49% came apart into 1-2 bp pieces that were each excused. A run across the
origin is one run, reported as its pieces at the end and the start of the sequence.

The contexts excuse what reads do there, which on the benchmark is never more than about 70%
of them (68% at most over 715 correct sequences). A change carried by more than
``EXCUSED_MAX`` of the reads is reported wherever it is: most reads disagree, so the sequence
is wrong there.

A second version is in the molecules, so reads of both strands carry it. hac reads miscall
some positions on one strand only: on the 384 hac benchmark clones every false site had 40-60%
of one strand's reads against 0-4% of the other's (in sup reads of the same molecules, 5-20%
against 0-5%), while barcodes 30, 51 and 69 carry theirs at the same share on both. Given the
counts of each strand, a site needs the other version in ``STRAND_MIN_FRACTION`` of the reads
of each strand with ``SPLIT_MIN_DEPTH`` reads or more, as the mixed-clone check does; a strand
with fewer reads doesn't vote. That clears 33 correct hac clones and leaves every wrong one
flagged.

Some read errors pass that line on both strands, though far more on one. On the eight ELP
plasmids (PRJNA1372713) p08 matches its design but warned at two backbone bases: the T after
a GATC site, missing in 33% of reverse reads and 14% of forward ones (23% pooled), and a base
of a GGG run, 35% against 17% (26%). A real second version is a share of the molecules, so
both strands carry it at about the same share. So a possible second version (not a site most
reads disagree with, which is judged as before) also needs the weaker voting strand at
``STRAND_BALANCE`` of the pooled share or more, unless the strands' difference is one chance
gives (two-sided Fisher's exact test, p of ``STRAND_ALPHA`` or more). Both parts are needed:
at 100x (50 reads a strand) chance alone puts a strand under three quarters of a real 22%
share in about one run in ten, and at 2,000x a real version with a few extra errors on one
strand (25% against 33%) differs by more than chance. p08's two are at 0.66 and 0.60 of the
pooled share, p = 0.0007 and 0.0002. In the limits-of-detection mixtures no run's one-base
version comes under both lines (450 runs at 20-50%, 100x-2,000x, sup and hac, piled up against
the design), and the 240 full runs at 20-30%, 100x and 500x catch the same: two lose a false
deletion at the sequence's end besides their real site, one (hac 500x, 20%) only had that.
Under chance alone a real version at 22% is lost about once in 250 at 100x and 500x.
p10 keeps the same GATC-side T (21% of 70 forward reads, 40% of 73 reverse: p = 0.02).

Pure Python, so QC can read the sites without the pileup's dependencies.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import exp, lgamma

SPLIT_MIN_FRACTION = 0.20       # the mixed-clone check's lower bound too (het_minor_lo)
SPLIT_MIN_DEPTH = 20            # fewer reads can't give a share worth reporting
MOST_READS = 0.5                # above this share the reads disagree with the sequence
HOMOPOLYMER_MIN = 4
BIG_INDEL = 3                   # at a methylation site, indels this long or longer still count
EXCUSED_MAX = 0.8               # above this share of the reads, no context excuses a change
STRAND_MIN_FRACTION = 0.10      # of each strand's reads (heterogeneity's min_strand_frac)
STRAND_BALANCE = 0.75           # a second version: the weaker strand's share, of the pooled one
STRAND_ALPHA = 0.01             # ... unless chance explains the strands' difference this often
_METHYLATION_MOTIFS = ("GATC", "CCAGG", "CCTGG")    # Dam; Dcm (CCWGG). All palindromic.


@dataclass
class SplitSite:
    start: int            # 0-based, on the delivered sequence
    end: int              # inclusive
    ref: str              # the delivered base(s)
    alt: str              # the other base, or "-" for a deletion
    fraction: float       # share of the reads carrying it (a deleted block: its lowest)
    # share of the reads NOT carrying the delivered base (another base or a deletion): more
    # than MOST_READS is the sequence being wrong there, even with no one other base at half.
    # None where it wasn't recorded (an insertion, or an older summary): *fraction* stands.
    disagree: float | None = None

    def most_reads_disagree(self) -> bool:
        share = self.disagree if self.disagree is not None else self.fraction
        return share > MOST_READS

    def label(self) -> str:
        pct = f"{self.fraction * 100:.0f}%"
        if self.alt == "+":
            return f"base {self.start + 1:,}: extra bases after it in {pct} of reads"
        if self.alt == "-":
            where = (f"base {self.start + 1:,}" if self.start == self.end
                     else f"bases {self.start + 1:,}-{self.end + 1:,}")
            return f"{where} missing in {pct} of reads"
        if self.disagree is not None and self.disagree > MOST_READS >= self.fraction:
            return (f"base {self.start + 1:,}: {self.ref} in the sequence but only "
                    f"{(1 - self.disagree) * 100:.0f}% of reads carry it ({self.alt} in {pct})")
        return f"base {self.start + 1:,}: {self.alt} in {pct} of reads, {self.ref} in the sequence"


def _run_length(seq: str, i: int) -> int:
    """Length of the run of identical bases through position *i*, round the circle."""
    n, base, length = 1, seq[i], len(seq)
    j = i - 1
    while n < length and seq[j % length] == base:
        n += 1
        j -= 1
    j = i + 1
    while n < length and seq[j % length] == base:
        n += 1
        j += 1
    return n


def _homopolymer_prone(seq: str, i: int) -> bool:
    """In or beside a homopolymer of ``HOMOPOLYMER_MIN`` or more."""
    length = len(seq)
    return any(_run_length(seq, (i + d) % length) >= HOMOPOLYMER_MIN for d in (-1, 0, 1))


def _within_run(seq: str, start: int, end: int) -> bool:
    """Whether bases *start*..*end* all lie in one homopolymer of ``HOMOPOLYMER_MIN`` or more."""
    base = seq[start]
    return (all(seq[k % len(seq)] == base for k in range(start, end + 1))
            and _run_length(seq, start) >= HOMOPOLYMER_MIN)


def _methylation_site(seq: str, i: int) -> bool:
    """Inside a Dam or Dcm methylation site."""
    length = len(seq)
    for motif in _METHYLATION_MOTIFS:
        m = len(motif)
        for s in range(i - m + 1, i + 1):
            if all(seq[(s + k) % length] == motif[k] for k in range(m)):
                return True
    return False


def error_prone(seq: str, i: int) -> bool:
    """True where nanopore reads miscall on their own: in or beside a homopolymer of
    ``HOMOPOLYMER_MIN`` or more, or inside a Dam or Dcm methylation site."""
    return _homopolymer_prone(seq, i) or _methylation_site(seq, i)


def _fisher_two_sided(a: int, n: int, b: int, m: int) -> float:
    """Fisher's exact test, two-sided: is *a* of *n* a different share from *b* of *m*?"""
    def log_p(x: int) -> float:       # the table with x of the first n carrying it
        y = c - x
        return (fixed - lgamma(x + 1) - lgamma(n - x + 1) - lgamma(y + 1)
                - lgamma(m - y + 1))
    c = a + b
    fixed = (lgamma(n + 1) + lgamma(m + 1) + lgamma(c + 1) + lgamma(n + m - c + 1)
             - lgamma(n + m + 1))
    seen = log_p(a) + 1e-9            # (ties within rounding count as as extreme)
    p = sum(exp(q) for q in map(log_p, range(max(0, c - m), min(n, c) + 1)) if q <= seen)
    return min(p, 1.0)


def _strand_counts(strands, i: int, alt: str, ref: str, min_depth: int,
                   any_other: bool = False, big_only: bool = False) -> list[tuple[int, int]]:
    """``(reads carrying *alt*, reads)`` at *i* of each strand with *min_depth* reads there
    ("+" an insertion after it, "-" a deletion). With *any_other*, any call but *ref* counts.
    With *big_only*, only insertions of BIG_INDEL bases or more count (each strand's fourth
    array)."""
    idx = {"A": 0, "C": 1, "G": 2, "T": 3}
    out = []
    for counts, dels, ins, *big in strands:
        depth = sum(counts[i]) + int(dels[i])
        if depth < min_depth:
            continue
        if alt == "+":
            pick = big[0] if (big_only and big) else ins
            n = int(pick[i]) if pick is not None else 0
        elif any_other:
            n = depth - counts[i][idx[ref]]
        else:
            n = int(dels[i]) if alt == "-" else counts[i][idx[alt]]
        out.append((n, depth))
    return out


def _balanced(voting: list[tuple[int, int]]) -> bool:
    """Whether the two strands carry the other version at shares a real minority gives: not
    the weaker strand under STRAND_BALANCE of the pooled share *and* a difference between
    the strands that chance gives less often than STRAND_ALPHA. With one strand voting there
    is nothing to compare."""
    if len(voting) < 2:
        return True
    (a, n), (b, m) = voting
    pooled = (a + b) / (n + m)
    return (min(a / n, b / m) >= STRAND_BALANCE * pooled
            or _fisher_two_sided(a, n, b, m) >= STRAND_ALPHA)


def _on_both_strands(strands, i: int, alt: str, ref: str, min_depth: int,
                     any_other: bool = False, big_only: bool = False,
                     balance: bool = False) -> bool:
    """Whether each strand with *min_depth* reads at *i* carries *alt* ("+" an insertion after
    it, "-" a deletion) in STRAND_MIN_FRACTION of them. With *any_other*, any call but *ref*
    counts: a site where most reads disagree, whose most common other base can differ between
    the strands or reach no line of its own. With
    *big_only*, only insertions of BIG_INDEL bases or more count (each strand's fourth array).
    With *balance* (a possible second version, not most reads disagreeing), the two strands
    must also carry it at a balanced share (:func:`_balanced`)."""
    voting = _strand_counts(strands, i, alt, ref, min_depth, any_other, big_only)
    if any(n / depth < STRAND_MIN_FRACTION for n, depth in voting):
        return False
    return not balance or _balanced(voting)


def split_sites(seq: str, counts, dels, ins=None, big_ins=None, *, strands=None,
                min_fraction: float = SPLIT_MIN_FRACTION,
                min_depth: int = SPLIT_MIN_DEPTH) -> list[SplitSite]:
    """Positions of *seq* where at least *min_fraction* of the reads carry another base or a
    deletion, or extra bases after it, outside error-prone contexts. *counts* holds each
    position's [A, C, G, T] read counts, *dels* its deletions, *ins* the reads with extra
    bases after it (alt "+") and *big_ins* those whose extra bases number BIG_INDEL or more.
    An insertion sits between two bases, so the context of both counts. A methylation site
    exempts substitutions and indels under BIG_INDEL bases only (see the module docstring);
    without *big_ins* an insertion there stays exempt, as before. A homopolymer exempts the
    same small events unless most reads carry them. *strands*, the forward and the reverse
    reads' own ``(counts, dels, ins[, big_ins])``, keeps only sites both strands carry."""
    sites: list[SplitSite] = []
    methylated: list[bool] = []       # per site: does it touch a methylation site
    in_run: list[bool] = []           # ... or a homopolymer
    run_of: list[int] = []            # per deletion: its contiguous deleted run (-1: not one)
    length = len(seq)
    for i, (a, c, g, t) in enumerate(counts):
        if ins is not None and seq[i] in "ACGT":
            depth = a + c + g + t + int(dels[i])
            share = int(ins[i]) / depth if depth else 0.0
            j = (i + 1) % length
            at_meth = _methylation_site(seq, i) or _methylation_site(seq, j)
            at_run = _homopolymer_prone(seq, i) or _homopolymer_prone(seq, j)
            big = (int(big_ins[i]) / depth if (big_ins is not None and depth) else 0.0)
            # at a run or a methylation site only size counts: reads miscount runs, often in
            # most of them
            beyond = share > EXCUSED_MAX                  # more than any context explains
            run_ok = not at_run or big >= min_fraction or beyond
            meth_ok = not at_meth or big >= min_fraction or beyond
            # counted only for its large insertions: they must be on both strands
            big_only = (at_meth or at_run) and big >= min_fraction and not beyond
            if (depth >= min_depth and share >= min_fraction and run_ok and meth_ok
                    and (strands is None or _on_both_strands(strands, i, "+", seq[i], min_depth,
                                                             big_only=big_only,
                                                             balance=share <= MOST_READS))):
                # the share itself is the disagreement, kept to 4 decimals as below
                sites.append(SplitSite(i, i, seq[i], "+", round(share, 3), round(share, 4)))
                methylated.append(False)
                in_run.append(False)
                run_of.append(-1)
        ref = seq[i]
        if ref not in "ACGT":
            continue
        d = int(dels[i])
        depth = a + c + g + t + d
        if depth < min_depth:
            continue
        calls = (("A", a), ("C", c), ("G", g), ("T", t), ("-", d))
        alt, n = max((call for call in calls if call[0] != ref), key=lambda call: call[1])
        fraction = n / depth
        disagree = 1 - dict(calls)[ref] / depth
        if fraction < min_fraction and disagree <= MOST_READS:
            continue
        run = _homopolymer_prone(seq, i)
        if run and alt != "-" and disagree <= MOST_READS:
            continue                  # a miscall beside a run, in a share of the reads
        meth = _methylation_site(seq, i)
        if meth and alt != "-" and disagree <= EXCUSED_MAX:
            continue                  # a single-base miscall at a methylation site
        if strands is not None and not _on_both_strands(
                strands, i, alt, ref, min_depth,
                any_other=fraction < min_fraction or disagree > MOST_READS,
                balance=disagree <= MOST_READS):
            continue                  # one strand only, or mostly: a basecalling artefact
        last = next((s for s in reversed(sites) if s.alt != "+"), None)
        # 4 decimals: at the 2,000-read cap, 1,001 disagreeing is 0.5005, which 3 rounded to
        # 0.5 and so to a possible second version rather than most reads disagreeing
        # a deleted run is one site, but never across the line where most reads disagree:
        # merged with a 30% neighbour, a 90% deletion took the lower share and passed as a
        # possible second version
        if (alt == "-" and last is not None and last.alt == "-" and last.end == i - 1
                and (last.disagree > MOST_READS) == (disagree > MOST_READS)):
            last.end = i
            last.ref += ref
            last.fraction = min(last.fraction, round(fraction, 3))
            last.disagree = min(last.disagree, round(disagree, 4))
            k = next(k for k in range(len(sites) - 1, -1, -1) if sites[k] is last)
            methylated[k] = methylated[k] or meth
            in_run[k] = in_run[k] or run
        else:
            # a piece right after another deleted piece belongs to the same deleted run
            if alt == "-" and last is not None and last.alt == "-" and last.end == i - 1:
                k = next(k for k in range(len(sites) - 1, -1, -1) if sites[k] is last)
                run_of.append(run_of[k])
            else:
                run_of.append(len(sites) if alt == "-" else -1)
            sites.append(SplitSite(i, i, ref, alt, round(fraction, 3), round(disagree, 4)))
            methylated.append(meth)
            in_run.append(run)
    # the sequence is a circle, so a deleted run across its origin is one run too: its pieces
    # at the start count as following those at the end (one length further round). With no
    # recognised origin the frame starts beside an A/T run, so a 4 bp deletion there came
    # apart into 2 bp pieces that were each excused as a run miscount.
    shift = [0] * len(sites)
    deleted = [k for k, st in enumerate(sites) if st.alt == "-"]
    if deleted and sites[deleted[0]].start == 0 and sites[deleted[-1]].end == length - 1:
        head, tail = run_of[deleted[0]], run_of[deleted[-1]]
        for k, r in enumerate(run_of):
            if r == head != tail:             # (one run all the way round already is one)
                run_of[k], shift[k] = tail, length
    # a deletion touching a methylation site or a run counts only at BIG_INDEL bases or more,
    # and one that only shortens a run never does: judged on the whole deleted run, unless
    # more reads carry it than the context explains
    whole: dict[int, list] = {}       # run -> [start, end, touches methylation, touches a run]
    for st, m, h, r, sh in zip(sites, methylated, in_run, run_of, shift):
        if r >= 0:
            w = whole.setdefault(r, [st.start + sh, st.end + sh, False, False])
            w[0], w[1] = min(w[0], st.start + sh), max(w[1], st.end + sh)
            w[2], w[3] = w[2] or m, w[3] or h
    keep = []
    for st, r in zip(sites, run_of):
        if r >= 0:
            start, end, m, h = whole[r]
            if ((m or h) and (end - start + 1 < BIG_INDEL or _within_run(seq, start, end))
                    and not st.disagree > EXCUSED_MAX):
                continue
        keep.append(st)
    return keep


def encode_sites(sites: list[SplitSite]) -> str:
    """One summary-table cell: ``start-end:ref>alt:fraction[:disagree]`` (1-based), joined
    by ';'."""
    return ";".join(f"{s.start + 1}-{s.end + 1}:{s.ref}>{s.alt}:{s.fraction:.3f}"
                    + (f":{s.disagree:.4f}" if s.disagree is not None else "") for s in sites)


def decode_sites(text: str) -> list[SplitSite]:
    """The inverse of :func:`encode_sites`; an unreadable item is skipped."""
    out: list[SplitSite] = []
    for item in (text or "").split(";"):
        try:
            span, change, fraction, *rest = item.strip().split(":")
            first, last = span.split("-")
            ref, alt = change.split(">")
            disagree = float(rest[0]) if rest else None
            out.append(SplitSite(int(first) - 1, int(last) - 1, ref, alt, float(fraction),
                                 disagree))
        except (ValueError, IndexError):
            continue
    return out
