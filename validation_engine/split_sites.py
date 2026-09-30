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

A second version is in the molecules, so reads of both strands carry it. hac reads miscall
some positions on one strand only: on the 384 hac benchmark clones every false site had 40-60%
of one strand's reads against 0-4% of the other's (in sup reads of the same molecules, 5-20%
against 0-5%), while barcodes 30, 51 and 69 carry theirs at the same share on both. Given the
counts of each strand, a site needs the other version in ``STRAND_MIN_FRACTION`` of the reads
of each strand with ``SPLIT_MIN_DEPTH`` reads or more, as the mixed-clone check does; a strand
with fewer reads doesn't vote. That clears 33 correct hac clones and leaves every wrong one
flagged.

Pure Python, so QC can read the sites without the pileup's dependencies.
"""

from __future__ import annotations

from dataclasses import dataclass

SPLIT_MIN_FRACTION = 0.20       # the mixed-clone check's lower bound too (het_minor_lo)
SPLIT_MIN_DEPTH = 20            # fewer reads can't give a share worth reporting
MOST_READS = 0.5                # above this share the reads disagree with the sequence
HOMOPOLYMER_MIN = 4
BIG_INDEL = 3                   # at a methylation site, indels this long or longer still count
STRAND_MIN_FRACTION = 0.10      # of each strand's reads (heterogeneity's min_strand_frac)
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


def _on_both_strands(strands, i: int, alt: str, ref: str, min_depth: int,
                     any_other: bool = False) -> bool:
    """Whether each strand with *min_depth* reads at *i* carries *alt* ("+" an insertion after
    it, "-" a deletion) in STRAND_MIN_FRACTION of them. With *any_other*, any call but *ref*
    counts: a site where most reads disagree without one other base reaching the line."""
    idx = {"A": 0, "C": 1, "G": 2, "T": 3}
    for counts, dels, ins in strands:
        depth = sum(counts[i]) + int(dels[i])
        if depth < min_depth:
            continue
        if alt == "+":
            n = int(ins[i]) if ins is not None else 0
        elif any_other:
            n = depth - counts[i][idx[ref]]
        else:
            n = int(dels[i]) if alt == "-" else counts[i][idx[alt]]
        if n / depth < STRAND_MIN_FRACTION:
            return False
    return True


def split_sites(seq: str, counts, dels, ins=None, big_ins=None, *, strands=None,
                min_fraction: float = SPLIT_MIN_FRACTION,
                min_depth: int = SPLIT_MIN_DEPTH) -> list[SplitSite]:
    """Positions of *seq* where at least *min_fraction* of the reads carry another base or a
    deletion, or extra bases after it, outside error-prone contexts. *counts* holds each
    position's [A, C, G, T] read counts, *dels* its deletions, *ins* the reads with extra
    bases after it (alt "+") and *big_ins* those whose extra bases number BIG_INDEL or more.
    An insertion sits between two bases, so the context of both counts. A methylation site
    exempts substitutions and indels under BIG_INDEL bases only (see the module docstring);
    without *big_ins* an insertion there stays exempt, as before. *strands*, the forward and
    the reverse reads' own ``(counts, dels, ins)``, keeps only sites both strands carry."""
    sites: list[SplitSite] = []
    methylated: list[bool] = []       # per site: does it touch a methylation site
    length = len(seq)
    for i, (a, c, g, t) in enumerate(counts):
        if ins is not None and seq[i] in "ACGT":
            depth = a + c + g + t + int(dels[i])
            share = int(ins[i]) / depth if depth else 0.0
            j = (i + 1) % length
            at_meth = _methylation_site(seq, i) or _methylation_site(seq, j)
            big = (int(big_ins[i]) / depth if (big_ins is not None and depth) else 0.0)
            if (depth >= min_depth and share >= min_fraction
                    and not _homopolymer_prone(seq, i) and not _homopolymer_prone(seq, j)
                    and (not at_meth or big >= min_fraction)
                    and (strands is None or _on_both_strands(strands, i, "+", seq[i], min_depth))):
                # the share itself is the disagreement, kept to 4 decimals as below
                sites.append(SplitSite(i, i, seq[i], "+", round(share, 3), round(share, 4)))
                methylated.append(False)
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
        if (fraction < min_fraction and disagree <= MOST_READS) or _homopolymer_prone(seq, i):
            continue
        meth = _methylation_site(seq, i)
        if meth and alt != "-":
            continue                  # a single-base miscall at a methylation site
        if strands is not None and not _on_both_strands(
                strands, i, alt, ref, min_depth, any_other=fraction < min_fraction):
            continue                  # one strand only: a basecalling artefact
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
        else:
            sites.append(SplitSite(i, i, ref, alt, round(fraction, 3), round(disagree, 4)))
            methylated.append(meth)
    # a deletion touching a methylation site counts only at BIG_INDEL bases or more
    return [s for s, m in zip(sites, methylated)
            if not (m and s.alt == "-" and s.end - s.start + 1 < BIG_INDEL)]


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
