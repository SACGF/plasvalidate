"""Where a second plasmid comes from: the other plasmids of the same run.

Every barcode is judged alone, so a sample holding a second plasmid could only be told "a
different molecule". This run-level pass, once every barcode has finished, maps each sample's
unexplained plasmid-length reads (a bounded sample kept by the mixed-clone pass, see
``heterogeneity``) against every delivered plasmid in the run and names the ones they match.

- A read counts for a plasmid when >= ``span`` of the read aligns to it at >= ``identity``
  (the plasmid is doubled, so a read across its origin or a dimer read still aligns whole). A
  read of a larger plasmid that carries a smaller one aligns over only part of itself, so it
  doesn't count for the smaller one (barcode26's ~8.5 kb second plasmid matched two smaller
  plasmids of the run). The read need not cover the whole plasmid: in a fragmented library
  most reads are pieces (barcode66's were 1.6-5 kb pieces of a 6.8 kb plasmid).
- Among the plasmids a read counts for, the one with the most matching bases wins, and those
  within ``tie`` of the best are named together. A read whose best match includes its own
  plasmid is not a source, and neither is a read matching nothing. Overlapping ties are merged
  into one group: barcode66's reads matched four near-identical plasmids (barcodes 39, 64, 67
  and 68, a few bases apart), sometimes two of them equally, sometimes three, and in the same
  local run 12 designs (barcodes 01-16) were too alike for any read to tell apart.
- A source's share is of the sample's plasmid-length reads: matched reads over reads checked,
  scaled by the unexplained share.
- Within a group, a plasmid is ruled out when at least ``MIX_MIN_READS`` reads, and 10% of the
  group's, fit other members but not it: of barcode66's 77 reads, 36 fit all four, but 31 fit
  only barcode64 or barcode67, so it is named "barcode64 or barcode67" (they differ by 179 bp
  that one read crossed).
- A **mix** is a source holding at least ``MIX_MIN_SHARE`` (2%) of the plasmid-length reads, at
  least ``MIX_MIN_READS`` reads, and above the run's bleed level (the median over the run's
  samples of the share matching other plasmids, times 3; with fewer than ``MIN_SAMPLES``
  samples, nothing). Smaller sources are kept in the table as "low", not flagged. On
  plasmid_2025.04 a clean sample carries ~0.04% of other barcodes' reads; published
  demultiplexing error is 0.39-3.87% (PMID 34431763).

The same pass also compares the delivered plasmids with each other: two samples are labelled
SAME when one aligns over its whole length to the other with at most ``SAME_MAX_DIFF_FRAC``
(0.1%, at least ``SAME_MIN_DIFFS``) differences. barcode11 on FBC27848 came out as barcode21's
plasmid, 4 bases apart; its reads then counted as its own, so the source check alone could not
say so. Replicates of one plasmid in several wells are labelled the same way. The words say how
close they are, not that they are the same: two clones a few bases apart are different
plasmids, so only no difference at all is called identical.

A sample's second plasmid, when it was assembled (``steps/second_plasmid``, as
``<bc>_2``), is compared with every delivered plasmid in the same way, and the nearest one that
it aligns over nearly whole is named with the bases they differ by: barcode17's second plasmid
is barcode24's.

A blank well (sample sheet ``type`` negative_control; ``steps/control``) has no plasmid of its
own: its reads of 1 kb or more are matched the same way, it is left out of the bleed level, and
``control_verdict`` judges it: FAIL when one of the run's plasmids makes up at least
``CONTROL_MIN_READS`` of its reads and ``CONTROL_MIN_FRACTION`` of a typical sample's
plasmid-length reads (a blank picks up stray reads in proportion to the run's yield, so a
fixed count alone would mean different things on a large and a small run).

Labels only, except a blank's own verdict: nothing here changes a sample's verdict.
"""

from __future__ import annotations

import json
import math
import statistics
import tempfile
import threading
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

from .fastq import gzip_open

TABLE = "run_crosscheck.tsv"
SAME_TABLE = "run_same_plasmid.tsv"
SECOND_TABLE = "run_second_plasmid.tsv"
SECOND_MIN_SPAN = 0.9        # a second plasmid matches a delivered one aligned over this much
                             # of both
SAME_MAX_DIFF_FRAC = 0.001   # the same plasmid: at most 0.1% of its length different ...
SAME_MIN_DIFFS = 2           # ... and never fewer than this many bases allowed
MIX_MIN_SHARE = 0.02   # a mix holds at least 2% of the plasmid-length reads ...
MIX_MIN_READS = 3      # ... from at least this many reads
BLEED_TIMES = 3.0
MIN_SAMPLES = 5
MIN_READS = 2          # listed in the table at all: a single read is not a source
CONTROL_MIN_READS = 25        # a blank is contaminated from this many reads of one plasmid ...
CONTROL_MIN_FRACTION = 0.05   # ... that are also this share of a typical sample's
                              # plasmid-length reads (the run's median)


@dataclass
class Sample:
    barcode: str
    plasmid: str                  # the delivered sequence ("" if none)
    reads: list[str]              # a bounded sample of its unexplained plasmid-length reads
    unexplained: int = 0          # all of its unexplained plasmid-length reads
    informative: int = 0          # all of its plasmid-length reads
    control: bool = False         # a blank well: no plasmid, reads of 1 kb or more
    ecoli: int = 0                # a blank's reads of 1 kb or more that map to E. coli


@dataclass
class Source:
    barcodes: tuple[str, ...]     # one plasmid, or a group of near-identical ones
    reads: int                    # reads in the checked sample
    share: float                  # of the sample's plasmid-length reads
    level: str                    # "mix" | "low"


@dataclass
class Result:
    barcode: str
    sources: list[Source] = field(default_factory=list)
    reads_checked: int = 0
    other_share: float = 0.0      # all reads matching other plasmids in the run
    bleed_cut: float = 0.0        # the run's bleed level
    control: bool = False         # a blank well: its matches are its verdict, not a mix


def bleed_cut(other_shares: list[float]) -> float:
    """3x the run's median share of reads matching other plasmids (0 with too few samples)."""
    if len(other_shares) < MIN_SAMPLES:
        return 0.0
    return BLEED_TIMES * statistics.median(other_shares)


def level(share: float, reads: int, cut: float) -> str:
    return ("mix" if share >= MIX_MIN_SHARE and reads >= MIX_MIN_READS and share > cut
            else "low")


def _narrow(members: set, ties: list[tuple[tuple, int]]) -> tuple[str, ...]:
    """The members of a group the reads leave standing: one is ruled out when at least
    MIX_MIN_READS reads, and 10% of the group's, fit other members but not it (barcode66: 31
    reads fit barcode64 or barcode67 only, ruling out barcode39 and barcode68)."""
    total = sum(n for _, n in ties)
    keep = [m for m in members
            if sum(n for bcs, n in ties if m not in bcs) < max(MIX_MIN_READS, 0.1 * total)]
    return tuple(sorted(keep or members))


def _groups(tally: dict[tuple, int]) -> dict[tuple, int]:
    """Merge tie sets that share a plasmid into one group, summing their reads, and name the
    group by the members its reads don't rule out."""
    groups: list[tuple[set, list]] = []
    for bcs, n in tally.items():
        merged, ties = set(bcs), [(bcs, n)]
        for g in [g for g in groups if g[0] & merged]:
            groups.remove(g)
            merged |= g[0]
            ties += g[1]
        groups.append((merged, ties))
    out: dict[tuple, int] = {}
    for members, ties in groups:
        key = _narrow(members, ties)
        out[key] = out.get(key, 0) + sum(n for _, n in ties)
    return out


def _index(samples: list[Sample]):
    import mappy  # lazy - worker env only

    targets = [s for s in samples if s.plasmid]
    if not targets:
        return None, {}
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as fh:
        for s in targets:
            fh.write(f">{s.barcode}\n{s.plasmid}{s.plasmid}\n")      # doubled, for the circle
        path = fh.name
    try:
        aligner = mappy.Aligner(path, preset="map-ont", best_n=max(10, len(targets)))
    finally:
        Path(path).unlink(missing_ok=True)
    return (aligner if aligner else None), {s.barcode: len(s.plasmid) for s in targets}


def _each(fn, items: list, threads: int = 1) -> list:
    """``[fn(item, buf)]`` in the order of *items*, on up to *threads* threads, each thread with
    its own ``mappy.ThreadBuffer`` (``mappy.map`` drops the GIL while it aligns, so the threads
    run at once). Each item is mapped on its own against the same index, so the results, and
    the tables made from them, are the same on any number of threads.

    The work is not done sample by sample as the samples finish instead: minimap2 weighs each
    read against the whole index at once (its cut-off for repetitive minimizers, the secondary
    hits it keeps only within 0.8 of the best, and best_n are all taken over every plasmid of
    the run), so the hits against the run's plasmids need not be those against each alone."""
    import mappy  # lazy - worker env only

    if threads <= 1 or len(items) <= 1:
        buf = mappy.ThreadBuffer()
        return [fn(item, buf) for item in items]
    local = threading.local()

    def one(item):
        buf = getattr(local, "buf", None)
        if buf is None:
            buf = local.buf = mappy.ThreadBuffer()
        return fn(item, buf)

    with ThreadPoolExecutor(max_workers=min(threads, len(items))) as pool:
        return list(pool.map(one, items))


def _best(aligner, lengths, read: str, *, span: float, identity: float, tie: float, buf):
    """The plasmids *read* matches best (a tuple, sorted), or () for none."""
    best: dict[str, int] = {}
    for h in aligner.map(read, buf=buf):
        L = lengths.get(h.ctg)
        if L is None:
            continue
        if (h.q_en - h.q_st) < span * len(read) or h.mlen < identity * h.blen:
            continue
        best[h.ctg] = max(best.get(h.ctg, 0), h.mlen)
    if not best:
        return ()
    top = max(best.values())
    return tuple(sorted(bc for bc, m in best.items() if m >= (1.0 - tie) * top))


def match(samples: list[Sample], *, span: float = 0.8, identity: float = 0.8,
          tie: float = 0.01, threads: int = 1) -> dict[str, Result]:
    """``{barcode: Result}`` for every sample, naming the run's plasmids its unexplained reads
    match (see the module docstring). The reads are mapped on *threads* threads (``_each``)."""
    aligner, lengths = _index(samples)
    checked = [s for s in samples if aligner is not None and s.reads and s.informative]
    best = iter(_each(lambda r, buf: _best(aligner, lengths, r, span=span, identity=identity,
                                           tie=tie, buf=buf),
                      [r for s in checked for r in s.reads], threads))
    counts: dict[str, dict[tuple, int]] = {}
    results: dict[str, Result] = {}
    for s in samples:
        res = results[s.barcode] = Result(s.barcode, reads_checked=len(s.reads),
                                          control=s.control)
        tally: dict[tuple, int] = {}
        if aligner is not None and s.reads and s.informative:
            for _ in s.reads:
                hit = next(best)
                if hit and s.barcode not in hit:
                    tally[hit] = tally.get(hit, 0) + 1
        counts[s.barcode] = _groups(tally)
        scale = (s.unexplained / s.informative / len(s.reads)) if (s.reads and s.informative) \
            else 0.0
        res.other_share = round(sum(tally.values()) * scale, 6)

    # a blank's reads are all strays: they would raise the bleed level they are judged by
    cut = bleed_cut([results[s.barcode].other_share for s in samples
                     if s.informative and not s.control])
    for s in samples:
        res = results[s.barcode]
        res.bleed_cut = cut
        scale = (s.unexplained / s.informative / len(s.reads)) if (s.reads and s.informative) \
            else 0.0
        res.sources = sorted(
            (Source(bcs, n, round(n * scale, 6), level(n * scale, n, cut))
             for bcs, n in counts[s.barcode].items() if n >= MIN_READS),
            key=lambda src: (-src.reads, src.barcodes))
    return results


def _name(bc: str, names: dict[str, str]) -> str:
    alias = names.get(bc)
    return f"{bc}'s plasmid ({alias})" if alias and alias != bc else f"{bc}'s plasmid"


def group_name(barcodes: tuple[str, ...], limit: int = 4) -> str:
    """"barcode24", "barcode21 or barcode09", or "barcode39, barcode64, barcode67 or barcode68";
    past *limit*, "barcode01, barcode03, barcode04 and 9 more"."""
    bcs = list(barcodes)
    if len(bcs) == 1:
        return bcs[0]
    if len(bcs) > limit:
        return ", ".join(bcs[:3]) + f" and {len(bcs) - 3} more"
    return ", ".join(bcs[:-1]) + " or " + bcs[-1]


def describe(src: Source, names: dict[str, str]) -> str:
    """One plain sentence: what the reads match. No advice."""
    pct = f"{src.share * 100:.1f}%"
    if len(src.barcodes) == 1:
        what = _name(src.barcodes[0], names)
    elif len(src.barcodes) <= 4:
        what = (f"the plasmid of {group_name(src.barcodes)}, too alike for the reads to "
                "tell apart")
    else:
        what = (f"one of {len(src.barcodes)} plasmids too alike for the reads to tell apart ("
                + group_name(src.barcodes) + ")")
    text = f"{pct} of the plasmid-length reads match {what} in this run"
    if src.level == "low":
        text += f", below the {MIX_MIN_SHARE * 100:.0f}% a mix needs"
    return text


def control_verdict(reads_long: int, sources: list[Source], typical: float | None,
                    names: dict[str, str] | None = None, ecoli: int = 0) -> tuple[str, str]:
    """``(verdict, note)`` for a blank well with *reads_long* reads of 1 kb or more, whose
    checked reads matched *sources* (a share each of its reads of 1 kb or more), in a run
    whose typical sample has *typical* plasmid-length reads (None: no sample to compare).
    *ecoli* of its reads map to E. coli: reads matching none of the run's plasmids are a
    WARN either way (host DNA, or another plasmid), and the note says how many are which."""
    names = names or {}
    bar = max(CONTROL_MIN_READS, CONTROL_MIN_FRACTION * typical) if typical else \
        CONTROL_MIN_READS
    est = sorted(((round(src.share * reads_long), src) for src in sources),
                 key=lambda x: (-x[0], x[1].barcodes))
    matched = sum(n for n, _ in est)

    def of_typical(n: int) -> str:
        return (f", equal to {n / typical * 100:.0f}% of a typical sample's plasmid-length "
                f"reads," if typical else ",")

    if est and est[0][0] >= bar:
        n, src = est[0]
        what = (_name(src.barcodes[0], names) if len(src.barcodes) == 1
                else f"the plasmid of {group_name(src.barcodes)}")
        more = ""
        if len(est) > 1 and est[1][0] >= bar:
            more = f"; {sum(1 for m, _ in est[1:] if m >= bar)} more of the run's plasmids too"
        return "FAIL", (f"negative control: {n:,} reads of 1 kb or more are {what}"
                        f"{of_typical(n)} so the blank is contaminated{more}")
    if matched >= bar:
        return "WARN", (f"negative control: {matched:,} reads of 1 kb or more match "
                        f"{len(est)} of the run's plasmids{of_typical(matched)} none enough "
                        f"on its own to call contamination: more stray reads than a blank "
                        f"should have")
    unmatched = reads_long - matched
    if unmatched >= bar:
        share = of_typical(unmatched).rstrip(",")
        host = min(ecoli, unmatched)
        what = (f" ({host:,} of them E. coli, {unmatched - host:,} not)" if host else "")
        return "WARN", (f"negative control: {unmatched:,} reads of 1 kb or more match none of "
                        f"the run's plasmids{what}{share}: DNA in the blank that is not one of "
                        f"the run's plasmids")
    under = f", under the {math.ceil(bar):,} that would mean contamination" if matched else ""
    return "PASS", (f"negative control: clean ({reads_long:,} reads of 1 kb or more, "
                    f"{matched:,} of them from the run's plasmids{under})")


def same_plasmids(samples: list[Sample], *, threads: int = 1
                  ) -> dict[str, list[tuple[str, int]]]:
    """``{barcode: [(other barcode, differences)]}`` for every sample whose delivered plasmid
    is another sample's (see the module docstring), nearest first. The plasmids are mapped on
    *threads* threads (``_each``)."""
    aligner, lengths = _index(samples)
    if aligner is None:
        return {}

    def nearest(s: Sample, buf) -> dict[str, int]:
        L = len(s.plasmid)
        allow = max(SAME_MIN_DIFFS, int(SAME_MAX_DIFF_FRAC * L))
        best: dict[str, int] = {}
        for h in aligner.map(s.plasmid, buf=buf):
            if h.ctg == s.barcode or abs(lengths.get(h.ctg, 0) - L) > allow:
                continue
            diffs = h.NM + (L - (h.q_en - h.q_st))       # unaligned ends count as different
            if diffs <= allow:
                best[h.ctg] = min(best.get(h.ctg, diffs), diffs)
        return best

    delivered = [s for s in samples if s.plasmid]
    out: dict[str, list[tuple[str, int]]] = {}
    for s, best in zip(delivered, _each(nearest, delivered, threads)):
        if best:
            out[s.barcode] = sorted(best.items(), key=lambda x: (x[1], x[0]))
    return out


def second_matches(samples: list[Sample], seconds: dict[str, str], *, threads: int = 1
                   ) -> dict[str, tuple[str, int]]:
    """``{barcode: (delivered barcode, differences)}``: the run's delivered plasmid nearest
    each assembled second plasmid in *seconds* (``{barcode: sequence}``), when one aligns over
    at least SECOND_MIN_SPAN of both. Differences are the alignment's edits plus any end
    left unaligned on either sequence. Mapped on *threads* threads (``_each``)."""
    aligner, lengths = _index(samples)
    if aligner is None:
        return {}

    def nearest(item: tuple[str, str], buf) -> tuple[int, str] | None:
        bc, seq = item
        n = len(seq)
        best: tuple[int, str] | None = None
        for h in aligner.map(seq, buf=buf):
            L = lengths.get(h.ctg)
            q_span, r_span = h.q_en - h.q_st, h.r_en - h.r_st
            if L is None or h.ctg == bc or q_span < SECOND_MIN_SPAN * n \
                    or r_span < SECOND_MIN_SPAN * L:
                continue
            # NM holds the indels inside the alignment; only what is left unaligned on
            # either side is added (the doubled target can give r_span > L: no addition)
            diffs = h.NM + (n - q_span) + max(0, L - r_span)
            if best is None or (diffs, h.ctg) < best:
                best = (diffs, h.ctg)
        return best

    items = sorted(seconds.items())
    out: dict[str, tuple[str, int]] = {}
    for (bc, _), best in zip(items, _each(nearest, items, threads)):
        if best is not None:
            out[bc] = (best[1], best[0])
    return out


# what two plasmids a few bases apart may mean (the SAME label's words)
SAME_MEANING = "possibly the same plasmid, or a mix-up between wells"


def bases(n: int) -> str:
    return f"{n} base{'s' if n != 1 else ''}"


def identity(diffs: int, length: int | None) -> str | None:
    """"99.91%": the share of a plasmid of *length* bp that *diffs* differences leave alike
    (6 of 6,361 bp is 99.91%), to two decimal places, but never 100.00% while a base differs
    (a near miss shows 99.99%). None when the length isn't known (a label stored before 1.2.2)."""
    if not length or length <= 0:
        return None
    pct = 100.0 if not diffs else min(round(100.0 * (1 - diffs / length), 2), 99.99)
    return f"{pct:.2f}%"


def identity_bp(diffs: int, length: int | None, *, at_least: bool = False) -> str | None:
    """"99.91% identity (6,355/6,361 bp)": the identity with the bases alike over the plasmid's
    length (1.3.5, Ashi: in place of "identical" and "differ by only"); "100% identity" when no
    base differs, "at least" for the most any of a group differ by. None without a length."""
    pct = identity(diffs, length)
    if pct is None:
        return None
    if not diffs:
        pct = "100%"
    alike = max(0, length - diffs)
    pre = "at least " if at_least and diffs else ""
    return f"{pre}{pct} identity ({pre}{alike:,}/{length:,} bp)"


def and_list(items: list[str]) -> str:
    """"a", "a and b", "a, b and c"."""
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def describe_same(pairs: list[tuple[str, int]], names: dict[str, str],
                  length: int | None = None) -> str:
    """How close this sample's plasmid (*length* bp) is to each other sample's in *pairs*:
    "100% identity (5,000/5,000 bp) with the plasmid of barcode02 (pUC)" when no base differs,
    otherwise "99.92% identity (4,996/5,000 bp) with the plasmid of barcode21: possibly the same
    plasmid, or a mix-up between wells". Without the length (a label stored before 1.2.2),
    "identical to" and "differs from ... by only 4 bases", as before 1.3.5."""
    def who(bc):
        alias = names.get(bc)
        return f"{bc} ({alias})" if alias and alias != bc else bc

    def by(n):
        pct = identity(n, length)
        return f"only {bases(n)}" + (f" ({pct} identical)" if pct else "")

    def plasmids_of(items):
        return f"the plasmid{'s' if len(items) > 1 else ''} of {and_list(items)}"
    if length and length > 0:
        alike = [who(bc) for bc, n in pairs if n == 0]
        words = [f"{identity_bp(0, length)} with {plasmids_of(alike)}"] if alike else []
        words += [f"{identity_bp(n, length)} with the plasmid of {who(bc)}" for bc, n in pairs if n]
        return ", and ".join(words) + (f": {SAME_MEANING}" if any(n for _, n in pairs) else "")
    alike = [who(bc) for bc, n in pairs if n == 0]
    near = [f"{who(bc)} by {by(n)}" for bc, n in pairs if n]
    words = [f"identical to {plasmids_of(alike)}"] if alike else []
    if near:
        words.append(f"differs from {plasmids_of(near)}")
    return ", and ".join(words) + (f": {SAME_MEANING}" if near else "")


def same_groups(same: dict[str, list[tuple[str, int]]]) -> list[tuple[tuple[str, ...], int]]:
    """The samples sharing a plasmid, joined into groups, with the most bases any pair in the
    group differs by."""
    groups: list[tuple[set, int]] = []
    for bc, pairs in same.items():
        members, worst = {bc} | {o for o, _ in pairs}, max(n for _, n in pairs)
        for g in [g for g in groups if g[0] & members]:
            groups.remove(g)
            members |= g[0]
            worst = max(worst, g[1])
        groups.append((members, worst))
    return sorted(((tuple(sorted(g)), n) for g, n in groups), key=lambda x: x[0])


# --- files ------------------------------------------------------------------------------
def write_sample(folder: Path, barcode: str, reads: list[str], *, unexplained: int,
                 informative: int, control: bool = False, ecoli: int = 0) -> None:
    """Keep a sample's unexplained reads for the run pass: ``<bc>.unexplained.fasta.gz`` and
    ``<bc>.unexplained.json`` (the counts)."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    with gzip_open(folder / f"{barcode}.unexplained.fasta.gz", "wt", compresslevel=6) as fh:
        for i, r in enumerate(reads):
            fh.write(f">u{i}\n{r}\n")
    (folder / f"{barcode}.unexplained.json").write_text(
        json.dumps({"unexplained": unexplained, "informative": informative,
                    **({"control": True, "ecoli": ecoli} if control else {})}),
        encoding="utf-8")


def load_sample(folder: Path, barcode: str, plasmid: str) -> Sample | None:
    folder = Path(folder)
    meta = folder / f"{barcode}.unexplained.json"
    fa = folder / f"{barcode}.unexplained.fasta.gz"
    if not (meta.is_file() and fa.is_file()):
        return None
    counts = json.loads(meta.read_text(encoding="utf-8"))
    with gzip_open(fa, "rt") as fh:
        reads = [ln.strip() for ln in fh if ln.strip() and not ln.startswith(">")]
    return Sample(barcode, plasmid, reads, unexplained=int(counts.get("unexplained", 0)),
                  informative=int(counts.get("informative", 0)),
                  control=bool(counts.get("control")), ecoli=int(counts.get("ecoli", 0)))


def write_table(path: Path, results: dict[str, Result]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tsource\treads_checked\treads_matched\tshare\tlevel\tbleed_cut\n")
        for bc in sorted(results):
            r = results[bc]
            for s in r.sources or [None]:
                fh.write(f"{bc}\t{','.join(s.barcodes) if s else ''}\t{r.reads_checked}\t"
                         f"{s.reads if s else 0}\t{s.share if s else 0}\t"
                         f"{s.level if s else ''}\t{r.bleed_cut}\n")


def read_table(path: Path) -> dict[str, list[Source]]:
    """``{barcode: [Source]}`` from a run's table ({} when there is none)."""
    path = Path(path)
    if not path.is_file():
        return {}
    out: dict[str, list[Source]] = {}
    lines = path.read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t") if lines else []
    for ln in lines[1:]:
        row = dict(zip(head, ln.split("\t")))
        srcs = out.setdefault(row["barcode"], [])
        if row.get("source"):
            srcs.append(Source(tuple(row["source"].split(",")), int(row["reads_matched"]),
                               float(row["share"]), row["level"]))
    return out


def write_same_table(path: Path, same: dict[str, list[tuple[str, int]]]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tsame_as\tdifferences\n")
        for bc in sorted(same):
            for other, n in same[bc]:
                fh.write(f"{bc}\t{other}\t{n}\n")


def read_same_table(path: Path) -> dict[str, list[tuple[str, int]]]:
    path = Path(path)
    if not path.is_file():
        return {}
    out: dict[str, list[tuple[str, int]]] = {}
    lines = path.read_text(encoding="utf-8").splitlines()
    for ln in lines[1:]:
        bc, other, n = ln.split("\t")
        out.setdefault(bc, []).append((other, int(n)))
    return out


def write_second_table(path: Path, matches: dict[str, tuple[str, int]]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tmatches\tdifferences\n")
        for bc in sorted(matches):
            other, n = matches[bc]
            fh.write(f"{bc}\t{other}\t{n}\n")


def read_second_table(path: Path) -> dict[str, tuple[str, int]]:
    path = Path(path)
    if not path.is_file():
        return {}
    out: dict[str, tuple[str, int]] = {}
    for ln in path.read_text(encoding="utf-8").splitlines()[1:]:
        bc, other, n = ln.split("\t")
        out[bc] = (other, int(n))
    return out


def _second_seqs(root: Path) -> dict[str, str]:
    """``{barcode: sequence}`` of every assembled second plasmid under the run's subtrees."""
    from .steps.second_plasmid import SUFFIX
    from .steps.reorient import _longest_seq

    out = {}
    for sub in sorted(p for p in root.iterdir() if p.is_dir()) if root.is_dir() else []:
        fa = sub / "16_second" / f"{sub.name}{SUFFIX}.fasta"
        if fa.is_file():
            seq = _longest_seq(fa) or ""
            if seq:
                out[sub.name] = seq.upper()
    return out


def _final_seq(run_dir: Path, barcode: str) -> str:
    from .reference_support import _final_seq as final
    return final(run_dir, barcode)


def run(run_dir: Path, threads: int = 1) -> dict[str, Result]:
    """The run-level pass for a command-line run: every barcode subtree's kept reads against
    every delivered plasmid; writes ``<run>/run_crosscheck.tsv``. A run with no kept reads
    (the mixed-clone check was off) writes nothing. It runs once every barcode is done, so it
    may use the *threads* the whole run had: the tables are the same on any number."""
    run_dir = Path(run_dir)
    (run_dir / TABLE).unlink(missing_ok=True)       # never leave an earlier run's labels
    (run_dir / SAME_TABLE).unlink(missing_ok=True)
    (run_dir / SECOND_TABLE).unlink(missing_ok=True)
    root = run_dir / "barcodes"
    samples = []
    for sub in sorted(p for p in root.iterdir() if p.is_dir()) if root.is_dir() else []:
        s = load_sample(sub / "14_heterogeneity", sub.name, _final_seq(run_dir, sub.name))
        if s is not None:
            samples.append(s)
    if not samples:
        return {}
    results = match(samples, threads=threads)
    write_table(run_dir / TABLE, results)
    write_same_table(run_dir / SAME_TABLE, same_plasmids(samples, threads=threads))
    seconds = _second_seqs(root)
    if seconds:
        write_second_table(run_dir / SECOND_TABLE,
                           second_matches(samples, seconds, threads=threads))
    return results
