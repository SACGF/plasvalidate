"""Deliver both versions of a mixed clone (1.3.4): build the second version from its reads.

QC flags a sample that holds two versions of one plasmid in four ways, and only the majority
version was delivered: a possible second version (a split site, where 20-50% of the reads carry
another base, lack bases or carry extra ones, on both strands), a site most reads disagree
with, a mixed clone (3 or more minority positions that move together) and a structural variant
in part of the molecules (a large deletion or insertion). The other version is built here, in
``16_second`` beside the second plasmid:

1. the flagged sites are taken from the support pileup, the mixed-clone pass and the structural
   pass, all on the delivered sequence (:func:`sites_from`);
2. the reads, in hash order up to PARTITION_DEPTH x the plasmid, are mapped to the delivered
   sequence (doubled, for the circle) and each read's allele is read at each site it covers; a
   read with the other allele at most of the sites it covers is the other version's. With
   several sites that is what co-segregation means: the same reads carry them;
3. the delivered sequence, with the change those reads carry applied at each site, is the draft
   for the engine's read-anchored consensus (refine) of those reads, run twice, and the result
   is polished by Medaka as the delivered sequence was, with the same model;
4. every read the support pileup took (its depth cap) is mapped to both versions, and the
   second version's share is the reads that match it better, of the reads that match one of
   the two better. A read across neither difference matches both alike and is not counted.

A version identical to the delivered sequence, or one fewer than MIN_READS reads match
better, is not delivered; the summary says why. Labels only: no verdict or QC reason changes,
and a sample with none of the signals gets no files and costs only the look at the sites.

The draft is edited at the sites, not taken as delivered, because refine keeps the draft where
the reads don't agree on one exact string: a 12 bp insertion read with 5% errors is exact in
about half the reads, and a read across a 500 bp deletion or a 1.3 kb insertion aligns in
pieces, which refine's single-alignment gate drops. The edits come from the reads themselves
(their inserted bases, their deletion's ends), and refine then settles every base.
"""

from __future__ import annotations

import logging
import statistics
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

from ..fastq import gzip_open, hash_ordered_reads, iter_records, write_record

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "second_version_summary.tsv"
FASTA_SUFFIX = ".second_version.fasta"          # <barcode>.second_version.fasta
DIFFERENCES_SUFFIX = ".second_version_differences.tsv"
WORK_DIR = "version"                             # 16_second/version: the build's own files
MIN_READS = 10              # reads matching it better than the delivered one: fewer, not delivered
PARTITION_DEPTH = 600.0     # x the plasmid of aligned read bases looked at for the version's reads
PAD = 3                     # bases either side of a small deletion or insertion read with it
REFINE_ROUNDS = 2           # refine again on its own result: an edit's ends settle in the second
POA_SEGMENTS = 60           # inserted stretches handed to abPOA, around the median length
_COMP = str.maketrans("ACGT", "TGCA")


@dataclass
class Site:
    """One place the two versions differ, as a check flagged it on the delivered sequence."""
    kind: str               # SNP | DEL | INS (support pileup, mixed clone) | SV_DEL | SV_INS
    start: int              # 0-based; an insertion: the base it follows
    end: int                # inclusive
    ref: str = ""
    alt: str = ""           # SNP: the other base
    length: int = 0         # bases missing (DEL, SV_DEL) or added (SV_INS; INS: found from reads)
    source: str = ""        # split | disagree | mixed | structural

    def label(self) -> str:
        if self.kind == "SNP":
            return f"base {self.start + 1:,} {self.ref}>{self.alt}"
        if self.kind == "DEL":
            return (f"base {self.start + 1:,} missing" if self.start == self.end
                    else f"bases {self.start + 1:,}-{self.end + 1:,} missing")
        if self.kind == "INS":
            return f"extra bases after base {self.start + 1:,}"
        what = "deletion" if self.kind == "SV_DEL" else "insertion"
        return f"{what} of about {self.length:,} bp near base {self.start + 1:,}"


@dataclass
class VersionResult:
    barcode: str
    status: str = "not_built"   # built | identical | too_few_reads | polish_failed | error
    sites: list = field(default_factory=list)
    reads_used: int = 0         # reads that carry the other version, the consensus's reads
    length: int | None = None
    share: float | None = None  # of the reads that match one version better
    reads_second: int = 0       # reads matching the second version better
    reads_delivered: int = 0    # ... the delivered one
    differences: int | None = None
    model: str = ""             # Medaka's, as the polish summary names it
    note: str = ""              # why it was not delivered, or what failed


def sites_from(seq: str, split=(), *, het=None, het_walk=None, het_params=None,
               reads_path: Path | None = None, structural=None) -> list[Site]:
    """The sites where the delivered *seq* and a second version differ: the support pileup's
    split sites (*split*, ``split_sites.SplitSite``: possible second versions and sites most
    reads disagree with), the mixed-clone check's co-segregating positions (*het*, a mixed
    ``HetResult``: read from *het_walk*, its pass over the reads, or with *het_params* from
    the reads again) and the structural check's events (*structural*). Empty when none of the
    checks flagged anything: then nothing is built."""
    L = len(seq)
    out: list[Site] = []
    for s in split or ():
        source = "disagree" if s.most_reads_disagree() else "split"
        if s.alt == "+":
            out.append(Site("INS", s.start, s.start, ref=s.ref, source=source))
        elif s.alt == "-":
            out.append(Site("DEL", s.start, s.end, ref=s.ref, length=s.end - s.start + 1,
                            source=source))
        else:
            out.append(Site("SNP", s.start, s.start, ref=s.ref, alt=s.alt, source=source))
    if het is not None and het.verdict == "mixed" and het_params is not None and L:
        from .heterogeneity import _pileup, find_variable_positions
        if (het_walk is not None and het_walk.finished and het_walk.consensus == seq
                and het_walk.p == het_params):
            counts, strand_counts = het_walk.counts, het_walk.strand_counts
        elif reads_path is not None:
            pile = _pileup(seq, Path(reads_path), het_params)
            counts, strand_counts = pile[0], pile[6]
        else:
            counts = strand_counts = None
        if counts is not None:
            for pos, alt in find_variable_positions(counts, seq, het_params, strand_counts):
                if not any(x.kind == "SNP" and x.start == pos for x in out):
                    out.append(Site("SNP", pos, pos, ref=seq[pos], alt=alt, source="mixed"))
    if structural is not None and structural.verdict == "structural_variant" and L:
        for e in structural.events:
            if e.kind == "DEL":
                out.append(Site("SV_DEL", e.pos % L, (e.pos + e.length - 1) % L,
                                length=e.length, source="structural"))
            else:
                out.append(Site("SV_INS", e.pos % L, e.pos % L, length=e.length,
                                source="structural"))
    out.sort(key=lambda x: (x.start, x.kind))
    return out


# ---- reading each read's allele at the sites -----------------------------------------------

def _window(site: Site) -> tuple[int, int]:
    """The delivered bases a read must show to be read at a small site (0-based, inclusive;
    may run past either end of the circle). An insertion sits before base start + 1."""
    if site.kind == "SNP":
        return site.start, site.start
    if site.kind == "DEL":
        return site.start - PAD, site.end + PAD
    return site.start + 1 - PAD, site.start + 1 + PAD


def _placed(ws: int, we: int, r_st: int, r_end: int, L: int) -> int | None:
    """The offset (a multiple of L) that puts the window [ws, we] inside the alignment's
    reference span [r_st, r_end) of the doubled sequence with a base to spare either side,
    or None when the read doesn't cover it."""
    for o in (0, L, -L, 2 * L):
        if r_st <= ws + o - 1 and we + o + 1 < r_end:
            return o
    return None


def _read_small(cigar, r_st: int, cap: int, q: str, q_st: int, wins: list) -> None:
    """Walk one alignment (*cigar* from *r_st* on the doubled sequence, *q* the read as it
    aligned, from *q_st*) for at most *cap* reference bases, filling each window of *wins*
    (dicts with ``ws``, ``we``, ``kind``, ``p``, sorted by ``ws``): the read's base at a SNP,
    and the bases deleted and inserted (with the inserted stretches) across the others."""
    r, qi, end_r = r_st, q_st, r_st + cap
    k = 0
    for length, op in cigar:
        if r >= end_r:
            break
        while k < len(wins) and wins[k]["we"] < r:
            k += 1
        if op == 0:                                   # M
            stop = r + length
            j = k
            while j < len(wins) and wins[j]["ws"] < stop:
                w = wins[j]
                if w["kind"] == "SNP" and r <= w["p"] < stop:
                    w["base"] = q[qi + w["p"] - r]
                j += 1
            r, qi = stop, qi + length
        elif op == 1:                                 # I: extra read bases before base r
            j = k
            while j < len(wins) and wins[j]["ws"] <= r:
                w = wins[j]
                if w["kind"] != "SNP" and w["ws"] <= r <= w["we"]:
                    w["ins"] += length
                    w["segs"].append((r, q[qi:qi + length]))
                j += 1
            qi += length
        elif op in (2, 3):                            # D/N: delivered bases the read lacks
            stop = r + length
            j = k
            while j < len(wins) and wins[j]["ws"] < stop:
                w = wins[j]
                if w["kind"] == "SNP":
                    if r <= w["p"] < stop:
                        w["base"] = "-"
                else:
                    over = min(stop, w["we"] + 1) - max(r, w["ws"])
                    if over > 0:
                        w["dels"] += over
                j += 1
            r = stop


def _cs_edits(cs: str, r_st: int, min_len: int, doubled: str) -> list[tuple[int, int, str]]:
    """The large changes inside one alignment, from its cs string, as ``(first delivered base,
    one past the last, the read's bases there)`` on the doubled sequence (*doubled*): gaps a
    few matching bases apart make one change (structural.MERGE_MATCH), as the structural check
    counts them, and only a change that adds or removes *min_len* bases or more is kept."""
    import re

    from .structural import MERGE_MATCH
    out = []
    r = r_st
    run = None                         # [start, end, read bases]
    for kind, body in re.findall(r"([:*+\-~])([0-9]+|[a-z]+)", cs):
        if kind == ":":
            n = int(body)
            if run is not None and n <= MERGE_MATCH:
                run[1] += n
                run[2] += doubled[r:r + n]       # matched: the read has the delivered bases
            elif run is not None:
                out.append(run)
                run = None
            r += n
            continue
        if run is None:
            run = [r, r, ""]
        if kind == "*":
            run[1] += 1
            run[2] += body[1].upper()
            r += 1
        elif kind == "+":
            run[2] += body.upper()
        elif kind == "-":
            run[1] += len(body)
            r += len(body)
    if run is not None:
        out.append(run)
    return [(a, b, s) for a, b, s in out if abs(len(s) - (b - a)) >= min_len]


def _sv_edits(pick, q0: str, qlen: int, L: int, min_len: int,
              doubled: str) -> list[tuple[int, int, str]]:
    """The large changes one read shows, as :func:`_cs_edits` gives them: inside each piece of
    its chain (structural._pick) and between consecutive pieces, where the delivered bases the
    read jumps are replaced by the read's own bases between the pieces."""
    from .reorient import revcomp
    from .structural import _colinear
    best, chain, _, _ = pick
    q = q0 if best.strand == 1 else revcomp(q0)
    out = []
    for i, h in enumerate(chain):
        if getattr(h, "cs", None):
            out += _cs_edits(h.cs, h.r_st, min_len, doubled)
        if i:
            a = chain[i - 1]
            qa, qh = _colinear(a, qlen)[1], _colinear(h, qlen)[0]
            jump = (h.r_st - a.r_en) % L
            step = jump - L if jump > L - min_len else jump
            seg = q[qa:qh] if qh > qa else ""
            if abs(len(seg) - step) >= min_len:
                out.append((a.r_en, a.r_en + max(step, 0), seg))
    return out


def _near(edit, site: Site, L: int, tol: int) -> bool:
    """Whether *edit* is the change *site* flagged: of its kind, about its size and place."""
    a, b, s = edit
    net = len(s) - (b - a)
    if site.kind == "SV_DEL" and net >= 0 or site.kind == "SV_INS" and net <= 0:
        return False
    size = abs(net)
    if abs(size - site.length) > max(0.3 * site.length, 50):
        return False
    d = abs(a % L - site.start)
    return min(d, L - d) <= tol


def partition(seq: str, reads_path: Path, sites: list[Site], *, min_mapq: int = 0,
              min_identity: float = 0.7, min_read_frac: float = 0.5,
              max_depth: float = PARTITION_DEPTH, sv_params=None, threads: int = 1):
    """Read each read's allele at each site and pick the reads of the other version.

    Returns ``(names, calls, evidence)``: the IDs of the reads that carry the other allele at
    most of the sites they cover, the per-site ``[other, delivered]`` read counts, and for each
    site the other version's change as those reads show it (see :func:`_edit_for`). Reads are
    taken in hash order (fastq.hash_ordered_reads) until *max_depth* x the plasmid has aligned,
    so the same reads in any file order give the same version. The gate is the support
    pileup's (*min_mapq*, *min_identity*, *min_read_frac*), which measured the split sites; a
    large event is read with the structural check's own (*sv_params*: its pieces, chained)."""
    import mappy  # lazy - worker env only

    from . import refine
    from ._align import pick_best
    L = len(seq)
    doubled = seq + seq
    aligner = mappy.Aligner(seq=doubled, preset="map-ont")
    if not aligner or L == 0:
        return set(), [[0, 0] for _ in sites], [None] * len(sites)
    small = [i for i, s in enumerate(sites) if s.kind in ("SNP", "DEL", "INS")]
    large = [i for i, s in enumerate(sites) if s.kind in ("SV_DEL", "SV_INS")]
    clip_al = None
    if large and sv_params is not None:
        from .structural import (DEL_FLANK, _covers, _insertion_window, _pick, clip_aligner,
                                 clip_hits)
        clip_al = clip_aligner(seq)
    elif large:
        large = []                       # no structural settings: the event can't be read

    def place(rec, buf):
        q0 = rec.seq.upper()
        return rec.header.split()[0], q0, list(aligner.map(q0, buf=buf, cs=bool(large)))

    per_read = []                        # (name, small values, large calls, large edits)
    covered_bp = 0
    cap = max_depth * L if max_depth and max_depth > 0 else None
    buf = mappy.ThreadBuffer()
    for name, q0, hits in refine._placed(hash_ordered_reads(reads_path, L, max_depth), place,
                                         buf, threads):
        qlen = len(q0) or 1
        vals: dict[int, object] = {}
        picked = pick_best(hits, q0, qlen, min_mapq=min_mapq, min_identity=min_identity,
                           min_read_frac=min_read_frac)
        if picked is not None and small:
            best, q, r, qi = picked
            span = sum(ln for ln, op in best.cigar if op in (0, 2, 3))
            cap_r = min(span, L)
            wins = []
            for i in small:
                ws, we = _window(sites[i])
                o = _placed(ws, we, r, r + cap_r, L)
                if o is None:
                    continue
                p = sites[i].start + o
                wins.append({"i": i, "ws": ws + o, "we": we + o, "kind": sites[i].kind,
                             "p": p, "base": None, "dels": 0, "ins": 0, "segs": []})
            wins.sort(key=lambda w: w["ws"])
            _read_small(best.cigar, r, cap_r, q, qi, wins)
            for w in wins:
                if w["kind"] == "SNP":
                    vals[w["i"]] = w["base"]
                else:
                    vals[w["i"]] = (w["dels"], w["ins"],
                                    [((r0 - 1) % L, s) for r0, s in w["segs"]])
            covered_bp += best.q_en - best.q_st
        lcalls: dict[int, bool] = {}
        ledits: dict[int, tuple] = {}
        if large:
            pk = _pick(hits, qlen, sv_params, L)
            if pk is not None:
                extra = clip_hits(clip_al, q0, pk[1], qlen, buf)
                if extra:
                    pk = _pick(hits + extra, qlen, sv_params, L) or pk
            if pk is not None:
                edits = _sv_edits(pk, q0, qlen, L, sv_params.min_sv_len, doubled)
                s0, s1 = pk[3]
                for i in large:
                    site = sites[i]
                    tol = max(sv_params.cluster_pos_tol, site.length)
                    hit = next((e for e in edits if _near(e, site, L, tol)), None)
                    if hit is not None:
                        lcalls[i] = True
                        ledits[i] = hit
                    elif site.kind == "SV_DEL" and _covers(
                            s0, s1, L, site.start - DEL_FLANK, site.start + site.length
                            + DEL_FLANK):
                        lcalls[i] = False
                    elif site.kind == "SV_INS" and _covers(
                            s0, s1, L, *_insertion_window(site.start, site.length, s1 - s0, L)):
                        lcalls[i] = False
                if picked is None:
                    covered_bp += pk[0].q_en - pk[0].q_st
        per_read.append((name, vals, lcalls, ledits))
        if cap is not None and covered_bp >= cap:
            break

    # the size of each small insertion, from the reads that show one there: the median of
    # the bases added (a read errs by a base or two, a planted insertion is all of them)
    sizes: dict[int, float] = {}
    for i in small:
        if sites[i].kind != "INS":
            continue
        nets = [vals[i][1] - vals[i][0] for _, vals, _, _ in per_read
                if isinstance(vals.get(i), tuple) and vals[i][1] - vals[i][0] >= 1]
        sizes[i] = statistics.median(nets) if nets else 0.0

    def call(i: int, v) -> bool | None:
        site = sites[i]
        if v is None:
            return None
        if site.kind == "SNP":
            return True if v == site.alt else (False if v == site.ref else None)
        dels, ins, _ = v
        if site.kind == "DEL":
            net, size = dels - ins, site.length
        else:
            net, size = ins - dels, sizes.get(i, 0.0)
            if size <= 0:
                return None
        half = size / 2
        return True if net > half else (False if net < half else None)

    names: set[str] = set()
    counts = [[0, 0] for _ in sites]
    evidence: list[list] = [[] for _ in sites]
    for name, vals, lcalls, ledits in per_read:
        calls = {i: call(i, v) for i, v in vals.items()}
        calls.update(lcalls)
        for i, c in calls.items():
            if c is not None:
                counts[i][0 if c else 1] += 1
        other = sum(1 for c in calls.values() if c is True)
        here = sum(1 for c in calls.values() if c is False)
        if other > here:
            names.add(name)
            for i, c in calls.items():
                if c is True:
                    evidence[i].append(ledits.get(i) if i in ledits else vals.get(i))
    return names, counts, [_edit_for(sites[i], evidence[i], seq) for i in range(len(sites))]


def _consensus(segs: list[str]) -> str:
    """One stretch the reads agree on: the most common, or abPOA's consensus when no one
    string is carried by most of them (reads err)."""
    segs = [s for s in segs if s]
    if not segs:
        return ""
    top, n = Counter(segs).most_common(1)[0]
    if n > len(segs) / 2 or len(segs) < 3:
        return top
    segs.sort(key=len)
    mid = len(segs) // 2
    pick = segs[max(0, mid - POA_SEGMENTS // 2):mid + POA_SEGMENTS // 2]
    try:
        from .read_consensus import poa_consensus
        cons = poa_consensus(pick)
    except Exception as exc:                 # abPOA missing or failing: the commonest stands
        log.debug("second version: abPOA not used: %s", exc)
        cons = None
    return cons or top


def _edit_for(site: Site, evidence: list, seq: str):
    """The other version's change at *site*, as ``(first delivered base, one past the last,
    the bases in their place)`` (0-based, on the circle; the end may run past L), from what
    its reads show there; None when no read of it was read there."""
    L = len(seq)
    ev = [e for e in evidence if e is not None]
    if not ev:
        return None
    if site.kind == "SNP":
        return site.start, site.start + 1, site.alt
    if site.kind == "DEL":
        return site.start, site.end + 1, ""
    if site.kind == "INS":
        found = []
        for _, _, segs in ev:
            if segs:
                found.append(max(segs, key=lambda x: len(x[1])))
        if not found:
            return None
        after = Counter(p for p, _ in found).most_common(1)[0][0]
        ins = _consensus([s for p, s in found if p == after])
        return (after + 1, after + 1, ins) if ins else None
    # a large event: where most of its reads put it (in a tandem array the aligner puts one
    # unit more or less at any unit, and each place reads as another turn of the unit), and
    # the bases those reads show there
    near = Counter((a % L) // 10 for a, _, _ in ev)
    top = max(near, key=lambda k: near[k] + near.get(k - 1, 0) + near.get(k + 1, 0))
    ev = [e for e in ev if abs((e[0] % L) // 10 - top) <= 1]
    a = round(statistics.median(e[0] % L for e in ev))
    b = a + round(statistics.median(e[1] - e[0] for e in ev))
    mid = statistics.median(len(s) for _, _, s in ev)
    seqs = [s for _, _, s in ev if s and abs(len(s) - mid) <= max(0.3 * mid, 10)]
    return a, b, (_consensus(seqs) if mid > PAD and seqs else "")


def apply_edits(seq: str, edits: list, reaches: list | None = None) -> str:
    """*seq* with each edit ``(start, end, bases)`` made, in its own frame (an edit across
    its end turns the circle so that edit starts it). An edit within *reaches* (bases, one
    per edit; none by default) of one taken earlier in the list is the same change seen by
    two checks and is left out: the list gives the small sites first, whose places the pileup
    measured base by base, then the large events, which are placed to about 50 bp."""
    L = len(seq)
    taken: list[tuple[int, int, str]] = []
    spans: list[tuple[int, int]] = []
    for e, reach in zip(edits, reaches or [0] * len(edits)):
        if e is None:
            continue
        a, b, s = e
        a %= L
        b = a + (b - e[0])
        lo, hi = a - reach, b + reach
        if any(lo <= tb + o and ta + o <= hi for ta, tb in spans for o in (-L, 0, L)):
            continue
        taken.append((a, b, s))
        spans.append((lo, hi))
    if not taken:
        return seq
    shift = 0
    wrap = [t for t in taken if t[1] > L]
    if wrap:
        shift = wrap[0][0]
        seq = seq[shift:] + seq[:shift]
        taken = [((a - shift) % L, (a - shift) % L + (b - a), s) for a, b, s in taken]
    out, i = [], 0
    for a, b, s in sorted(taken):
        out.append(seq[i:a])
        out.append(s)
        i = min(b, L)
    out.append(seq[i:])
    return "".join(out)


# ---- the share of the reads -----------------------------------------------------------------

def _cost(hits, qlen: int) -> int | None:
    """A read's edits against a sequence: its best hit's mismatches and gaps plus the read
    bases left out of it. None when it doesn't align."""
    best = None
    for h in hits:
        c = (h.blen - h.mlen) + (qlen - (h.q_en - h.q_st))
        if best is None or c < best:
            best = c
    return best


def share(delivered: str, second: str, reads_path: Path, *, max_depth: float,
          threads: int = 1) -> tuple[int, int]:
    """``(reads matching *second* better, reads matching *delivered* better)``: every read in
    hash order, up to *max_depth* x the plasmid (the support pileup's cap), mapped to both
    (doubled). A read with as many edits against each, one that crosses no difference, is
    neither's."""
    import mappy  # lazy - worker env only

    from . import refine
    a_al = mappy.Aligner(seq=delivered + delivered, preset="map-ont")
    b_al = mappy.Aligner(seq=second + second, preset="map-ont")
    L = len(delivered)
    if not a_al or not b_al or not L:
        return 0, 0

    def place(rec, buf):
        q0 = rec.seq.upper()
        hits_a = list(a_al.map(q0, buf=buf))
        return (len(q0), _cost(hits_a, len(q0)), _cost(list(b_al.map(q0, buf=buf)), len(q0)),
                max((h.q_en - h.q_st for h in hits_a), default=0))

    n_b = n_a = 0
    covered = 0
    cap = max_depth * L if max_depth and max_depth > 0 else None
    for qlen, ca, cb, span in refine._placed(hash_ordered_reads(reads_path, L, max_depth),
                                             place, mappy.ThreadBuffer(), threads):
        if ca is not None or cb is not None:
            ca = qlen if ca is None else ca
            cb = qlen if cb is None else cb
            if cb < ca:
                n_b += 1
            elif ca < cb:
                n_a += 1
        covered += span
        if cap is not None and covered >= cap:
            break
    return n_b, n_a


# ---- the differences between the two, as the design comparison lists them -------------------

def differences(delivered: str, second: str, features=None) -> list:
    """Where *second* differs from *delivered*, by the design comparison (variants.compare)
    with the delivered sequence as the reference: each ``Variant``'s ``pos`` and ``ref`` are
    on the delivered sequence, ``alt`` the second version's bases, and the feature and protein
    effect are the delivered sequence's annotation (*features*, as variants.load_features
    gives them) carried onto the second version, read from the delivered protein to the
    second version's."""
    from .. import design_features
    from .variants import compare
    lifted = design_features.lift(features, delivered, second) if features else None
    return compare(second, delivered, features=lifted).variants


_DIFF_COLUMNS = ["pos", "kind", "ref", "alt", "context", "feature", "frame"]


def write_differences(path: Path, variants: list) -> None:
    """One row per difference: its first delivered base (1-based; an insertion, the base it
    follows), the kind, the delivered and second version's bases (without the VCF anchor
    base of an insertion or deletion), the context, feature and effect."""
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(_DIFF_COLUMNS) + "\n")
        for v in sorted(variants, key=lambda x: x.pos):
            if v.kind == "SNP":
                pos, ref, alt = v.pos, v.ref, v.alt
            elif v.kind == "DEL":
                pos, ref, alt = v.pos + 1, v.ref[1:], ""
            else:
                pos, ref, alt = v.pos, "", v.alt[1:]
            fh.write("\t".join(str(x).replace("\t", " ") for x in (
                pos, v.kind, ref, alt, v.context, v.feature, v.frame_consequence or "")) + "\n")


def read_differences(path: Path) -> list[dict]:
    """The rows :func:`write_differences` wrote; [] when there is no file."""
    import csv
    path = Path(path)
    if not path.is_file():
        return []
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---- the step ---------------------------------------------------------------------------------

def _write_reads(reads_path: Path, out_fastq: Path, keep: set) -> None:
    """The reads named in *keep*, in file order and with their qualities, to *out_fastq*."""
    out_fastq.parent.mkdir(parents=True, exist_ok=True)
    with gzip_open(out_fastq, "wt", compresslevel=1) as fh:
        for rec in iter_records(reads_path):
            if rec.header.split()[0] in keep:
                write_record(fh, rec)


def _load(path: Path) -> str:
    from .reorient import _longest_seq
    return ((_longest_seq(path) or "") if Path(path).is_file() else "").upper()


def _same_circle(a: str, b: str) -> bool:
    return len(a) == len(b) and b in a + a


def header(name: str, res: VersionResult) -> str:
    """The FASTA header: the version's share of the reads that tell the two apart."""
    told = res.reads_second + res.reads_delivered
    return (f"{name} second version, {res.share * 100:.0f}% of the reads "
            f"({res.reads_second:,} of the {told:,} that match one version better)")


def run(barcode: str, final_fasta: Path, reads_path: Path, out_dir: Path, config, *,
        sites: list[Site], max_depth: float, sv_params=None, features=None) -> VersionResult:
    """Build *barcode*'s second version in ``out_dir`` from the reads that carry the other
    version at *sites* (see the module docstring) and write its summary; the FASTA
    (``<barcode>.second_version.fasta``) and the differences only when it is delivered.
    *max_depth*: the support pileup's depth cap, the reads the share is counted on;
    *sv_params*: the structural check's settings, to read its events; *features*: the
    delivered sequence's annotation. Never raises: a failure is recorded, not passed on."""
    from . import polish as polish_step
    from . import refine as refine_step

    out_dir = Path(out_dir)
    res = VersionResult(barcode, sites=[s.label() for s in sites])
    work = out_dir / WORK_DIR
    reads_fq = work / "reads" / f"{barcode}.fastq.gz"
    try:
        out_dir.mkdir(parents=True, exist_ok=True)
        seq = _load(Path(final_fasta))
        names, _counts, edits = partition(
            seq, Path(reads_path), sites, min_mapq=config.align_min_mapq,
            min_identity=config.support_min_identity,
            min_read_frac=config.support_min_read_frac, sv_params=sv_params,
            threads=config.threads)
        res.reads_used = len(names)
        if len(names) < MIN_READS:
            res.status = "too_few_reads"
            res.note = (f"only {len(names)} read{'s' if len(names) != 1 else ''} carry the "
                        f"other version at the sites")
            return _done(out_dir, res)
        # the small sites first (placed base by base), then the large events (to ~50 bp)
        order = sorted(range(len(sites)), key=lambda i: sites[i].kind.startswith("SV_"))
        draft = apply_edits(seq, [edits[i] for i in order],
                            [max(50, sites[i].length) if sites[i].kind.startswith("SV_")
                             else PAD for i in order])
        _write_reads(Path(reads_path), reads_fq, names)
        for k in range(REFINE_ROUNDS):
            rdir = work / f"refine{k + 1}"
            rdir.mkdir(parents=True, exist_ok=True)
            (rdir / f"{barcode}.fasta").unlink(missing_ok=True)
            src = work / f"draft{k + 1}.fasta"
            src.write_text(f">{barcode}\n{draft}\n", encoding="utf-8")
            r = refine_step.refine_barcode(
                barcode, src, reads_fq, rdir, low_agree=config.refine_min_agreement,
                min_mapq=config.align_min_mapq, min_identity=config.align_min_identity,
                min_read_frac=config.align_min_read_frac,
                use_all_reads=config.refine_use_all_reads,
                max_coverage=config.refine_max_coverage, selection=config.refine_selection,
                strand_x=config.refine_strand_x, s4=config.refine_s4, threads=config.threads)
            if r.status != "ok" or r.output is None:
                break
            refined = _load(r.output)
            last = rdir / f"{barcode}.fasta"
            if refined == draft:
                break
            draft = refined
        polished = polish_step.polish_barcode(
            barcode, last if r.status == "ok" else src, reads_fq, work / "polish",
            model=config.medaka_model, threads=config.threads, medaka_cmd=config.medaka_cmd,
            max_overlap=config.polish_max_overlap, bacteria=config.polish_bacteria(),
            timeout=config.medaka_timeout, max_depth=config.medaka_max_depth,
            hac_hybrid=config.polish_hac_hybrid and not config.medaka_model_explicit,
            basecaller=("" if config.medaka_model_explicit else config.basecaller_model),
            offline=config.offline)
        res.model = polished.model
        if polished.status != "ok" or polished.output is None:
            res.status = "polish_failed"
            res.note = polished.note or polished.status
            return _done(out_dir, res)
        second = _load(Path(polished.output))
        res.length = len(second)
        if _same_circle(seq, second) or _same_circle(seq, second.translate(_COMP)[::-1]):
            res.status = "identical"
            res.note = "the reads that carry the other version give the delivered sequence"
            return _done(out_dir, res)
        res.reads_second, res.reads_delivered = share(seq, second, Path(reads_path),
                                                      max_depth=max_depth,
                                                      threads=config.threads)
        told = res.reads_second + res.reads_delivered
        res.share = round(res.reads_second / told, 4) if told else 0.0
        if res.reads_second < MIN_READS:
            res.status = "too_few_reads"
            res.note = (f"only {res.reads_second} read{'s' if res.reads_second != 1 else ''} "
                        f"match it better than the delivered sequence")
            return _done(out_dir, res)
        diffs = differences(seq, second, features)
        res.differences = len(diffs)
        write_differences(out_dir / f"{barcode}{DIFFERENCES_SUFFIX}", diffs)
        name = f"{barcode}.second_version"
        (out_dir / f"{barcode}{FASTA_SUFFIX}").write_text(
            f">{header(name, res)}\n" + "".join(second[i:i + 60] + "\n"
                                                 for i in range(0, len(second), 60)),
            encoding="utf-8")
        res.status = "built"
    except Exception as exc:                          # labels only: never fail the barcode
        log.warning("%s: second version not built: %s", barcode, exc)
        res.status, res.note = "error", f"{type(exc).__name__}: {exc}"
    finally:
        reads_fq.unlink(missing_ok=True)
    return _done(out_dir, res)


def _done(out_dir: Path, res: VersionResult) -> VersionResult:
    write_summary(Path(out_dir) / SUMMARY_FILENAME, [res])
    return res


_COLUMNS = ["barcode", "status", "sites", "reads_used", "length", "share", "reads_second",
            "reads_delivered", "differences", "model", "note"]


def write_summary(path: Path, results: list[VersionResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(_COLUMNS) + "\n")
        for r in results:
            fh.write("\t".join(str(v).replace("\t", " ").replace("\n", " ") for v in [
                r.barcode, r.status, "; ".join(r.sites), r.reads_used,
                "" if r.length is None else r.length, "" if r.share is None else r.share,
                r.reads_second, r.reads_delivered,
                "" if r.differences is None else r.differences, r.model, r.note,
            ]) + "\n")


def read_summary(path: Path) -> dict[str, dict[str, str]]:
    """``{barcode: row}`` from a (merged) summary; {} when there is none."""
    path = Path(path)
    if not path.is_file():
        return {}
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        return {}
    head = lines[0].split("\t")
    return {row[0]: dict(zip(head, row)) for row in (ln.split("\t") for ln in lines[1:]) if row}
