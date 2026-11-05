"""Structural-variant verdict (Feature 10).

Per-base SNP calling (variants.py) misses the big, dangerous events: a recombination that
deletes a chunk, a large insertion, a subpopulation carrying a structural rearrangement the
consensus averaged away. Those show up not as single-base disagreements but as **large CIGAR
indels** shared across many reads aligned to the recovered plasmid.

So, like heterogeneity, we reuse the read alignment and ask a coordinated-signal question:
do many reads carry the SAME large deletion/insertion at the SAME place? A read with a big
``D`` op is missing a span the consensus has (a deletion in that molecule); a big ``I`` op is
an extra span (an insertion). We cluster those signatures by (kind, position, length) and
call a structural variant only when a cluster is supported by >= ``min_support`` reads AND
>= ``min_fraction`` of the reads — an isolated mis-mapping or chimera can't clear that bar.
Reported with an approximate breakpoint + the supporting fraction (a subpopulation SV, e.g.
a 20% recombinant). ``classify_structural`` is pure (no mappy) and unit-tested.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path

from ..fastq import find_barcode_files, hash_ordered_reads, iter_records

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "structural_summary.tsv"


FULL_SPAN_FRACTION = 0.98   # of the sequence, aligned in one piece: a read across all of it


@dataclass(frozen=True)
class StructuralParams:
    min_sv_len: int = 50            # only cluster indels at least this long (ignore SNP noise)
    min_fraction: float = 0.15      # a called SV must be carried by this share of reads
    min_support: int = 3            # ...and by at least this many reads (guards against 1 chimera)
    min_depth: int = 5              # need at least this many aligned reads to judge at all
    cluster_pos_tol: int = 50       # breakpoints within this many bp cluster together
    cluster_len_tol: float = 0.20   # lengths within this relative tolerance cluster together
    max_coverage: float = 200.0     # cap the alignment pass (0 = no cap)
    # Circularity of the delivered sequence: reads crossing its origin vs the mean depth.
    seam_min_reads: int = 5         # need this many origin-crossing reads to say "circular"
    seam_min_ratio: float = 0.5     # ... and at least this share of the mean depth
    seam_judge_depth: float = 10.0  # below this mean depth, don't say "not circular"
    # read-alignment gate (shared spirit with refine/support/heterogeneity)
    min_mapq: int = 0
    min_identity: float = 0.80      # looser than the consensus gate: an SV read maps worse
    min_read_frac: float = 0.40


@dataclass
class StructuralEvent:
    kind: str        # "DEL" | "INS"
    pos: int         # approximate breakpoint (0-based, on the recovered sequence)
    length: int      # approximate event size (bp)
    fraction: float  # share of the reads spanning it that carry it (0..1)
    support: int     # number of reads supporting it
    confident: bool = False   # clear enough to fail on (see CONFIDENT_FRACTION)

    def label(self) -> str:
        return (f"{self.kind.lower()} ~{self.length} bp near {self.pos} bp "
                f"(~{self.fraction * 100:.0f}% of the reads that span it)")


@dataclass
class StructuralResult:
    barcode: str
    verdict: str = "clean"           # clean | structural_variant | undetermined
    n_events: int = 0
    events: list[StructuralEvent] = field(default_factory=list)
    status: str = "ok"               # ok | low_depth | no_seq | no_reads
    seam_reads: int = 0              # reads aligned across where the assembly's ends meet
    mean_depth: float = 0.0          # aligned reads' coverage of the circle (their spans / L)
    circular: str = ""               # "yes" | "no" | "" (not enough reads to judge)
    seam_at: int | None = None       # 1-based position on the delivered sequence of that join
    full_span_reads: int = 0         # reads aligned end to end over a whole turn, no large indel

    @property
    def top(self) -> StructuralEvent | None:
        return self.events[0] if self.events else None

    @property
    def label(self) -> str:
        t = self.top
        return t.label() if t else "no structural variants"


SPAN_FLANK = 100     # a read counts towards an event's share when it spans it and this far beyond
# ... and for a deletion's ends, this far: a read of the deleted molecule shows the join only
# with enough of the plasmid either side to align there (each piece JUNCTION_MIN_PIECE bases and
# more), so full-molecule reads reaching only 100 bp past an end counted against the deletion
# and its share read low: a 500 bp deletion in 25% of the molecules was caught in 75 of 90
# limits-of-detection runs. At 300 bp simulated shares match the truth (25% reads 0.25, 30%
# 0.30-0.31); 400-500 bp read high. Insertions keep SPAN_FLANK (300 there read a 3 kb
# insertion in 30% at 37%).
DEL_FLANK = 300

# An event the data make clear FAILs, the rest WARN: this share of the spanning reads, this
# many reads, and each strand carrying this share of them (a molecule is read from both strands;
# a basecalling or alignment artefact often isn't). Signatures without a strand can't be.
CONFIDENT_FRACTION = 0.20
CONFIDENT_READS = 10
CONFIDENT_STRAND_SHARE = 0.20


def _confident(frac: float, strands: list) -> bool:
    if frac < CONFIDENT_FRACTION or len(strands) < CONFIDENT_READS:
        return False
    return all(strands.count(x) >= CONFIDENT_STRAND_SHARE * len(strands) for x in "+-")


def _covers(s: int, e: int, L: int, a: int, b: int) -> bool:
    """Whether the read span ``(s, e)`` (s in [0, L), e as far round as the read runs, so
    beyond 2L for a read more than once round) covers [a, b] on the circle. A read once round
    covers every stretch but the ones across its own ends; a read twice round, all of them."""
    a0 = a % L
    b0 = a0 + (b - a)
    return (s <= a0 and b0 <= e) or (s <= a0 + L and b0 + L <= e)


def _spanning(spans, L: int, a: int, b: int) -> int:
    """How many read spans cover [a, b] on the circle (see _covers)."""
    return sum(1 for s, e in spans if _covers(s, e, L, a, b))


def _insertion_window(pos: int, ins: int, span: int, L: int) -> tuple[int, int]:
    """The stretch around an insertion of *ins* bp at *pos* that a read of the full molecule,
    covering *span* bases of the circle, must span to count against it: as long as a read of the
    inserted molecule must run to show it (the insertion and SPAN_FLANK either side), so partial
    reads of each molecule count equally often. A read of the whole circle starts anywhere on
    its molecule, which for the inserted one is longer: the stretch is scaled by L / (L + ins),
    so the share of whole reads that miss it (they start inside it) is the same for both."""
    w = ins + 2 * SPAN_FLANK
    if span >= FULL_SPAN_FRACTION * L:
        w = w * L / (L + ins)
    return round(pos - w / 2), round(pos + w / 2)


def classify_structural(signatures, n_reads: int, p: StructuralParams, *,
                        spans=None, L: int | None = None) -> StructuralResult:
    """Pure structural verdict from per-read SV signatures.

    ``signatures``: list of ``(kind, pos, length[, strand[, read]])`` large-indel events, one
    per (read, event); *strand* ("+" or "-") lets an event be confident (CONFIDENT_FRACTION),
    *read* is the read's index in *spans*.
    Clusters them by kind + nearby position + similar length, then calls any cluster with
    enough support. With *spans* (each read's covered stretch) and *L*, a cluster's share is
    of the reads that span it and SPAN_FLANK either side (for a deletion, either of its ends);
    without them, of all *n_reads*.
    Partial reads that never reach the site diluted a 500 bp deletion in 30% of molecules to
    12% (F3). No mappy: unit-testable directly."""
    res = StructuralResult("")
    if n_reads < p.min_depth:
        # Too few reads to judge: report 'undetermined', not a clean bill of health that
        # falsely implies "no structural variant found". (n_reads == 0 is left to the
        # caller's no_reads path.)
        if n_reads > 0:
            res.verdict = "undetermined"
            res.status = "low_depth"
        return res

    clusters: list[dict] = []
    for kind, pos, length, *rest in signatures:
        strand = rest[0] if rest else None
        read = rest[1] if len(rest) > 1 else None
        if length < p.min_sv_len:
            continue
        placed = False
        for cl in clusters:
            if (cl["kind"] == kind
                    and abs(cl["pos"] - pos) <= p.cluster_pos_tol
                    and abs(cl["len"] - length) <= max(p.cluster_len_tol * cl["len"], p.min_sv_len)):
                cl["members"].append((pos, length))
                cl["strands"].append(strand)
                cl["reads"].add(read)
                placed = True
                break
        if not placed:
            clusters.append({"kind": kind, "pos": pos, "len": length,
                             "members": [(pos, length)], "strands": [strand],
                             "reads": {read}})

    events: list[StructuralEvent] = []
    for cl in clusters:
        count = len(cl["members"])
        if spans is not None and L:
            pos = cl["pos"]
            if cl["kind"] == "DEL":
                # A read tells a deletion's molecules from the full ones where it spans either
                # end: a full molecule's read runs on across it, a deleted one's shows the join.
                # Counting only the reads across the whole stretch left few full-molecule reads
                # for a kb-scale deletion (a 3.2 kb one in 10% of molecules read as 26%). The
                # two ends' counts are averaged: a deleted read spans both, as it jumps from
                # one to the other, but a partial full-molecule read often only one, and
                # counting it whole put a 3.2 kb deletion in 30% at 22-24% with half the
                # reads partial.
                end = pos + cl["len"]
                n_span = (_spanning(spans, L, pos - DEL_FLANK, pos + DEL_FLANK)
                          + _spanning(spans, L, end - DEL_FLANK, end + DEL_FLANK)) / 2
            else:
                # A read shows an insertion only when it runs across all of it and on into the
                # plasmid either side, so the reads of the full molecule count where they span
                # as much (see _insertion_window), with the reads carrying it once each. Over
                # the reads across its point alone, a 3 kb insertion in 30% of the molecules
                # read as 12-19%.
                n_span = count + sum(
                    1 for i, (s, e) in enumerate(spans) if i not in cl["reads"]
                    and _covers(s, e, L, *_insertion_window(pos, cl["len"], e - s, L)))
            denom = max(count, n_span)
        else:
            denom = n_reads
        frac = count / denom if denom else 0.0
        if count >= p.min_support and frac >= p.min_fraction:
            mpos = round(sum(m[0] for m in cl["members"]) / count)
            mlen = round(sum(m[1] for m in cl["members"]) / count)
            events.append(StructuralEvent(cl["kind"], mpos, mlen, round(frac, 3), count,
                                          _confident(frac, cl["strands"])))

    # A confident event first, then by share: QC FAILs on any confident event and names the
    # top one, so a one-strand artefact at a higher share no longer hides it (a WARN).
    events.sort(key=lambda e: (e.confident, e.fraction), reverse=True)
    res.events = events
    res.n_events = len(events)
    if events:
        res.verdict = "structural_variant"
    return res


def _load_single_fasta(path: Path) -> str:
    seq = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq).upper()


# In noisy reads the aligner breaks a large indel into several gaps a few matching bases apart.
# Gaps separated by at most MERGE_MATCH matched bases are one event, sized by how much shorter
# (or longer) the read is than the reference across them, provided one piece is at least
# MIN_PIECE bases (so a noisy stretch of 1-2 bp slips isn't added up into an event).
MERGE_MATCH = 20
MIN_PIECE = 20


def _read_signatures(cigar, r_start: int, L: int, min_sv_len: int, span_cap: int | None = None):
    """Extract large-indel signatures ``(kind, pos, length)`` from one read's CIGAR walk
    against the (doubled) recovered sequence. Positions are taken modulo *L* so a variant at
    the circular seam is not split. Gaps a few matching bases apart are one event (see
    MERGE_MATCH): a 500 bp deletion in 30% of molecules came out as a dozen pieces and was
    missed.

    ``span_cap`` bounds the reference bases consumed to one pass over the circle: a
    tandem-dimer read spans ~2L and would otherwise contribute each event TWICE (once per
    copy), inflating the SV support fraction. ``None`` = no cap (single-read unit tests)."""
    sigs = []
    r = r_start
    run = None          # [start, reference consumed, read consumed, largest piece]; a short
                        # match inside a run adds to both sides equally, so it isn't counted.
                        # It starts at its first piece of MIN_PIECE: 1-2 bp slips before it
                        # spread one deletion's breakpoints over 75 bp, and its reads over
                        # several clusters.

    def close():
        if run is not None and run[3] >= MIN_PIECE:
            net = run[1] - run[2]
            if net >= min_sv_len:
                sigs.append(("DEL", run[0] % L, net))
            elif -net >= min_sv_len:
                sigs.append(("INS", run[0] % L, -net))

    for length, op in cigar:
        if span_cap is not None and (r - r_start) >= span_cap:
            break              # one pass over the circle; drop the dimer's redundant copy
        if op == 0:            # M
            if run is None or length > MERGE_MATCH:
                close()
                run = None
            r += length
        elif op in (1, 2, 3):  # I (read has extra bases) / D, N (read is missing bases)
            if run is None:
                run = [None, 0, 0, 0]
            if run[0] is None and length >= MIN_PIECE:
                run[0] = r
            run[3] = max(run[3], length)
            if op == 1:
                run[2] += length
            else:
                run[1] += length
                r += length
    close()
    return sigs


# A read of a molecule lacking a stretch of the delivered sequence aligns across it in one
# piece, with one large deletion, or in pieces either side of it (mappy joins gaps up to a few
# kb in noisy reads and splits larger ones). Both were lost: the one-piece read's deletion
# counted against its identity, so the identity gate dropped the read, and only a read's
# longest piece was looked at. Identity is now of the aligned bases, without gaps of
# min_sv_len or more, and pieces on the same strand are chained: the reference stretch jumped
# between two consecutive pieces is a deletion signature. A piece needs JUNCTION_MIN_PIECE
# read bases, and overlaps another in the read by less than JUNCTION_MAX_OVERLAP (the doubled
# reference gives each piece a copy that overlaps it entirely).
JUNCTION_MIN_PIECE = 100
JUNCTION_MAX_OVERLAP = 50


def _identity(hit, min_sv_len: int) -> float:
    """Matching bases over aligned bases, leaving out gaps of *min_sv_len* or more."""
    big = sum(ln for ln, op in hit.cigar if op in (1, 2, 3) and ln >= min_sv_len)
    denom = hit.blen - big
    return hit.mlen / denom if denom > 0 else 0.0


def _colinear(hit, qlen: int) -> tuple[int, int]:
    """The hit's stretch of the read, in the orientation that aligned (a reverse hit's read
    is reverse complemented), so consecutive pieces run along the reference."""
    return (hit.q_st, hit.q_en) if hit.strand == 1 else (qlen - hit.q_en, qlen - hit.q_st)


def _pick(hits, qlen: int, p: "StructuralParams", L: int):
    """The read's best piece and the chain of same-strand pieces around it, or None when the
    read doesn't pass the gate: mapping quality, identity without large gaps, and the chain
    covering ``min_read_frac`` of the read. Returns ``(best, chain, signatures, span)``:
    *chain* in reference order, *signatures* the deletions jumped and insertions of read bases
    between pieces and each piece's own large gaps (from its cs string where there is one),
    *span* the stretch of the circle the whole chain covers."""
    ok = [h for h in hits
          if h.mapq >= p.min_mapq and _identity(h, p.min_sv_len) >= p.min_identity]
    if not ok:
        return None
    best = max(ok, key=lambda h: h.q_en - h.q_st)
    chain = [best]
    for h in sorted(ok, key=lambda h: h.q_en - h.q_st, reverse=True):
        if h is best or h.strand != best.strand or h.q_en - h.q_st < JUNCTION_MIN_PIECE:
            continue
        if all(min(h.q_en, c.q_en) - max(h.q_st, c.q_st) < JUNCTION_MAX_OVERLAP for c in chain):
            chain.append(h)
    if sum(h.q_en - h.q_st for h in chain) / qlen < p.min_read_frac:
        return None
    chain.sort(key=lambda h: _colinear(h, qlen)[0])
    # The whole chain gets one pass over the circle, walked in reference order: each piece of a
    # tandem-dimer read had its own, so an event in both pieces counted twice (a 500 bp
    # deletion in 15% of molecules read as 22%). Pieces past it aren't walked.
    sigs = []
    budget = L
    covered = 0
    for i, h in enumerate(chain):
        if i:
            a = chain[i - 1]
            jump = (h.r_st - a.r_en) % L
            gap = max(0, _colinear(h, qlen)[0] - _colinear(a, qlen)[1])
            step = jump - L if jump > L - p.min_sv_len else jump   # a step back is negative
            if budget > 0 and p.min_sv_len <= jump <= L - p.min_sv_len:
                if jump - gap >= p.min_sv_len:
                    sigs.append(("DEL", a.r_en % L, jump - gap))
            elif budget > 0 and gap - step >= p.min_sv_len:
                # read bases of its own between pieces that meet: an insertion (an IS element
                # or transposon the aligner splits the read around)
                sigs.append(("INS", a.r_en % L, gap - step))
            covered += step
            budget -= step
        ref = sum(ln for ln, op in h.cigar if op in (0, 2, 3))
        ops = cs_ops(h.cs) if getattr(h, "cs", None) else h.cigar
        sigs += _read_signatures(ops, h.r_st, L, p.min_sv_len, budget)   # none past it
        covered += ref
        budget -= ref
    start = chain[0].r_st % L
    return best, chain, _distinct(sigs, p, L), (start, start + covered)


# A read's unaligned end of CLIP_MIN bases or more is mapped again on its own, with a more
# sensitive aligner: on a plasmid under 4 kb, a read of a molecule lacking 0.6-1.3 kb aligns
# its longer side and leaves the other, 300-800 bp, unaligned and unsplit, so the deletion had
# no signature (an 800 bp deletion in 30% of a 3 kb plasmid was found in 0 of 3 runs; 1.2 #34).
CLIP_MIN = 150


@dataclass
class _ClipHit:
    """A hit of a read's clipped end, placed back on the whole read (mappy's own hits can't
    be moved)."""
    q_st: int
    q_en: int
    r_st: int
    r_en: int
    strand: int
    mapq: int
    mlen: int
    blen: int
    cigar: list
    cs: str


def _thread_buffer():
    """A ``mappy.ThreadBuffer``: mapping without one makes and frees a buffer for every read."""
    import mappy
    return mappy.ThreadBuffer()


def clip_aligner(seq: str):
    """The sensitive aligner for clipped ends, on the doubled sequence (or None)."""
    import mappy
    a = mappy.Aligner(seq=seq + seq, preset="map-ont", k=11, w=4, min_cnt=2,
                      min_chain_score=25)
    return a if a else None


def clip_hits(clip_al, q0: str, chain, qlen: int, buf=None) -> list:
    """Hits of the read's unaligned ends (CLIP_MIN bases or more, outside every piece of
    *chain*), on the same strand as the chain, as _ClipHit on the whole read's coordinates.
    *buf*: a ``mappy.ThreadBuffer`` to map with (one made and freed per call without)."""
    if clip_al is None or not chain:
        return []
    lo = min(h.q_st for h in chain)
    hi = max(h.q_en for h in chain)
    strand = chain[0].strand
    out = []
    for a, b in ((0, lo), (hi, qlen)):
        if b - a < CLIP_MIN:
            continue
        for h in clip_al.map(q0[a:b], buf=buf, cs=True):
            if h.strand != strand or h.q_en - h.q_st < JUNCTION_MIN_PIECE:
                continue
            out.append(_ClipHit(h.q_st + a, h.q_en + a, h.r_st, h.r_en, h.strand, h.mapq,
                                h.mlen, h.blen, list(h.cigar), h.cs))
    return out


def _distinct(sigs, p: "StructuralParams", L: int):
    """A read's signatures less its repeats of one event (as classify_structural clusters
    them): one read is one vote."""
    out = []
    for s in sigs:
        if not any(o[0] == s[0]
                   and min(abs(o[1] - s[1]), L - abs(o[1] - s[1])) <= p.cluster_pos_tol
                   and abs(o[2] - s[2]) <= max(p.cluster_len_tol * o[2], p.min_sv_len)
                   for o in out):
            out.append(s)
    return out


def cs_ops(cs: str) -> list[tuple[int, int]]:
    """A hit's cs string as CIGAR-like ``(length, op)``: each run of exact matches and each
    mismatch its own M (0), extra read bases I (1), missing ones D (2). A CIGAR M runs matches
    and mismatches together, so where a read's own sequence replaces a stretch (a plasmid
    sharing the backbone, its insert aligned against the delivered one's as noise) long M
    blocks broke the run of gaps into pieces under min_sv_len. Split at every mismatch, a
    block ends a run only at MERGE_MATCH exact matches."""
    import re
    out: list[tuple[int, int]] = []
    for kind, body in re.findall(r"([:*+\-~])([0-9]+|[a-z]+)", cs):
        if kind == ":":
            out.append((int(body), 0))
        elif kind == "*":
            out.append((1, 0))
        elif kind == "+":
            out.append((len(body), 1))
        elif kind == "-":
            out.append((len(body), 2))
    return out


def _assembly_join(seq: str, draft: str | None) -> int:
    """Where the assembly's own ends meet on the delivered *seq* (0-based: the base that was
    the draft's first), or 0 (the delivered sequence's own start) when *draft* can't be
    placed. Every sequence is rotated before this check, to its origin or a fixed frame, so
    the delivered start is an arbitrary point: for a linear molecule, an interior one."""
    L, k = len(seq), 30
    if not draft or len(draft) < 2 * k or L < 2 * k:
        return 0
    window = draft[-k:] + draft[:k]
    doubled = seq + seq
    i = doubled.find(window)
    if i < 0:
        comp = str.maketrans("ACGT", "TGCA")
        i = doubled.find(window.translate(comp)[::-1])
    return (i + k) % L if i >= 0 else 0


class StructuralPass:
    """The structural check's walk over the reads, one read at a time: :meth:`feed` takes each
    read in hash order with its hits on the DOUBLED sequence (``aligner.map(read, cs=True)``
    of the upper-cased read) until it returns True, the check's depth cap reached. The support
    pileup walks the same reads in the same order against the same doubled sequence, so it maps
    each read once for both (support.pileup_barcode's ``passes``); :func:`analyze_barcode`
    walks them on its own otherwise. The sensitive aligner for clipped ends is the check's
    own. *draft* is the sequence before it was rotated (see :func:`_assembly_join`)."""

    cs = True                   # read pieces are walked by their cs strings
    finished = False            # set by the walk once the pass has had all its reads

    def __init__(self, seq: str, p: StructuralParams, draft: str | None):
        self.seq, self.p, self.draft = seq, p, draft
        L = self.L = len(seq)
        self.clip_al = clip_aligner(seq)
        # feed() takes one read at a time, so the clipped ends are mapped with one buffer
        self.clip_buf = _thread_buffer() if self.clip_al is not None else None
        self.signatures: list = []
        self.spans: list = []
        self.n_reads = 0
        # A read aligned across position L of the doubled sequence runs from its end straight
        # into its start: the delivered sequence's ends join. For a circle about as many reads
        # do that as cover any other point, which is the mean depth (the aligned spans, each
        # capped at one turn, over L); for a sequence whose ends don't join, almost none do.
        self.seam_reads = 0
        self.full_span = 0
        self.join = _assembly_join(seq, draft)
        self.span_bp = 0
        self.covered_bp = 0
        self.cap_bp = p.max_coverage * L if (p.max_coverage and p.max_coverage > 0) else None
        self.done = False

    def feed(self, q0: str, hits: list) -> bool:
        """Take one read; True once the check has all the reads it takes."""
        p, L, join = self.p, self.L, self.join
        qlen = len(q0) or 1
        picked = _pick(hits, qlen, p, L)
        if picked is not None:
            extra = clip_hits(self.clip_al, q0, picked[1], qlen, self.clip_buf)
            if extra:
                picked = _pick(hits + extra, qlen, p, L) or picked
        if picked is None:
            return False
        best, chain, sigs, span = picked
        self.n_reads += 1
        strand = "+" if best.strand == 1 else "-"
        ref_span = sum(ln for ln, op in best.cigar if op in (0, 2, 3))   # M/D/N consume reference
        span_cap = min(ref_span, L)
        self.spans.append(span)
        self.signatures.extend(sig + (strand, len(self.spans) - 1) for sig in sigs)
        # a whole turn in one piece: the read runs across every copy of a k-copy sequence
        if ref_span >= FULL_SPAN_FRACTION * L and not sigs:
            self.full_span += 1
        self.span_bp += span_cap
        if any(best.r_st < j < best.r_st + ref_span for j in (join, join + L)):
            self.seam_reads += 1
        self.covered_bp += best.q_en - best.q_st
        if self.cap_bp is not None and self.covered_bp >= self.cap_bp:
            self.done = True
        return self.done

    def result(self, barcode: str) -> StructuralResult:
        p, L = self.p, self.L
        res = classify_structural(self.signatures, self.n_reads, p, spans=self.spans, L=L)
        res.barcode = barcode
        if self.n_reads == 0:
            res.status = "no_reads"
        res.seam_reads = self.seam_reads
        res.seam_at = self.join + 1
        res.full_span_reads = self.full_span
        res.mean_depth = round(self.span_bp / L, 1)
        if (self.seam_reads >= p.seam_min_reads
                and self.seam_reads >= p.seam_min_ratio * res.mean_depth):
            res.circular = "yes"
        elif res.mean_depth >= p.seam_judge_depth:
            res.circular = "no"
        return res


def _draft_of(draft_fasta: Path | None) -> str | None:
    return (_load_single_fasta(Path(draft_fasta)) if draft_fasta is not None
            and Path(draft_fasta).is_file() else None)


def analyze_barcode(barcode: str, final_fasta: Path, reads_path: Path, out_dir: Path,
                    p: StructuralParams | None = None,
                    draft_fasta: Path | None = None,
                    walked: "StructuralPass | None" = None) -> StructuralResult:
    """One alignment pass over the reads vs the FINAL sequence; collect large-indel
    signatures per read and classify. Aligns to the DOUBLED sequence (circular wrap).
    *draft_fasta* is the sequence before it was rotated (09_polish), whose ends are the
    assembly's: circularity is judged by reads running across them. *walked* is that pass
    already made, alongside the support pileup's (:class:`StructuralPass`); it is used when it
    was made on this sequence, draft and settings."""
    p = p or StructuralParams()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    seq = _load_single_fasta(Path(final_fasta))
    L = len(seq)
    if L == 0:
        return StructuralResult(barcode, status="no_seq")
    draft = _draft_of(draft_fasta)
    if (walked is not None and walked.finished and walked.seq == seq and walked.p == p
            and walked.draft == draft):
        return walked.result(barcode)

    import mappy  # lazy - worker env only
    aligner = mappy.Aligner(seq=seq + seq, preset="map-ont")   # doubled for circular wrap
    if not aligner:
        return StructuralResult(barcode, status="no_reads")
    walk = StructuralPass(seq, p, draft)
    buf = mappy.ThreadBuffer()
    # reads met in hash order (the clustering is greedy): the same reads in any file order
    # give the same events. The pass stops on the plasmid bases aligned, not a share of all
    # the bases, so host DNA in the reads doesn't thin the sample.
    for rec in hash_ordered_reads(reads_path, L, p.max_coverage):
        q0 = rec.seq.upper()
        if walk.feed(q0, list(aligner.map(q0, buf=buf, cs=True))):
            break
    return walk.result(barcode)


def write_summary(path: Path, results: list[StructuralResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tverdict\tn_events\ttop_kind\ttop_pos\ttop_len\ttop_fraction\tstatus\t"
                 "seam_reads\tmean_depth\tcircular\tseam_at\tfull_span_reads\ttop_confident\t"
                 "any_confident\n")
        for r in results:
            t = r.top
            fh.write(f"{r.barcode}\t{r.verdict}\t{r.n_events}\t"
                     f"{t.kind if t else ''}\t{t.pos if t else ''}\t{t.length if t else ''}\t"
                     f"{t.fraction if t else ''}\t{r.status}\t{r.seam_reads}\t{r.mean_depth}\t"
                     f"{r.circular}\t{r.seam_at or ''}\t{r.full_span_reads}\t"
                     f"{('yes' if t.confident else 'no') if t else ''}\t"
                     f"{('yes' if any(e.confident for e in r.events) else 'no') if t else ''}\n")


def run(final_dir: Path, reads_dir: Path, output_dir: Path, *,
        params: StructuralParams | None = None,
        draft_dir: Path | None = None,
        walked: "dict[str, StructuralPass] | None" = None) -> list[StructuralResult]:
    """Structural-variant verdict for every final FASTA in *final_dir* against *reads_dir*.
    *walked* holds, by barcode, passes the support pileup has already made (StructuralPass)."""
    final_dir, reads_dir, output_dir = Path(final_dir), Path(reads_dir), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    reads_by_bc = dict(find_barcode_files(reads_dir))

    results: list[StructuralResult] = []
    for fa in sorted(final_dir.glob("*.fasta")):
        bc = fa.stem
        reads = reads_by_bc.get(bc)
        if reads is None:
            results.append(StructuralResult(bc, status="no_reads"))
            continue
        draft = Path(draft_dir) / fa.name if draft_dir is not None else None
        results.append(analyze_barcode(bc, fa, reads, output_dir, params, draft_fasta=draft,
                                       walked=(walked or {}).get(bc)))
    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
