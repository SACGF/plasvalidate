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

from ..fastq import find_barcode_files, iter_records
from ._align import best_alignment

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
    fraction: float  # share of reads supporting it (0..1)
    support: int     # number of reads supporting it

    def label(self) -> str:
        return (f"{self.kind.lower()} ~{self.length} bp near {self.pos} bp "
                f"(~{self.fraction * 100:.0f}% of reads)")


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


def _spanning(spans, L: int, a: int, b: int) -> int:
    """How many read spans ``(start, end)`` (start in [0, L), end up to 2L on the doubled
    sequence) cover [a, b] on the circle."""
    a0 = a % L
    b0 = a0 + (b - a)
    return sum(1 for s, e in spans
               if (s <= a0 and b0 <= e) or (s <= a0 + L and b0 + L <= e))


def classify_structural(signatures, n_reads: int, p: StructuralParams, *,
                        spans=None, L: int | None = None) -> StructuralResult:
    """Pure structural verdict from per-read SV signatures.

    ``signatures``: list of ``(kind, pos, length)`` large-indel events, one per (read, event).
    Clusters them by kind + nearby position + similar length, then calls any cluster with
    enough support. With *spans* (each read's covered stretch) and *L*, a cluster's share is
    of the reads that span it and SPAN_FLANK either side; without them, of all *n_reads*.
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
    for kind, pos, length in signatures:
        if length < p.min_sv_len:
            continue
        placed = False
        for cl in clusters:
            if (cl["kind"] == kind
                    and abs(cl["pos"] - pos) <= p.cluster_pos_tol
                    and abs(cl["len"] - length) <= max(p.cluster_len_tol * cl["len"], p.min_sv_len)):
                cl["members"].append((pos, length))
                placed = True
                break
        if not placed:
            clusters.append({"kind": kind, "pos": pos, "len": length,
                             "members": [(pos, length)]})

    events: list[StructuralEvent] = []
    for cl in clusters:
        count = len(cl["members"])
        if spans is not None and L:
            end = cl["pos"] + (cl["len"] if cl["kind"] == "DEL" else 0)
            denom = max(count, _spanning(spans, L, cl["pos"] - SPAN_FLANK, end + SPAN_FLANK))
        else:
            denom = n_reads
        frac = count / denom if denom else 0.0
        if count >= p.min_support and frac >= p.min_fraction:
            mpos = round(sum(m[0] for m in cl["members"]) / count)
            mlen = round(sum(m[1] for m in cl["members"]) / count)
            events.append(StructuralEvent(cl["kind"], mpos, mlen, round(frac, 3), count))

    events.sort(key=lambda e: e.fraction, reverse=True)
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
                        # match inside a run adds to both sides equally, so it isn't counted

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
                run = [r, 0, 0, 0]
            run[3] = max(run[3], length)
            if op == 1:
                run[2] += length
            else:
                run[1] += length
                r += length
    close()
    return sigs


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


def analyze_barcode(barcode: str, final_fasta: Path, reads_path: Path, out_dir: Path,
                    p: StructuralParams | None = None,
                    draft_fasta: Path | None = None) -> StructuralResult:
    """One alignment pass over the reads vs the FINAL sequence; collect large-indel
    signatures per read and classify. Aligns to the DOUBLED sequence (circular wrap).
    *draft_fasta* is the sequence before it was rotated (09_polish), whose ends are the
    assembly's: circularity is judged by reads running across them."""
    p = p or StructuralParams()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    seq = _load_single_fasta(Path(final_fasta))
    L = len(seq)
    if L == 0:
        return StructuralResult(barcode, status="no_seq")

    import mappy  # lazy - worker env only
    aligner = mappy.Aligner(seq=seq + seq, preset="map-ont")   # doubled for circular wrap
    if not aligner:
        return StructuralResult(barcode, status="no_reads")

    signatures: list = []
    spans: list = []
    n_reads = 0
    covered_bp = 0
    # A read aligned across position L of the doubled sequence runs from its end straight into
    # its start: the delivered sequence's ends join. For a circle about as many reads do that
    # as cover any other point, which is the mean depth (the aligned spans, each capped at one
    # turn, over L); for a sequence whose ends don't join, almost none do.
    seam_reads = 0
    full_span = 0
    draft = (_load_single_fasta(Path(draft_fasta)) if draft_fasta is not None
             and Path(draft_fasta).is_file() else None)
    join = _assembly_join(seq, draft)
    span_bp = 0
    cap_bp = p.max_coverage * L if (p.max_coverage and p.max_coverage > 0) else None
    for rec in iter_records(reads_path):
        q0 = rec.seq.upper()
        qlen = len(q0) or 1
        picked = best_alignment(aligner, q0, qlen, min_mapq=p.min_mapq,
                                min_identity=p.min_identity, min_read_frac=p.min_read_frac)
        if picked is None:
            continue
        best, q, r, qi = picked
        n_reads += 1
        ref_span = sum(ln for ln, op in best.cigar if op in (0, 2, 3))   # M/D/N consume reference
        span_cap = min(ref_span, L)
        spans.append((best.r_st % L, best.r_st % L + span_cap))
        sigs = _read_signatures(best.cigar, best.r_st, L, p.min_sv_len, span_cap)
        signatures.extend(sigs)
        # a whole turn in one piece: the read runs across every copy of a k-copy sequence
        if ref_span >= FULL_SPAN_FRACTION * L and not sigs:
            full_span += 1
        span_bp += span_cap
        if any(best.r_st < j < best.r_st + ref_span for j in (join, join + L)):
            seam_reads += 1
        covered_bp += best.q_en - best.q_st
        if cap_bp is not None and covered_bp >= cap_bp:
            break

    res = classify_structural(signatures, n_reads, p, spans=spans, L=L)
    res.barcode = barcode
    if n_reads == 0:
        res.status = "no_reads"
    res.seam_reads = seam_reads
    res.seam_at = join + 1
    res.full_span_reads = full_span
    res.mean_depth = round(span_bp / L, 1)
    if seam_reads >= p.seam_min_reads and seam_reads >= p.seam_min_ratio * res.mean_depth:
        res.circular = "yes"
    elif res.mean_depth >= p.seam_judge_depth:
        res.circular = "no"
    return res


def write_summary(path: Path, results: list[StructuralResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tverdict\tn_events\ttop_kind\ttop_pos\ttop_len\ttop_fraction\tstatus\t"
                 "seam_reads\tmean_depth\tcircular\tseam_at\tfull_span_reads\n")
        for r in results:
            t = r.top
            fh.write(f"{r.barcode}\t{r.verdict}\t{r.n_events}\t"
                     f"{t.kind if t else ''}\t{t.pos if t else ''}\t{t.length if t else ''}\t"
                     f"{t.fraction if t else ''}\t{r.status}\t{r.seam_reads}\t{r.mean_depth}\t"
                     f"{r.circular}\t{r.seam_at or ''}\t{r.full_span_reads}\n")


def run(final_dir: Path, reads_dir: Path, output_dir: Path, *,
        params: StructuralParams | None = None,
        draft_dir: Path | None = None) -> list[StructuralResult]:
    """Structural-variant verdict for every final FASTA in *final_dir* against *reads_dir*."""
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
        results.append(analyze_barcode(bc, fa, reads, output_dir, params, draft_fasta=draft))
    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
