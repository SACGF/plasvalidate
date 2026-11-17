"""Reconcile the per-subsample assemblies of each barcode into one consensus.

``subsample`` makes N subsamples per barcode and ``assemble`` produces one
assembly each (``barcode33.sub1`` / ``.sub2`` / ``.sub3``). This groups them back
per barcode and picks a consensus: cluster the primary-contig lengths, take the
largest (majority) cluster, and select a representative assembly from it
(circular preferred, then closest to the cluster median).

This is lightweight **consensus-by-selection**, NOT base-level reconciliation
(Trycycler): it does not merge sequences, it picks the best-supported one. Its
main value is outvoting chimeras/dimers — lengths (3009, 3009, 6018) → consensus
3009, the 6018 dimer discarded.
"""

from __future__ import annotations

import logging
import shutil
import statistics
from dataclasses import dataclass, field
from pathlib import Path

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "reconcile_summary.tsv"
ASSEMBLY_SUMMARY = "assembly_summary.tsv"


@dataclass
class SubAssembly:
    subname: str            # e.g. "barcode33.sub1"
    length: int | None
    circular: bool
    copies: int = 1         # de-concat copy number: 1 = direct monomer, 2+ = collapsed dimer
    assembler: str = "flye" # which assembler produced it: "miniasm", "flye" or "canu"


@dataclass
class ReconcileResult:
    barcode: str
    subsample_lengths: list = field(default_factory=list)
    consensus_length: int | None = None
    circular: bool = False
    agreement: str = "0/0"          # majority cluster size / assembled subsamples
    status: str = "ok"              # "ok" | "failed"
    output: Path | None = None
    subsample_names: list = field(default_factory=list)   # parallel to subsample_lengths
    assembler: str = "flye"         # assembler behind the CHOSEN consensus ("flye" | "miniasm")
    # A long repeat collapsed on most replicates: "rescued" when the read-guided consensus
    # replaced them, "unrescued" when it could not (off, failed or off-size), "" otherwise.
    repeat_collapse: str = ""


def read_assembly_summary(path: Path) -> list[SubAssembly]:
    rows: list[SubAssembly] = []
    with open(path, encoding="utf-8") as fh:
        fh.readline()  # header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            name, _n_contigs, length, circ = parts[0], parts[1], parts[2], parts[3]
            rows.append(
                SubAssembly(name, int(length) if length else None, circ.strip().lower() == "yes")
            )
    return rows


def base_barcode(subname: str) -> str:
    """'barcode33.sub2' -> 'barcode33'."""
    return subname.rsplit(".sub", 1)[0] if ".sub" in subname else subname


def cluster_lengths(valid: list[SubAssembly], tolerance: float) -> list[list[SubAssembly]]:
    """Length clustering with a **bounded** spread.

    An assembly joins a cluster only if it is within *tolerance* of the cluster's
    SMALLEST member (input is sorted ascending, so that's ``cluster[0]``). This caps a
    cluster's total span at ~*tolerance* and prevents transitive median-chaining, where
    a run of steadily-shrinking assemblies (e.g. 6875→7098, a 3.2% spread at 2 %
    tolerance) merges into one "agreeing" group that then out-votes a tight, correct
    cluster (e.g. three exact 7221s). Bounded clusters keep those separate.
    """
    clusters: list[list[SubAssembly]] = []
    for item in sorted(valid, key=lambda s: s.length):
        for cluster in clusters:
            base = cluster[0].length            # smallest member (sorted input)
            if (item.length - base) / base <= tolerance:
                cluster.append(item)
                break
        else:
            clusters.append([item])
    return clusters


def has_majority(subs: list[SubAssembly], tolerance: float, *, min_cluster: int = 2) -> bool:
    """True when one length cluster holds a strict majority of assembled subsamples.

    "Majority" = the largest cluster contains more than half of the subsamples that
    actually produced an assembly, and at least *min_cluster* of them (so a lone
    assembly is never treated as a consensus). This is the stop condition for
    adaptive subsampling: the normal 2-of-3 agreement already qualifies (2 > 1.5),
    while a three-way split (1/1/1) does not — keep drawing.
    """
    valid = [s for s in subs if s.length]
    if not valid:
        return False
    best = max(cluster_lengths(valid, tolerance), key=len)
    return len(best) >= min_cluster and len(best) > len(valid) / 2


def _is_collapse_length(length: float, anchors: list, collapse_tol: float) -> bool:
    """*length* is a 1/2, 1/3 or 1/4 sub-multiple of a design anchor and not itself
    anchor-sized: one squashed copy of a repeat, not the real molecule."""
    if any(abs(length - a) / a <= collapse_tol for a in anchors):
        return False
    return any(abs(length * k - a) / a <= collapse_tol for a in anchors for k in (2, 3, 4))


def has_repeat_collapse(subs: list[SubAssembly], tolerance: float, *,
                        predicted: int | None = None, expected: int | None = None,
                        collapse_tol: float = 0.06, min_members: int = 2) -> bool:
    """Did the assembler repeatedly collapse a long repeat? True when at least *min_members*
    replicates agree on a length that is a 1/2, 1/3 or 1/4 sub-multiple of a size anchor.

    When it did, an on-size replicate is usually the collapsed copy doubled, so every repeat
    junction in it carries the same sequence; refine and Medaka cannot separate them again.
    Across the 384-clone benchmark this fires on barcode75 alone (both assemblers)."""
    anchors = [a for a in (expected, predicted) if a]
    valid = [s for s in subs if s.length]
    if not anchors or not valid:
        return False
    return any(len(cl) >= min_members
               and _is_collapse_length(statistics.median(m.length for m in cl), anchors,
                                       collapse_tol)
               for cl in cluster_lengths(valid, tolerance))


def on_size_minority(subs: list[SubAssembly], *, predicted: int | None = None,
                     expected: int | None = None, anchor_tol: float = 0.03) -> bool:
    """Fewer than half of the replicates that produced a contig match a size anchor. With a
    repeat collapse, that is when an on-size replicate is the odd one out, most likely the
    collapsed copy doubled; when most replicates are on size, the assembler resolved the
    repeat and its answer stands."""
    produced = [s for s in subs if s.length]
    if not produced:
        return False
    on = sum(1 for s in produced if size_matches_anchor(s.length, expected, predicted, anchor_tol))
    return on * 2 < len(produced)


def no_two_agree(subs: list[SubAssembly], tolerance: float, *, min_produced: int = 3) -> bool:
    """At least *min_produced* assemblies produced a contig and no two of them agree on a
    length (each is a length cluster of its own). The assemblies then carry no consensus, and
    the size anchors alone pick one of them; for a long repeat that is often a mis-assembled
    multimer cut to size. ELP p12 (22,256 bp) on 4 threads (1.3.3): eight assemblies from
    19.6 to 44 kb, and a 44 kb dimer halved to 22,096 bp became the draft, delivered at
    22,012 bp. On one thread miniasm timed out on every subsample and the read consensus,
    exact, was the draft. Across the 1.3.3 benchmark (SUP x3, HAC, sizes, Flye first, the
    depth tiers and the ELP set) this holds on p12 at 4 threads and on p11, which already
    takes the read consensus, and nowhere else. The read-guided consensus is not counted."""
    produced = [s for s in subs if s.length and s.assembler != "read-poa"]
    if len(produced) < min_produced:
        return False
    return max(len(cl) for cl in cluster_lengths(produced, tolerance)) == 1


def size_matches_anchor(length: float, expected=None, predicted=None, tol: float = 0.03) -> bool:
    """True if *length* is within *tol* of a size anchor (expected/predicted), or if no
    anchor was supplied. Mirrors choose_consensus's ``size_ok`` gate so the caller can
    re-score after a seam trim changes the emitted length."""
    anchors = [a for a in (expected, predicted) if a]
    if not anchors:
        return True
    return any(abs(length - a) / a <= tol for a in anchors)


def choose_consensus(
    subs: list[SubAssembly],
    tolerance: float,
    *,
    predicted: int | None = None,
    expected: int | None = None,
    anchor_tol: float = 0.03,
    tight_anchor_tol: float = 0.015,
    fragment_floor: float = 0.6,
    collapse_tol: float = 0.06,
    prefer: str | None = None,
):
    """Return ``(consensus_length, representative, agreement, size_ok)`` or None.

    ``prefer`` names a member (by subname) to emit whenever its own length matches an anchor,
    ahead of every rule below: the read-guided consensus after a repeat collapse (see
    :func:`has_repeat_collapse`), where the length rules cannot tell the right molecule
    from the collapsed copy doubled.

    ``consensus_length`` is the length of the **representative** member that is actually
    emitted (not the cluster median — they differ for a multi-member cluster), so it equals
    the length of the FASTA written to disk (Feature 14).

    Selection, in order of preference:

      * **Size-anchored** (when ``predicted`` and/or ``expected`` are given): first
        discard clusters that can't be the real molecule — **fragments** (median below
        ``fragment_floor`` of the design size) and **collapsed tandem multimers** (median
        ×2/3/4 lands on an anchor while the median itself does not, the signature of Flye
        squashing a repeat array, e.g. 2494×3≈7365). Whatever survives is ranked by:

          1. ``anchor_score`` — how many anchors it is within ``anchor_tol`` (loose, 3%) of;
             ``expected`` (operator design size) counts double, ``predicted`` (read-length
             estimate) single.
          2. ``tight_hits`` — how many anchors it is within ``tight_anchor_tol`` (1.5%) of.
             This is the key that lets an assembly sitting *right on* the intrinsic
             read-length prediction beat a **larger but slightly-shorter** cluster, WITHOUT
             any operator size: dimer-halving and consensus noise scatter mis-assemblies
             1.5–3% short of true, so they clear the loose gate and out-number the one exact
             monomer — but only the exact one clears the tight gate. Proximity-to-prediction
             therefore outranks raw vote count. (Directly recovers the benchmark's bc23/bc24
             cases, where Flye produced the correct length but a 2–3-vote short cluster
             out-voted it.)
          3. ``len`` (support) — among equally-proximate clusters, more votes win.
          4. closeness to the nearest anchor, then length.

        ``size_ok`` is False when the **emitted representative's length** matches *no* anchor
        within ``anchor_tol`` (→ caller flags ``size_conflict`` — honest even for a near miss).
      * **Unanchored** fallback: the largest cluster, ties toward the longer construct.

    The representative prefers a **direct monomer** (``copies == 1``) over a
    de-concatenated dimer (whose halved length carries ±100 bp noise), then a circular
    contig, then the one nearest the cluster median. (The read-length ``predicted`` anchor
    is deliberately NOT used to pick the member: it runs ~1% below true length, precise
    enough to choose the right *cluster* but not the right *member* — anchoring member
    choice to it biases the emitted length short.)
    """
    valid = [s for s in subs if s.length]
    if not valid:
        return None

    clusters = cluster_lengths(valid, tolerance)

    def med(cl: list[SubAssembly]) -> float:
        return statistics.median([m.length for m in cl])

    anchors = [a for a in (expected, predicted) if a]

    def dist(cl: list[SubAssembly]) -> float:
        m = med(cl)
        return min(abs(m - a) / a for a in anchors) if anchors else 0.0

    def _score_len(length: float, tol: float) -> int:
        """Anchor concordance of *length* within *tol*: expected (authoritative) ×2, predicted ×1."""
        s = 0
        if expected and abs(length - expected) / expected <= tol:
            s += 2
        if predicted and abs(length - predicted) / predicted <= tol:
            s += 1
        return s

    def anchor_score(cl: list[SubAssembly]) -> int:
        return _score_len(med(cl), anchor_tol)   # loose gate (3%), on the cluster median

    def tight_hits(cl: list[SubAssembly]) -> int:
        return _score_len(med(cl), tight_anchor_tol)  # tight gate (1.5%): proximity > votes

    def is_collapse(cl: list[SubAssembly]) -> bool:
        """Median is a 1/2, 1/3 or 1/4 sub-multiple of a design anchor (repeat collapse),
        and not itself anchor-sized — so it's one squashed copy, not the real molecule."""
        return _is_collapse_length(med(cl), anchors, collapse_tol)

    if prefer:
        pick = next((s for s in valid if s.subname == prefer), None)
        if pick is not None and (not anchors or _score_len(pick.length, anchor_tol) > 0):
            home = next(cl for cl in clusters if pick in cl)
            return pick.length, pick, f"{len(home)}/{len(valid)}", True

    if anchors:
        basis = expected or predicted            # trust the design size over read-length
        floor = fragment_floor * basis
        eligible = [cl for cl in clusters if med(cl) >= floor and not is_collapse(cl)]
        candidates = eligible or clusters        # never eliminate every option
        best = max(candidates, key=lambda cl:
                   (anchor_score(cl), tight_hits(cl),
                    # Asymmetric tie-break: among clusters that are EQUALLY tight to an anchor,
                    # prefer the LONGER one over more votes. Mis-assemblies err SHORT (repeat
                    # collapse, dimer-halving), so a shorter cluster with more members must not
                    # out-vote an equally-tight, longer (more-complete) one. Gated on tight_hits
                    # so it only acts inside the tight band (bc24-type residual); elsewhere the
                    # vote count still decides. (Feature 03.)
                    med(cl) if tight_hits(cl) else 0.0,
                    len(cl), -dist(cl), med(cl)))
    else:
        best = max(clusters, key=lambda cl: (len(cl), med(cl)))

    # Representative selection is UNCHANGED (monomer, then circular, then nearest the cluster
    # median), so the emitted sequence is byte-identical to before.
    rep = representative(best)
    # Feature 14: report the length of the member we ACTUALLY emit, not the cluster median
    # (they differ for a multi-member cluster, e.g. bc37 median 7358 vs rep 7365), and derive
    # ``size_ok`` from that same emitted length — so ``consensus_length`` equals the length of
    # the FASTA on disk and the size verdict describes the sequence the operator receives.
    consensus_len = rep.length
    size_ok = _score_len(rep.length, anchor_tol) > 0 if anchors else True
    agreement = f"{len(best)}/{len(valid)}"
    return consensus_len, rep, agreement, size_ok


def representative(cluster: list[SubAssembly]) -> SubAssembly:
    """The member a length cluster is emitted as: a direct monomer before a de-concatenated
    multimer, then a circular contig, then the one nearest the cluster's median."""
    cluster_median = round(statistics.median([m.length for m in cluster]))
    return min(cluster, key=lambda m: (0 if m.copies == 1 else 1,
                                       0 if m.circular else 1,
                                       abs(m.length - cluster_median)))


def passed_over(
    subs: list[SubAssembly],
    tolerance: float,
    *,
    predicted: int | None = None,
    expected: int | None = None,
    anchor_tol: float = 0.03,
    tight_anchor_tol: float = 0.015,
    fragment_floor: float = 0.6,
    collapse_tol: float = 0.06,
):
    """``(chosen, rival)`` length clusters when choose_consensus's "prefer the longer" tie-break
    took *chosen* over *rival*, a cluster with MORE members that is as close to the size anchors
    on both of its tests (within ``anchor_tol`` and within ``tight_anchor_tol``); else None.

    Mis-assemblies mostly err short, which is why the longer one wins such a tie (Feature 03),
    but they can err long: ELP p07 (4,976 bp) in 1.3.3 drew a lone 5,089 bp assembly, a repeat
    copy no read has, over three that agreed at 4,976-4,984 bp, both within 1.5% of the
    read-length estimate (5,040). The caller lets the reads decide (read_vote). Across every
    1.3.3 benchmark run this tie arose twice: p07, and FBC27737 barcode17 at 30-fold."""
    valid = [s for s in subs if s.length]
    anchors = [a for a in (expected, predicted) if a]
    if not valid or not anchors:
        return None
    clusters = cluster_lengths(valid, tolerance)

    def med(cl):
        return statistics.median([m.length for m in cl])

    def score(length, tol):
        return ((2 if expected and abs(length - expected) / expected <= tol else 0)
                + (1 if predicted and abs(length - predicted) / predicted <= tol else 0))

    basis = expected or predicted
    eligible = [cl for cl in clusters if med(cl) >= fragment_floor * basis
                and not _is_collapse_length(med(cl), anchors, collapse_tol)]
    candidates = eligible or clusters

    def tie_key(cl):
        return (score(med(cl), anchor_tol), score(med(cl), tight_anchor_tol))

    def full_key(cl):                 # choose_consensus's ranking, up to the vote count
        t = score(med(cl), tight_anchor_tol)
        return (*tie_key(cl), med(cl) if t else 0.0, len(cl))

    chosen = max(candidates, key=lambda cl: (*full_key(cl),
                                             -min(abs(med(cl) - a) / a for a in anchors),
                                             med(cl)))
    if not tie_key(chosen)[1]:
        return None
    rivals = [cl for cl in candidates if cl is not chosen and tie_key(cl) == tie_key(chosen)
              and len(cl) > len(chosen)]
    if not rivals:
        return None
    return chosen, max(rivals, key=lambda cl: (len(cl), med(cl)))


READ_VOTE_READS = 200       # reads drawn for the vote, in a fixed order: their names' md5
READ_VOTE_MIN = 20          # reads that must tell the two apart for the vote to count


def read_vote(reads_path: Path, seq_a: str, seq_b: str, *,
              n_reads: int = READ_VOTE_READS) -> tuple[int, int]:
    """``(for_a, for_b)``: of up to *n_reads* reads at least half the shorter sequence's length
    (taken by the md5 of their names, so the same reads whatever the file order or threads),
    how many match circular *seq_a* better than *seq_b*, and the other way round. A read's
    cost against a sequence is its best alignment's edits plus the read bases left out of it;
    reads that cost the same against both are not counted."""
    import mappy

    from ..fastq import iter_records, read_hash

    floor = min(len(seq_a), len(seq_b)) / 2
    drawn = sorted(((read_hash(r), r.seq) for r in iter_records(Path(reads_path))
                    if len(r.seq) >= floor), key=lambda x: x[0])[:n_reads]
    aligners = [mappy.Aligner(seq=s + s, preset="map-ont") for s in (seq_a, seq_b)]

    def cost(aligner, seq: str) -> int:
        hits = list(aligner.map(seq)) if aligner else []
        if not hits:
            return len(seq)
        best = max(hits, key=lambda h: (h.q_en - h.q_st, -h.NM))
        return best.NM + len(seq) - (best.q_en - best.q_st)

    for_a = for_b = 0
    for _, seq in drawn:
        ca, cb = cost(aligners[0], seq), cost(aligners[1], seq)
        if ca < cb:
            for_a += 1
        elif cb < ca:
            for_b += 1
    return for_a, for_b


# Bases of the chosen member's sequence that most other members of its length cluster don't
# carry, from which it is a misjoin, not read noise: FBC24981
# barcode34's hac sub12 began with 305 bp of the plasmid's other strand from elsewhere, the
# same length as the right unit, and the length rules above chose it (1.3.3).
MISJOIN_GAP = 50


def _disagreement(ref: str, query: str) -> tuple[int, int]:
    """``(uncovered, edits)``: bases of *query* that no alignment to the circular *ref* on the
    strand of its longest alignment covers, and the edits in the alignments that do. A piece
    of the other strand (a fold-back misjoin) counts as uncovered."""
    import mappy

    aligner = mappy.Aligner(seq=ref + ref, preset="asm5")
    hits = list(aligner.map(query)) if aligner else []
    if not hits:
        return len(query), 0
    strand = max(hits, key=lambda h: h.q_en - h.q_st).strand
    covered = bytearray(len(query))
    edits = 0
    for hit in hits:
        if hit.strand == strand:
            covered[hit.q_st:hit.q_en] = b"\x01" * (hit.q_en - hit.q_st)
            edits += hit.NM
    return len(query) - sum(covered), edits


def avoid_misjoin(rep: SubAssembly, subs: list[SubAssembly], tolerance: float,
                  unit_dir: Path) -> SubAssembly:
    """*rep*, or when the rest of its length cluster leave ``MISJOIN_GAP`` bp or more of it
    uncovered (most of them: the lower median), the member the others but *rep* cover that has the
    fewest edits against all the others (ties by the representative's own preference:
    monomer, circular, nearest the cluster's median). *rep* still counts in the edits: away
    from its misjoin it is a vote like any other. *unit_dir* holds each member's
    ``<subname>/assembly.fasta``. With fewer than three members, or none the others cover,
    *rep* stands."""
    cluster = next((cl for cl in cluster_lengths([s for s in subs if s.length], tolerance)
                    if rep in cl), [])
    if len(cluster) < 3:
        return rep
    seqs = {}
    for m in cluster:
        path = unit_dir / m.subname / "assembly.fasta"
        if not path.exists():
            return rep
        seqs[m.subname] = _read_single_fasta(path)[1].upper()

    def against(i: int) -> list[tuple[int, int, int]]:
        """``(other's position, uncovered, edits)`` of member *i* against each other one."""
        return [(j, *_disagreement(seqs[o.subname], seqs[cluster[i].subname]))
                for j, o in enumerate(cluster) if j != i]

    r = next(i for i, m in enumerate(cluster) if m is rep)
    if statistics.median_low(u for _, u, _ in against(r)) < MISJOIN_GAP:
        return rep
    cluster_median = round(statistics.median(m.length for m in cluster))
    best, best_key = rep, None
    for i, m in enumerate(cluster):
        if i == r:
            continue
        d = against(i)
        if statistics.median_low(u for j, u, _ in d if j != r) >= MISJOIN_GAP:
            continue
        key = (statistics.median(e for _, _, e in d), 0 if m.copies == 1 else 1,
               0 if m.circular else 1, abs(m.length - cluster_median))
        if best_key is None or key < best_key:
            best, best_key = m, key
    return best


_OVERLAP_CAP = 300      # bp; a wrap-around seam on a linear-reported circular contig


def _read_single_fasta(path: Path) -> tuple[str, str]:
    header, seq = ">seq", []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                header = line.rstrip("\n")
            else:
                seq.append(line.strip())
    return header, "".join(seq)


def _exact_terminal_overlap(seq: str, cap: int) -> int:
    """Largest k (>=20) where the sequence's start is repeated at its end, else 0."""
    n = len(seq)
    cap = min(cap, n // 2)
    for k in range(cap, 19, -1):
        if seq[:k] == seq[n - k:]:
            return k
    return 0


def recover_circularity(fasta_path: Path | None, circular: bool) -> tuple[bool, int]:
    """Circularity recovery: if a **linear**-reported assembly actually carries a clean
    wrap-around seam (its start duplicated at its end), the molecule is circular. Trim
    the seam in place and report it circular. Returns ``(circular, trimmed_bp)``; a
    no-op for already-circular assemblies. (Polish re-trims idempotently later.)
    """
    if circular or fasta_path is None or not Path(fasta_path).exists():
        return circular, 0
    header, seq = _read_single_fasta(fasta_path)
    k = _exact_terminal_overlap(seq, _OVERLAP_CAP)
    if not k:
        return circular, 0
    with open(fasta_path, "w", encoding="utf-8") as fh:
        fh.write(f"{header}\n{seq[: len(seq) - k]}\n")
    return True, k


def write_summary(path: Path, results: list[ReconcileResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tsubsample_lengths\tconsensus_length\tcircular\tagreement\tstatus\t"
                 "subsample_names\tassembler\trepeat_collapse\n")
        for r in results:
            lengths = ",".join(str(x) if x else "-" for x in r.subsample_lengths)
            names = ",".join(str(x) for x in r.subsample_names)
            cons = "" if r.consensus_length is None else str(r.consensus_length)
            fh.write(
                f"{r.barcode}\t{lengths}\t{cons}\t{'yes' if r.circular else 'no'}\t"
                f"{r.agreement}\t{r.status}\t{names}\t{r.assembler}\t{r.repeat_collapse}\n"
            )


def run(assemble_dir: Path, output_dir: Path, *, tolerance: float = 0.1) -> list[ReconcileResult]:
    """Reconcile per-subsample assemblies in *assemble_dir* into per-barcode consensuses."""
    assemble_dir = Path(assemble_dir)
    output_dir = Path(output_dir)

    summary_path = assemble_dir / ASSEMBLY_SUMMARY
    if not summary_path.exists():
        raise FileNotFoundError(
            f"{summary_path} not found (run the 'assemble' step first)."
        )

    rows = read_assembly_summary(summary_path)
    groups: dict[str, list[SubAssembly]] = {}
    for sub in rows:
        groups.setdefault(base_barcode(sub.subname), []).append(sub)

    output_dir.mkdir(parents=True, exist_ok=True)
    results: list[ReconcileResult] = []
    for barcode in sorted(groups):
        subs = groups[barcode]
        lengths = [s.length for s in subs]
        names = [s.subname for s in subs]
        chosen = choose_consensus(subs, tolerance)
        if chosen is None:
            results.append(ReconcileResult(barcode, lengths, None, False, "0/0", "failed",
                                           subsample_names=names))
            continue

        consensus_len, rep, agreement, size_ok = chosen
        other = avoid_misjoin(rep, subs, tolerance, assemble_dir)
        if other is not rep:                     # no size anchors here: size_ok stays True
            rep, consensus_len = other, other.length
        out_path = output_dir / f"{barcode}.fasta"
        src = assemble_dir / rep.subname / "assembly.fasta"
        circular = rep.circular
        if src.exists():
            shutil.copyfile(src, out_path)
            circular, trimmed = recover_circularity(out_path, rep.circular)
            consensus_len -= trimmed
        else:
            out_path = None
        results.append(
            ReconcileResult(
                barcode, lengths, consensus_len, circular, agreement,
                "ok" if size_ok else "size_conflict", out_path, subsample_names=names,
                assembler=rep.assembler,
            )
        )

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
