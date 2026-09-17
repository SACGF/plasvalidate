"""Read-anchored consensus — refine the reconciled draft against ALL the reads, BEFORE Medaka.

The assemble→deconcat→reconcile chain produces a *draft* consensus from up to 12 subsampled
assemblies. This step then uses that draft as a reference and realigns **every read in the
full-length window** back to it, taking the per-position **majority (with indels)** as the
read-anchored consensus. Because indels are applied, the plasmid can **grow or shrink** to
match what the reads actually support — not just get its bases substituted. The circular
seam is re-trimmed afterwards (a base that grew across the origin mustn't duplicate), and
then Medaka polishes this read-anchored consensus.

It also records a per-base **agreement track** (at each position, the fraction of covering
reads that support the consensus call) — the evidence the recovered sequence is the real
molecule, drawn as the consensus-agreement diagram in the report.
"""

from __future__ import annotations

import logging
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from ..fastq import find_barcode_files, iter_records
from ._align import best_alignment
from .predict import read_predicted_sizes
from .reconcile import recover_circularity

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "refine_summary.tsv"
TRACK_SUFFIX = "agreement_track.tsv"
_BASES = ("A", "C", "G", "T")
_BIDX = {"A": 0, "C": 1, "G": 2, "T": 3}


@dataclass
class RefineResult:
    barcode: str
    draft_length: int | None = None
    length: int | None = None           # refined length (may differ from the draft = grew/shrank)
    reads_in_window: int = 0
    reads_used: int = 0                 # reads that actually aligned to the draft
    mean_agreement: float = 0.0
    min_agreement: float = 0.0
    mean_depth: float = 0.0
    subs: int = 0                       # substituted bases
    inserted_bp: int = 0               # bases the reads added (plasmid grew)
    deleted_bp: int = 0                # bases the reads removed (plasmid shrank)
    trimmed: int = 0                   # circular-seam bp trimmed after refinement
    low_agreement: int = 0             # covered columns BELOW the agreement floor
    covered: int = 0                   # covered columns (depth >= min_depth)
    status: str = "ok"                  # ok | no_draft | no_reads
    output: Path | None = None

    @property
    def corrections(self) -> int:
        return self.subs + self.inserted_bp + self.deleted_bp


def _load_single_fasta(path: Path) -> tuple[str, str]:
    header, seq = ">seq", []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                header = line.rstrip("\n")
            else:
                seq.append(line.strip())
    return header, "".join(seq).upper()


def _write_track(path: Path, track: list, length: int, bins: int) -> None:
    """Downsample the per-base (depth, agreement) track into ~*bins* windows for the diagram."""
    bins = max(1, min(bins, length))
    step = length / bins
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("pos\tdepth\tagreement\n")
        for b in range(bins):
            lo, hi = int(b * step), max(int((b + 1) * step), int(b * step) + 1)
            seg = track[lo:hi]
            deps = [d for _, d, _ in seg]
            ags = [a for _, _, a in seg if a is not None]
            depth = sum(deps) / len(deps) if deps else 0.0
            agree = round(sum(ags) / len(ags), 4) if ags else ""
            fh.write(f"{(lo + hi) // 2}\t{depth:.1f}\t{agree}\n")


def refine_barcode(
    barcode: str,
    draft_fasta: Path,
    reads_path: Path,
    out_dir: Path,
    *,
    predicted: int | None = None,
    approx: int | None = None,
    window_lo_frac: float = 0.8,
    window_hi_frac: float = 1.5,
    min_depth: int = 5,
    min_frac: float = 0.6,
    indel_frac: float = 0.6,
    low_agree: float = 0.7,
    track_bins: int = 240,
    min_mapq: int = 0,
    min_identity: float = 0.9,
    min_read_frac: float = 0.8,
    use_all_reads: bool = True,
    max_coverage: float = 1000.0,
) -> RefineResult:
    """Realign the full-length-window reads to *draft_fasta*, majority-call with indels so
    the consensus can grow/shrink, re-trim the circular seam, and emit the agreement track.

    Only reads that align **highly** to the draft consensus are counted — mapping quality
    >= ``min_mapq``, per-read identity >= ``min_identity`` (matched bases / alignment
    length), and at least ``min_read_frac`` of the read aligned — so partial, chimeric, or
    contaminant reads can't skew the consensus."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if not Path(draft_fasta).exists():
        return RefineResult(barcode, status="no_draft")
    header, draft = _load_single_fasta(draft_fasta)
    L = len(draft)
    if L == 0:
        return RefineResult(barcode, status="no_draft")

    # Centre the full-length window on the DRAFT length (the molecule we're refining against)
    # — NOT on the read-length prediction/approx. We're realigning reads to a draft of length
    # L, so the reads we want are the ones that span L, whatever the predictor guessed. When
    # the prediction disagrees with the assembly (a fragment or multimer peak, e.g. predicted
    # ~1.6 kb but the draft is ~8.8 kb), centring on it would exclude every real full-length
    # read → reads_in_window ≈ 0, depth ≈ 0, and a spurious low-depth QC failure even with
    # abundant coverage. ``predicted``/``approx`` are retained for signature stability only.
    centre = float(L)
    lo, hi = window_lo_frac * centre, window_hi_frac * centre

    import mappy  # lazy — worker env only
    aligner = mappy.Aligner(seq=draft + draft, preset="map-ont")  # doubled for circular wrap
    if not aligner:
        return RefineResult(barcode, L, L, status="no_reads")
    buf = mappy.ThreadBuffer()   # reuse one scratch buffer for every read (avoid a per-read alloc)

    counts = [[0, 0, 0, 0] for _ in range(L)]      # A/C/G/T matches per draft position
    dels = [0] * L                                 # reads deleting this position
    inserts: list[Counter | None] = [None] * L     # inserted seq (before this position)
    reads_in_window = reads_used = 0
    # Cap the pileup at ~max_coverage x of the draft: realigning every read is the slow part,
    # and the majority consensus plateaus by a few hundred x. The 1000x default keeps headroom
    # above that plateau (deliberately higher than the het/structural DETECTION caps - a
    # consensus-PRODUCING pass wants the depth) so a real signal is never clipped; it is the
    # benchmark-locked value, so retune it with a re-benchmark, not casually. 0/negative
    # disables the cap (infinite). Reads are taken in file order until the depth budget is spent.
    covered_bp = 0
    cap_bp = max_coverage * L if (max_coverage and max_coverage > 0) else None
    for rec in iter_records(reads_path):
        if not use_all_reads and not (lo <= rec.length <= hi):
            continue
        reads_in_window += 1
        q0 = rec.seq.upper()
        qlen = len(q0) or 1
        # keep only the best HIGH-QUALITY alignment: confidently + almost-fully mapped, and
        # highly identical to the consensus. One map() call tries both strands; a reverse hit
        # returns the reverse-complemented query so the CIGAR is walked in the orientation that
        # aligned. Poorly-aligning reads are dropped. (min_mapq defaults to 0 — mapq is
        # unreliable on the DOUBLED circular reference, where a body read matches both copies.)
        picked = best_alignment(aligner, q0, qlen, min_mapq=min_mapq,
                                min_identity=min_identity, min_read_frac=min_read_frac, buf=buf)
        if picked is None:
            continue
        best, q, r, qi = picked
        reads_used += 1
        covered_bp += best.q_en - best.q_st
        # Reference is DOUBLED (draft+draft) for circular wrap, so a tandem-dimer read
        # aligns across ~2L and would be counted twice at every (r % L) position, inflating
        # depth and agreement. Cap each read to ONE pass over the circle: consume at most
        # span_cap reference bases. This keeps a seam-spanning monomer (span == L) intact
        # while discarding a dimer's redundant second copy.
        r_start = r
        ref_span = sum(ln for ln, op in best.cigar if op in (0, 2, 3))   # M/D/N consume reference
        span_cap = min(ref_span, L)
        for length, op in best.cigar:
            if (r - r_start) >= span_cap:
                break                               # reference budget spent; drop the redundant pass
            if op == 0:                             # M
                take = min(length, span_cap - (r - r_start))
                for i in range(take):
                    j = _BIDX.get(q[qi + i])
                    if j is not None:
                        counts[(r + i) % L][j] += 1
                r += length
                qi += length
            elif op == 1:                           # I: read has extra bases -> possible growth
                pos = r % L
                seg = q[qi:qi + length]
                if inserts[pos] is None:
                    inserts[pos] = Counter()
                inserts[pos][seg] += 1
                qi += length
            elif op in (2, 3):                      # D/N: read lacks these draft bases -> shrink
                take = min(length, span_cap - (r - r_start))
                for i in range(take):
                    dels[(r + i) % L] += 1
                r += length
        if cap_bp is not None and covered_bp >= cap_bp:
            break            # depth budget spent; stop realigning (perf on high-read barcodes)

    refined: list[str] = []
    track: list[tuple[int, int, float | None]] = []
    agree_sum = depth_sum = 0.0
    covered = subs = inserted_bp = deleted_bp = low = 0
    min_ag = 1.0
    for pos in range(L):
        m = counts[pos]
        m_depth = m[0] + m[1] + m[2] + m[3]
        depth = m_depth + dels[pos]                 # reads covering this reference position
        # insertion before this position (grow) when a clear majority of reads insert here
        if depth >= min_depth and inserts[pos]:
            seg, cnt = inserts[pos].most_common(1)[0]
            if cnt / depth >= indel_frac:
                refined.append(seg)
                inserted_bp += len(seg)
        ag: float | None = None
        if depth >= min_depth:
            if dels[pos] and dels[pos] / depth >= indel_frac:
                deleted_bp += 1                     # shrink: majority of reads skip this base
                ag = dels[pos] / depth
            else:
                j = max(range(4), key=m.__getitem__)
                base = draft[pos]
                if m_depth and _BASES[j] != base and m[j] / m_depth >= min_frac:
                    base = _BASES[j]
                    subs += 1
                refined.append(base)
                ag = (m[_BIDX[base]] / m_depth) if m_depth else 0.0
            agree_sum += ag
            depth_sum += depth
            covered += 1
            if ag < low_agree:
                low += 1
            if ag < min_ag:
                min_ag = ag
        else:
            refined.append(draft[pos])
        track.append((pos, depth, ag))

    out_path = out_dir / f"{barcode}.fasta"
    seq = "".join(refined)
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(f"{header}\n")
        for i in range(0, len(seq), 60):
            fh.write(seq[i:i + 60] + "\n")

    # redundant circular-seam trim: growth across the origin can duplicate the start at the
    # end — trim it so Medaka polishes a clean, non-redundant molecule.
    _, trimmed = recover_circularity(out_path, circular=False)
    final_len = len(seq) - trimmed
    _write_track(out_dir / f"{barcode}.{TRACK_SUFFIX}", track, L, track_bins)

    return RefineResult(
        barcode, L, final_len, reads_in_window, reads_used,
        round(agree_sum / covered, 4) if covered else 0.0,
        round(min_ag, 4) if covered else 0.0,
        round(depth_sum / covered, 1) if covered else 0.0,
        subs, inserted_bp, deleted_bp, trimmed, low, covered=covered,
        status="ok" if reads_used else "no_reads", output=out_path,
    )


def write_summary(path: Path, results: list[RefineResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tdraft_length\tlength\treads_in_window\treads_used\tmean_agreement\t"
                 "min_agreement\tmean_depth\tsubs\tinserted_bp\tdeleted_bp\ttrimmed\t"
                 "low_agreement\tcovered\tstatus\n")
        for r in results:
            dl = "" if r.draft_length is None else str(r.draft_length)
            ln = "" if r.length is None else str(r.length)
            fh.write(f"{r.barcode}\t{dl}\t{ln}\t{r.reads_in_window}\t{r.reads_used}\t"
                     f"{r.mean_agreement}\t{r.min_agreement}\t{r.mean_depth}\t{r.subs}\t"
                     f"{r.inserted_bp}\t{r.deleted_bp}\t{r.trimmed}\t{r.low_agreement}\t"
                     f"{r.covered}\t{r.status}\n")


def run(draft_dir: Path, reads_dir: Path, output_dir: Path, predict_dir: Path,
        *, approx_sizes: dict[str, int] | None = None, **kw) -> list[RefineResult]:
    """Refine every draft FASTA in *draft_dir* against the reads in *reads_dir*."""
    draft_dir, reads_dir, output_dir = Path(draft_dir), Path(reads_dir), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    approx_sizes = approx_sizes or {}
    sizes_path = Path(predict_dir) / "predicted_sizes.tsv"
    predicted = read_predicted_sizes(sizes_path) if sizes_path.exists() else {}
    reads_by_bc = dict(find_barcode_files(reads_dir))

    results: list[RefineResult] = []
    for draft in sorted(draft_dir.glob("*.fasta")):
        bc = draft.stem
        reads = reads_by_bc.get(bc)
        if reads is None:
            results.append(RefineResult(bc, status="no_reads"))
            continue
        results.append(refine_barcode(
            bc, draft, reads, output_dir,
            predicted=predicted.get(bc), approx=approx_sizes.get(bc), **kw))
    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
