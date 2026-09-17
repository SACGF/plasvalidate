"""Mixed-clone / heterogeneity verdict (Feature 04).

A prep with two plasmid species is otherwise averaged into one confident-but-wrong consensus -
a silent, retraction-grade failure. We already align every read to the recovered sequence
(refine/support); here we reuse that to ask: is the minority disagreement *coordinated*?

The distinguisher is **co-segregation**. Random basecall error scatters - each read disagrees
with the consensus at a few *different* positions. A genuine second species concentrates - the
SAME reads carry an alternate base across MANY positions (its species-specific SNPs). So:

  1. find VARIABLE positions: a consistent alternate base held by a substantial minority
     (~20-50%) of >= ``min_depth`` reads;
  2. phase reads across those positions: a read that carries the alternate at >= ``coseg``
     of the variable positions it covers is a "minority-haplotype" read;
  3. call **mixed** only when there are >= ``min_variable`` such positions AND the minority
     haplotype is >= ``min_fraction`` of phased reads (i.e. purity < 1 - min_fraction).

Random error can't produce reads that carry ~all the alternates, so clean clones stay
homogeneous. ``classify`` is pure (no mappy) and unit-tested; ``analyze_barcode`` does the one
alignment pass. Read-length multimodality (predict.find_candidate_peaks) is an independent
corroborating signal, recorded but not required.
"""

from __future__ import annotations

import logging
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from ..fastq import find_barcode_files, iter_records
from ._align import best_alignment

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "heterogeneity_summary.tsv"
_BASES = "ACGT"


@dataclass(frozen=True)
class HetParams:
    min_depth: int = 5           # a variable position needs at least this many reads
    minor_lo: float = 0.20       # candidate second-species SNP: alt fraction in [lo, hi]
    minor_hi: float = 0.50
    min_variable: int = 3        # need this many co-segregating positions to call mixed
    min_covered: int = 3         # a read must cover this many variable positions to be phased
    coseg: float = 0.80          # a minority-haplotype read carries alt at >= this fraction of them
    min_fraction: float = 0.10   # the minority haplotype must be at least this share of reads
    min_minority_reads: int = 2  # >=2 reads must co-segregate: a single noisy read is not a clone
    max_coverage: float = 300.0  # cap the alignment pass (0 = no cap); detection needs few reads
    # read-alignment gate (shared spirit with refine/support)
    min_mapq: int = 0
    min_identity: float = 0.90
    min_read_frac: float = 0.80


@dataclass
class HetResult:
    barcode: str
    verdict: str = "homogeneous"     # homogeneous | mixed | undetermined
    minority_fraction: float = 0.0   # estimated share of the minority species (0..0.5)
    purity: float = 1.0              # 1 - minority_fraction
    n_variable: int = 0              # co-segregating variable positions found
    reads_phased: int = 0
    n_peaks: int = 1                 # read-length histogram peaks (independent corroboration)
    status: str = "ok"               # ok | no_seq | no_reads

    @property
    def label(self) -> str:
        if self.verdict != "mixed":
            return "homogeneous"
        maj = 1.0 - self.minority_fraction
        return f"mixed (~{maj * 100:.0f}% : {self.minority_fraction * 100:.0f}%)"


def find_variable_positions(counts, consensus: str, p: HetParams):
    """Positions where a consistent alternate base is held by a ``minor_lo``..``minor_hi``
    minority of >= ``min_depth`` reads. Returns ``[(pos, alt_base), ...]``."""
    out = []
    for pos, c in enumerate(counts):
        depth = sum(c.values())
        if depth < p.min_depth:
            continue
        cons = consensus[pos] if pos < len(consensus) else None
        alts = [(b, n) for b, n in c.items() if b != cons and b in _BASES]
        if not alts:
            continue
        alt_base, alt_n = max(alts, key=lambda x: x[1])
        frac = alt_n / depth
        if p.minor_lo <= frac <= p.minor_hi:
            out.append((pos, alt_base))
    return out


def _phase(variable, reads, p: HetParams):
    """Fraction of phased reads that belong to the MINORITY haplotype (carry the alternate at
    >= ``coseg`` of the variable positions they cover). Returns ``(minority_fraction,
    reads_phased)``. Only reads covering >= ``min_covered`` variable positions are phased."""
    vmap = {pos: alt for pos, alt in variable}
    vpos = list(vmap)
    minority = phased = 0
    for r_st, r_en, mm in reads:
        covered = [pos for pos in vpos if r_st <= pos < r_en]
        if len(covered) < p.min_covered:
            continue
        phased += 1
        alt_hits = sum(1 for pos in covered if mm.get(pos) == vmap[pos])
        if alt_hits / len(covered) >= p.coseg:
            minority += 1
    if phased == 0:
        return 0.0, 0
    return minority / phased, phased


def classify(barcode: str, consensus: str, counts, reads, p: HetParams,
             n_peaks: int = 1) -> HetResult:
    """Pure heterogeneity verdict from the per-position base counts + per-read mismatch data.

    ``counts``: list of ``{base: n}`` per consensus position. ``reads``: list of
    ``(r_st, r_en, {pos: alt_base})`` - each read's aligned span and the positions where it
    differs from the consensus. No mappy: unit-testable directly."""
    if not reads:
        # Zero aligned reads: we could not assess this prep at all. Report 'undetermined'
        # explicitly rather than defaulting to a clean 'homogeneous' verdict - a silent
        # false-clean that would pass an unvalidated barcode off as a single clone.
        return HetResult(barcode, verdict="undetermined", n_peaks=n_peaks, status="no_reads")
    variable = find_variable_positions(counts, consensus, p)
    res = HetResult(barcode, n_variable=len(variable), n_peaks=n_peaks)
    if len(variable) < p.min_variable:
        return res                                   # too few coordinated positions -> clean
    frac, phased = _phase(variable, reads, p)
    res.reads_phased = phased
    res.minority_fraction = round(frac, 3)
    res.purity = round(1.0 - frac, 3)
    # Require the minority haplotype to carry >= min_minority_reads: at low local depth a
    # single noisy read (its error-riddled tail hitting a few positions) otherwise reaches
    # min_fraction (1/5 = 0.20) and manufactures a false "mixed clone" call.
    minority_reads = round(frac * phased)
    if phased and frac >= p.min_fraction and minority_reads >= p.min_minority_reads:
        res.verdict = "mixed"
    return res


def _load_single_fasta(path: Path) -> str:
    seq = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq).upper()


def analyze_barcode(barcode: str, final_fasta: Path, reads_path: Path, out_dir: Path,
                    p: HetParams | None = None, n_peaks: int = 1) -> HetResult:
    """One alignment pass over the reads vs the FINAL consensus: build per-position base
    counts + per-read mismatch sets, then classify. Aligns to the SINGLE consensus (SNP
    phasing doesn't need the circular double); reads are taken until the coverage cap."""
    p = p or HetParams()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    consensus = _load_single_fasta(Path(final_fasta))
    L = len(consensus)
    if L == 0:
        return HetResult(barcode, status="no_seq")

    import mappy  # lazy - worker env only
    aligner = mappy.Aligner(seq=consensus, preset="map-ont")
    if not aligner:
        return HetResult(barcode, verdict="undetermined", status="no_reads")

    counts = [Counter() for _ in range(L)]
    reads: list = []
    covered_bp = 0
    cap_bp = p.max_coverage * L if (p.max_coverage and p.max_coverage > 0) else None
    for rec in iter_records(reads_path):
        q0 = rec.seq.upper()
        qlen = len(q0) or 1
        # one map() call (both strands); a reverse hit returns the reverse-complemented query
        # so its bases are walked in the aligned orientation.
        picked = best_alignment(aligner, q0, qlen, min_mapq=p.min_mapq,
                                min_identity=p.min_identity, min_read_frac=p.min_read_frac)
        if picked is None:
            continue
        best, q, r, qi = picked
        mm: dict = {}
        for length, op in best.cigar:
            if op == 0:                              # M
                for i in range(length):
                    pos = r + i
                    if 0 <= pos < L:
                        b = q[qi + i]
                        if b in _BASES:
                            counts[pos][b] += 1
                            if b != consensus[pos]:
                                mm[pos] = b
                r += length
                qi += length
            elif op == 1:                            # I
                qi += length
            elif op in (2, 3):                       # D/N
                r += length
        reads.append((best.r_st, best.r_en, mm))
        covered_bp += best.q_en - best.q_st
        if cap_bp is not None and covered_bp >= cap_bp:
            break

    return classify(barcode, consensus, counts, reads, p, n_peaks=n_peaks)


def write_summary(path: Path, results: list[HetResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tverdict\tminority_fraction\tpurity\tn_variable\treads_phased\t"
                 "n_peaks\tstatus\n")
        for r in results:
            fh.write(f"{r.barcode}\t{r.verdict}\t{r.minority_fraction}\t{r.purity}\t"
                     f"{r.n_variable}\t{r.reads_phased}\t{r.n_peaks}\t{r.status}\n")


def run(final_dir: Path, reads_dir: Path, output_dir: Path, *, params: HetParams | None = None,
        peaks_by_bc: dict[str, int] | None = None) -> list[HetResult]:
    """Heterogeneity verdict for every final FASTA in *final_dir* against *reads_dir*."""
    final_dir, reads_dir, output_dir = Path(final_dir), Path(reads_dir), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    reads_by_bc = dict(find_barcode_files(reads_dir))
    peaks_by_bc = peaks_by_bc or {}

    results: list[HetResult] = []
    for fa in sorted(final_dir.glob("*.fasta")):
        bc = fa.stem
        reads = reads_by_bc.get(bc)
        if reads is None:
            results.append(HetResult(bc, verdict="undetermined", status="no_reads"))
            continue
        results.append(analyze_barcode(bc, fa, reads, output_dir, params,
                                       n_peaks=peaks_by_bc.get(bc, 1)))
    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
