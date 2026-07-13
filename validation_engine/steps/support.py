"""Per-base read support against the FINAL consensus — data for the report's base-support viewer.

Realigns the reads to the *published* sequence (reorient output if it ran, else the Medaka
polish) and records, at every final-sequence position, how many reads support each of A/C/G/T
plus the covering depth. Because it pileups against the SAME sequence shown in the report, the
per-base support lines up exactly with the consensus letters, the circular map, and the
annotations — so the viewer can overlay all three in one coordinate system. Runs at the very
end of the pipeline (after reorient/annotate), reusing the read-anchored consensus's strict,
both-orientation alignment gate so only reads that align highly are counted.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path

from ..fastq import find_barcode_files, iter_records
from .reorient import revcomp

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "support_summary.tsv"
TRACK_SUFFIX = "base_support.tsv"
_BIDX = {"A": 0, "C": 1, "G": 2, "T": 3}


@dataclass
class SupportResult:
    barcode: str
    length: int = 0
    reads_in_window: int = 0
    reads_used: int = 0                 # reads that aligned highly to the final sequence
    mean_depth: float = 0.0
    status: str = "ok"                  # ok | no_seq | no_reads
    output: Path | None = None


def _load_single_fasta(path: Path) -> str:
    seq = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq).upper()


def pileup_barcode(
    barcode: str,
    final_fasta: Path,
    reads_path: Path,
    out_dir: Path,
    *,
    window_lo_frac: float = 0.8,
    window_hi_frac: float = 1.5,
    min_mapq: int = 20,
    min_identity: float = 0.9,
    min_read_frac: float = 0.8,
) -> SupportResult:
    """Realign the full-length-window reads to *final_fasta* and count, per final position,
    how many reads carry each base (+ how many delete it). Only reads that align **highly**
    are counted — mapping quality >= ``min_mapq``, identity >= ``min_identity``, and at least
    ``min_read_frac`` of the read aligned — so partial/chimeric/contaminant reads don't skew
    the per-base support. Writes a per-base track: ``pos  base  depth  A  C  G  T``."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    seq = _load_single_fasta(Path(final_fasta))
    L = len(seq)
    if L == 0:
        return SupportResult(barcode, status="no_seq")

    lo, hi = window_lo_frac * L, window_hi_frac * L
    import mappy  # lazy — worker env only
    aligner = mappy.Aligner(seq=seq + seq, preset="map-ont")   # doubled for circular wrap
    if not aligner:
        return SupportResult(barcode, L, status="no_reads")

    counts = [[0, 0, 0, 0] for _ in range(L)]      # A/C/G/T matches per final position
    dels = [0] * L                                 # reads deleting each final position
    reads_in_window = reads_used = 0
    for rec in iter_records(reads_path):
        if not (lo <= rec.length <= hi):
            continue
        reads_in_window += 1
        q0 = rec.seq.upper()
        qlen = len(q0) or 1
        # best HIGH-QUALITY alignment, forward-strand only, trying both orientations so a
        # reverse read's bases are walked in the orientation that actually aligned.
        best, q = None, q0
        for cand in (q0, revcomp(q0)):
            for h in aligner.map(cand):
                if h.strand != 1 or h.mapq < min_mapq:
                    continue
                if (h.mlen / h.blen if h.blen else 0.0) < min_identity:
                    continue
                if (h.q_en - h.q_st) / qlen < min_read_frac:
                    continue
                if best is None or (h.q_en - h.q_st) > (best.q_en - best.q_st):
                    best, q = h, cand
        if best is None:
            continue
        reads_used += 1
        r, qi = best.r_st, best.q_st
        for length, op in best.cigar:
            if op == 0:                             # M: read base votes for this position
                for i in range(length):
                    j = _BIDX.get(q[qi + i])
                    if j is not None:
                        counts[(r + i) % L][j] += 1
                r += length
                qi += length
            elif op == 1:                           # I: read has extra bases (no final slot)
                qi += length
            elif op in (2, 3):                      # D/N: read skips these final bases
                for i in range(length):
                    dels[(r + i) % L] += 1
                r += length

    out_path = out_dir / f"{barcode}.{TRACK_SUFFIX}"
    depth_sum = 0.0
    covered = 0
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("pos\tbase\tdepth\tA\tC\tG\tT\n")
        for pos in range(L):
            a, c, g, t = counts[pos]
            depth = a + c + g + t + dels[pos]       # reads present at this column
            if depth:
                covered += 1
                depth_sum += depth
            fh.write(f"{pos}\t{seq[pos]}\t{depth}\t{a}\t{c}\t{g}\t{t}\n")

    return SupportResult(
        barcode, L, reads_in_window, reads_used,
        round(depth_sum / covered, 1) if covered else 0.0,
        status="ok" if reads_used else "no_reads", output=out_path,
    )


def write_summary(path: Path, results: list[SupportResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tlength\treads_in_window\treads_used\tmean_depth\tstatus\n")
        for r in results:
            fh.write(f"{r.barcode}\t{r.length}\t{r.reads_in_window}\t{r.reads_used}\t"
                     f"{r.mean_depth}\t{r.status}\n")


def run(final_dir: Path, reads_dir: Path, output_dir: Path, **kw) -> list[SupportResult]:
    """Pileup every final FASTA in *final_dir* against the reads in *reads_dir*."""
    final_dir, reads_dir, output_dir = Path(final_dir), Path(reads_dir), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    reads_by_bc = dict(find_barcode_files(reads_dir))

    results: list[SupportResult] = []
    for fa in sorted(final_dir.glob("*.fasta")):
        bc = fa.stem
        reads = reads_by_bc.get(bc)
        if reads is None:
            results.append(SupportResult(bc, status="no_reads"))
            continue
        results.append(pileup_barcode(bc, fa, reads, output_dir, **kw))
    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
