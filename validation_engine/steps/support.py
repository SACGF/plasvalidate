"""Per-base read support against the FINAL consensus — data for the report's base-support viewer.

Realigns the reads to the *published* sequence (reorient output if it ran, else the Medaka
polish) and records, at every final-sequence position, how many reads support each of A/C/G/T
plus the covering depth. Because it pileups against the SAME sequence shown in the report, the
per-base support lines up exactly with the consensus letters, the circular map, and the
annotations — so the viewer can overlay all three in one coordinate system. Runs at the very
end of the pipeline (after reorient/annotate), reusing the read-anchored consensus's strict,
both-orientation alignment gate so only reads that align highly are counted.

Deep barcodes (5,000-20,000x) don't need every read for this view: ``max_depth`` (default
2000x) takes an EVEN sample across the whole read file (every k-th read, so early and late
reads are both represented) sized to about that depth. On six benchmark barcodes a 2000x
sample changed no called base and moved per-base agreement by at most 1.5 points, at a
fraction of the time. The summary records how many reads were sampled so the report can
say so. ``max_depth=0`` counts every read. The per-base counting is vectorised with numpy
(same counts as the per-base Python loop it replaced).
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..fastq import find_barcode_files, iter_records
from ..tsv import read_tsv
from ._align import best_alignment

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "support_summary.tsv"
TRACK_SUFFIX = "base_support.tsv"
_BIDX = {"A": 0, "C": 1, "G": 2, "T": 3}
# byte -> base index (0-3) for A/C/G/T, 4 for anything else (N, IUPAC): not counted.
_LUT = np.full(256, 4, dtype=np.int8)
for _ch, _i in _BIDX.items():
    _LUT[ord(_ch)] = _i


@dataclass
class SupportResult:
    barcode: str
    length: int = 0
    reads_total: int = 0                # all reads in the barcode's read file
    reads_used: int = 0                 # reads that aligned highly to the final sequence
    mean_depth: float = 0.0
    reads_sampled: int = 0              # reads actually aligned (= reads_total unless capped)
    max_depth: float = 0.0              # the depth cap applied (0 = every read)
    status: str = "ok"                  # ok | no_seq | no_reads
    output: Path | None = None


def _load_single_fasta(path: Path) -> str:
    seq = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq).upper()


def _pileup_chunk(aligner, records, L, min_mapq, min_identity, min_read_frac, buf):
    """Pile up one chunk of reads into local ``(counts, dels, reads_used, reads_total)``
    numpy arrays. Runs on a worker thread with its OWN ``mappy.ThreadBuffer`` (``buf``) and
    local arrays, so no locking is needed - the caller merges the locals. ``mappy.map``
    releases the GIL during the C-level alignment, so these threads genuinely run the
    (dominant) alignment work in parallel."""
    counts = np.zeros((L, 4), dtype=np.int64)       # A/C/G/T matches per final position
    dels = np.zeros(L, dtype=np.int64)
    reads_used = reads_total = 0
    for rec in records:
        reads_total += 1
        q0 = rec.seq.upper()
        qlen = len(q0) or 1
        # best HIGH-QUALITY alignment; one map() call tries both strands, and a reverse hit
        # returns the reverse-complemented query so its bases are walked in the orientation
        # that actually aligned.
        picked = best_alignment(aligner, q0, qlen, min_mapq=min_mapq,
                                min_identity=min_identity, min_read_frac=min_read_frac, buf=buf)
        if picked is None:
            continue
        best, q, r, qi = picked
        reads_used += 1
        qb = np.frombuffer(q.encode("ascii", "replace"), dtype=np.uint8)
        # Reference is doubled (seq+seq) for circular wrap, so a tandem-dimer read spans
        # ~2L and would vote twice at every (r % L) position, inflating base support. Cap
        # each read to one pass over the circle (span_cap reference bases), keeping a
        # seam-spanning monomer (span == L) intact while dropping a dimer's second copy.
        # Within that single pass every final position is touched at most once, so the
        # fancy-indexed += below never sees a repeated index.
        r_start = r
        ref_span = sum(ln for ln, op in best.cigar if op in (0, 2, 3))
        span_cap = min(ref_span, L)
        for length, op in best.cigar:
            if (r - r_start) >= span_cap:
                break
            if op == 0:                             # M: read base votes for this position
                take = min(length, span_cap - (r - r_start))
                pos = (np.arange(r, r + take) % L)
                b = _LUT[qb[qi:qi + take]]
                ok = b < 4
                counts[pos[ok], b[ok]] += 1
                r += length
                qi += length
            elif op == 1:                           # I: read has extra bases (no final slot)
                qi += length
            elif op in (2, 3):                      # D/N: read skips these final bases
                take = min(length, span_cap - (r - r_start))
                dels[np.arange(r, r + take) % L] += 1
                r += length
    return counts, dels, reads_used, reads_total


def _read_totals(reads_path: Path) -> "tuple[int, int] | None":
    """(reads, bases) for *reads_path* from the trim stage's stats.tsv, which counted exactly
    this file (reads_out/bases_out). None when it isn't there, e.g. a stand-alone run."""
    stats = Path(reads_path).parent / "stats.tsv"
    if not stats.exists():
        return None
    barcode = Path(reads_path).name.split(".")[0]
    try:
        header, rows = read_tsv(stats)
        col = {name: i for i, name in enumerate(header)}
        bc_i, r_i, b_i = col["barcode"], col["reads_out"], col["bases_out"]
        for row in rows:
            if len(row) > max(bc_i, r_i, b_i) and row[bc_i] == barcode:
                return int(row[r_i]), int(row[b_i])
    except (OSError, KeyError, ValueError, IndexError):
        return None
    return None


def _even_sample(reads_path: Path, L: int, max_depth: float):
    """Every-k-th-read sampler sized to ~``max_depth`` x of an ``L`` bp sequence, and the
    read-file totals. Returns ``(keep, reads_total)`` where ``keep(i)`` says whether read
    ``i`` (0-based, file order) is used. With no cap it does no counting at all and returns
    ``reads_total=None`` (the pileup counts them instead); with a cap it reads the totals
    from the trim stats (same file, already counted) and only falls back to a counting pass
    when those aren't available."""
    if not max_depth or max_depth <= 0 or L <= 0:
        return (lambda i: True), None
    totals = _read_totals(reads_path)
    if totals is not None:
        total_reads, total_bases = totals
    else:
        total_reads = total_bases = 0
        for rec in iter_records(reads_path):
            total_reads += 1
            total_bases += rec.length
    if total_bases <= max_depth * L:
        return (lambda i: True), total_reads
    k = math.ceil(total_bases / (max_depth * L))
    return (lambda i: i % k == 0), total_reads


def _merge(counts, dels, lc, ld):
    """Add a chunk's local (lc, ld) into the running (counts, dels)."""
    counts += lc
    dels += ld


def _medaka_changed(aligner, seq: str, L: int, draft_fasta: Path, *,
                    min_mapq: int, min_identity: float, min_read_frac: float, buf) -> list[int]:
    """Per-final-position flag: 1 where the FINAL (published) base differs from the pre-Medaka
    draft base, i.e. a substitution Medaka introduced. The draft is aligned to the FINAL with
    the SAME doubled-circular aligner as the pileup, so rotation/orientation are handled, and
    only a high-quality alignment is used. Only base substitutions are flagged (not indels).
    Best-effort: any failure returns all-zero, never raising - the counts still render."""
    md = [0] * L
    try:
        draft = _load_single_fasta(Path(draft_fasta))
    except OSError:
        return md
    if not draft:
        return md
    picked = best_alignment(aligner, draft, len(draft) or 1, min_mapq=min_mapq,
                            min_identity=min_identity, min_read_frac=min_read_frac, buf=buf)
    if picked is None:
        return md
    best, q, r, qi = picked
    r_start = r
    ref_span = sum(ln for ln, op in best.cigar if op in (0, 2, 3))
    span_cap = min(ref_span, L)                      # one pass over the circle (mirrors the pileup)
    for length, op in best.cigar:
        if (r - r_start) >= span_cap:
            break
        if op == 0:                                  # M: compare draft base vs final base
            take = min(length, span_cap - (r - r_start))
            for i in range(take):
                db = q[qi + i]
                fb = seq[(r + i) % L]
                if db in _BIDX and fb in _BIDX and db != fb:
                    md[(r + i) % L] = 1
            r += length
            qi += length
        elif op == 1:                                # I: draft-only bases (no final slot)
            qi += length
        elif op in (2, 3):                           # D/N: draft skips these final bases
            r += length
    return md


def pileup_barcode(
    barcode: str,
    final_fasta: Path,
    reads_path: Path,
    out_dir: Path,
    *,
    min_mapq: int = 20,
    min_identity: float = 0.9,
    min_read_frac: float = 0.8,
    threads: int = 1,
    draft_fasta: Path | None = None,
    max_depth: float = 0.0,
) -> SupportResult:
    """Realign **every** read to *final_fasta* and count, per final position, how many reads
    carry each base (+ how many delete it). This is a true pileup — fragment reads are counted
    too, not just full-length ones — so the per-base support reflects ALL the reads covering
    each position. Only reads that align **highly** contribute — mapping quality >=
    ``min_mapq``, identity >= ``min_identity``, and at least ``min_read_frac`` of the read
    aligned — so chimeric/contaminant reads don't skew it. Writes a per-base track:
    ``pos  base  depth  A  C  G  T``.

    Realigning every read is the cost, so with ``threads`` > 1 reads are striped across a
    thread pool (each with its own ``mappy.ThreadBuffer``); ``mappy.map`` drops the GIL during
    the C alignment, so this scales. Reads are streamed in bounded batches, so memory stays flat
    regardless of read count. The result is identical to the serial pileup (addition is
    order-independent)."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    seq = _load_single_fasta(Path(final_fasta))
    L = len(seq)
    if L == 0:
        return SupportResult(barcode, status="no_seq")

    import mappy  # lazy — worker env only
    aligner = mappy.Aligner(seq=seq + seq, preset="map-ont")   # doubled for circular wrap
    if not aligner:
        return SupportResult(barcode, L, status="no_reads")

    # Which final bases Medaka changed from the pre-polish draft (for the report's flag). Cheap:
    # one extra alignment of the single draft sequence, reusing the pileup's circular aligner.
    md = ([0] * L)
    if draft_fasta is not None:
        md = _medaka_changed(aligner, seq, L, Path(draft_fasta), min_mapq=min_mapq,
                             min_identity=min_identity, min_read_frac=min_read_frac,
                             buf=mappy.ThreadBuffer())

    counts = np.zeros((L, 4), dtype=np.int64)       # A/C/G/T matches per final position
    dels = np.zeros(L, dtype=np.int64)              # reads deleting each final position
    reads_sampled = reads_used = 0
    nthreads = max(1, threads)
    keep, reads_total = _even_sample(Path(reads_path), L, max_depth)
    sampled = (rec for i, rec in enumerate(iter_records(reads_path)) if keep(i))

    if nthreads == 1:
        lc, ld, reads_used, reads_sampled = _pileup_chunk(
            aligner, sampled, L, min_mapq, min_identity, min_read_frac, None)
        _merge(counts, dels, lc, ld)
    else:
        # Stripe each bounded batch of reads across a thread pool (each thread has its own
        # ThreadBuffer + local arrays), then merge - so memory stays flat and the alignment
        # (which drops the GIL) runs in parallel.
        from concurrent.futures import ThreadPoolExecutor
        bufs = [mappy.ThreadBuffer() for _ in range(nthreads)]
        batch_size = 4096 * nthreads

        def _flush(recs, executor):
            nonlocal reads_used, reads_sampled
            stripes = [(recs[i::nthreads], bufs[i]) for i in range(nthreads)]
            for lc, ld, lu, lt in executor.map(
                    lambda a: _pileup_chunk(aligner, a[0], L, min_mapq, min_identity,
                                            min_read_frac, a[1]), stripes):
                _merge(counts, dels, lc, ld)
                reads_used += lu
                reads_sampled += lt

        with ThreadPoolExecutor(max_workers=nthreads) as executor:
            pending: list = []
            for rec in sampled:
                pending.append(rec)
                if len(pending) >= batch_size:
                    _flush(pending, executor)
                    pending = []
            if pending:
                _flush(pending, executor)

    if reads_total is None:                          # uncapped: every read was piled up
        reads_total = reads_sampled
    out_path = out_dir / f"{barcode}.{TRACK_SUFFIX}"
    depth_sum = 0.0
    covered = 0
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("pos\tbase\tdepth\tA\tC\tG\tT\tmd\n")
        for pos, (a, c, g, t) in enumerate(counts.tolist()):
            depth = a + c + g + t + int(dels[pos])  # reads present at this column
            if depth:
                covered += 1
                depth_sum += depth
            fh.write(f"{pos}\t{seq[pos]}\t{depth}\t{a}\t{c}\t{g}\t{t}\t{md[pos]}\n")

    return SupportResult(
        barcode, L, reads_total, reads_used,
        round(depth_sum / covered, 1) if covered else 0.0,
        status="ok" if reads_used else "no_reads", output=out_path,
        reads_sampled=reads_sampled, max_depth=max_depth or 0.0,
    )


def write_summary(path: Path, results: list[SupportResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tlength\treads_total\treads_used\tmean_depth\tstatus\t"
                 "reads_sampled\tmax_depth\n")
        for r in results:
            fh.write(f"{r.barcode}\t{r.length}\t{r.reads_total}\t{r.reads_used}\t"
                     f"{r.mean_depth}\t{r.status}\t{r.reads_sampled}\t{r.max_depth:g}\n")


def run(final_dir: Path, reads_dir: Path, output_dir: Path, *,
        draft_dir: Path | None = None, **kw) -> list[SupportResult]:
    """Pileup every final FASTA in *final_dir* against the reads in *reads_dir*. When
    *draft_dir* (the pre-Medaka draft, e.g. the refine/reconcile output) is given, each
    barcode's final bases are also compared to its draft so the report can flag the ones
    Medaka changed."""
    final_dir, reads_dir, output_dir = Path(final_dir), Path(reads_dir), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    reads_by_bc = dict(find_barcode_files(reads_dir))
    draft_dir = Path(draft_dir) if draft_dir else None

    results: list[SupportResult] = []
    for fa in sorted(final_dir.glob("*.fasta")):
        bc = fa.stem
        reads = reads_by_bc.get(bc)
        if reads is None:
            results.append(SupportResult(bc, status="no_reads"))
            continue
        draft_fa = next(iter(sorted(draft_dir.glob(f"{bc}*.fasta"))), None) if draft_dir else None
        results.append(pileup_barcode(bc, fa, reads, output_dir, draft_fasta=draft_fa, **kw))
    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
