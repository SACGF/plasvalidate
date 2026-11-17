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

from bisect import bisect_left
from collections import Counter

import itertools
import logging
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..fastq import (even_sample, find_barcode_files, hash_ordered_reads, iter_records,
                     read_hash, read_totals, totals)
from ..split_sites import BIG_INDEL, SplitSite, decode_sites, encode_sites, split_sites  # noqa: F401
from .. import read_alignments
from ._align import best_alignment, pick_best

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "support_summary.tsv"
TRACK_SUFFIX = "base_support.tsv"
RUNS_SUFFIX = "indel_runs.tsv"     # per-read lengths of the stretches differences sit in
HOMOPOLYMER_SUFFIX = "homopolymers.tsv"   # per-read lengths of every long homopolymer
REPEATS_SUFFIX = "repeats.tsv"     # per-read lengths of every tandem repeat array (repeats.py)
# Runs this long or longer are measured read by read, for QC's run-length check: where
# nanopore reads (hac above all) miscount a run, and a consensus one base off can otherwise
# pass unseen. From 4 since 1.3.3 (6 before): a run of 5 or 6 delivered a base short was
# never measured (scripts/benchmark/homopolymer).
HOMOPOLYMER_CHECK_MIN = 4
# The long runs: those the size range allows a miscount of (homopolymers.size_range), as
# measured up to 1.3.2.
HOMOPOLYMER_MEASURE_MIN = 6
# Each run is also measured with this many bases either side (the wide_ columns): a base lost
# or gained just beside a run, where reads of the run blur into its neighbours (FBC27737
# barcode90's ATCTCCCCCC delivered as ATTCCCCCC), shows there and not in the run alone.
HOMOPOLYMER_WIDE_PAD = 2


def _homopolymer_spans(seq: str, min_run: int = HOMOPOLYMER_CHECK_MIN):
    """Every run of *min_run* or more identical bases in *seq*, as (lo, hi, base), 0-based and
    inclusive. The plasmid is circular: a run across base 1 (lo > hi) is one run, the last
    one listed. A plasmid with no origin is turned to start at its longest A or T run
    (reorient's canonical frame), so its poly-A tail is just such a run."""
    out, i, n = [], 0, len(seq)
    if n == 0 or len(set(seq)) == 1:
        return out
    while i < n:
        j = i
        while j + 1 < n and seq[j + 1] == seq[i]:
            j += 1
        if j - i + 1 >= min_run and seq[i] in "ACGT" and i > 0 and j < n - 1:
            out.append((i, j, seq[i]))
        i = j + 1
    head = next(k for k in range(n) if seq[k] != seq[0])            # bases at the start
    tail = next(k for k in range(n) if seq[n - 1 - k] != seq[-1])   # and at the end
    if seq[0] in "ACGT":
        if seq[0] == seq[-1]:
            if head + tail >= min_run:
                out.append((n - tail, head - 1, seq[0]))            # one run, across base 1
        else:
            if head >= min_run:
                out.insert(0, (0, head - 1, seq[0]))
    if seq[-1] in "ACGT" and seq[0] != seq[-1] and tail >= min_run:
        out.append((n - tail, n - 1, seq[-1]))
    return out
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
    # positions where a share of the reads carries another base (see split_sites.py)
    split_sites: list[SplitSite] = field(default_factory=list)


def _load_single_fasta(path: Path) -> str:
    seq = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq).upper()


def _pileup_chunk(aligner, records, L, min_mapq, min_identity, min_read_frac, buf, spans=(),
                  mapped=False, kept=None):
    """Pile up one chunk of reads into local ``(counts, dels, ins, runs, reads_used,
    reads_total)``. *spans* are stretches of the final sequence (0-based, inclusive; empty when
    lo == hi + 1) whose length is measured in each read, between the bases either side: *runs*
    holds a Counter of those lengths per span.
    numpy arrays. Runs on a worker thread with its OWN ``mappy.ThreadBuffer`` (``buf``) and
    local arrays, so no locking is needed - the caller merges the locals. ``mappy.map``
    releases the GIL during the C-level alignment, so these threads genuinely run the
    (dominant) alignment work in parallel. With *mapped*, each of *records* is
    ``(upper-cased read, its hits)``, mapped already (see pileup_barcode's ``passes``).
    *kept*, a list, gets ``(start, strand, cigar)`` of each read used (read_alignments)."""
    # the first axis is the read's strand (0 forward, 1 reverse): split_sites keeps only what
    # both strands carry
    counts = np.zeros((2, L, 4), dtype=np.int64)    # A/C/G/T matches per final position
    dels = np.zeros((2, L), dtype=np.int64)
    # reads with extra bases after it: [any, BIG_INDEL or more] (split_sites reads both)
    ins = np.zeros((2, L, 2), dtype=np.int64)
    runs = [Counter() for _ in spans]
    # each span's two flanking bases, at both copies of the doubled reference, sorted, so a
    # match block finds the flanks it covers by bisection
    targets = sorted((pos + off, k, side)
                     for k, (lo, hi) in enumerate(spans)
                     for side, pos in ((0, (lo - 1) % L), (1, (hi + 1) % L))
                     for off in (0, L))
    tpos = [t[0] for t in targets]
    reads_used = reads_total = 0
    for rec in records:
        reads_total += 1
        if mapped:
            q0, hits = rec
        else:
            q0 = rec.seq.upper()
            hits = aligner.map(q0, buf=buf)
        qlen = len(q0) or 1
        # best HIGH-QUALITY alignment; one map() call tries both strands, and a reverse hit
        # returns the reverse-complemented query so its bases are walked in the orientation
        # that actually aligned (best_alignment, from hits mapped here or already).
        picked = pick_best(hits, q0, qlen, min_mapq=min_mapq,
                           min_identity=min_identity, min_read_frac=min_read_frac)
        if picked is None:
            continue
        best, q, r, qi = picked
        reads_used += 1
        if kept is not None:
            kept.append((r, best.strand, best.cigar))
        st = 0 if best.strand == 1 else 1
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
        at = [[None, None] for _ in spans]          # the read index at each span's flanks
        for length, op in best.cigar:
            if (r - r_start) >= span_cap:
                break
            if op == 0:                             # M: read base votes for this position
                take = min(length, span_cap - (r - r_start))
                pos = (np.arange(r, r + take) % L)
                b = _LUT[qb[qi:qi + take]]
                ok = b < 4
                counts[st, pos[ok], b[ok]] += 1
                if targets:
                    for j in range(bisect_left(tpos, r), bisect_left(tpos, r + take)):
                        t, k, side = targets[j]
                        # the base after a span only once the base before it is passed: a
                        # run across base 1 has its "after" flank first in the reference
                        if at[k][side] is None and (side == 0 or at[k][0] is not None):
                            at[k][side] = qi + (t - r)
                r += length
                qi += length
            elif op == 1:                           # I: read has extra bases (no final slot):
                if r > r_start:                     # counted after the base before them
                    ins[st, (r - 1) % L, 0] += 1
                    if length >= BIG_INDEL:
                        ins[st, (r - 1) % L, 1] += 1
                qi += length
            elif op in (2, 3):                      # D/N: read skips these final bases
                take = min(length, span_cap - (r - r_start))
                dels[st, np.arange(r, r + take) % L] += 1
                r += length
        for k, (qa, qz) in enumerate(at):
            if qa is not None and qz is not None and qz > qa:
                runs[k][qz - qa - 1] += 1
    return counts, dels, ins, runs, reads_used, reads_total


# Shared with polish (which caps Medaka's depth the same way); see fastq.even_sample.
_read_totals = read_totals
_even_sample = even_sample


def _merge(counts, dels, ins, runs, lc, ld, li, lr):
    """Add a chunk's local (lc, ld, li, lr) into the running (counts, dels, ins, runs)."""
    counts += lc
    dels += ld
    ins += li
    for total, part in zip(runs, lr):
        total.update(part)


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
    spans: list[tuple[int, int]] | None = None,
    passes: list = (),
    observers: list = (),
    cut_site: str | None = None,
    design_fasta: Path | None = None,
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
    order-independent).

    *passes* are the read checks that walk the same reads against the same doubled sequence
    (heterogeneity.HetPass, structural.StructuralPass): each read is then mapped once, its
    hits handed to the pileup and to every pass still taking reads, in hash order, and the
    walk goes on past the pileup's own cap while a pass wants more. The reads are then always
    met in hash order: the pileup's sums are the same in any order. A pass is marked
    ``finished`` when it has had every read it would have taken on its own walk.

    *observers* are told of every read the walk maps, ``observer(record, upper-cased read,
    hits)``, and never make it go further or change what it does with a read: the
    second-plasmid step takes the placements of the reads it meets first from one
    (second_plasmid.Placements) instead of mapping them again.

    With a *cut_site* (an enzyme's name or a sequence), the reads piled up are also counted by
    where their alignments end (linearisation.py, information only) into
    ``<barcode>.linearisation.tsv``; *design_fasta*, the design the barcode was checked
    against, says whether a site missing from the delivered sequence is in the design."""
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

    # per strand, as _pileup_chunk counts them (0 forward, 1 reverse); summed below
    counts = np.zeros((2, L, 4), dtype=np.int64)    # A/C/G/T matches per final position
    dels = np.zeros((2, L), dtype=np.int64)         # reads deleting each final position
    # reads with extra bases after it: [any, BIG_INDEL or more] (split_sites reads both)
    ins = np.zeros((2, L, 2), dtype=np.int64)
    spans = list(spans or [])
    homopolymers = _homopolymer_spans(seq)
    from ..repeats import find_arrays
    arrays = find_arrays(seq)
    pad = HOMOPOLYMER_WIDE_PAD
    wide = [((lo - pad) % L, (hi + pad) % L) for lo, hi, _ in homopolymers]
    measured = (spans + [(lo, hi) for lo, hi, _ in homopolymers]
                + [(a.start, a.end) for a in arrays] + wide)
    runs = [Counter() for _ in measured]            # each span's length, read by read
    linear = None                                   # the cut site's tally, when one is given
    if cut_site:
        from .. import linearisation
        design = (_load_single_fasta(Path(design_fasta))
                  if design_fasta is not None and Path(design_fasta).is_file() else None)
        try:
            linear = linearisation.measure(barcode, seq, linearisation.parse_cut_site(cut_site),
                                           design)
        except ValueError as exc:   # checked where it is given; information only, so never fatal
            log.warning("%s: linearisation not measured: %s", barcode, exc)
    reads_sampled = reads_used = 0
    nthreads = max(1, threads)
    # With a cap the reads are met in hash order and the pileup stops once it holds max_depth
    # x L aligned bases (its depth), so the same reads in any order give the same pileup and
    # host DNA in the reads doesn't thin it: a share of all the bases gave a run that was half
    # host half the depth. It stops only at fixed steps of the hash (a sixteenth of what the
    # cap would need if every base were plasmid), where every read below has been piled up
    # whatever the batching or thread count.
    cap_bp = max_depth * L if max_depth and max_depth > 0 else 0
    reads_total = step = None
    if cap_bp:
        reads_total, total_bases = totals(Path(reads_path))
        if total_bases > cap_bp:
            step = max(cap_bp / total_bases / 16, 1 / 4096)
    passes = list(passes)
    reads = iter(hash_ordered_reads(Path(reads_path), L, max_depth) if (step or passes)
                 else iter_records(reads_path))

    # Stripe each bounded batch of reads across a thread pool (each thread has its own
    # ThreadBuffer + local arrays), then merge - so memory stays flat and the alignment
    # (which drops the GIL) runs in parallel.
    from concurrent.futures import ThreadPoolExecutor
    from contextlib import closing, nullcontext
    # one buffer per thread, a single thread too: without one, map() makes and frees a
    # buffer for every read, about half as much again as the alignment of a 7 kb read
    bufs = [mappy.ThreadBuffer() for _ in range(nthreads)]
    batch_size = 4096 * nthreads
    observers = list(observers)
    walk_buf = mappy.ThreadBuffer() if (passes or observers) else None

    def _taking():
        return [p for p in passes if not p.done]

    def _hits(q0, buf, cs):
        return list(aligner.map(q0, buf=buf, cs=cs) if cs else aligner.map(q0, buf=buf))

    def _walk(recs):
        """Map each read once, for the pileup and every pass still taking reads (cs tags
        while one reads them: they are added to the same alignment), in order."""
        for rec in recs:
            q0 = rec.seq.upper()
            taking = _taking()
            hits = _hits(q0, walk_buf, any(p.cs for p in taking))
            for p in taking:
                p.feed(q0, hits)
            for ob in observers:
                ob(rec, q0, hits)
            yield q0, hits

    def _flush(recs, executor):
        nonlocal reads_used, reads_sampled
        mapped = bool(passes or observers)
        if not mapped:
            stripes = [(recs[i::nthreads], bufs[i]) for i in range(nthreads)]
        elif nthreads == 1:
            stripes = [(_walk(recs), None)]
        else:
            # map the batch across the threads, then hand the hits to the passes in order
            cs = any(p.cs for p in _taking())
            maps = list(executor.map(
                lambda a: [_hits(r.seq.upper(), a[1], cs) for r in a[0]],
                [(recs[i::nthreads], bufs[i]) for i in range(nthreads)]))
            pairs = [None] * len(recs)
            for i, part in enumerate(maps):
                for j, hits in enumerate(part):
                    pairs[i + j * nthreads] = (recs[i + j * nthreads].seq.upper(), hits)
            for rec, (q0, hits) in zip(recs, pairs):
                for p in _taking():
                    p.feed(q0, hits)
                for ob in observers:
                    ob(rec, q0, hits)
            stripes = [(pairs[i::nthreads], bufs[i]) for i in range(nthreads)]
        run = executor.map if executor is not None else map
        keeps = [[] for _ in stripes]               # each stripe's alignments, to keep
        for lc, ld, li, lr, lu, lt in run(
                lambda a: _pileup_chunk(aligner, a[0][0], L, min_mapq, min_identity,
                                        min_read_frac, a[0][1], measured, mapped=mapped,
                                        kept=a[1]), zip(stripes, keeps)):
            _merge(counts, dels, ins, runs, lc, ld, li, lr)
            reads_used += lu
            reads_sampled += lt
        for k in keeps:
            if linear is not None and linear.tally is not None:
                linear.tally.add(k)                 # the same reads, by their ends
            aln_writer.add(k)

    # where each read used aligned, kept with the results so any stretch can be measured
    # after the run from the same reads as here (read_alignments, #7); a pileup of every read
    # keeps the read checks' depth of them
    aln_writer = read_alignments.Writer(
        read_alignments.path_for(out_dir, barcode), seq,
        0 if cap_bp else read_alignments.KEEP_DEPTH * L)
    stopped_at = None
    with closing(aln_writer), (ThreadPoolExecutor(max_workers=nthreads) if nthreads > 1
                               else nullcontext()) as executor:
        pending: list = []
        line = step
        for rec in reads:
            if step is not None and read_hash(rec) >= line:
                if pending:
                    _flush(pending, executor)
                    pending = []
                if counts.sum() + dels.sum() >= cap_bp:
                    stopped_at = rec
                    break
                line = (math.floor(read_hash(rec) / step) + 1) * step
            pending.append(rec)
            if len(pending) >= batch_size:
                _flush(pending, executor)
                pending = []
        if pending:
            _flush(pending, executor)
    # The passes cap their own depth, on their own gates: one that wants more reads than the
    # pileup took walks on, from the read the pileup stopped at.
    if _taking():
        rest = reads if stopped_at is None else itertools.chain([stopped_at], reads)
        for _ in _walk(rest):
            if not _taking():
                break
    for p in passes:
        p.finished = True

    if reads_total is None:                          # uncapped: every read was piled up
        reads_total = reads_sampled
    strands = tuple((counts[k].tolist(), dels[k].tolist(), ins[k, :, 0].tolist(),
                     ins[k, :, 1].tolist()) for k in (0, 1))
    counts, dels, ins = counts.sum(axis=0), dels.sum(axis=0), ins.sum(axis=0)
    out_path = out_dir / f"{barcode}.{TRACK_SUFFIX}"
    depth_sum = 0.0
    covered = 0
    rows = counts.tolist()
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("pos\tbase\tdepth\tA\tC\tG\tT\tmd\tins\n")
        for pos, (a, c, g, t) in enumerate(rows):
            depth = a + c + g + t + int(dels[pos])  # reads present at this column
            if depth:
                covered += 1
                depth_sum += depth
            fh.write(f"{pos}\t{seq[pos]}\t{depth}\t{a}\t{c}\t{g}\t{t}\t{md[pos]}"
                     f"\t{int(ins[pos, 0])}\n")

    if spans:
        with open(out_dir / f"{barcode}.{RUNS_SUFFIX}", "w", encoding="utf-8") as fh:
            fh.write("start\tend\treads\tlengths\n")
            for (lo, hi), c in zip(spans, runs):
                fh.write(f"{lo + 1}\t{hi + 1}\t{sum(c.values())}\t"
                         + ";".join(f"{k}:{v}" for k, v in sorted(c.items())) + "\n")
    hp_at, arrays_at = len(spans), len(spans) + len(homopolymers)
    wide_at = arrays_at + len(arrays)
    with open(out_dir / f"{barcode}.{HOMOPOLYMER_SUFFIX}", "w", encoding="utf-8") as fh:
        fh.write("start\tend\tbase\tlength\treads\tlengths"
                 "\twide_start\twide_end\twide_reads\twide_lengths\n")
        for (lo, hi, base), c, (wlo, whi), w in zip(homopolymers, runs[hp_at:arrays_at], wide,
                                                     runs[wide_at:]):
            # (end before start: the run crosses base 1); wide_: the run and
            # HOMOPOLYMER_WIDE_PAD bases either side
            fh.write(f"{lo + 1}\t{hi + 1}\t{base}\t{(hi - lo) % L + 1}\t{sum(c.values())}\t"
                     + ";".join(f"{k}:{v}" for k, v in sorted(c.items()))
                     + f"\t{wlo + 1}\t{whi + 1}\t{sum(w.values())}\t"
                     + ";".join(f"{k}:{v}" for k, v in sorted(w.items())) + "\n")

    if arrays:
        with open(out_dir / f"{barcode}.{REPEATS_SUFFIX}", "w", encoding="utf-8") as fh:
            fh.write("start\tend\tperiod\tcopies\treads\tlengths\n")
            for a, c in zip(arrays, runs[arrays_at:wide_at]):
                fh.write(f"{a.start + 1}\t{a.end + 1}\t{a.period}\t{a.copies:.1f}\t"
                         f"{sum(c.values())}\t"
                         + ";".join(f"{k}:{v}" for k, v in sorted(c.items())) + "\n")

    if linear is not None:
        linearisation.write(linearisation.path_for(out_dir, barcode),
                            linearisation.finish(linear))

    return SupportResult(
        barcode, L, reads_total, reads_used,
        round(depth_sum / covered, 1) if covered else 0.0,
        status="ok" if reads_used else "no_reads", output=out_path,
        reads_sampled=reads_sampled, max_depth=max_depth or 0.0,
        split_sites=(split_sites(seq, rows, dels.tolist(), ins[:, 0].tolist(), ins[:, 1].tolist(),
                                 strands=strands)
                     if reads_used else []),
    )


def write_summary(path: Path, results: list[SupportResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tlength\treads_total\treads_used\tmean_depth\tstatus\t"
                 "reads_sampled\tmax_depth\tsplit_sites\n")
        for r in results:
            fh.write(f"{r.barcode}\t{r.length}\t{r.reads_total}\t{r.reads_used}\t"
                     f"{r.mean_depth}\t{r.status}\t{r.reads_sampled}\t{r.max_depth:g}\t"
                     f"{encode_sites(r.split_sites)}\n")


def _difference_spans(differences_dir: Path | None, barcode: str, final_fasta: Path):
    """The stretches to measure in the reads: those the barcode's differences from its
    reference (the variant step's differences file) sit in."""
    if differences_dir is None:
        return []
    path = Path(differences_dir) / f"{barcode}.differences.tsv"
    if not path.exists():
        return []
    import csv
    from ..reference_support import indel_spans
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return indel_spans(_load_single_fasta(final_fasta), rows)


def run(final_dir: Path, reads_dir: Path, output_dir: Path, *,
        draft_dir: Path | None = None, differences_dir: Path | None = None,
        passes_for=None, observers_for=None, cut_site: str | None = None,
        design_dir: Path | None = None, **kw) -> list[SupportResult]:
    """Pileup every final FASTA in *final_dir* against the reads in *reads_dir*. When
    *draft_dir* (the pre-Medaka draft, e.g. the refine/reconcile output) is given, each
    barcode's final bases are also compared to its draft so the report can flag the ones
    Medaka changed. *passes_for(barcode, final_fasta)* gives the read checks to walk the
    reads with (pileup_barcode's ``passes``), *observers_for(barcode, final_fasta)* those
    to tell of each read mapped (its ``observers``). *cut_site* measures each barcode's
    linearisation there (pileup_barcode's), *design_dir* holding the design each was checked
    against (``<barcode>.reference.fasta``)."""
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
        results.append(pileup_barcode(bc, fa, reads, output_dir, draft_fasta=draft_fa,
                                      spans=_difference_spans(differences_dir, bc, fa),
                                      passes=passes_for(bc, fa) if passes_for else (),
                                      observers=observers_for(bc, fa) if observers_for else (),
                                      cut_site=cut_site,
                                      design_fasta=(Path(design_dir) / f"{bc}.reference.fasta"
                                                    if design_dir else None),
                                      **kw))
    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
