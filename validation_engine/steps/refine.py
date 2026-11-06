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

import hashlib
import heapq
import itertools
import logging
import re
from array import array
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..fastq import find_barcode_files, iter_records
from ._align import best_alignment
from .predict import read_predicted_sizes

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "refine_summary.tsv"
TRACK_SUFFIX = "agreement_track.tsv"
# Full-resolution per-base read support, written next to the draft. The agreement track above
# is downsampled for the report; polish needs the real per-position numbers to tell whether a
# Medaka substitution contradicts the reads (see polish._guard_medaka_substitutions).
CALLS_SUFFIX = "base_calls.tsv"
_BASES = ("A", "C", "G", "T")
_BIDX = {"A": 0, "C": 1, "G": 2, "T": 3}
# byte -> base index (0-3); 4 = anything else (N, IUPAC), which is not counted. Same table
# and the same vectorised walk the support pileup uses.
_LUT = np.full(256, 4, dtype=np.int8)
for _ch, _i in _BIDX.items():
    _LUT[ord(_ch)] = _i

# Long insertions (e.g. a 100-300 bp block Flye dropped at a contig's circular junction) are
# carried by most reads, but nanopore errors make every copy a slightly different string, so
# the exact-string majority below never fires and the block stays missing. When a clear
# majority of reads insert SOMETHING this long at (about) the same place, insert an abPOA
# consensus of those segments instead; Medaka then polishes it with every read. Short
# insertions keep the exact-string rule, so homopolymer calls are unchanged.
_LONG_INS_MIN = 20          # bp; shorter insertions use the exact-string majority only
_LONG_INS_WINDOW = 10       # bp either side: the aligner can place one insertion a few bp apart
_LONG_INS_KEEP = 400        # segments stored per position (memory bound; all are counted)
_LONG_INS_POA = 60          # segments fed to abPOA, taken around the median length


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


def _long_insertion_sites(L, counts, dels, inserts, long_n, long_segs,
                          min_depth, indel_frac, poa) -> dict[int, str]:
    """Positions where a majority of reads carry a long insertion that no single exact string
    wins, mapped to the abPOA consensus of those segments (see _LONG_INS_MIN)."""
    sites: dict[int, str] = {}
    if not long_n:
        return sites
    taken: set[int] = set()
    for pos in sorted(long_n, key=lambda p: -long_n[p]):
        if pos in taken:
            continue
        window = [p % L for p in range(pos - _LONG_INS_WINDOW, pos + _LONG_INS_WINDOW + 1)]
        n_long = sum(long_n.get(p, 0) for p in window)
        m = counts[pos]
        depth = m[0] + m[1] + m[2] + m[3] + dels[pos]
        if depth >= min_depth and n_long / depth >= indel_frac:
            _, top = inserts[pos].most_common(1)[0]
            if top / depth < indel_frac:              # the exact-string rule won't fire
                segs = sorted((s for p in window for s in long_segs.get(p, [])), key=len)
                mid = len(segs) // 2
                pick = segs[max(0, mid - _LONG_INS_POA // 2):mid + _LONG_INS_POA // 2]
                if poa is None:
                    from .read_consensus import poa_consensus as poa
                cons = poa(pick)
                if cons:
                    sites[pos] = cons
            taken.update(window)
    return sites


# V3 read choice: whole-plasmid reads first, in a fixed pseudo-random order, to
# about this many x of aligned bases on EACH strand. S4 then re-calls every homopolymer of at
# least _HP_RUN from the strand whose per-read run lengths are most concentrated.
_V3_STRAND_X = 600.0
_HP_RUN = 4
_S4_MIN_READS = 20


# Bases of reads held at once while V3 walks the reads in its order (~2 bytes per base).
# Holding every read cost ~2 GB on a 1 Gb barcode; a run usually fills both strands within
# the first pass of this size.
_V3_PASS_BP = 32_000_000


def _v3_records(reads_path: Path, L: int, pass_bp: int = _V3_PASS_BP):
    """The reads of *reads_path* in V3 order: whole-plasmid reads (0.9-1.1x the draft) first,
    then the rest, each group ordered by an MD5 of the read ID (file order on a tie), so the
    choice is the same whatever order the basecaller wrote the reads in, and not a corner of
    the run. A first pass keeps each read's hash and length, and the first whole-plasmid reads
    in order up to *pass_bp* bases; each later pass reads the file again and yields the next
    reads in order, up to about *pass_bp* bases, so memory does not grow with the reads, and a
    caller that stops early (most do, within the first reads) saves the later passes."""
    hi, lo, lengths = array("Q"), array("Q"), array("Q")
    # The first whole-plasmid reads, as a heap with the last in order on top. A read is let in
    # only before the first one let go, so what is left is exactly the start of the order.
    first: list = []
    first_bp, cutoff = 0, None
    for i, rec in enumerate(iter_records(reads_path)):
        digest = hashlib.md5((rec.header[1:].split()[0] if rec.header else "").encode()).digest()
        key = (int.from_bytes(digest[:8], "big"), int.from_bytes(digest[8:], "big"), i)
        hi.append(key[0])
        lo.append(key[1])
        lengths.append(rec.length)
        if 0.9 * L <= rec.length <= 1.1 * L and (cutoff is None or key < cutoff):
            heapq.heappush(first, (-key[0], -key[1], -i, rec))
            first_bp += rec.length
            while first_bp > pass_bp:
                *top, out = heapq.heappop(first)
                first_bp -= out.length
                cutoff = (-top[0], -top[1], -top[2])
    n = len(lengths)
    held = [rec for *_, rec in sorted(first, reverse=True)]
    del first
    yield from held
    start = len(held)
    del held
    size = np.frombuffer(lengths, dtype=np.uint64)
    # lexsort is stable and sorts on the last key first: the digest as one 128-bit number,
    # which orders the reads as their hex digests did
    order = np.lexsort((np.frombuffer(lo, dtype=np.uint64), np.frombuffer(hi, dtype=np.uint64)))
    del hi, lo
    whole = (0.9 * L <= size[order]) & (size[order] <= 1.1 * L)
    order = np.concatenate([order[whole], order[~whole]])
    rank = np.empty(n, dtype=np.int64)
    rank[order] = np.arange(n)
    ends = np.cumsum(size[order])
    while start < n:
        before = int(ends[start - 1]) if start else 0
        end = max(start + 1, int(np.searchsorted(ends, before + pass_bp, side="right")))
        held = [None] * (end - start)
        for i, rec in enumerate(iter_records(reads_path)):
            if start <= rank[i] < end:
                held[rank[i] - start] = rec
        yield from held
        start = end


def _s4_cleaner_strand(cons: str, reads: list[str], flank: int = 8,
                       min_reads: int = _S4_MIN_READS):
    """Re-call each homopolymer run of *cons* from the cleaner strand.

    A read's run length is counted between exact copies of the run's flanks, on whichever
    strand the flanks match (one unique flank pins the site; they widen to 12 and 16 bp when
    8 isn't unique). The strand with the higher share at its most common length decides, if it
    has at least *min_reads*. Nanopore miscounts some runs far worse read one way than the
    other, so pooling lets the smeared strand drag the call (FBC24981 barcode24, A9: 68% of
    forward reads right, 4% of reverse) and requiring both strands lets it veto a needed fix
    (FBC27807 barcode20, G8 -> G9). Returns (new_cons, [(start, old_len, new_len, share)])."""
    L = len(cons)
    runs, i = [], 0
    while i < L:
        j = i
        while j + 1 < L and cons[j + 1] == cons[i]:
            j += 1
        if j - i + 1 >= _HP_RUN and i >= 16 and j + 1 + 16 <= L:
            runs.append((i, j + 1))
        i = j + 1
    rc = str.maketrans("ACGT", "TGCA")
    rcs = [r[::-1].translate(rc) for r in reads]
    doubled = cons + cons
    new, edits = {}, []
    for st, en in runs:
        b = cons[st]
        for f in (flank, 12, 16):
            left, right = cons[st - f:st], cons[en:en + f]
            if doubled.count(left) == 2 or doubled.count(right) == 2:
                break
        else:
            continue
        pat = re.compile(re.escape(left) + "(" + b + "{1,40})" + re.escape(right))
        dist = [Counter(), Counter()]
        for fw, rv in zip(reads, rcs):
            m = pat.search(fw)
            if m:
                dist[0][len(m.group(1))] += 1
                continue
            m = pat.search(rv)
            if m:
                dist[1][len(m.group(1))] += 1
        best = None
        for d in dist:
            n = sum(d.values())
            if n < min_reads:
                continue
            ln, c = d.most_common(1)[0]
            if best is None or c / n > best[1]:
                best = (ln, c / n)
        if best and best[0] != en - st:
            new[st] = (en, b * best[0])
            edits.append((st, en - st, best[0], round(best[1], 3)))
    if not new:
        return cons, edits
    out, i = [], 0
    for st in sorted(new):
        en, rep = new[st]
        out.append(cons[i:st])
        out.append(rep)
        i = en
    out.append(cons[i:])
    return "".join(out), edits


def _shift_calls(calls, edits):
    """Refine's per-base rows re-keyed to the sequence after S4's run-length edits: rows after
    an edited run move by its length change, a shortened run's dropped bases lose their rows,
    and bases S4 added have none (polish's guard then leaves Medaka alone there)."""
    if not edits:
        return calls
    ed = sorted(edits)
    out = []
    for pos, depth, ag in calls:
        shift, drop = 0, False
        for st, old, new, _ in ed:
            if pos >= st + old:
                shift += new - old
            elif pos >= st + new:          # inside a run that got shorter, past its new end
                drop = True
                break
        if not drop:
            out.append((pos + shift, depth, ag))
    return out


# reads mapped ahead per thread when refine maps across threads (_placed)
_BATCH_PER_THREAD = 16


def _placed(reads, place, buf, threads: int):
    """``place(read, buffer)`` of each of *reads*, in order. With *threads* > 1 the next
    ``_BATCH_PER_THREAD`` x threads reads are mapped across the threads (map() drops the GIL),
    each with a buffer of its own, and handed on in order: the caller takes the same reads,
    and when it stops early at most one batch was mapped for nothing."""
    if threads <= 1:
        for rec in reads:
            yield place(rec, buf)
        return
    import mappy  # lazy — worker env only
    from concurrent.futures import ThreadPoolExecutor
    bufs = [mappy.ThreadBuffer() for _ in range(threads)]
    size = _BATCH_PER_THREAD * threads
    reads = iter(reads)
    with ThreadPoolExecutor(max_workers=threads) as pool:
        while True:
            batch = list(itertools.islice(reads, size))
            if not batch:
                return
            parts = list(pool.map(lambda k: [place(r, bufs[k]) for r in batch[k::threads]],
                                  range(threads)))
            for i in range(len(batch)):
                yield parts[i % threads][i // threads]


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
    poa=None,
    selection: str = "file",
    strand_x: float = _V3_STRAND_X,
    s4: bool = False,
    threads: int = 1,
) -> RefineResult:
    """Realign the full-length-window reads to *draft_fasta*, majority-call with indels so
    the consensus can grow/shrink, re-trim the circular seam, and emit the agreement track.
    With *threads* > 1 the reads are mapped across that many threads, a batch ahead, and
    taken in the same order, so the result is the same (:func:`_placed`).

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

    counts = np.zeros((L, 4), dtype=np.int64)      # A/C/G/T matches per draft position
    dels = np.zeros(L, dtype=np.int64)             # reads deleting this position
    inserts: list[Counter | None] = [None] * L     # inserted seq (before this position)
    long_n: dict[int, int] = {}                    # insertions >= _LONG_INS_MIN bp per position
    long_segs: dict[int, list[str]] = {}           # a bounded sample of those segments
    reads_in_window = reads_used = 0
    # Cap the pileup at ~max_coverage x of the draft: realigning every read is the slow part,
    # and the majority consensus plateaus by a few hundred x. The 1000x default keeps headroom
    # above that plateau (deliberately higher than the het/structural DETECTION caps - a
    # consensus-PRODUCING pass wants the depth) so a real signal is never clipped; it is the
    # benchmark-locked value, so retune it with a re-benchmark, not casually. 0/negative
    # disables the cap (infinite). Reads are taken in file order until the depth budget is spent.
    covered_bp = 0
    cap_bp = max_coverage * L if (max_coverage and max_coverage > 0) else None
    # selection='v3': whole-plasmid reads first in a fixed pseudo-random order, each strand
    # filled to ~strand_x of aligned bases (a read whose strand is full is skipped), no overall
    # cap. 'file' (1.0): reads in file order until the cap.
    v3 = selection == "v3"
    if v3:
        source = _v3_records(reads_path, L, _V3_PASS_BP)
        cap_bp = None
        strand_cap = strand_x * L
    else:
        source = iter_records(reads_path)
    strand_bp = [0, 0]
    used_seqs: list[str] = []
    in_window = (rec for rec in source if use_all_reads or lo <= rec.length <= hi)

    def place(rec, b):
        # keep only the best HIGH-QUALITY alignment: confidently + almost-fully mapped, and
        # highly identical to the consensus. One map() call tries both strands; a reverse hit
        # returns the reverse-complemented query so the CIGAR is walked in the orientation that
        # aligned. Poorly-aligning reads are dropped. (min_mapq defaults to 0 — mapq is
        # unreliable on the DOUBLED circular reference, where a body read matches both copies.)
        q0 = rec.seq.upper()
        return q0, best_alignment(aligner, q0, len(q0) or 1, min_mapq=min_mapq,
                                  min_identity=min_identity, min_read_frac=min_read_frac, buf=b)

    for q0, picked in _placed(in_window, place, buf, threads):
        reads_in_window += 1
        if picked is None:
            continue
        best, q, r, qi = picked
        if v3:
            si = 0 if best.strand == 1 else 1
            if strand_bp[si] >= strand_cap:
                if strand_bp[1 - si] >= strand_cap:
                    break
                continue
            strand_bp[si] += best.q_en - best.q_st
        if s4:
            used_seqs.append(q0)
        qb = np.frombuffer(q.encode("ascii", "replace"), dtype=np.uint8)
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
                # One pass over the circle, so each position is touched at most once here:
                # the fancy-indexed += never sees a repeated index.
                pos_ix = np.arange(r, r + take) % L
                b = _LUT[qb[qi:qi + take]]
                ok = b < 4
                counts[pos_ix[ok], b[ok]] += 1
                r += length
                qi += length
            elif op == 1:                           # I: read has extra bases -> possible growth
                pos = r % L
                seg = q[qi:qi + length]
                if inserts[pos] is None:
                    inserts[pos] = Counter()
                inserts[pos][seg] += 1
                if length >= _LONG_INS_MIN:
                    long_n[pos] = long_n.get(pos, 0) + 1
                    kept = long_segs.setdefault(pos, [])
                    if len(kept) < _LONG_INS_KEEP:
                        kept.append(seg)
                qi += length
            elif op in (2, 3):                      # D/N: read lacks these draft bases -> shrink
                take = min(length, span_cap - (r - r_start))
                dels[np.arange(r, r + take) % L] += 1
                r += length
        if cap_bp is not None and covered_bp >= cap_bp:
            break            # depth budget spent; stop realigning (perf on high-read barcodes)

    long_site = _long_insertion_sites(L, counts, dels, inserts, long_n, long_segs,
                                      min_depth, indel_frac, poa)

    refined: list[str] = []
    track: list[tuple[int, int, float | None]] = []
    # Per-base read support keyed by the position in the sequence refine WRITES (the draft
    # Medaka polishes and polish's substitution guard indexes), not by draft position: an
    # inserted or deleted base shifts everything after it. Inserted bases have no per-base
    # counts, so they get no row (the guard then leaves Medaka's call there alone).
    calls: list[tuple[int, int, float | None]] = []
    out_len = 0
    agree_sum = depth_sum = 0.0
    covered = subs = inserted_bp = deleted_bp = low = 0
    min_ag = 1.0
    counts_list = counts.tolist()                  # one conversion, then plain Python ints
    dels_list = dels.tolist()
    for pos in range(L):
        m = counts_list[pos]
        m_depth = m[0] + m[1] + m[2] + m[3]
        depth = m_depth + dels_list[pos]            # reads covering this reference position
        # insertion before this position (grow) when a clear majority of reads insert here
        if pos in long_site:
            refined.append(long_site[pos])
            inserted_bp += len(long_site[pos])
            out_len += len(long_site[pos])
        elif depth >= min_depth and inserts[pos]:
            seg, cnt = inserts[pos].most_common(1)[0]
            if cnt / depth >= indel_frac:
                refined.append(seg)
                inserted_bp += len(seg)
                out_len += len(seg)
        ag: float | None = None
        if depth >= min_depth:
            if dels_list[pos] and dels_list[pos] / depth >= indel_frac:
                deleted_bp += 1                     # shrink: majority of reads skip this base
                ag = dels_list[pos] / depth
            else:
                j = max(range(4), key=m.__getitem__)
                base = draft[pos]
                if m_depth and _BASES[j] != base and m[j] / m_depth >= min_frac:
                    base = _BASES[j]
                    subs += 1
                refined.append(base)
                ag = (m[_BIDX[base]] / m_depth) if m_depth else 0.0
                calls.append((out_len, depth, ag))
                out_len += 1
            agree_sum += ag
            depth_sum += depth
            covered += 1
            if ag < low_agree:
                low += 1
            if ag < min_ag:
                min_ag = ag
        else:
            refined.append(draft[pos])
            calls.append((out_len, depth, None))
            out_len += 1
        track.append((pos, depth, ag))

    out_path = out_dir / f"{barcode}.fasta"
    seq = "".join(refined)
    if s4:
        seq, s4_edits = _s4_cleaner_strand(seq, used_seqs)
        calls = _shift_calls(calls, s4_edits)
        for st, old, new, share in s4_edits:
            log.info("%s: S4 re-called the run at %d from %d to %d (cleaner strand %.0f%%)",
                     barcode, st + 1, old, new, 100 * share)
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(f"{header}\n")
        for i in range(0, len(seq), 60):
            fh.write(seq[i:i + 60] + "\n")

    # No sequence-only seam trim: the reads were aligned to the doubled draft, so a real
    # duplicated seam already showed as reads skipping it and was deleted above. Trimming
    # any exact start == end of 20 bp or more cut whole units off a correct draft that
    # starts inside an exact tandem array (15.7% of starts on a 24 x 50 bp array).
    trimmed = 0
    final_len = len(seq)
    _write_track(out_dir / f"{barcode}.{TRACK_SUFFIX}", track, L, track_bins)
    with open(out_dir / f"{barcode}.{CALLS_SUFFIX}", "w", encoding="utf-8") as fh:
        fh.write("pos\tdepth\tagreement\n")
        for pos, depth, ag in calls:
            fh.write(f"{pos}\t{depth}\t{'' if ag is None else round(ag, 4)}\n")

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
