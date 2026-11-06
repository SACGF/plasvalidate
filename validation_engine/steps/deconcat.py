"""De-concatenate assemblies: collapse tandem-repeat contigs to one plasmid unit.

Nanopore plasmid reads are often concatemeric, so the assembler can build the
plasmid as N tandem copies (barcode33: 6018bp = 2x 3009bp; barcode01: ~11.4kb).
Guided by the predicted plasmid size, this detects when an assembly is ~k x the
expected size AND is a genuine tandem repeat, and collapses it to one unit. Runs
between assemble and reconcile so the consensus is built from monomers.

Conservative on purpose: only collapses when the unit length is within tolerance of
the predicted size AND the unit aligns to the next copy at high identity (mappy). The
unit length is assembly_len / k when the contig's start recurs one such share later (a
whole multimer); otherwise it is the spacing measured between the contig's own copies,
because a repeat plasmid's spiral (1.8 copies, or turns holding different numbers of an
internal repeat) is not k equal shares and length / k would cut an off-size unit.
Messy/mis-assemblies (no copy spacing near the expected size — e.g. barcode01's
~5.7kb period) are left UNCHANGED rather than mangled.
"""

from __future__ import annotations

import logging
import multiprocessing as mp
import time
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from .predict import read_predicted_sizes
from .reconcile import ASSEMBLY_SUMMARY, base_barcode, read_assembly_summary
from .reorient import read_fasta_records

if TYPE_CHECKING:
    from ..progress import BarcodeProgress

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "deconcat_summary.tsv"


@dataclass
class DeconcatResult:
    subname: str
    length_before: int | None
    length_after: int | None
    copies: int              # tandem copies collapsed (1 = unchanged/trimmed)
    action: str              # "unchanged" | "collapsed" | "trimmed"
    circular: bool
    output: Path | None
    seconds: float = 0.0

    @property
    def status(self) -> str:
        return self.action


def _identity(a: str, b: str) -> float:
    """Best coverage-weighted identity aligning b to a (0..1)."""
    if not a or not b:
        return 0.0
    import mappy

    aligner = mappy.Aligner(seq=a, preset="map-ont")
    if not aligner:
        return 0.0
    best = 0.0
    denom = max(len(a), len(b))
    for hit in aligner.map(b):
        score = hit.mlen / denom
        if score > best:
            best = score
    return best


def _trim_terminal_redundancy(
    seq: str, predicted: int, *, size_tol: float = 0.2, min_identity: float = 0.85
) -> str | None:
    """Trim an un-circularised overshoot whose end duplicates its start.

    A circular assembly Flye didn't circularise is left with terminal redundancy
    (contig = plasmid + a copy of its start). We index only the FIRST half and map
    the SECOND half to it, so the redundant end can only match the start (mapping
    against the whole contig would just match the tail to itself). If the second
    half's END aligns to the first half's START, the overlap is the redundancy and
    the trimmed length must match the predicted size.
    """
    import mappy

    length = len(seq)
    if length <= predicted * 1.02:
        return None

    half = length // 2
    head = seq[:half]
    suffix = seq[half:]
    slen = len(suffix)

    aligner = mappy.Aligner(seq=head, preset="map-ont")
    if not aligner:
        return None

    best = None
    for hit in aligner.map(suffix):
        # Terminal redundancy: suffix END (q_en ~ slen) maps to head START (r_st ~ 0).
        if hit.strand != 1 or hit.r_st > half * 0.1 or hit.q_en < slen * 0.9:
            continue
        if (hit.q_en - hit.q_st) == 0 or hit.mlen / (hit.q_en - hit.q_st) < min_identity:
            continue
        if best is None or hit.r_en > best.r_en:
            best = hit

    if best is None:
        return None

    true_len = length - best.r_en  # redundant head region is [0, r_en]
    if true_len > 0 and abs(true_len - predicted) / predicted <= size_tol:
        return seq[:true_len]
    return None


_PROBE = 1000          # bp per probe of the contig mapped back to itself
_PROBE_MIN = 200
_PERIOD_CLUSTER = 0.005   # offsets within 0.5% of each other measure the same period
_EQUAL_SPLIT_TOL = 0.005  # the start recurring this close to length / k = a whole multimer
_MAX_CUTS = 4             # measured cuts tried before giving up on a collapse


def _probe_len(predicted: int) -> int:
    return max(_PROBE_MIN, min(_PROBE, predicted // 4))


def _self_offsets(seq: str, predicted: int, size_tol: float) -> list[tuple[int, int]]:
    """Where the contig's own sequence recurs one plasmid length further down it.

    Probes of ``_probe_len(predicted)`` bp, half a probe apart, are mapped back to the
    contig (forward strand). Each hit at a spacing within *size_tol* of *predicted* gives
    ``(period, start)``: the base at *start* (where the probe's alignment begins) recurs
    *period* bases later. The probe at the contig's start gives the starts below half a
    probe. Sorted, so the result does not depend on mappy's hit order.
    """
    import mappy

    n = len(seq)
    plen = _probe_len(predicted)
    if n < 2 * plen:
        return []
    aligner = mappy.Aligner(seq=seq, preset="map-ont", best_n=int(4 * n / predicted) + 20)
    if not aligner:
        return []
    lo, hi = predicted * (1 - size_tol), predicted * (1 + size_tol)
    found = set()
    for s in range(0, n - plen + 1, plen // 2):
        for hit in aligner.map(seq[s:s + plen]):
            if hit.strand != 1 or (hit.q_en - hit.q_st) < 0.8 * plen:
                continue
            start = s + hit.q_st
            period = hit.r_st - start
            if lo <= period <= hi:
                found.add((period, start))
    return sorted(found)


def _measured_cuts(offsets: list[tuple[int, int]], predicted: int) -> list[tuple[int, int]]:
    """The ``(period, start)`` cuts of the contig's commonest copy spacing, earliest first.

    Offsets within ``_PERIOD_CLUSTER`` of each other are one period. The period seen most
    often wins (ties: nearest *predicted*, then the shorter), and its cuts are returned in
    order of start, one per start. A spiral (turns holding different numbers of repeat
    copies) has several spacings; its plain turn, the plasmid, is the common one.
    """
    if not offsets:
        return []
    ds = sorted(offsets)
    best: list[tuple[int, int]] = []
    best_key = None
    for i, (d, _s) in enumerate(ds):
        group = [x for x in ds[i:] if x[0] <= d * (1 + _PERIOD_CLUSTER)]
        mid = sorted(x[0] for x in group)[(len(group) - 1) // 2]
        key = (-len(group), abs(mid - predicted), mid)
        if best_key is None or key < best_key:
            best, best_key = group, key
    cuts: dict[int, int] = {}
    for d, s in sorted(best, key=lambda x: (x[1], x[0])):
        cuts.setdefault(s, d)
    return [(d, s) for s, d in sorted(cuts.items())]


def deconcatenate(
    seq: str,
    predicted_size: int | None,
    *,
    size_tol: float = 0.2,
    min_identity: float = 0.85,
) -> tuple[str, int, str]:
    """Reduce a concatemer/overshoot to one unit. Returns (sequence, copies, action)."""
    length = len(seq)
    if not predicted_size or predicted_size <= 0 or length == 0:
        return seq, 1, "unchanged"

    # 1) Tandem copies (about an integer multiple of the predicted size). Where the contig's
    #    start recurs one equal share (length / k) later, or nothing recurs at about the
    #    predicted size, it is a whole multimer: cut its first share, as always. Otherwise the
    #    copies are not equal shares (1.8 copies, or a spiral whose turns hold different
    #    numbers of an internal repeat), and length / k would give an off-size unit: cut one
    #    turn at the spacing measured between the contig's own copies instead.
    k = round(length / predicted_size)
    if k >= 2:
        period = round(length / k)
        offsets = _self_offsets(seq, predicted_size, size_tol)
        head_step = _probe_len(predicted_size) // 2
        whole = not offsets or any(
            abs(d - length / k) <= _EQUAL_SPLIT_TOL * length / k
            for d, s in offsets if s < head_step)
        if whole:
            if abs(period - predicted_size) / predicted_size <= size_tol:
                unit = seq[:period]
                nxt = seq[period : 2 * period]
                if len(nxt) >= period * 0.8 and _identity(unit, nxt) >= min_identity:
                    return unit, k, "collapsed"
        else:
            for period, start in _measured_cuts(offsets, predicted_size)[:_MAX_CUTS]:
                unit = seq[start : start + period]
                nxt = seq[start + period : start + 2 * period]
                # The next copy may be partial (1.8 copies): compare what overlaps.
                if (len(nxt) >= period * 0.8
                        and _identity(unit[: len(nxt)], nxt) >= min_identity):
                    return unit, max(2, round(length / period)), "collapsed"

    # 2) Terminal redundancy / partial overshoot (un-circularised assembly).
    trimmed = _trim_terminal_redundancy(
        seq, predicted_size, size_tol=size_tol, min_identity=min_identity
    )
    if trimmed is not None:
        return trimmed, 1, "trimmed"

    return seq, 1, "unchanged"


def _longest_seq(path: Path) -> str:
    records = read_fasta_records(path)
    if not records:
        return ""
    return max(records, key=lambda r: len(r[1]))[1]


def _chosen_seq(path: Path, contig: str | None) -> str:
    """The named contig's sequence (the assembler's primary), else the longest record."""
    if contig:
        for name, seq in read_fasta_records(path):
            if name.split()[0] == contig:
                return seq
    return _longest_seq(path)


def deconcat_subassembly(
    subname: str,
    fasta_path: Path,
    predicted_size: int | None,
    circular: bool,
    out_dir: Path,
    *,
    size_tol: float = 0.2,
    progress: "BarcodeProgress | None" = None,
    contig: str | None = None,
) -> DeconcatResult:
    """De-concatenate one subassembly. *contig* names the assembler's primary contig (see
    AssembleResult.primary); without it the longest record is used."""
    if progress is not None:
        progress.start(subname, 0)
    start = time.perf_counter()

    seq = _chosen_seq(fasta_path, contig) if fasta_path.exists() else ""
    length_before = len(seq) if seq else None

    output = None
    length_after = length_before
    copies = 1
    action = "unchanged"
    if seq:
        unit, copies, action = deconcatenate(seq, predicted_size, size_tol=size_tol)
        length_after = len(unit)
        sub_out = out_dir / subname
        sub_out.mkdir(parents=True, exist_ok=True)
        out_fasta = sub_out / "assembly.fasta"
        with open(out_fasta, "w", encoding="utf-8") as fh:
            fh.write(f">{subname}\n")
            for i in range(0, len(unit), 80):
                fh.write(unit[i : i + 80] + "\n")
        output = out_fasta

    # A collapsed tandem repeat (the unit wraps onto itself) or a trimmed terminal-
    # redundant overshoot (its end duplicates its start) is, by construction, a
    # circularisable monomer. Report it circular even when the assembler left the
    # multimer/overshoot flagged linear (mirrors reconcile.recover_circularity, whose
    # seam scan the deconcat trim pre-empts by removing that seam here).
    if action in ("collapsed", "trimmed"):
        circular = True

    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    return DeconcatResult(
        subname, length_before, length_after, copies, action, circular, output, elapsed
    )


def _deconcat_worker(task) -> DeconcatResult:
    subname, fasta_path, predicted_size, circular, out_dir, size_tol = task
    return deconcat_subassembly(
        subname, fasta_path, predicted_size, circular, out_dir,
        size_tol=size_tol, progress=None,
    )


def write_summaries(output_dir: Path, results: list[DeconcatResult]) -> None:
    # Report of what was collapsed.
    with open(output_dir / SUMMARY_FILENAME, "w", encoding="utf-8") as fh:
        fh.write("subassembly\tlength_before\tlength_after\tcopies\tstatus\n")
        for r in results:
            before = "" if r.length_before is None else str(r.length_before)
            after = "" if r.length_after is None else str(r.length_after)
            fh.write(f"{r.subname}\t{before}\t{after}\t{r.copies}\t{r.status}\n")
    # assembly_summary.tsv in the assemble format, so reconcile reads it unchanged.
    with open(output_dir / ASSEMBLY_SUMMARY, "w", encoding="utf-8") as fh:
        fh.write("barcode\tn_contigs\tlength\tcircular\n")
        for r in results:
            length = "" if r.length_after is None else str(r.length_after)
            n = 0 if r.length_after is None else 1
            fh.write(f"{r.subname}\t{n}\t{length}\t{'yes' if r.circular else 'no'}\n")


def run(
    assemble_dir: Path,
    sizes_path: Path,
    output_dir: Path,
    *,
    processes: int = 1,
    size_tol: float = 0.2,
    progress: "BarcodeProgress | None" = None,
) -> list[DeconcatResult]:
    """De-concatenate every subassembly in *assemble_dir*."""
    assemble_dir = Path(assemble_dir)
    output_dir = Path(output_dir)
    sizes_path = Path(sizes_path)
    processes = max(1, processes)

    summary_path = assemble_dir / ASSEMBLY_SUMMARY
    if not summary_path.exists():
        raise FileNotFoundError(f"{summary_path} not found (run the 'assemble' step first).")
    if not sizes_path.exists():
        raise FileNotFoundError(f"{sizes_path} not found (run the 'predict' step first).")

    rows = read_assembly_summary(summary_path)
    sizes = read_predicted_sizes(sizes_path)
    output_dir.mkdir(parents=True, exist_ok=True)

    tasks = [
        (row.subname, assemble_dir / row.subname / "assembly.fasta",
         sizes.get(base_barcode(row.subname)), row.circular, output_dir, size_tol)
        for row in rows
    ]

    results: list[DeconcatResult] = []
    if processes == 1:
        for subname, fasta, size, circ, od, tol in tasks:
            results.append(
                deconcat_subassembly(subname, fasta, size, circ, od, size_tol=tol, progress=progress)
            )
    else:
        with mp.Pool(processes=processes) as pool:
            for result in pool.imap_unordered(_deconcat_worker, tasks):
                results.append(result)
                if progress is not None:
                    progress.complete(result.subname, 0, result.seconds)
        results.sort(key=lambda r: r.subname)

    write_summaries(output_dir, results)
    return results
