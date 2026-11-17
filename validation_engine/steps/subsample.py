"""Subsample reads per barcode for assembly.

Creates N independent random subsamples per barcode (default 3, matching
EPI2ME's approach — the three sets are assembled separately and reconciled
downstream), each coverage-targeted to ``target_coverage`` fold depth of the
predicted plasmid size.

Two gates skip a barcode before assembly (so we never hand junk to the
assembler):

  * **too small** — predicted size below ``min_plasmid_size`` (default 1000bp).
    Catches non-sample barcodes (empty/unused kit barcodes that only caught
    short background/adapter-dimer reads) without needing a sample sheet.
  * **low coverage** — available depth below ``min_coverage`` (EPI2ME's
    checkIfEnoughReads, 0.8 x target coverage).

Optional **length windowing** (``window_low``/``window_high``, a fraction of the
predicted size) can restrict to near-full-length reads before the coverage draw.
It is **OFF by default** (``window_low=0``): benchmarking showed it REGRESSES small
circular plasmids — dropping the shorter reads that anchor circularisation makes
Flye emit dimers / non-circular contigs (e.g. golden barcode33: 3009 circular with
all reads vs a non-circular 3110 with windowing). Kept as an opt-in knob only.

Output per (passing) barcode: ``<barcode>.sub1``, ``<barcode>.sub2``, ...
"""

from __future__ import annotations

import logging
import math
import multiprocessing as mp
import random
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

from ..fastq import FastqRecord, find_barcode_files, iter_records, open_text, write_record
from .predict import read_predicted_sizes

if TYPE_CHECKING:
    from ..progress import BarcodeProgress

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "subsample_summary.tsv"


class _ReadLen:
    """A read's length alone - all the draw and the coverage budget ever look at."""

    __slots__ = ("length",)

    def __init__(self, length: int):
        self.length = length

# Auto length-bias detection (see subsample_barcode). Near-full-length = >= this
# fraction of the predicted size; auto-bias fires only when those reads can cover the
# target on their own YET are below _AUTO_BIAS_MAX_FRAC of the pool (so uniform
# sampling would under-represent the repeat-spanning reads and let Flye collapse a
# tandem array). A clean plasmid whose reads are mostly full-length stays uniform.
_AUTO_BIAS_FULLLEN_FRAC = 0.9
_AUTO_BIAS_MAX_FRAC = 0.5


def _auto_bias_applies(reads, predicted_size: int, target_coverage: float) -> tuple[bool, int, float]:
    """Return ``(fire, n_full_length, full_length_coverage)``.

    ``fire`` is True when near-full-length reads (>= ``_AUTO_BIAS_FULLLEN_FRAC`` of the
    predicted size) are abundant enough to cover ``target_coverage`` on their own but are
    a minority (< ``_AUTO_BIAS_MAX_FRAC``) of the pool — the concatemer/tandem-array
    signature where a uniform draw dilutes the spanning reads.
    """
    if not predicted_size or predicted_size <= 0 or target_coverage <= 0 or not reads:
        return False, 0, 0.0
    floor = _AUTO_BIAS_FULLLEN_FRAC * predicted_size
    full = [r for r in reads if r.length >= floor]
    cov = sum(r.length for r in full) / predicted_size
    fire = cov >= target_coverage and len(full) < _AUTO_BIAS_MAX_FRAC * len(reads)
    return fire, len(full), cov


@dataclass
class SubsampleResult:
    """Result of subsampling one barcode into N subsamples."""

    barcode: str
    predicted_size: int | None
    reads_in: int
    available_coverage: float = 0.0     # total depth available before targeting
    status: str = "ok"                  # "ok" | "no_size" | "too_small" | "low_coverage" | "error"
    outputs: list = field(default_factory=list)            # per-subsample paths
    reads_per_subsample: list = field(default_factory=list)
    achieved_coverage: float = 0.0                          # per subsample (~equal, ~= target)
    # DISTINCT coverage across ALL subsamples: bases of the UNION of reads drawn over every
    # subsample / predicted size. This is the honest ceiling — if it's barely above
    # achieved_coverage, the subsamples reused the same reads (not independent replicates).
    unique_coverage: float = 0.0
    unique_reads: int = 0               # distinct reads used across all subsamples
    reads_windowed: int = 0             # reads inside the size window that were used
    windowed: bool = False              # True if the length window was applied
    seconds: float = 0.0
    # With write=False: each output not written yet, and its reads in draw order (write_draws)
    unwritten: dict = field(default_factory=dict, repr=False)

    @property
    def sufficient(self) -> bool:
        return self.status == "ok"

    @property
    def n_subsamples(self) -> int:
        return len(self.outputs)


def _draw_order(reads, rng: random.Random, length_bias: float) -> list[int]:
    """Read indices in draw-priority order.

    ``length_bias <= 0`` → a plain uniform shuffle (the default; unchanged behaviour).
    Otherwise a **length-weighted** random order (Efraimidis–Spirakis weighted sampling
    without replacement, weight = ``length ** length_bias``): longer reads tend to come
    first, so a coverage-limited draw front-loads the long, repeat-spanning reads that
    let Flye resolve large internal repeats — while staying stochastic (diverse across
    subsamples) and still admitting short reads. This is a *soft* preference, unlike the
    hard length window, so it doesn't starve the short reads that anchor circularisation.
    """
    n = len(reads)
    if length_bias <= 0:
        order = list(range(n))
        rng.shuffle(order)
        return order
    keyed = []
    for i in range(n):
        w = reads[i].length ** length_bias if reads[i].length > 0 else 1e-9
        u = rng.random() or 1e-12
        keyed.append((math.log(u) / w, i))     # larger key = higher u**(1/w) = drawn first
    keyed.sort(reverse=True)
    return [i for _, i in keyed]


def subsample_barcode(
    barcode: str,
    in_path: Path,
    out_dir: Path,
    predicted_size: int | None,
    *,
    min_plasmid_size: int = 1000,
    target_coverage: float = 60.0,
    min_coverage: float = 24.0,
    subsamples: int = 3,
    seed: int = 0,
    index_offset: int = 0,
    window_low: float = 0.0,
    window_high: float = 0.0,
    length_bias: float = 0.0,
    auto_length_bias: float = 0.0,
    max_read_multiple: float = 0.0,
    compress: bool = True,
    progress: "BarcodeProgress | None" = None,
    write: bool = True,
) -> SubsampleResult:
    """Draw *subsamples* independent coverage-targeted subsamples of one barcode.

    Skips (no output) if the predicted size is implausibly small or the available
    depth is below *min_coverage*. If *window_low* > 0, reads are first restricted
    to a length window around the predicted plasmid size (drops fragments), unless
    that would starve coverage — then it falls back to all reads.

    *index_offset* shifts the subsample numbering and seeds: draw k produces
    ``<barcode>.sub{index_offset + k + 1}`` with seed ``seed + index_offset + k``.
    The adaptive controller uses this to append fresh, independent subsamples
    (sub4, sub5, …) across rounds without redrawing or overwriting earlier ones.

    With *write* False every draw is made, and counted in the result, as before, but no file
    is written: ``outputs`` names them and :func:`write_draws` writes the ones asked for, the
    same reads in the same order. The adaptive controller draws a pool of 12 and assembles 4
    of them on most barcodes, so the other 8 were written for nothing.
    """
    if progress is not None:
        progress.start(barcode, 0)
    start = time.perf_counter()

    # No usable size prediction: neither the size gate nor the coverage gate below can
    # fire (coverage is undefined without a size), so the barcode would otherwise be
    # handed to the assembler unvetted. Skip with a distinct status instead.
    if not predicted_size or predicted_size <= 0:
        elapsed = time.perf_counter() - start
        if progress is not None:
            progress.finish()
        log.info("%s: no usable size prediction, skipped (no_size)", barcode)
        return SubsampleResult(barcode, predicted_size, 0, 0.0, status="no_size", seconds=elapsed)

    # Size gate — decided from the prediction alone, so no need to read the file.
    if 0 < predicted_size < min_plasmid_size:
        elapsed = time.perf_counter() - start
        if progress is not None:
            progress.finish()
        log.info("%s: predicted %dbp < %dbp, skipped (too small)", barcode, predicted_size, min_plasmid_size)
        return SubsampleResult(barcode, predicted_size, 0, 0.0, status="too_small", seconds=elapsed)

    # Two passes over the file instead of holding every read in memory: which reads a
    # subsample keeps depends only on their LENGTHS (the draw weights by length and the
    # coverage budget adds lengths), so pass 1 collects lengths and pass 2 re-reads only the
    # handful actually drawn (~900 of 45,000 here). Peak memory drops from ~380 MB to ~30 MB
    # per barcode, which is what limits how many barcodes the portal can run at once (its
    # scratch is tmpfs, i.e. RAM). The draws, and the files written, are unchanged.
    lengths = [rec.length for rec in iter_records(in_path)]
    reads_in = len(lengths)
    all_reads = [_ReadLen(n) for n in lengths]      # stand-ins: only .length is ever read
    keep_index = list(range(reads_in))              # subset position -> position in the file

    # Length window relative to the plasmid size: prefer near-full-length reads so
    # the coverage budget isn't spent on fragments. Only applied when it still
    # meets the coverage gate — else fall back to all reads (never starves/skips).
    reads = all_reads
    windowed = False
    if predicted_size and predicted_size > 0 and window_low > 0:
        lo = window_low * predicted_size
        hi = window_high * predicted_size if window_high and window_high > 0 else float("inf")
        sel = [i for i, r in enumerate(all_reads) if lo <= r.length <= hi]
        w = [all_reads[i] for i in sel]
        if sum(r.length for r in w) / predicted_size >= min_coverage:
            reads = w
            keep_index = sel
            windowed = True
            log.info("%s: length window [%.0f,%s]bp kept %d/%d reads",
                     barcode, lo, "inf" if hi == float("inf") else f"{hi:.0f}", len(w), reads_in)

    # Upper cap: a read many times the plasmid size (a giant irregular concatemer, or a
    # low-complexity artefact such as a 50-200 kb poly-G read) can eat most of a
    # subsample's coverage budget and wedge Flye until its timeout. Leave such reads out of
    # the ASSEMBLY draw only (refine/polish/support still see every read), unless that
    # would starve coverage.
    if predicted_size and predicted_size > 0 and max_read_multiple > 0:
        cap = max_read_multiple * predicted_size
        sel = [i for i, r in enumerate(reads) if r.length <= cap]
        kept = [reads[i] for i in sel]
        if len(kept) < len(reads) and sum(r.length for r in kept) / predicted_size >= min_coverage:
            log.info("%s: left %d read(s) > %.0f bp (%.0fx the predicted size) out of the "
                     "assembly draw", barcode, len(reads) - len(kept), cap, max_read_multiple)
            reads = kept
            keep_index = [keep_index[i] for i in sel]

    reads_used = len(reads)
    total_bases = sum(r.length for r in reads)
    available = total_bases / predicted_size if (predicted_size and predicted_size > 0) else 0.0

    # Coverage gate — don't attempt assembly on too little depth.
    if predicted_size and predicted_size > 0 and available < min_coverage:
        elapsed = time.perf_counter() - start
        if progress is not None:
            progress.finish()
        log.info("%s: %.1fx < %.0fx, skipped (low coverage)", barcode, available, min_coverage)
        return SubsampleResult(barcode, predicted_size, reads_in, available, status="low_coverage", seconds=elapsed)

    # Effective draw bias. If the caller didn't force a bias but enabled auto-bias,
    # front-load long reads ONLY when the reads show the concatemer/tandem signature
    # (abundant but minority near-full-length reads) — so Flye gets repeat-spanning
    # reads on pass 1 instead of collapsing the array and needing the hard-retry.
    eff_bias = length_bias
    if length_bias <= 0 < auto_length_bias:
        fire, n_full, fl_cov = _auto_bias_applies(reads, predicted_size, target_coverage)
        if fire:
            eff_bias = auto_length_bias
            log.info(
                "%s: %d near-full-length reads (%.0fx, %.0f%% of pool) — length-biasing "
                "draw to span repeats", barcode, n_full, fl_cov, 100 * n_full / reads_used)

    ext = ".fastq.gz" if compress else ".fastq"
    target_bases = (
        target_coverage * predicted_size
        if (predicted_size and predicted_size > 0 and target_coverage > 0)
        else None
    )

    outputs: list[Path] = []
    per_subsample: list[int] = []
    first_bases = 0
    used_indices: set[int] = set()          # union of reads drawn across ALL subsamples
    draws: list[list[int]] = []             # per subsample, the kept positions (draw order)
    for k in range(subsamples):
        idx = index_offset + k
        rng = random.Random(seed + idx)  # independent draw per subsample
        order = _draw_order(reads, rng, eff_bias)

        if target_bases is not None:
            kept: list[int] = []
            bases = 0
            for i in order:
                if bases >= target_bases:
                    break
                kept.append(i)
                bases += reads[i].length
        else:
            kept = order
            bases = total_bases

        outputs.append(out_dir / f"{barcode}.sub{idx + 1}{ext}")
        draws.append(list(kept))
        per_subsample.append(len(kept))
        used_indices.update(kept)
        if k == 0:
            first_bases = bases

    # Pass 2: re-read the file, keeping ONLY the records some subsample drew, then write each
    # subsample in its own draw order (as before), now or when write_draws asks for it.
    wanted = {keep_index[i] for i in used_indices}
    records: dict[int, "FastqRecord"] = {}
    if wanted:
        for pos, rec in enumerate(iter_records(in_path)):
            if pos in wanted:
                records[pos] = rec
    unwritten = {out_path: [records[keep_index[i]] for i in kept]
                 for out_path, kept in zip(outputs, draws)}
    del records

    denom = predicted_size if (predicted_size and predicted_size > 0) else 0
    achieved = first_bases / denom if denom else 0.0
    # Distinct coverage = the UNION of reads over every subsample. If this barely exceeds
    # the per-subsample achieved coverage, the subsamples reused the same reads (they are
    # correlated, not independent replicates) — the honest signal the per-subsample number
    # hides.
    unique_bases = sum(reads[i].length for i in used_indices)
    unique_cov = unique_bases / denom if denom else 0.0
    result = SubsampleResult(
        barcode, predicted_size, reads_in, available, "ok",
        outputs, per_subsample, achieved,
        unique_coverage=unique_cov, unique_reads=len(used_indices),
        reads_windowed=reads_used, windowed=windowed,   # reads actually drawn from
        unwritten=unwritten,
    )
    if write:
        write_draws(result, outputs)
    result.seconds = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    return result


def write_draws(result: SubsampleResult, paths) -> None:
    """Write each draw of *result* among *paths* that is not written yet (see
    :func:`subsample_barcode`'s *write*); one already written, or never drawn, is left alone."""
    for out_path in paths:
        records = result.unwritten.pop(out_path, None)
        if records is None:
            continue
        with open_text(out_path, "wt") as out:
            for rec in records:
                write_record(out, rec)


def _error_result(barcode: str, predicted_size: int | None, exc: Exception) -> SubsampleResult:
    """Per-barcode failure result, so one raising barcode can't abort the whole
    batch (and skip ``write_summary``). Recorded with status ``error``, no outputs."""
    log.error("%s: subsample failed, skipped (%s: %s)", barcode, type(exc).__name__, exc)
    return SubsampleResult(barcode, predicted_size, 0, 0.0, status="error")


def _subsample_worker(task) -> SubsampleResult:
    (barcode, in_path, out_dir, size, min_plasmid_size, target_coverage,
     min_coverage, subsamples, seed, window_low, window_high, length_bias,
     auto_length_bias, max_read_multiple, compress) = task
    # Catch inside the worker: keeps a per-barcode failure from crossing the Pool
    # boundary (where it would re-raise in the consumer loop and abort the batch).
    try:
        return subsample_barcode(
            barcode, in_path, out_dir, size,
            min_plasmid_size=min_plasmid_size, target_coverage=target_coverage,
            min_coverage=min_coverage, subsamples=subsamples, seed=seed,
            window_low=window_low, window_high=window_high, length_bias=length_bias,
            auto_length_bias=auto_length_bias, max_read_multiple=max_read_multiple,
            compress=compress, progress=None,
        )
    except Exception as exc:
        return _error_result(barcode, size, exc)


def write_summary(path: Path, results: list[SubsampleResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(
            "barcode\tpredicted_size\treads_in\treads_windowed\twindowed\t"
            "available_coverage\tstatus\tn_subsamples\treads_per_subsample\t"
            "achieved_coverage\tunique_coverage\tunique_reads\n"
        )
        for r in results:
            size = "" if r.predicted_size is None else str(r.predicted_size)
            per_sub = ",".join(str(n) for n in r.reads_per_subsample)
            fh.write(
                f"{r.barcode}\t{size}\t{r.reads_in}\t{r.reads_windowed}\t"
                f"{'yes' if r.windowed else 'no'}\t{r.available_coverage:.1f}\t{r.status}\t"
                f"{r.n_subsamples}\t{per_sub}\t{r.achieved_coverage:.1f}\t"
                f"{r.unique_coverage:.1f}\t{r.unique_reads}\n"
            )


def run(
    reads_dir: Path,
    sizes_path: Path,
    output_dir: Path,
    *,
    processes: int = 1,
    min_plasmid_size: int = 1000,
    target_coverage: float = 60.0,
    min_coverage_frac: float = 0.4,
    subsamples: int = 3,
    seed: int = 0,
    window_low: float = 0.0,
    window_high: float = 0.0,
    length_bias: float = 0.0,
    auto_length_bias: float = 0.0,
    max_read_multiple: float = 0.0,
    compress: bool = True,
    progress: "BarcodeProgress | None" = None,
) -> list[SubsampleResult]:
    """Run the subsample step over every per-barcode FASTQ in *reads_dir*.

    The enough-reads gate is ``min_coverage_frac * target_coverage`` (24x by default;
    EPI2ME uses 0.8 x assm_coverage).
    """
    reads_dir = Path(reads_dir)
    output_dir = Path(output_dir)
    sizes_path = Path(sizes_path)
    processes = max(1, processes)
    min_coverage = min_coverage_frac * target_coverage

    if not sizes_path.exists():
        raise FileNotFoundError(f"{sizes_path} not found (run the 'predict' step first).")
    sizes = read_predicted_sizes(sizes_path)

    files = find_barcode_files(reads_dir)
    if not files:
        raise FileNotFoundError(f"No FASTQ files found in {reads_dir}.")

    output_dir.mkdir(parents=True, exist_ok=True)
    tasks = [
        (bc, path, output_dir, sizes.get(bc), min_plasmid_size, target_coverage,
         min_coverage, subsamples, seed, window_low, window_high, length_bias,
         auto_length_bias, max_read_multiple, compress)
        for bc, path in files
    ]

    results: list[SubsampleResult] = []
    if processes == 1:
        for (bc, path, out_dir, size, minsz, cov, mincov, subs, sd, wlo, whi, lbias,
             albias, maxmult, comp) in tasks:
            try:
                results.append(
                    subsample_barcode(
                        bc, path, out_dir, size,
                        min_plasmid_size=minsz, target_coverage=cov, min_coverage=mincov,
                        subsamples=subs, seed=sd, window_low=wlo, window_high=whi,
                        length_bias=lbias, auto_length_bias=albias,
                        max_read_multiple=maxmult, compress=comp, progress=progress,
                    )
                )
            except Exception as exc:  # one bad barcode must not abort the whole batch
                results.append(_error_result(bc, size, exc))
    else:
        with mp.Pool(processes=processes) as pool:
            for result in pool.imap_unordered(_subsample_worker, tasks):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds)
        results.sort(key=lambda r: r.barcode)

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
