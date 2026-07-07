"""Predict plasmid length per barcode from the read-length distribution.

A plasmid prep's read-length histogram peaks at the full-length molecule size
(and, for concatemers, at integer multiples 2x, 3x...). This step reads the
histogram emitted by ``trim`` (``length_hist.tsv``) and estimates each barcode's
plasmid size by locating the dominant peak, refined to sub-bin resolution.

It works entirely from the histogram (no FASTQ re-read), so it is fast. Output
is ``predicted_sizes.tsv`` (feeds subsample; also useful for the report).

Note: a rough-assembly alternative (miniasm) was trialled as the length source
but reverted. A tall, sharp read-length peak is the real full-length molecule;
larger *assembled* contigs can be concatemer/chimera artifacts (e.g. barcode33's
sharp 3100bp peak is the true plasmid — a 6018bp assembly of it is a dimer).
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path

log = logging.getLogger(__name__)

LENGTH_HIST_FILENAME = "length_hist.tsv"
PREDICTED_SIZES_FILENAME = "predicted_sizes.tsv"


@dataclass
class SizePrediction:
    """Predicted plasmid size for one barcode."""

    barcode: str
    predicted_size: int | None      # None if no usable signal
    peak_count: int                 # reads in the dominant peak bin
    total_reads: int                # reads in the histogram (>= min_size)
    multimer: bool                  # a comparable peak near 2x was seen
    source: str = "reads"           # "reads" | "approx_size" (operator fallback)
    read_estimate: int | None = None  # the read-length estimate before any fallback


def read_length_hist(path: Path) -> dict[str, dict[int, int]]:
    """Read ``length_hist.tsv`` into {barcode: {bin_start: count}}."""
    hists: dict[str, dict[int, int]] = {}
    with open(path, encoding="utf-8") as fh:
        header = fh.readline()  # barcode\tbin_start\tcount
        if not header:
            return hists
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 3:
                continue
            barcode, bin_start, count = parts
            hists.setdefault(barcode, {})[int(bin_start)] = int(count)
    return hists


def _infer_bin_size(bins: list[int]) -> int:
    """Smallest positive gap between histogram bins (the trim hist_bin)."""
    gaps = [b - a for a, b in zip(bins, bins[1:]) if b - a > 0]
    return min(gaps) if gaps else 100


def _moving_average(values: list[float], window: int) -> list[float]:
    if window <= 1 or len(values) <= 1:
        return list(values)
    half = window // 2
    out: list[float] = []
    for i in range(len(values)):
        lo = max(0, i - half)
        hi = min(len(values), i + half + 1)
        out.append(sum(values[lo:hi]) / (hi - lo))
    return out


def predict_size(
    hist: dict[int, int],
    *,
    min_size: int = 500,
    smooth_window: int = 3,
    multimer_ratio: float = 0.5,
) -> tuple[int | None, int, int, bool]:
    """Predict plasmid size from one histogram.

    Returns (predicted_size, peak_count, total_reads, multimer_flag).
    """
    bins = sorted(b for b in hist if b >= min_size)
    if not bins:
        return None, 0, 0, False

    bin_size = _infer_bin_size(sorted(hist))
    counts = [hist[b] for b in bins]
    total_reads = sum(counts)

    smoothed = _moving_average([float(c) for c in counts], smooth_window)
    peak_i = max(range(len(smoothed)), key=smoothed.__getitem__)
    peak_bin = bins[peak_i]
    peak_count = hist[peak_bin]

    # Sub-bin refinement: count-weighted centroid over a window around the peak.
    lo = max(0, peak_i - smooth_window)
    hi = min(len(bins), peak_i + smooth_window + 1)
    weight = sum(counts[i] for i in range(lo, hi))
    if weight > 0:
        centroid = sum((bins[i] + bin_size / 2) * counts[i] for i in range(lo, hi)) / weight
        predicted = int(round(centroid))
    else:
        predicted = peak_bin + bin_size // 2

    # Multimer flag: is there a comparable peak near 2x the predicted size?
    peak_height = smoothed[peak_i]
    multimer = False
    for i, b in enumerate(bins):
        if abs(b - 2 * predicted) <= bin_size and smoothed[i] >= multimer_ratio * peak_height:
            multimer = True
            break

    return predicted, peak_count, total_reads, multimer


def read_predicted_sizes(path: Path) -> dict[str, int | None]:
    """Read ``predicted_sizes.tsv`` into {barcode: predicted_size or None}."""
    sizes: dict[str, int | None] = {}
    with open(path, encoding="utf-8") as fh:
        fh.readline()  # header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            sizes[parts[0]] = int(parts[1]) if parts[1] else None
    return sizes


def apply_approx_fallback(
    read_estimate: int | None,
    approx: int | None,
    *,
    tol: float = 0.5,
) -> tuple[int | None, str]:
    """Fall back to the operator's *approx* size when the read-length estimate fails.

    Large plasmids yield few full-length reads, so the read-length histogram is
    dominated by short fragments and ``read_estimate`` collapses to a tiny value
    (e.g. 671 for a 9 kb plasmid). When an operator ``approx_size`` is available and
    the read estimate is missing or implausible — outside ``[tol, 1/tol] * approx``
    — we use ``approx`` instead (matching EPI2ME, which drives assembly from the
    sample sheet). Otherwise the data-driven read estimate is kept (it is more
    precise than a round operator guess). Returns ``(size, source)``.
    """
    if approx is None or approx <= 0:
        return read_estimate, "reads"
    if read_estimate is None or read_estimate <= 0:
        return approx, "approx_size"
    if read_estimate < tol * approx or read_estimate > approx / tol:
        return approx, "approx_size"
    return read_estimate, "reads"


def write_predicted_sizes(path: Path, results: list[SizePrediction]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tpredicted_size\tpeak_count\ttotal_reads\tmultimer\tsource\tread_estimate\n")
        for r in results:
            size = "" if r.predicted_size is None else str(r.predicted_size)
            read_est = "" if r.read_estimate is None else str(r.read_estimate)
            fh.write(
                f"{r.barcode}\t{size}\t{r.peak_count}\t{r.total_reads}\t"
                f"{'yes' if r.multimer else 'no'}\t{r.source}\t{read_est}\n"
            )


def run(
    input_dir: Path,
    output_dir: Path,
    *,
    min_size: int = 500,
    smooth_window: int = 3,
    approx_sizes: dict[str, int] | None = None,
    approx_tol: float = 0.5,
) -> list[SizePrediction]:
    """Predict plasmid sizes from the trim step's ``length_hist.tsv``.

    If *approx_sizes* (barcode -> operator approx_size, from the sample sheet) is
    given, it is used as a fallback when the read-length estimate fails or is
    implausible (see :func:`apply_approx_fallback`).
    """
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)

    hist_path = input_dir / LENGTH_HIST_FILENAME
    if not hist_path.exists():
        raise FileNotFoundError(
            f"{hist_path} not found (run the 'trim' step first — it emits the histogram)."
        )

    hists = read_length_hist(hist_path)
    approx_sizes = approx_sizes or {}
    output_dir.mkdir(parents=True, exist_ok=True)

    results: list[SizePrediction] = []
    for barcode in sorted(hists):
        read_est, peak_count, total_reads, multimer = predict_size(
            hists[barcode], min_size=min_size, smooth_window=smooth_window
        )
        size, source = apply_approx_fallback(
            read_est, approx_sizes.get(barcode), tol=approx_tol
        )
        results.append(
            SizePrediction(barcode, size, peak_count, total_reads, multimer, source, read_est)
        )

    write_predicted_sizes(output_dir / PREDICTED_SIZES_FILENAME, results)
    return results
