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
    """The histogram's bin width (the trim ``hist_bin``), from the GCD of the bin gaps.

    The smallest gap alone is wrong on a sparse histogram whose bins don't all sit on the same
    grid (a 150 bp gap between two 100 bp-spaced bins would infer 50, and the dense grid built
    from it then lands between real bins). The GCD recovers the true spacing."""
    import math
    from functools import reduce

    gaps = [b - a for a, b in zip(bins, bins[1:]) if b - a > 0]
    if not gaps:
        return 100
    return max(1, reduce(math.gcd, gaps))


# A read-length peak below this is fragment noise, not a molecule (mirrors qc.MIN_CREDIBLE_PEAK
# and subsample's min_plasmid_size gate).
_MIN_CREDIBLE_PEAK = 1000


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


def _dense_hist(hist: dict[int, int], min_size: int, bin_size: int):
    """A DENSE bp-indexed (bins, counts) from the first present bin >= min_size to the
    last, stepping by ``bin_size`` and inserting 0 for absent bins.

    Smoothing and the centroid window index by POSITION, so they must run over bp-adjacent
    bins. Over the compacted (gap-collapsed) key list a gap makes ``+/- smooth_window``
    jump across an empty span -- averaging or centroid-ing two distinct peaks together and
    mis-sizing a sparse/bimodal read-length distribution.
    """
    present = sorted(b for b in hist if b >= min_size)
    if not present:
        return [], []
    bins = list(range(present[0], present[-1] + 1, bin_size))
    return bins, [hist.get(b, 0) for b in bins]


# A plasmid-length peak behind a fragment shoulder must stand this far above the mass just
# below it, and hold at least this many reads, to be taken for the molecule. Fewer reads
# than this can't be assembled anyway (the draw needs ~24x of plasmid-length reads), and a
# bump of a few long fragments would send the draw to the wrong size: a 15.6 kb plasmid
# at 2.1 fmol has 4 reads at its own length and 7 in a 7 kb fragment bump.
_MASS_PEAK_PROMINENCE = 2.0
_MASS_PEAK_MIN_READS = 10


def _plasmid_mass_peak(bins, counts, bin_size, smooth_window):
    """The bin of the plasmid in a fragment-heavy library, or None.

    Tn5 over-fragmentation (rapid barcoding of dilute plasmid) leaves a falling
    shoulder of short reads that can outweigh the plasmid even in BASES near 1 kb, so the
    heaviest bin at molecule scale is the shoulder, not the molecule: a 3,987 bp plasmid came
    out as ~1 kb and was refused, though 68 reads spanned it. The molecule is a local peak of
    mass that stands out from the shoulder below it; take the heaviest such peak at 1 kb or
    more, backed by enough reads to assemble. None when nothing stands out (the library is
    fragments, and the barcode is refused as before)."""
    mass = _moving_average([(b + bin_size / 2) * c for b, c in zip(bins, counts)],
                           smooth_window)
    k = max(2, 1000 // bin_size)                          # the ~1 kb of shoulder below

    def stands_out(i):
        below = sorted(mass[max(0, i - k):max(0, i - 1)])
        return mass[i] >= _MASS_PEAK_PROMINENCE * (below[len(below) // 2] if below else 0.0)

    def molecule_scale(i):
        return bins[i] + bin_size // 2 >= _MIN_CREDIBLE_PEAK

    # The heaviest bin, when it is a peak of its own (the case this rescue was built for, and
    # every low-coverage benchmark barcode it fires on).
    top = max(range(len(mass)), key=mass.__getitem__)
    if molecule_scale(top) and stands_out(top):
        return top
    # The heaviest bin is fragment shoulder: look past it for the molecule.
    best = None
    for i in range(len(bins)):
        if not molecule_scale(i) or mass[i] <= 0:
            continue
        if sum(counts[max(0, i - 1):i + 2]) < _MASS_PEAK_MIN_READS:
            continue
        if stands_out(i) and (best is None or mass[i] > mass[best]):
            best = i
    return best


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
    bin_size = _infer_bin_size(sorted(hist))
    bins, counts = _dense_hist(hist, min_size, bin_size)
    if not bins:
        return None, 0, 0, False

    total_reads = sum(counts)

    smoothed = _moving_average([float(c) for c in counts], smooth_window)
    peak_i = max(range(len(smoothed)), key=smoothed.__getitem__)

    # Fragment-heavy rescue: a library with many short fragments can hold more READS in a
    # ~600 bp junk bin than in the plasmid's own bin, predicting ~690 bp - below the size
    # gate, so the barcode was skipped and produced nothing (3 of 384 benchmark clones).
    # Only when the count peak lands below molecule scale, re-pick it by SEQUENCE MASS
    # (length x reads). Gated this way, a healthy or concatemer-heavy library is untouched:
    # mass weighting alone would prefer a dimer peak that carries more bases.
    if bins[peak_i] + bin_size // 2 < _MIN_CREDIBLE_PEAK:
        mass_i = _plasmid_mass_peak(bins, counts, bin_size, smooth_window)
        if mass_i is not None:
            log.info("read-length peak %d bp is below molecule scale; using the "
                     "sequence-mass peak %d bp instead (fragment-heavy library)",
                     bins[peak_i] + bin_size // 2, bins[mass_i] + bin_size // 2)
            peak_i = mass_i
    peak_bin = bins[peak_i]
    peak_count = hist.get(peak_bin, 0)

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


def find_candidate_peaks(
    hist: dict[int, int],
    *,
    min_size: int = 500,
    smooth_window: int = 3,
    rel_height: float = 0.4,
    max_candidates: int = 4,
) -> list[int]:
    """Distinct candidate plasmid sizes = the significant peaks in the read-length
    histogram (each at least ``rel_height`` of the tallest), refined to sub-bin resolution
    and de-duplicated, EXCLUDING integer multiples of a smaller peak (concatemers). Sorted
    dominant-first. One peak → one candidate; several comparable peaks → an ambiguous
    sample whose true size can't be told from the reads alone.
    """
    bin_size = _infer_bin_size(sorted(hist))
    bins, counts = _dense_hist(hist, min_size, bin_size)
    if not bins:
        return []
    smoothed = _moving_average([float(c) for c in counts], smooth_window)
    peak_h = max(smoothed) if smoothed else 0.0
    if peak_h <= 0:
        return []

    raw: list[tuple[float, int]] = []
    for i in range(len(bins)):
        if smoothed[i] < rel_height * peak_h:
            continue
        lo, hi = max(0, i - 1), min(len(bins), i + 2)
        if smoothed[i] < max(smoothed[lo:hi]):        # not a local maximum
            continue
        a, b = max(0, i - smooth_window), min(len(bins), i + smooth_window + 1)
        w = sum(counts[j] for j in range(a, b))
        size = (int(round(sum((bins[j] + bin_size / 2) * counts[j] for j in range(a, b)) / w))
                if w else bins[i] + bin_size // 2)
        raw.append((smoothed[i], size))

    raw.sort(reverse=True)                            # (height, size), tallest first
    kept: list[int] = []
    for height, size in raw:
        if any(abs(size - s) <= 2 * bin_size for s in kept):
            continue                                  # merge near-equal peaks
        # Drop a concatemer of a smaller SUBSTANTIAL peak (kept or not, so a dimer taller
        # than its monomer is still caught). The smaller peak must carry real support --
        # at least a quarter of this peak's height -- so a genuine dominant plasmid that is
        # merely coincidentally ~k× a minor fragment/noise peak is NOT dropped, while a true
        # monomer still suppresses its dimer.
        if any(sh >= 0.25 * height and s < size
               and abs(size - k * s) <= max(2 * bin_size, int(0.02 * size))
               for sh, s in raw for k in (2, 3, 4)):
            continue
        kept.append(size)
        if len(kept) >= max_candidates:
            break
    return kept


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


MIN_CREDIBLE_PEAK = 1000     # a read-length peak below this is fragment noise, not a molecule


def apply_approx_fallback(
    read_estimate: int | None,
    approx: int | None,
    *,
    min_credible_peak: int = MIN_CREDIBLE_PEAK,
) -> tuple[int | None, str]:
    """Choose the size that drives assembly: the read-length estimate, falling back to the
    operator's *approx* ONLY when the reads give no usable signal.

    The read-length peak IS the molecule the reads came from, so a CREDIBLE read estimate
    is ALWAYS kept — even when it disagrees with the operator's ``approx``. The prediction
    must NOT be silently set to ``approx`` just because they differ: a disagreement means
    the ``approx`` (or the sample) is wrong, which QC flags — it doesn't mean the reads are
    wrong. ``approx`` is used only when the read estimate is missing or below molecule
    scale (< ``min_credible_peak`` — fragment noise; a large plasmid yields few full-length
    reads and its read peak collapses here, e.g. ~671 for a 9 kb plasmid). Returns
    ``(size, source)``.
    """
    if approx is None or approx <= 0:
        return read_estimate, "reads"
    if read_estimate is None or read_estimate < min_credible_peak:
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
    min_credible_peak: int = MIN_CREDIBLE_PEAK,
    force_sizes: dict[str, int] | None = None,
) -> list[SizePrediction]:
    """Predict plasmid sizes from the trim step's ``length_hist.tsv``.

    If *approx_sizes* (barcode -> operator approx_size, from the sample sheet) is given, it
    is used ONLY as a fallback when the read-length estimate is missing or fragment-noise
    (see :func:`apply_approx_fallback`) — a credible read estimate is never overwritten by
    the operator's size. *force_sizes* (barcode -> size) hard-sets the predicted size (the
    portal's per-candidate multi-size fan-out uses this to drive one run per read peak).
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
    force_sizes = force_sizes or {}
    output_dir.mkdir(parents=True, exist_ok=True)

    results: list[SizePrediction] = []
    for barcode in sorted(hists):
        read_est, peak_count, total_reads, multimer = predict_size(
            hists[barcode], min_size=min_size, smooth_window=smooth_window
        )
        if force_sizes.get(barcode):
            size, source = int(force_sizes[barcode]), "forced"
        else:
            size, source = apply_approx_fallback(
                read_est, approx_sizes.get(barcode), min_credible_peak=min_credible_peak
            )
        results.append(
            SizePrediction(barcode, size, peak_count, total_reads, multimer, source, read_est)
        )

    write_predicted_sizes(output_dir / PREDICTED_SIZES_FILENAME, results)
    return results
