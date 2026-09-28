"""Unit tests for the size-prediction step (validation_engine/steps/predict.py).

This step is entirely pure / plain-file I/O: it estimates each barcode's plasmid
size from a read-length histogram and never touches a bio tool. So the tests call
the public functions directly with hand-built {bin_start: count} dicts, round-trip
the TSV readers/writers against temp files, and drive run() end-to-end by writing a
length_hist.tsv into a temp input dir and reading back predicted_sizes.tsv.

Covered: predict_size, find_candidate_peaks, apply_approx_fallback, read_length_hist,
read_predicted_sizes, write_predicted_sizes, run. Every expected value below was
derived by walking the module's own arithmetic (moving-average smoothing, count-
weighted sub-bin centroid, concatemer exclusion) and is asserted exactly.

Run:  python -m unittest tests.test_predict -v
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from validation_engine.steps.predict import (
    LENGTH_HIST_FILENAME,
    PREDICTED_SIZES_FILENAME,
    SizePrediction,
    apply_approx_fallback,
    find_candidate_peaks,
    predict_size,
    read_length_hist,
    read_predicted_sizes,
    run,
    write_predicted_sizes,
)


# A symmetric single-peak histogram centred on the 1000 bin. The count-weighted
# sub-bin centroid over the whole (symmetric) window lands on the centre bin's
# midpoint 1050, and the smoothing keeps the peak at the 1000 bin.
SINGLE_PEAK = {700: 3, 800: 8, 900: 20, 1000: 50, 1100: 20, 1200: 8, 1300: 3}


class TestPredictSize(unittest.TestCase):
    def test_single_sharp_peak(self):
        # Symmetric peak on the 1100 bin -> centroid on that bin's midpoint 1150.
        hist = {900: 3, 1000: 10, 1100: 50, 1200: 10, 1300: 3}
        predicted, peak_count, total_reads, multimer = predict_size(hist, min_size=500)
        self.assertEqual(predicted, 1150)
        self.assertEqual(peak_count, 50)
        self.assertEqual(total_reads, 76)   # 3 + 10 + 50 + 10 + 3
        self.assertFalse(multimer)

    def test_no_signal_below_min_size(self):
        # Every bin is below min_size -> no usable signal at all.
        result = predict_size({100: 5, 200: 3}, min_size=500)
        self.assertEqual(result, (None, 0, 0, False))

    def test_multimer_flag_set_when_2x_peak_present(self):
        # Main peak ~1000 plus a comparable peak near 2x (2000/2100).
        hist = {
            700: 3, 800: 8, 900: 20, 1000: 50, 1100: 20, 1200: 8, 1300: 3,
            1900: 5, 2000: 30, 2100: 5,
        }
        predicted, peak_count, total_reads, multimer = predict_size(hist, min_size=500)
        self.assertEqual(predicted, 1050)
        self.assertEqual(peak_count, 50)
        self.assertEqual(total_reads, 152)
        self.assertTrue(multimer)

    def test_multimer_flag_clear_without_2x_peak(self):
        # Same main peak, no 2x companion -> multimer stays False, size unchanged.
        predicted, peak_count, total_reads, multimer = predict_size(SINGLE_PEAK, min_size=500)
        self.assertEqual(predicted, 1050)
        self.assertEqual(peak_count, 50)
        self.assertEqual(total_reads, 112)
        self.assertFalse(multimer)


class TestApplyApproxFallback(unittest.TestCase):
    def test_credible_read_estimate_is_never_overwritten(self):
        # read estimate >= MIN_CREDIBLE_PEAK (1000): kept even though approx disagrees.
        self.assertEqual(apply_approx_fallback(3000, 9000), (3000, "reads"))

    def test_fragment_noise_falls_back_to_approx(self):
        # read estimate below molecule scale -> operator approx takes over.
        self.assertEqual(apply_approx_fallback(671, 9000), (9000, "approx_size"))

    def test_missing_read_estimate_falls_back_to_approx(self):
        self.assertEqual(apply_approx_fallback(None, 5000), (5000, "approx_size"))

    def test_no_usable_approx_keeps_reads(self):
        # approx None / zero / negative are all "no approx" -> keep the read estimate.
        self.assertEqual(apply_approx_fallback(671, None), (671, "reads"))
        self.assertEqual(apply_approx_fallback(671, 0), (671, "reads"))
        self.assertEqual(apply_approx_fallback(671, -5), (671, "reads"))


class TestFindCandidatePeaks(unittest.TestCase):
    def test_single_dominant_peak_one_candidate(self):
        self.assertEqual(find_candidate_peaks(SINGLE_PEAK, min_size=500), [1050])

    def test_no_bins_above_min_size_returns_empty(self):
        # Every bin is below min_size -> no candidates (early return, no spurious [0]).
        self.assertEqual(find_candidate_peaks({100: 5, 200: 3}, min_size=500), [])

    def test_all_zero_counts_returns_empty(self):
        # Bins exist above min_size but carry no reads -> peak height 0 -> no candidates.
        self.assertEqual(find_candidate_peaks({600: 0, 700: 0}, min_size=500), [])

    def test_concatemer_multiple_is_excluded(self):
        # A genuine ~1000 peak with a ~2x companion: the 2x multiple is dropped.
        hist = {
            700: 3, 800: 8, 900: 20, 1000: 50, 1100: 20, 1200: 8, 1300: 3,
            1900: 5, 2000: 30, 2100: 5,
        }
        self.assertEqual(find_candidate_peaks(hist, min_size=500), [1050])

    def test_taller_dimer_peak_is_still_excluded(self):
        # Regression: the ~2x (dimer) peak is TALLER than the monomer. Comparing only
        # against already-kept peaks kept the taller dimer first and never dropped it, so
        # prediction picked 2x the true size. It must still be excluded as a concatemer.
        hist = {
            700: 3, 800: 8, 900: 20, 1000: 50, 1100: 20, 1200: 8, 1300: 3,
            1900: 12, 2000: 80, 2100: 12,        # dimer taller than the monomer
        }
        self.assertEqual(find_candidate_peaks(hist, min_size=500), [1050])

    def test_dominant_peak_not_dropped_over_a_minor_fragment_multiple(self):
        # A genuine dominant ~6000 plasmid with a MINOR ~3000 fragment (~8% height). The
        # 6000 must NOT be dropped as a "dimer" of the tiny 3000 -- the smaller peak lacks
        # the support to suppress it (else the true dominant size is silently lost).
        hist = {
            5800: 5, 5900: 25, 6000: 100, 6100: 25, 6200: 5,   # dominant 6000
            2950: 2, 3000: 8, 3050: 2,                          # minor fragment ~8% height
        }
        peaks = find_candidate_peaks(hist, min_size=500)
        self.assertTrue(peaks)                                       # not everything dropped
        self.assertTrue(any(abs(p - 6000) <= 200 for p in peaks),   # true dominant kept (smoothed centroid)
                        f"true dominant ~6000 was dropped: {peaks}")
        self.assertFalse(any(p < 4000 for p in peaks),              # not collapsed onto the 3000 fragment
                         f"dominant replaced by the fragment: {peaks}")

    def test_two_genuinely_distinct_peaks(self):
        # ~1000 and ~3500 are not integer multiples -> both kept, tallest first.
        hist = {
            700: 3, 800: 8, 900: 20, 1000: 50, 1100: 20, 1200: 8, 1300: 3,
            3300: 4, 3400: 15, 3500: 40, 3600: 15, 3700: 4,
        }
        candidates = find_candidate_peaks(hist, min_size=500)
        # 3550 = the symmetric 3500 peak's count-weighted centroid (bin-start 3500 + the
        # bin_size/2 offset). Earlier this read 3469 because the compacted-bin window jumped
        # the 1300->3300 gap and dragged the centroid toward the 1000 peak; the dense-array
        # fix keeps the two peaks separate.
        self.assertEqual(candidates, [1050, 3550])
        self.assertEqual(candidates[0], 1050)   # the tallest/dominant peak leads

    def test_bimodal_gap_does_not_pull_the_centroid_across(self):
        # A dominant ~3100 peak and a distant ~9100 peak with a large empty gap between.
        # The dominant size must centroid within its own peak, not be dragged toward 9100.
        hist = {3000: 5, 3100: 40, 3200: 5, 9000: 6, 9100: 8, 9200: 6}
        pred, _pk, _tot, _mm = predict_size(hist)
        self.assertLess(abs(pred - 3150), 60)   # ~3100 peak + half-bin, not pulled high


class TestPredictedSizesRoundTrip(unittest.TestCase):
    def test_parse_int_and_blank_rows(self):
        # A hand-written TSV: one integer size, one blank (None) size.
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "predicted_sizes.tsv"
            path.write_text(
                "barcode\tpredicted_size\tpeak_count\ttotal_reads\tmultimer\tsource\tread_estimate\n"
                "bc1\t1500\t40\t100\tno\treads\t1500\n"
                "bc2\t\t0\t0\tno\treads\t\n",
                encoding="utf-8",
            )
            self.assertEqual(read_predicted_sizes(path), {"bc1": 1500, "bc2": None})

    def test_write_then_read_round_trips_including_none(self):
        results = [
            SizePrediction("bc1", 1500, 40, 100, False, "reads", 1500),
            SizePrediction("bc2", None, 0, 0, False, "reads", None),
            # multimer=True with peak_count != total_reads exercises the 'yes'
            # branch of write_predicted_sizes and pins the field order.
            SizePrediction("bc3", 3000, 12, 99, True, "reads", 3000),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "predicted_sizes.tsv"
            write_predicted_sizes(path, results)
            self.assertEqual(
                read_predicted_sizes(path),
                {"bc1": 1500, "bc2": None, "bc3": 3000},
            )
            # read_predicted_sizes drops every non-size column, so parse the full
            # rows to lock the multimer flag word and the peak_count/total_reads
            # field positions in the write format string.
            rows = _parse_predicted_rows(path)
            self.assertEqual(rows["bc3"]["multimer"], "yes")
            self.assertEqual(rows["bc3"]["peak_count"], "12")
            self.assertEqual(rows["bc3"]["total_reads"], "99")
            self.assertEqual(rows["bc3"]["source"], "reads")
            self.assertEqual(rows["bc3"]["read_estimate"], "3000")
            self.assertEqual(rows["bc1"]["multimer"], "no")


def _write_length_hist(path: Path, hists: dict[str, dict[int, int]]) -> None:
    """Emit a trim-style length_hist.tsv the way run() expects to read it."""
    lines = ["barcode\tbin_start\tcount"]
    for barcode in sorted(hists):
        for bin_start in sorted(hists[barcode]):
            lines.append(f"{barcode}\t{bin_start}\t{hists[barcode][bin_start]}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _parse_predicted_rows(path: Path) -> dict[str, dict[str, str]]:
    """Parse the full predicted_sizes.tsv into {barcode: {column: value}}."""
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    rows: dict[str, dict[str, str]] = {}
    for line in lines[1:]:
        parts = line.split("\t")
        rows[parts[0]] = dict(zip(header, parts))
    return rows


class TestRunEndToEnd(unittest.TestCase):
    def test_length_hist_round_trip(self):
        # read_length_hist reconstructs exactly what we wrote out.
        hists = {"bcA": {500: 5, 600: 20, 700: 50}, "bcB": {1000: 10}}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / LENGTH_HIST_FILENAME
            _write_length_hist(path, hists)
            self.assertEqual(read_length_hist(path), hists)

    def test_run_applies_force_and_approx_fallback(self):
        hists = {
            "bc_force": SINGLE_PEAK,                                  # read est 1050
            "bc_frag": {500: 5, 600: 20, 700: 50, 800: 20, 900: 5},  # read est 750 (fragment noise)
            "bc_reads": {1700: 3, 1800: 8, 1900: 20, 2000: 50,
                         2100: 20, 2200: 8, 2300: 3},                # read est 2050 (credible)
        }
        with tempfile.TemporaryDirectory() as tmp:
            input_dir = Path(tmp) / "in"
            output_dir = Path(tmp) / "out"
            input_dir.mkdir()
            _write_length_hist(input_dir / LENGTH_HIST_FILENAME, hists)

            results = run(
                input_dir,
                output_dir,
                # bc_force also carries an approx_size (8000) so this proves force
                # beats a PRESENT approx, not merely the read estimate.
                approx_sizes={"bc_force": 8000, "bc_frag": 8000, "bc_reads": 9999},
                force_sizes={"bc_force": 4200},
            )

            by_bc = {r.barcode: r for r in results}

            # forced barcode: predicted size is hard-set to 4200 (neither its read
            # estimate 1050 nor its approx 8000), source == 'forced', but the read
            # estimate is still computed and recorded.
            self.assertEqual(by_bc["bc_force"].predicted_size, 4200)
            self.assertEqual(by_bc["bc_force"].source, "forced")
            self.assertEqual(by_bc["bc_force"].read_estimate, 1050)

            # fragment-noise barcode: read estimate (750) is below molecule scale,
            # so the operator's approx (8000) is used.
            self.assertEqual(by_bc["bc_frag"].predicted_size, 8000)
            self.assertEqual(by_bc["bc_frag"].source, "approx_size")
            self.assertEqual(by_bc["bc_frag"].read_estimate, 750)

            # credible read barcode: approx (9999) is ignored; the reads win.
            self.assertEqual(by_bc["bc_reads"].predicted_size, 2050)
            self.assertEqual(by_bc["bc_reads"].source, "reads")
            self.assertEqual(by_bc["bc_reads"].read_estimate, 2050)

            # predicted_sizes.tsv on disk reflects both overrides.
            out_path = output_dir / PREDICTED_SIZES_FILENAME
            self.assertEqual(
                read_predicted_sizes(out_path),
                {"bc_force": 4200, "bc_frag": 8000, "bc_reads": 2050},
            )
            rows = _parse_predicted_rows(out_path)
            self.assertEqual(rows["bc_force"]["source"], "forced")
            self.assertEqual(rows["bc_frag"]["source"], "approx_size")
            self.assertEqual(rows["bc_reads"]["source"], "reads")
            self.assertEqual(rows["bc_frag"]["read_estimate"], "750")

    def test_run_missing_hist_raises(self):
        with tempfile.TemporaryDirectory() as tmp:
            input_dir = Path(tmp) / "empty_in"
            output_dir = Path(tmp) / "out"
            input_dir.mkdir()  # no length_hist.tsv inside
            with self.assertRaises(FileNotFoundError):
                run(input_dir, output_dir)

class TestBinInference(unittest.TestCase):
    def test_gcd_of_gaps_not_the_smallest_gap(self):
        from validation_engine.steps.predict import _infer_bin_size
        self.assertEqual(_infer_bin_size([0, 100, 200, 300]), 100)
        # a sparse histogram: gaps 100 and 150 -> the smallest gap (50 after the odd bin) would
        # build a grid that misses real bins; the GCD recovers the true 50 bp spacing
        self.assertEqual(_infer_bin_size([0, 100, 250, 350]), 50)
        self.assertEqual(_infer_bin_size([500]), 100)          # single bin -> default

    def test_sparse_histogram_still_predicts_the_peak(self):
        hist = {1000: 5, 2000: 50, 2100: 40, 3500: 5}
        predicted, _p, _t, _m = predict_size(hist, min_size=500)
        self.assertGreater(predicted, 1500)
        self.assertLess(predicted, 2600)


class TestFragmentHeavyRescue(unittest.TestCase):
    """A fragment-heavy library can hold more READS in a short junk bin than in the plasmid's
    own bin; the size peak is then re-picked by sequence mass so the barcode isn't skipped."""

    def _hist(self, plasmid_bin, plasmid_reads, junk_reads):
        # short-fragment ramp (0-900 bp) + the plasmid's own bin
        h = {b: junk_reads for b in range(500, 1000, 100)}
        h.update({b: junk_reads // 2 for b in range(1000, 1500, 100)})
        h[plasmid_bin] = plasmid_reads
        return h

    def test_short_junk_peak_is_rescued_by_sequence_mass(self):
        # 700 reads x 6.7 kb (4.7 Mb) vs 730 reads x ~0.6 kb (0.45 Mb): fragments win on
        # count, the plasmid wins on bases.
        hist = self._hist(6700, 700, 730)
        predicted, _peak, _total, _multi = predict_size(hist, min_size=500)
        self.assertAlmostEqual(predicted, 6750, delta=150)

    def test_genuinely_small_plasmid_is_not_moved(self):
        # a real ~800 bp molecule with no larger population: nothing to rescue to
        hist = {600: 5, 700: 30, 800: 120, 900: 30, 1000: 5}
        predicted, _p, _t, _m = predict_size(hist, min_size=500)
        self.assertLess(predicted, 1000)

    def test_concatemer_library_still_predicts_the_monomer(self):
        # the 2x peak carries MORE bases; mass weighting alone would pick it, the gate stops that
        hist = {700: 3, 800: 8, 900: 20, 1000: 50, 1100: 20, 1200: 8, 1300: 3,
                1900: 5, 2000: 30, 2100: 5}
        predicted, _p, _t, multimer = predict_size(hist, min_size=500)
        self.assertEqual(predicted, 1050)
        self.assertTrue(multimer)

    def test_healthy_library_unchanged(self):
        hist = {6900: 40, 7000: 300, 7100: 4378, 7200: 300, 7300: 40, 500: 20, 600: 15}
        predicted, _p, _t, _m = predict_size(hist, min_size=500)
        self.assertAlmostEqual(predicted, 7150, delta=120)

    @staticmethod
    def _tagmented(extra):
        """A dilute Tn5 library: Tn5 over-fragmentation leaves a falling shoulder of short
        reads from 500 bp to ~3.5 kb that outweighs the plasmid even in bases near 1 kb."""
        h, c = {}, 1500.0
        for b in range(500, 3600, 100):
            h[b] = int(c)
            c *= 0.85
        h.update(extra)
        return h

    def test_plasmid_behind_a_fragment_shoulder_is_found(self):
        # A dilute Tn5 library of a 3,987 bp plasmid (68 full-length reads in 7,924): the mass re-pick
        # landed on the ~1 kb shoulder and the barcode was refused as below the minimum size
        hist = self._tagmented({3900: 10, 4000: 50, 4100: 8})
        predicted, _p, _t, _m = predict_size(hist, min_size=500)
        self.assertAlmostEqual(predicted, 4000, delta=150)

    def test_a_large_plasmid_with_enough_full_length_reads_is_sized(self):
        # a 15.6 kb plasmid with ~20 full-length reads behind the shoulder
        hist = self._tagmented({15500: 14, 15600: 6})
        predicted, _p, _t, _m = predict_size(hist, min_size=500)
        self.assertAlmostEqual(predicted, 15550, delta=150)

    def test_a_heavy_shoulder_just_above_1_kb_is_not_the_plasmid(self):
        # A dilute Tn5 library of a 15.6 kb plasmid: the fragments' mass peaked at ~1 kb, so the
        # rescue took the shoulder for the plasmid and a 1,158 bp fragment was assembled
        hist = {600: 600, 700: 520, 800: 470, 900: 440, 1000: 450, 1100: 440, 1200: 330,
                1300: 200, 1400: 130, 1500: 90, 1600: 60, 1700: 40, 1800: 25, 1900: 15,
                2000: 8, 15500: 14, 15600: 6}
        predicted, _p, _t, _m = predict_size(hist, min_size=500)
        self.assertAlmostEqual(predicted, 15550, delta=150)

    def test_a_handful_of_reads_is_not_a_peak(self):
        # a few long reads can't be assembled, and taking them for the molecule sends the draw
        # to the wrong size: the 15.6 kb plasmid at 2.1 fmol has 4 reads at 15.6 kb and 7 in a 7 kb
        # fragment bump; at 0.5 fmol 3 stray 3.3 kb fragments
        for extra in ({3300: 3}, {7000: 3, 7100: 4, 15500: 3, 15600: 1}):
            predicted, _p, _t, _m = predict_size(self._tagmented(extra), min_size=500)
            self.assertLess(predicted, 1000, extra)


if __name__ == "__main__":
    unittest.main(verbosity=2)
