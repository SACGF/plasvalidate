"""Tool-free unit tests for the per-barcode subsample step.

Everything here runs on pure stdlib + validation_engine: reads are real
``FastqRecord`` objects (all we need is their ``.length``), inputs are written
with the package's own ``write_record`` and outputs re-read with
``iter_records`` — no aligner/assembler/network. The tests pin the two skip
gates (too-small / low-coverage), the coverage-targeted draw budget, the honest
unique-vs-achieved coverage signal, the ``index_offset`` append-without-overwrite
numbering, and the two pure helpers (``_draw_order`` uniform + length-weighted,
``_auto_bias_applies`` concatemer detection).

Run:  python -m unittest tests.test_subsample -v
"""

from __future__ import annotations

import random
import shutil
import tempfile
import unittest
from pathlib import Path

import validation_engine.steps.subsample as subsample_step
from validation_engine.fastq import FastqRecord, iter_records, open_text, write_record
from validation_engine.steps.subsample import (
    SUMMARY_FILENAME,
    SubsampleResult,
    _auto_bias_applies,
    _draw_order,
    _subsample_worker,
    run,
    subsample_barcode,
)


def make_record(length: int, i: int = 0) -> FastqRecord:
    """A syntactically valid FASTQ record whose ``.length`` is *length*."""
    return FastqRecord(header=f"@read{i}", seq="A" * length, plus="+", qual="I" * length)


def write_fastq(path: Path, records) -> None:
    with open_text(path, "wt") as fh:
        for r in records:
            write_record(fh, r)


class _Tmp(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)


class TestGates(_Tmp):
    def test_size_gate_skips_without_opening_file(self):
        # predicted 800 < min 1000 -> decided from the prediction alone; the file
        # (which does not exist) must never be opened.
        missing = self.tmp / "never_read.fastq"
        self.assertFalse(missing.exists())
        res = subsample_barcode(
            "bc01", missing, self.tmp, predicted_size=800,
            min_plasmid_size=1000, subsamples=3, compress=False,
        )
        self.assertIsInstance(res, SubsampleResult)
        self.assertEqual(res.status, "too_small")
        self.assertEqual(res.predicted_size, 800)
        self.assertEqual(res.reads_in, 0)
        self.assertEqual(res.outputs, [])
        self.assertEqual(res.n_subsamples, 0)
        self.assertEqual(res.available_coverage, 0.0)
        self.assertFalse(res.sufficient)

    def test_no_size_prediction_skips_without_opening_file(self):
        # Regression: predicted_size=None bypassed both gates (coverage is undefined
        # without a size) and drew every read for the assembler. It must skip as 'no_size'
        # and never open the file.
        missing = self.tmp / "never_read.fastq"
        self.assertFalse(missing.exists())
        for size in (None, 0):
            res = subsample_barcode(
                "bc01", missing, self.tmp, predicted_size=size,
                min_plasmid_size=1000, subsamples=3, compress=False,
            )
            self.assertEqual(res.status, "no_size")
            self.assertEqual(res.outputs, [])
            self.assertFalse(res.sufficient)

    def test_low_coverage_gate_records_available_and_skips(self):
        # 10 x 1000 bp = 10000 bases over a 2000 bp plasmid -> 5.0x available,
        # well below the 48x floor.
        in_path = self.tmp / "bc02.fastq"
        write_fastq(in_path, [make_record(1000, i) for i in range(10)])
        res = subsample_barcode(
            "bc02", in_path, self.tmp, predicted_size=2000,
            min_plasmid_size=1000, min_coverage=48.0, subsamples=3, compress=False,
        )
        self.assertEqual(res.status, "low_coverage")
        self.assertEqual(res.reads_in, 10)
        self.assertAlmostEqual(res.available_coverage, 5.0, places=6)
        self.assertEqual(res.outputs, [])
        self.assertEqual(res.n_subsamples, 0)
        self.assertFalse(res.sufficient)
        # no output files were created
        self.assertEqual(sorted(p.name for p in self.tmp.iterdir()), ["bc02.fastq"])

    def test_the_default_floor_assembles_a_30x_barcode(self):
        # The default floor is 0.4 of the 60x target (24x). With the 0.8 floor (48x) the 30x
        # benchmark copy assembled none of its 384 clones; at 24x it got 362 exactly right,
        # and QC still FAILs each one on depth, so a thin sample gets a sequence to check
        # instead of none. Full-depth results were identical under both floors.
        from validation_engine.config import PipelineConfig
        cfg = PipelineConfig()
        floor = cfg.min_coverage_frac * cfg.target_coverage
        self.assertEqual(floor, 24.0)
        in_path = self.tmp / "bc30.fastq"
        write_fastq(in_path, [make_record(2000, i) for i in range(30)])    # 30x of 2000 bp
        res = subsample_barcode("bc30", in_path, self.tmp, predicted_size=2000,
                                min_plasmid_size=1000, min_coverage=floor, subsamples=3,
                                compress=False)
        self.assertEqual(res.status, "ok")
        self.assertTrue(res.sufficient)
        self.assertEqual(res.n_subsamples, 3)


class TestHappyPath(_Tmp):
    def test_target_budget_stops_each_subsample_at_target_bases(self):
        # 30 x 1000 bp = 30x available; target 10x -> target_bases=10000 -> each
        # draw keeps exactly 10 reads and stops.
        in_path = self.tmp / "bc03.fastq"
        write_fastq(in_path, [make_record(1000, i) for i in range(30)])
        res = subsample_barcode(
            "bc03", in_path, self.tmp, predicted_size=1000,
            target_coverage=10.0, min_coverage=5.0, subsamples=3, seed=0, compress=False,
        )
        self.assertEqual(res.status, "ok")
        self.assertTrue(res.sufficient)
        self.assertEqual(res.reads_in, 30)
        self.assertEqual(res.n_subsamples, 3)
        self.assertEqual(res.reads_per_subsample, [10, 10, 10])
        self.assertAlmostEqual(res.achieved_coverage, 10.0, places=6)
        self.assertAlmostEqual(res.available_coverage, 30.0, places=6)

        # every output file re-reads as valid FASTQ with exactly 10 full-length reads
        self.assertEqual(len(res.outputs), 3)
        for out in res.outputs:
            recs = list(iter_records(out))
            self.assertEqual(len(recs), 10)
            self.assertTrue(all(r.length == 1000 for r in recs))

    def test_unique_equals_achieved_when_all_reads_fit(self):
        # Budget bigger than the whole pool (100x target over 30x available) -> every
        # subsample keeps ALL reads, so the honest union coverage equals the per-
        # subsample coverage: the "subsamples reused the same reads" signal.
        in_path = self.tmp / "bc04.fastq"
        write_fastq(in_path, [make_record(1000, i) for i in range(30)])
        res = subsample_barcode(
            "bc04", in_path, self.tmp, predicted_size=1000,
            target_coverage=100.0, min_coverage=5.0, subsamples=3, seed=0, compress=False,
        )
        self.assertEqual(res.status, "ok")
        self.assertEqual(res.reads_per_subsample, [30, 30, 30])
        self.assertAlmostEqual(res.achieved_coverage, 30.0, places=6)
        self.assertAlmostEqual(res.unique_coverage, res.achieved_coverage, places=6)
        self.assertEqual(res.unique_reads, res.reads_in)
        self.assertEqual(res.unique_reads, 30)

    def test_unique_coverage_exceeds_achieved_when_subsamples_draw_distinct_reads(self):
        # 30 x 1000 bp pool, target 10x -> each of the 3 subsamples keeps a strict
        # minority (10 reads) via an independent seeded shuffle. Because the draws
        # differ, the UNION of reads used is larger than any single subsample, so the
        # honest ceiling (unique_coverage) sits above the per-subsample achieved
        # coverage. This exercises used_indices.update(kept): a bug that tracked only
        # the last subsample (used_indices = set(kept)) would report unique_reads == 10.
        in_path = self.tmp / "bc06.fastq"
        write_fastq(in_path, [make_record(1000, i) for i in range(30)])
        res = subsample_barcode(
            "bc06", in_path, self.tmp, predicted_size=1000,
            target_coverage=10.0, min_coverage=5.0, subsamples=3, seed=0, compress=False,
        )
        self.assertEqual(res.status, "ok")
        self.assertEqual(res.reads_per_subsample, [10, 10, 10])
        self.assertAlmostEqual(res.achieved_coverage, 10.0, places=6)
        # union across the three distinct draws is strictly larger than one draw
        self.assertGreater(res.unique_coverage, res.achieved_coverage)
        self.assertGreater(res.unique_reads, res.reads_per_subsample[0])
        self.assertLessEqual(res.unique_reads, res.reads_in)
        # exact deterministic union for seed=0
        self.assertEqual(res.unique_reads, 19)
        self.assertAlmostEqual(res.unique_coverage, 19.0, places=6)

    def test_index_offset_appends_without_overwrite(self):
        # index_offset=3, subsamples=2 -> sub4, sub5 (idx+1), the adaptive
        # append-fresh-subsamples-across-rounds contract.
        in_path = self.tmp / "bc05.fastq"
        write_fastq(in_path, [make_record(1000, i) for i in range(30)])
        res = subsample_barcode(
            "bc05", in_path, self.tmp, predicted_size=1000,
            target_coverage=10.0, min_coverage=5.0, subsamples=2,
            index_offset=3, seed=0, compress=False,
        )
        self.assertEqual(res.status, "ok")
        self.assertEqual(res.n_subsamples, 2)
        self.assertEqual([p.name for p in res.outputs], ["bc05.sub4.fastq", "bc05.sub5.fastq"])
        for out in res.outputs:
            self.assertTrue(out.exists())


class TestWindow(_Tmp):
    def test_length_window_applies_when_it_still_clears_coverage(self):
        # 60 x 1000 bp (in window >= 0.8*1000=800) + 20 x 500 bp (below window).
        # The windowed pool alone is 60x >= min_coverage(48) -> the window is applied
        # and only the 60 in-window reads are used.
        in_path = self.tmp / "bc07.fastq"
        write_fastq(
            in_path,
            [make_record(1000, i) for i in range(60)] + [make_record(500, 100 + i) for i in range(20)],
        )
        res = subsample_barcode(
            "bc07", in_path, self.tmp, predicted_size=1000,
            target_coverage=60.0, min_coverage=48.0, subsamples=2, seed=0,
            window_low=0.8, compress=False,
        )
        self.assertEqual(res.status, "ok")
        self.assertTrue(res.windowed)
        self.assertEqual(res.reads_in, 80)
        self.assertEqual(res.reads_windowed, 60)   # only the in-window reads

    def test_length_window_falls_back_to_all_reads_when_it_would_starve_coverage(self):
        # 10 x 1000 bp (in window >= 0.95*1000=950) + 80 x 500 bp (below window).
        # All reads give 50x (passes the coverage gate) but the windowed pool is only
        # 10x < min_coverage(48) -> the window is silently dropped and every read is used.
        in_path = self.tmp / "bc08.fastq"
        write_fastq(
            in_path,
            [make_record(1000, i) for i in range(10)] + [make_record(500, 100 + i) for i in range(80)],
        )
        res = subsample_barcode(
            "bc08", in_path, self.tmp, predicted_size=1000,
            target_coverage=60.0, min_coverage=48.0, subsamples=2, seed=0,
            window_low=0.95, compress=False,
        )
        self.assertEqual(res.status, "ok")
        self.assertFalse(res.windowed)
        self.assertAlmostEqual(res.available_coverage, 50.0, places=6)
        self.assertEqual(res.reads_in, 90)
        self.assertEqual(res.reads_windowed, 90)   # fallback: all reads used


class TestAutoBiasIntegration(_Tmp):
    @staticmethod
    def _count_full_length(out_path) -> int:
        return sum(1 for r in iter_records(out_path) if r.length >= 900)

    def test_auto_length_bias_front_loads_full_length_reads_on_partial_draw(self):
        # Concatemer signature: 15 x 950 bp (near-full-length, >= 0.9*1000) + 20 x 500 bp.
        # available = 24.25x (>= min 5), target 10x forces a partial draw. auto_length_bias
        # fires (_auto_bias_applies is True here) and front-loads the 950 bp reads, so the
        # coverage budget is spent almost entirely on full-length spanning reads. A control
        # with auto_length_bias=0 keeps a uniform mix. Both use the same fixed seed.
        pool = [make_record(950, i) for i in range(15)] + [make_record(500, 100 + i) for i in range(20)]
        bias_path = self.tmp / "bc09.fastq"
        ctrl_path = self.tmp / "bc10.fastq"
        write_fastq(bias_path, pool)
        write_fastq(ctrl_path, pool)

        res_bias = subsample_barcode(
            "bc09", bias_path, self.tmp, predicted_size=1000,
            target_coverage=10.0, min_coverage=5.0, subsamples=3, seed=0,
            auto_length_bias=5.0, compress=False,
        )
        res_ctrl = subsample_barcode(
            "bc10", ctrl_path, self.tmp, predicted_size=1000,
            target_coverage=10.0, min_coverage=5.0, subsamples=3, seed=0,
            auto_length_bias=0.0, compress=False,
        )

        self.assertEqual(res_bias.status, "ok")
        self.assertEqual(res_ctrl.status, "ok")
        # Long reads fill the 10x budget in fewer reads than a uniform mix does.
        self.assertEqual(res_bias.reads_per_subsample, [11, 11, 12])
        self.assertEqual(res_ctrl.reads_per_subsample, [15, 15, 15])

        # Biased sub1 is dominated by full-length reads (10 of 11); control keeps only 7 of 15.
        bias_full = self._count_full_length(res_bias.outputs[0])
        ctrl_full = self._count_full_length(res_ctrl.outputs[0])
        self.assertEqual(bias_full, 10)
        self.assertEqual(ctrl_full, 7)
        self.assertGreater(bias_full, ctrl_full)
        # every biased subsample is dominated (>=80%) by full-length reads
        for out, kept in zip(res_bias.outputs, res_bias.reads_per_subsample):
            self.assertGreaterEqual(self._count_full_length(out), int(0.8 * kept))

    def test_auto_length_bias_ignored_when_caller_forces_length_bias(self):
        # The guard is `length_bias <= 0 < auto_length_bias`: if the caller already set a
        # positive length_bias, auto-bias must NOT override it. With length_bias=5.0 the
        # draw front-loads full-length reads regardless of auto_length_bias, so results are
        # identical whether auto_length_bias is 0 or 5.
        pool = [make_record(950, i) for i in range(15)] + [make_record(500, 100 + i) for i in range(20)]
        a_path = self.tmp / "bc11.fastq"
        b_path = self.tmp / "bc12.fastq"
        write_fastq(a_path, pool)
        write_fastq(b_path, pool)
        res_a = subsample_barcode(
            "bc11", a_path, self.tmp, predicted_size=1000,
            target_coverage=10.0, min_coverage=5.0, subsamples=3, seed=0,
            length_bias=5.0, auto_length_bias=0.0, compress=False,
        )
        res_b = subsample_barcode(
            "bc12", b_path, self.tmp, predicted_size=1000,
            target_coverage=10.0, min_coverage=5.0, subsamples=3, seed=0,
            length_bias=5.0, auto_length_bias=5.0, compress=False,
        )
        self.assertEqual(res_a.reads_per_subsample, res_b.reads_per_subsample)
        for out_a, out_b in zip(res_a.outputs, res_b.outputs):
            self.assertEqual(self._count_full_length(out_a), self._count_full_length(out_b))


class TestDrawOrder(unittest.TestCase):
    def test_uniform_is_reproducible_permutation(self):
        reads = [make_record(length, i) for i, length in enumerate((100, 200, 300, 400, 500))]
        order1 = _draw_order(reads, random.Random(0), length_bias=0.0)
        order2 = _draw_order(reads, random.Random(0), length_bias=0.0)
        self.assertEqual(len(order1), 5)
        self.assertEqual(sorted(order1), [0, 1, 2, 3, 4])   # a full permutation
        self.assertEqual(order1, order2)                    # reproducible on equal seeds
        # A dropped rng.shuffle would return the identity list(range(5)); pin the exact
        # Random(0) permutation so an unshuffled/identity return is caught.
        self.assertNotEqual(order1, [0, 1, 2, 3, 4])
        self.assertEqual(order1, [2, 1, 0, 4, 3])

    def test_length_bias_front_loads_long_reads_but_stays_a_permutation(self):
        reads = [make_record(1), make_record(1000)]         # indices 0 (short), 1 (long)
        n = 200
        long_first = 0
        for seed in range(n):
            order = _draw_order(reads, random.Random(seed), length_bias=5.0)
            self.assertEqual(sorted(order), [0, 1])          # always a valid permutation
            if order[0] == 1:
                long_first += 1
        short_first = n - long_first
        # weight = length**5 makes the 1000 bp read ~1e15x heavier: it leads nearly always
        self.assertGreater(long_first, short_first)
        self.assertGreaterEqual(long_first, int(0.9 * n))


class TestAutoBias(unittest.TestCase):
    def test_fires_on_concatemer_signature(self):
        # 15 near-full-length (950 >= 0.9*1000) can cover target 10x on their own
        # (14.25x) yet are a minority (15 < 0.5*35).
        reads = [make_record(950, i) for i in range(15)] + [make_record(500, 100 + i) for i in range(20)]
        fire, n_full, cov = _auto_bias_applies(reads, predicted_size=1000, target_coverage=10.0)
        self.assertTrue(fire)
        self.assertEqual(n_full, 15)
        self.assertAlmostEqual(cov, 14.25, places=6)

    def test_does_not_fire_when_full_length_reads_are_the_majority(self):
        # Same coverage clearance (14.25x >= 10) but full-length reads are 15/20 = the
        # majority (15 not < 0.5*20=10) -> a clean plasmid stays uniform.
        reads = [make_record(950, i) for i in range(15)] + [make_record(500, 100 + i) for i in range(5)]
        fire, n_full, cov = _auto_bias_applies(reads, predicted_size=1000, target_coverage=10.0)
        self.assertFalse(fire)
        self.assertEqual(n_full, 15)
        self.assertAlmostEqual(cov, 14.25, places=6)

    def test_negative_and_edge_cases_return_false_zero(self):
        good = [make_record(950, i) for i in range(15)]
        # non-positive predicted size -> early out
        self.assertEqual(_auto_bias_applies(good, predicted_size=0, target_coverage=10.0), (False, 0, 0.0))
        self.assertEqual(_auto_bias_applies(good, predicted_size=-5, target_coverage=10.0), (False, 0, 0.0))
        # empty read pool -> early out
        self.assertEqual(_auto_bias_applies([], predicted_size=1000, target_coverage=10.0), (False, 0, 0.0))
        # no near-full-length reads at all -> full-length coverage 0 < target
        fragments = [make_record(500, i) for i in range(10)]
        self.assertEqual(
            _auto_bias_applies(fragments, predicted_size=1000, target_coverage=10.0),
            (False, 0, 0.0),
        )


class TestRunErrorIsolation(_Tmp):
    """One raising barcode must not abort the batch or skip write_summary."""

    def _write_sizes(self, path: Path, sizes: dict) -> None:
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("barcode\tpredicted_size\n")
            for bc, size in sizes.items():
                fh.write(f"{bc}\t{size}\n")

    def test_run_completes_when_one_barcode_raises(self):
        reads_dir = self.tmp / "reads"
        out_dir = self.tmp / "out"
        reads_dir.mkdir()
        write_fastq(reads_dir / "bc01.fastq", [make_record(1000, i) for i in range(30)])
        write_fastq(reads_dir / "bc02.fastq", [make_record(1000, i) for i in range(30)])
        sizes_path = self.tmp / "predicted_sizes.tsv"
        self._write_sizes(sizes_path, {"bc01": 1000, "bc02": 1000})

        original = subsample_step.subsample_barcode

        def flaky(barcode, *args, **kwargs):
            if barcode == "bc02":
                raise RuntimeError("boom")
            return original(barcode, *args, **kwargs)

        subsample_step.subsample_barcode = flaky
        self.addCleanup(setattr, subsample_step, "subsample_barcode", original)

        results = run(
            reads_dir, sizes_path, out_dir,
            processes=1, target_coverage=10.0, subsamples=3, compress=False,
        )

        self.assertEqual(len(results), 2)
        by_bc = {r.barcode: r for r in results}
        self.assertEqual(by_bc["bc01"].status, "ok")
        self.assertEqual(by_bc["bc02"].status, "error")
        self.assertEqual(by_bc["bc02"].n_subsamples, 0)
        self.assertEqual(by_bc["bc02"].outputs, [])
        self.assertFalse(by_bc["bc02"].sufficient)

        # write_summary was reached and the error row is recorded verbatim.
        summary = out_dir / SUMMARY_FILENAME
        self.assertTrue(summary.exists())
        text = summary.read_text(encoding="utf-8")
        self.assertIn("bc02", text)
        self.assertIn("\terror\t", text)

    def test_subsample_worker_returns_error_on_raise(self):
        original = subsample_step.subsample_barcode

        def always_raise(*args, **kwargs):
            raise ValueError("bad read")

        subsample_step.subsample_barcode = always_raise
        self.addCleanup(setattr, subsample_step, "subsample_barcode", original)

        # Task tuple shape mirrors run()'s builder (15 fields, incl. max_read_multiple).
        task = (
            "bc07", self.tmp / "bc07.fastq", self.tmp, 1000, 1000, 60.0,
            48.0, 3, 0, 0.0, 0.0, 0.0, 0.0, 0.0, False,
        )
        res = _subsample_worker(task)
        self.assertIsInstance(res, SubsampleResult)
        self.assertEqual(res.status, "error")
        self.assertEqual(res.barcode, "bc07")
        self.assertEqual(res.n_subsamples, 0)

class TestTwoPassMemory(_Tmp):
    """The draw only needs read LENGTHS, so the file is read twice and only the reads some
    subsample actually drew are held (was: every read in memory)."""

    def test_only_drawn_reads_are_materialised(self):
        in_path = self.tmp / "bc.fastq"
        write_fastq(in_path, [make_record(1000, i) for i in range(200)])
        held = {}
        real = subsample_step.iter_records

        def counting(path):
            held.setdefault("passes", 0)
            held["passes"] += 1
            for rec in real(path):
                yield rec

        subsample_step.iter_records = counting
        try:
            res = subsample_barcode("bc", in_path, self.tmp, predicted_size=1000,
                                    target_coverage=10.0, min_coverage=5.0, subsamples=2,
                                    seed=0, compress=False)
        finally:
            subsample_step.iter_records = real
        self.assertEqual(res.status, "ok")
        self.assertEqual(held["passes"], 2)                     # lengths, then the drawn reads
        for out in res.outputs:                                 # and the files are complete
            recs = list(iter_records(out))
            self.assertEqual(len(recs), 10)
            self.assertTrue(all(r.length == 1000 and r.seq and r.qual for r in recs))

    def test_length_biased_draw_writes_each_record_once_and_correctly(self):
        # length_bias makes the draw order differ from file order, which is what the
        # index bookkeeping of the second pass has to get right.
        in_path = self.tmp / "bc.fastq"
        write_fastq(in_path, [make_record(100 * (i + 1), i) for i in range(40)])
        res = subsample_barcode("bc", in_path, self.tmp, predicted_size=1000,
                                target_coverage=5.0, min_coverage=1.0, subsamples=2,
                                seed=3, length_bias=2.0, compress=False)
        self.assertEqual(res.status, "ok")
        for out in res.outputs:
            recs = list(iter_records(out))
            headers = [r.header for r in recs]
            self.assertEqual(len(headers), len(set(headers)))          # each read at most once
            for r in recs:                                             # header matches payload
                self.assertEqual(len(r.seq), r.length)
                self.assertEqual(len(r.qual), r.length)


class TestRunPassesMaxReadMultiple(_Tmp):
    """The standalone `subsample` stage must apply the giant-read cap too: it was dropped
    from run()'s task tuple, so the stage and the adaptive path disagreed."""

    def test_run_applies_the_cap(self):
        in_dir = self.tmp / "reads"; in_dir.mkdir()
        write_fastq(in_dir / "bc01.fastq", [make_record(1000, i) for i in range(60)]
                    + [make_record(50_000, 99)])
        sizes = self.tmp / "sizes.tsv"
        sizes.write_text("barcode\tpredicted_size\nbc01\t1000\n")
        out = self.tmp / "out"
        run(in_dir, sizes, out, target_coverage=20.0, min_coverage_frac=0.5, subsamples=2,
            compress=False, max_read_multiple=4.0)
        drawn = sorted(r.length for f in out.glob("bc01.sub*.fastq") for r in iter_records(f))
        self.assertNotIn(50_000, drawn)


class TestMaxReadMultiple(_Tmp):
    """Reads far longer than the plasmid are left out of the assembly draw."""

    def _pool(self, res):
        return sorted(r.length for out in res.outputs for r in iter_records(out))

    def test_giant_read_excluded_from_every_subsample(self):
        in_path = self.tmp / "bc.fastq"
        reads = [make_record(1000, i) for i in range(60)] + [make_record(50_000, 99)]
        write_fastq(in_path, reads)
        res = subsample_barcode("bc", in_path, self.tmp, predicted_size=1000,
                                target_coverage=20.0, min_coverage=10.0, subsamples=3,
                                seed=0, compress=False, max_read_multiple=4.0)
        self.assertEqual(res.status, "ok")
        self.assertNotIn(50_000, self._pool(res))

    def test_disabled_keeps_giant_read_available(self):
        in_path = self.tmp / "bc.fastq"
        write_fastq(in_path, [make_record(1000, i) for i in range(5)] + [make_record(50_000, 99)])
        res = subsample_barcode("bc", in_path, self.tmp, predicted_size=1000,
                                target_coverage=100.0, min_coverage=10.0, subsamples=1,
                                seed=0, compress=False, max_read_multiple=0.0)
        self.assertIn(50_000, self._pool(res))

    def test_falls_back_to_all_reads_if_cap_would_starve_coverage(self):
        # only 5x of normal reads; the giant read is needed to clear the 10x gate
        in_path = self.tmp / "bc.fastq"
        write_fastq(in_path, [make_record(1000, i) for i in range(5)] + [make_record(50_000, 99)])
        res = subsample_barcode("bc", in_path, self.tmp, predicted_size=1000,
                                target_coverage=100.0, min_coverage=10.0, subsamples=1,
                                seed=0, compress=False, max_read_multiple=4.0)
        self.assertEqual(res.status, "ok")
        self.assertIn(50_000, self._pool(res))

    def test_pool_without_long_reads_draws_identically(self):
        # nothing above the cap -> the cap changes nothing, draw for draw
        in_path = self.tmp / "bc.fastq"
        write_fastq(in_path, [make_record(900 + 10 * i, i) for i in range(40)] + [make_record(3900, 98)])
        outs = []
        for mult, d in ((0.0, "a"), (4.0, "b")):
            (self.tmp / d).mkdir()
            res = subsample_barcode("bc", in_path, self.tmp / d, predicted_size=1000,
                                    target_coverage=10.0, min_coverage=5.0, subsamples=3,
                                    seed=0, compress=False, max_read_multiple=mult)
            outs.append([[r.header for r in iter_records(o)] for o in res.outputs])
        self.assertEqual(outs[0], outs[1])


class TestAdaptivePassesMaxReadMultiple(unittest.TestCase):
    """Every draw the adaptive loop makes (the pool, the hard retry, the fallback assembler's
    draw and the two-pass sketch) must keep giant reads out, or one 50-200 kb artefact can
    eat a subsample's coverage and wedge the assembler. Drives the real loop down its whole
    failure path with the tools faked, and checks what each draw was handed."""

    def test_every_assembly_draw_gets_the_cap(self):
        from tests._support import FakeAdaptiveRun

        fake = FakeAdaptiveRun(self, primary_len=2345, fallback_len=4690)
        fake.run(assembler="flye", fallback_assembler="miniasm", hard_retry=True,
                 two_pass_sketch=True, max_read_multiple=3.3, read_consensus_enabled=False)
        offsets = {c["index_offset"] for c in fake.subsample_calls}
        self.assertGreaterEqual(len(offsets), 4, "pool, hard retry, fallback and sketch draws")
        for call in fake.subsample_calls:
            self.assertEqual(call["max_read_multiple"], 3.3, call)


def _varied_reads(path: Path, n: int = 400, seed: int = 5) -> None:
    rng = random.Random(seed)
    recs = []
    for i in range(n):
        length = rng.randint(300, 3000)
        recs.append(FastqRecord(f"@r{i} ch={i % 7}", "".join(rng.choice("ACGT")
                                                             for _ in range(length)),
                                "+", "".join(rng.choice("5?I") for _ in range(length))))
    write_fastq(path, recs)


class TestDrawsWrittenWhenAssembled(_Tmp):
    """The adaptive pool is still drawn whole up front, and ranked by read count, but a draw's
    FASTQ is written only when it is about to be assembled (1.3.4): most barcodes assemble 4 of
    the 12. A draw written then holds the same reads, in the same order, as one written up
    front, and the subsample summary is unchanged."""

    def _pool(self, name: str, *, write: bool, compress: bool, bias: float):
        in_path = self.tmp / "bc.fastq"
        if not in_path.exists():
            _varied_reads(in_path)
        out = self.tmp / name
        out.mkdir()
        res = subsample_barcode("bc", in_path, out, predicted_size=1000, target_coverage=30.0,
                                min_coverage=5.0, subsamples=12, seed=3, length_bias=bias,
                                compress=compress, write=write)
        subsample_step.write_summary(out / SUMMARY_FILENAME, [res])
        return res, out

    def test_a_draw_written_later_holds_the_same_reads_as_one_written_up_front(self):
        for compress in (False, True):
            for bias in (0.0, 2.0):
                tag = f"{int(compress)}{int(bias)}"
                eager, e_dir = self._pool("eager" + tag, write=True, compress=compress,
                                          bias=bias)
                lazy, l_dir = self._pool("lazy" + tag, write=False, compress=compress,
                                         bias=bias)
                self.assertFalse(any(p.exists() for p in lazy.outputs))
                self.assertEqual((l_dir / SUMMARY_FILENAME).read_text(),
                                 (e_dir / SUMMARY_FILENAME).read_text())
                self.assertEqual([p.name for p in lazy.outputs],
                                 [p.name for p in eager.outputs])
                order = list(range(len(lazy.outputs)))
                random.Random(len(tag)).shuffle(order)
                for k in order[:5]:                 # some, in any order; the rest never
                    subsample_step.write_draws(lazy, [lazy.outputs[k]])
                    with open_text(lazy.outputs[k]) as a, open_text(eager.outputs[k]) as b:
                        self.assertEqual(a.read(), b.read(), (tag, k))
                subsample_step.write_draws(lazy, [lazy.outputs[order[0]]])   # once only
                self.assertEqual(sorted(p.name for p in l_dir.glob("bc.sub*")),
                                 sorted(lazy.outputs[k].name for k in order[:5]))

    def test_the_adaptive_loop_writes_only_the_draws_it_assembles(self):
        from tests._support import FakeAdaptiveRun

        real = subsample_barcode
        assembled: list = []

        class Real(FakeAdaptiveRun):
            """The real draws, on real reads; each draw must be on disk when it is assembled."""

            def _subsample(self, barcode, in_path, subsample_dir, predicted, **kw):
                if not self.subsample_calls:
                    self.dirs = (Path(in_path), Path(subsample_dir))
                    _varied_reads(Path(in_path), n=600)
                self.subsample_calls.append(kw)
                return real(barcode, in_path, subsample_dir, 1000, **kw)

            def _primary(self, subname, reads_path, out_dir, **kw):
                assembled.append((subname, list(iter_records(reads_path))))
                return super()._primary(subname, reads_path, out_dir, **kw)

            def _fallback(self, subname, reads_path, out_dir, assembler, **kw):
                assembled.append((subname, list(iter_records(reads_path))))
                return super()._fallback(subname, reads_path, out_dir, assembler, **kw)

        for length, n_pool in ((1000, 4), (2345, 12)):    # agrees at once / drains the pool
            assembled.clear()
            fake = Real(self, primary_len=length, fallback_len=1000, predicted=1000)
            fake.run(assembler="miniasm", fallback_assembler="flye", hard_retry=True,
                     read_consensus_enabled=False, target_coverage=30.0, compress=False)
            in_path, sub_dir = fake.dirs
            pool_call = fake.subsample_calls[0]
            self.assertIs(pool_call["write"], False)
            written = sorted(p.name[:-len(".fastq")] for p in sub_dir.glob("barcode.sub*.fastq"))
            self.assertEqual(written, sorted(s for s, _ in assembled), length)
            pooled = [(s, recs) for s, recs in assembled if int(s.rsplit("sub", 1)[1]) <= 12]
            self.assertEqual(len(pooled), n_pool, length)
            self.assertEqual(len(assembled), n_pool + (2 if length != 1000 else 0))
            # each pooled draw holds what the same draw written up front holds
            eager_dir = self.tmp / f"eager{length}"
            eager_dir.mkdir()
            real("barcode", in_path, eager_dir, 1000, **dict(pool_call, write=True))
            for subname, recs in pooled:
                want = list(iter_records(eager_dir / f"{subname}.fastq"))
                self.assertEqual([(r.header, r.seq, r.qual) for r in recs],
                                 [(r.header, r.seq, r.qual) for r in want], subname)


if __name__ == "__main__":
    unittest.main(verbosity=2)
