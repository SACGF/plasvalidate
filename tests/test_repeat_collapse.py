"""A plasmid built from a long direct repeat (barcode75: two identical 2,325 bp copies told
apart only by two 20 bp junctions) is collapsed to one copy by an overlap-layout assembler.
An occasional subsample comes back at full length, but as the collapsed copy doubled, so its
two junctions are the same sequence and nothing downstream can separate them again. The
reads span the whole molecule, so the read-guided consensus is the draft to trust whenever
the replicate assemblies show the collapse.

Run:  python -m unittest tests.test_repeat_collapse -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from validation_engine import adaptive
from validation_engine.assembly import Contig
from validation_engine.config import PipelineConfig
from validation_engine.steps import reconcile as R
from validation_engine.steps.assemble import AssembleResult
from validation_engine.steps.deconcat import DeconcatResult
from validation_engine.steps.read_consensus import ReadConsensusResult
from validation_engine.steps.reconcile import SubAssembly
from validation_engine.steps.subsample import SubsampleResult


_RND = random.Random(75)
_ASM = "".join(_RND.choice("ACGT") for _ in range(8000))     # a fake assembly, any length
_RC = "".join(_RND.choice("ACGT") for _ in range(8000))      # a fake read consensus


def _subs(*lengths, assembler="miniasm"):
    return [SubAssembly(f"bc.sub{i + 1}", L, True, 1, assembler=assembler)
            for i, L in enumerate(lengths)]


class TestRepeatCollapseSignal(unittest.TestCase):
    def test_two_half_length_replicates_are_a_collapse(self):
        self.assertTrue(R.has_repeat_collapse(_subs(2345, 2345, 4690, 2345), 0.1, predicted=4650))

    def test_a_single_half_length_replicate_is_not(self):
        self.assertFalse(R.has_repeat_collapse(_subs(4690, 4690, 2345), 0.1, predicted=4650))

    def test_on_size_replicates_are_not(self):
        self.assertFalse(R.has_repeat_collapse(_subs(4690, 4688, 4691), 0.1, predicted=4650))

    def test_a_third_length_cluster_is_a_collapse(self):
        self.assertTrue(R.has_repeat_collapse(_subs(2455, 2460, 7365), 0.1, expected=7365))

    def test_no_anchor_no_signal(self):
        self.assertFalse(R.has_repeat_collapse(_subs(2345, 2345, 4690), 0.1))

    def test_an_anchor_sized_cluster_is_never_a_collapse(self):
        # the operator typed the dimer size (9,380) but the reads peak at the monomer: on-size
        # monomer replicates are a sub-multiple of the expected size, yet they ARE the molecule
        self.assertFalse(R.has_repeat_collapse(_subs(4690, 4690, 4691), 0.1,
                                               predicted=4650, expected=9380))


class TestOnSizeMinority(unittest.TestCase):
    def test_minority(self):
        self.assertTrue(R.on_size_minority(_subs(2345, 2345, 4690, 2345), predicted=4650))

    def test_majority(self):
        self.assertFalse(R.on_size_minority(_subs(2345, 4690, 4690), predicted=4650))

    def test_half_is_not_a_minority(self):
        self.assertFalse(R.on_size_minority(_subs(2345, 4690), predicted=4650))

    def test_nothing_produced(self):
        self.assertFalse(R.on_size_minority([], predicted=4650))


class TestPreferredRepresentative(unittest.TestCase):
    def test_preferred_member_wins_when_on_size(self):
        subs = _subs(2345, 2345, 4690, 2345) + [SubAssembly("bc.readpoa", 4693, False, 1,
                                                            assembler="read-poa")]
        length, rep, agreement, size_ok = R.choose_consensus(
            subs, 0.1, predicted=4650, prefer="bc.readpoa")
        self.assertEqual(rep.subname, "bc.readpoa")
        self.assertEqual(length, 4693)
        self.assertEqual(agreement, "2/5")          # the read consensus + the doubled draft
        self.assertTrue(size_ok)

    def test_preferred_member_off_size_is_ignored(self):
        subs = _subs(4690, 4690, 4691) + [SubAssembly("bc.readpoa", 6161, False, 1,
                                                      assembler="read-poa")]
        _, rep, _, _ = R.choose_consensus(subs, 0.1, predicted=4650, prefer="bc.readpoa")
        self.assertNotEqual(rep.subname, "bc.readpoa")


class _Harness:
    """run_adaptive with faked tools: the assembler returns ``lengths`` in turn, and the read
    consensus returns a ``rc_len`` bp draft of different sequence (so the output file shows
    which draft reconcile emitted). Both are random, so no seam trim applies."""

    def __init__(self, lengths, rc_len=4693, predicted=4650):
        self.lengths = list(lengths)
        self.rc_len = rc_len
        self.predicted = predicted
        self.rc_calls = 0
        self.rc_anchor = None

    def _subsample(self, barcode, in_path, subsample_dir, predicted, *, subsamples,
                   index_offset=0, **kw):
        outs = [Path(subsample_dir) / f"{barcode}.sub{index_offset + i + 1}.fastq"
                for i in range(subsamples)]
        return SubsampleResult(barcode, predicted, 1000, 60.0, status="ok",
                               outputs=outs, reads_per_subsample=[100] * subsamples)

    def _assemble(self, subname, reads_path, out_dir, **kw):
        self.asm_calls = getattr(self, "asm_calls", 0) + 1
        L = self.lengths.pop(0) if self.lengths else 2345
        d = Path(out_dir) / subname
        d.mkdir(parents=True, exist_ok=True)
        f = d / "assembly.fasta"
        if L is None:                        # the assembler produced nothing
            return AssembleResult(subname, None, [], 0.0)
        f.write_text(f">{subname}\n{_ASM[:L]}\n")
        return AssembleResult(subname, f, [Contig(subname, L, True)], 0.0)

    def _deconcat(self, subname, fasta_path, predicted, circular, out_dir, **kw):
        d = Path(out_dir) / subname
        d.mkdir(parents=True, exist_ok=True)
        if not Path(fasta_path).exists():
            return DeconcatResult(subname, None, None, 1, "unchanged", circular, None)
        seq = "".join(ln.strip() for ln in Path(fasta_path).read_text().splitlines()[1:])
        (d / "assembly.fasta").write_text(f">{subname}\n{seq}\n")
        return DeconcatResult(subname, len(seq), len(seq), 1, "unchanged", circular, None)

    def _read_consensus(self, barcode, reads_path, predicted, params=None, **kw):
        self.rc_calls += 1
        self.rc_anchor = predicted
        if self.rc_len is None:              # too few full-length reads: the gate refuses
            return ReadConsensusResult(barcode, None, None, False, 3, 0, "too_few_full_length")
        return ReadConsensusResult(barcode, _RC[:self.rc_len], self.rc_len, False,
                                   7000, 60, "ok")

    def __enter__(self):
        pred = self.predicted
        self._orig = (adaptive.find_barcode_files, adaptive.read_predicted_sizes,
                      adaptive.subsample_step.subsample_barcode,
                      adaptive.assemble_step.assemble_barcode,
                      adaptive.deconcat_step.deconcat_subassembly,
                      adaptive.read_consensus_step.build_read_consensus)
        adaptive.find_barcode_files = lambda d: [("barcode", Path(d) / "barcode.fastq")]
        adaptive.read_predicted_sizes = lambda p: {"barcode": pred}
        adaptive.subsample_step.subsample_barcode = self._subsample
        adaptive.assemble_step.assemble_barcode = self._assemble
        adaptive.deconcat_step.deconcat_subassembly = self._deconcat
        adaptive.read_consensus_step.build_read_consensus = self._read_consensus
        return self

    def __exit__(self, *exc):
        (adaptive.find_barcode_files, adaptive.read_predicted_sizes,
         adaptive.subsample_step.subsample_barcode, adaptive.assemble_step.assemble_barcode,
         adaptive.deconcat_step.deconcat_subassembly,
         adaptive.read_consensus_step.build_read_consensus) = self._orig


def _run(harness, approx_size=None, hist=None, **cfg_over):
    root = Path(tempfile.mkdtemp())
    if hist is not None:                     # 03_trim/length_hist.tsv (trim_dir is root)
        (root / "length_hist.tsv").write_text(
            "barcode\tbin_start\tcount\n"
            + "".join(f"barcode\t{b}\t{n}\n" for b, n in sorted(hist.items())))
    dirs = {k: root / k for k in ("subsample", "assemble", "deconcat", "reconcile", "predict")}
    for d in dirs.values():
        d.mkdir(parents=True, exist_ok=True)
    (dirs["predict"] / "predicted_sizes.tsv").write_text("barcode\tpredicted_size\n")
    kw = dict(subsamples=4, max_subsamples=4, assembler="miniasm", fallback_assembler="none")
    kw.update(cfg_over)
    cfg = PipelineConfig(**kw)
    with harness:
        rec = adaptive.run_adaptive(
            "barcode", root, cfg,
            trim_dir=root, predict_dir=dirs["predict"],
            subsample_dir=dirs["subsample"], assemble_dir=dirs["assemble"],
            deconcat_dir=dirs["deconcat"], reconcile_dir=dirs["reconcile"],
            approx_size=approx_size,
        )
    harness.summary = (dirs["reconcile"] / "reconcile_summary.tsv").read_text()
    emitted = "".join(ln.strip() for ln in
                      (dirs["reconcile"] / "barcode.fasta").read_text().splitlines()[1:])
    return rec, emitted


class TestCollapseRoutesToReadConsensus(unittest.TestCase):
    def test_doubled_collapse_is_replaced_by_the_read_consensus(self):
        # FBC27848 with miniasm: three subsamples collapse to one copy, one comes back doubled.
        h = _Harness([2345, 2345, 4690, 2345])
        rec, emitted = _run(h)
        self.assertEqual(h.rc_calls, 1)
        self.assertEqual(rec.status, "ok")
        self.assertEqual(rec.assembler, "read-poa")
        self.assertEqual(emitted, _RC[:4693])

    def test_clean_assemblies_never_build_a_read_consensus(self):
        h = _Harness([4690, 4690, 4691, 4690])
        rec, emitted = _run(h)
        self.assertEqual(h.rc_calls, 0)
        self.assertEqual(rec.assembler, "miniasm")
        self.assertEqual(emitted, _ASM[:4690])

    def test_an_off_size_read_consensus_does_not_displace_the_assembly(self):
        h = _Harness([2345, 2345, 4690, 2345], rc_len=6161)
        rec, emitted = _run(h)
        self.assertEqual(h.rc_calls, 1)
        self.assertEqual(rec.assembler, "miniasm")
        self.assertEqual(emitted, _ASM[:4690])

    def test_disabled_read_consensus_is_respected(self):
        h = _Harness([2345, 2345, 4690, 2345])
        rec, _ = _run(h, read_consensus_enabled=False)
        self.assertEqual(h.rc_calls, 0)

    def test_an_unrescued_collapse_is_recorded(self):
        # read consensus off (a portal setting): the doubled copy is emitted, but the summary
        # must say the collapse was not rescued so QC can warn
        h = _Harness([2345, 2345, 4690, 2345])
        rec, _ = _run(h, read_consensus_enabled=False)
        self.assertEqual(rec.repeat_collapse, "unrescued")
        header, row = h.summary.splitlines()[:2]
        self.assertEqual(dict(zip(header.split("\t"), row.split("\t")))["repeat_collapse"],
                         "unrescued")

    def test_a_rescued_collapse_is_recorded(self):
        h = _Harness([2345, 2345, 4690, 2345])
        rec, _ = _run(h)
        self.assertEqual(rec.repeat_collapse, "rescued")

    def test_a_clean_run_records_no_collapse(self):
        h = _Harness([4690, 4690, 4691, 4690])
        rec, _ = _run(h)
        self.assertEqual(rec.repeat_collapse, "")

    def test_an_on_size_majority_is_not_overridden(self):
        # two half-size replicates beside five on-size ones: the assembler resolved the repeat
        # on most draws, so the read consensus must not displace it (adversarial review A6)
        h = _Harness([2345, 4690, 2345, 4690, 4690, 4690, 4690])
        rec, emitted = _run(h, subsamples=7, max_subsamples=7)
        self.assertEqual(h.rc_calls, 0)
        self.assertEqual(rec.assembler, "miniasm")
        self.assertEqual(emitted, _ASM[:4690])
        self.assertEqual(rec.repeat_collapse, "")

    def test_read_consensus_is_anchored_on_the_reads_own_peak(self):
        # an operator size 5% off must not move the full-length window off the reads' peak
        h = _Harness([2345, 2345, 4690, 2345])
        _run(h, approx_size=4920)
        self.assertEqual(h.rc_anchor, 4650)


def _hist(**peaks):
    """A read-length histogram in 100 bp bins: a low fragment floor up to 5.5 kb, plus a
    peak of n reads at each named size (``at4600=7000``)."""
    h = {b: 20 for b in range(0, 5600, 100)}
    for key, n in peaks.items():
        h[int(key[2:])] = n
    return h


_COLLAPSE_READS = _hist(at4600=7000)                 # barcode75: one peak, at full length
_MIXTURE_READS = _hist(at4600=7000, at2300=3000)     # a real 2.3 kb molecule as well


class TestEarlyVoteOnACollapse(unittest.TestCase):
    """The first batch agreeing on a collapsed unit takes the read consensus at once, instead
    of draining the pool, the hard retry and the fallback assembler first."""

    def test_a_unanimous_collapse_stops_at_the_first_batch(self):
        h = _Harness([2345] * 12)
        rec, emitted = _run(h, hist=_COLLAPSE_READS, max_subsamples=12)
        self.assertEqual(h.asm_calls, 4)             # no drain, no hard retry
        self.assertEqual(h.rc_calls, 1)
        self.assertEqual(rec.status, "ok")
        self.assertEqual(rec.assembler, "read-poa")
        self.assertEqual(rec.agreement, "1/5")
        self.assertEqual(rec.repeat_collapse, "rescued")
        self.assertEqual(emitted, _RC[:4693])

    def test_it_ships_what_the_drain_would_have_shipped(self):
        # without the read-length histogram there is no early vote: the drain, the hard
        # retry and the last-resort read consensus run as before, and end on the same draft
        early, early_seq = _run(_Harness([2345] * 12), hist=_COLLAPSE_READS, max_subsamples=12)
        h = _Harness([2345] * 12)
        late, late_seq = _run(h, max_subsamples=12)
        self.assertEqual(h.asm_calls, 13)
        self.assertEqual(h.rc_calls, 1)
        self.assertEqual(early_seq, late_seq)
        self.assertEqual((early.status, early.assembler, early.repeat_collapse,
                          early.consensus_length),
                         (late.status, late.assembler, late.repeat_collapse,
                          late.consensus_length))

    def test_a_majority_collapse_with_one_stray_fires(self):
        h = _Harness([2345, 2345, 3100, 2345] + [2345] * 8)
        rec, _ = _run(h, hist=_COLLAPSE_READS, max_subsamples=12)
        self.assertEqual(h.asm_calls, 4)
        self.assertEqual(rec.assembler, "read-poa")

    def test_the_fast_preset_batch_of_three_fires(self):
        h = _Harness([2345] * 12)
        rec, _ = _run(h, hist=_COLLAPSE_READS, subsamples=3, max_subsamples=12)
        self.assertEqual(h.asm_calls, 3)
        self.assertEqual(rec.assembler, "read-poa")

    def test_a_third_length_unit_fires(self):
        h = _Harness([2455] * 12, rc_len=7360, predicted=7365)
        rec, _ = _run(h, hist=_hist(at7300=5000), max_subsamples=12)
        self.assertEqual(h.asm_calls, 4)
        self.assertEqual(rec.assembler, "read-poa")

    # -- when it must not fire ---------------------------------------------------------
    def test_a_normal_plasmid_never_builds_a_read_consensus(self):
        h = _Harness([4690] * 12)
        rec, emitted = _run(h, hist=_COLLAPSE_READS, max_subsamples=12)
        self.assertEqual(h.rc_calls, 0)
        self.assertEqual(rec.assembler, "miniasm")
        self.assertEqual(emitted, _ASM[:4690])

    def test_an_on_size_member_in_the_first_batch_lets_the_drain_decide(self):
        # (with a collapsed majority beside it, the loop already stops at the batch today)
        h = _Harness([2345, 4690, 2345, 3100, 4690, 4690])
        rec, emitted = _run(h, hist=_COLLAPSE_READS, max_subsamples=6)
        self.assertEqual(h.asm_calls, 6)             # drained to the anchor confirmation
        self.assertEqual(h.rc_calls, 0)              # 3 of 6 on size: not a minority
        self.assertEqual(rec.assembler, "miniasm")
        self.assertEqual(emitted, _ASM[:4690])

    def test_a_mixture_with_a_real_unit_sized_molecule_does_not_fire(self):
        h = _Harness([2345] * 12)
        rec, _ = _run(h, hist=_MIXTURE_READS, max_subsamples=12)
        self.assertEqual(h.asm_calls, 13)            # drain + hard retry, as before
        self.assertEqual(h.rc_calls, 1)              # the last resort still runs

    def test_a_split_first_batch_does_not_fire(self):
        h = _Harness([2345, 2345, 3100, 3100] + [2345] * 8)
        _run(h, hist=_COLLAPSE_READS, max_subsamples=12)
        self.assertGreater(h.asm_calls, 4)

    def test_too_few_contigs_in_the_first_batch_does_not_fire(self):
        h = _Harness([2345, 2345, None, None] + [2345] * 8)
        _run(h, hist=_COLLAPSE_READS, max_subsamples=12)
        self.assertGreater(h.asm_calls, 4)

    def test_disabled_read_consensus_does_not_fire(self):
        h = _Harness([2345] * 12)
        _run(h, hist=_COLLAPSE_READS, max_subsamples=12, read_consensus_enabled=False)
        self.assertEqual(h.rc_calls, 0)
        self.assertEqual(h.asm_calls, 13)

    def test_a_refused_read_consensus_drains_as_before_and_is_not_rebuilt(self):
        h = _Harness([2345] * 12, rc_len=None)
        rec, _ = _run(h, hist=_COLLAPSE_READS, max_subsamples=12)
        self.assertEqual(h.asm_calls, 13)
        self.assertEqual(h.rc_calls, 1)
        self.assertEqual(rec.repeat_collapse, "unrescued")

    def test_an_off_size_read_consensus_drains_as_before_and_is_not_rebuilt(self):
        h = _Harness([2345] * 12, rc_len=6161)
        rec, _ = _run(h, hist=_COLLAPSE_READS, max_subsamples=12)
        self.assertEqual(h.asm_calls, 13)
        self.assertEqual(h.rc_calls, 1)
        self.assertEqual(rec.subsample_names.count("barcode.readpoa"), 1)
        h2 = _Harness([2345] * 12, rc_len=6161)
        rec2, _ = _run(h2, max_subsamples=12)
        self.assertEqual((rec.status, rec.assembler, rec.agreement),
                         (rec2.status, rec2.assembler, rec2.agreement))


if __name__ == "__main__":
    unittest.main()


class TestQcWarnsOnAnUnrescuedCollapse(unittest.TestCase):
    def _run_dir(self, flag):
        from validation_engine import qc
        seq = _ASM[:4690]
        d = Path(tempfile.mkdtemp())
        for sub in ("04_predict", "05_subsample", "08_reconcile", "09_polish"):
            (d / sub).mkdir()
        (d / "04_predict" / "predicted_sizes.tsv").write_text(
            "barcode\tpredicted_size\tread_estimate\tsource\nbc01\t4650\t4650\treads\n")
        (d / "05_subsample" / "subsample_summary.tsv").write_text(
            "barcode\tachieved_coverage\tunique_coverage\nbc01\t60\t150\n")
        (d / "08_reconcile" / "reconcile_summary.tsv").write_text(
            "barcode\tsubsample_lengths\tconsensus_length\tcircular\tagreement\tstatus\t"
            "subsample_names\tassembler\trepeat_collapse\n"
            f"bc01\t2345,2345,4690,2345\t4690\tyes\t1/4\tok\ts1,s2,s3,s4\tminiasm\t{flag}\n")
        (d / "09_polish" / "polish_summary.tsv").write_text(
            "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\nbc01\t4690\t0\tok\t\n")
        (d / "09_polish" / "bc01.fasta").write_text(f">bc01\n{seq}\n")
        return qc.run(d)[0]

    def test_unrescued_collapse_warns(self):
        rec = self._run_dir("unrescued")
        self.assertTrue(any("collapsed a long repeat" in r for r in rec.reasons), rec.reasons)
        self.assertIn(rec.verdict, ("WARN", "FAIL"))

    def test_rescued_or_no_collapse_is_silent(self):
        for flag in ("rescued", ""):
            rec = self._run_dir(flag)
            self.assertFalse(any("collapsed a long repeat" in r for r in rec.reasons), rec.reasons)


class _RefusedDrawHarness(_Harness):
    """The pool draw refuses the barcode (too little coverage, or below the minimum plasmid
    size), so nothing is assembled."""

    def __init__(self, status, **kw):
        super().__init__([], **kw)
        self.status = status

    def _subsample(self, barcode, in_path, subsample_dir, predicted, *, subsamples,
                   index_offset=0, **kw):
        return SubsampleResult(barcode, predicted, 15, 2.0, status=self.status,
                               outputs=[], reads_per_subsample=[])


class TestReadConsensusRespectsTheDrawGates(unittest.TestCase):
    """A barcode the draw refused must not get a plasmid from the read consensus instead: an
    unused barcode with a few crosstalk reads, or a 900 bp circle below the minimum plasmid
    size, came out as a sequence with only a WARN (input-robustness review I10)."""

    def test_low_coverage_barcode_gets_no_read_consensus(self):
        h = _RefusedDrawHarness("low_coverage")
        rec, _ = _run_no_emit(h)
        self.assertEqual(h.rc_calls, 0)
        self.assertEqual(rec.status, "failed")

    def test_too_small_barcode_gets_no_read_consensus(self):
        h = _RefusedDrawHarness("too_small", predicted=900)
        rec, _ = _run_no_emit(h)
        self.assertEqual(h.rc_calls, 0)


def _run_no_emit(harness, **cfg_over):
    root = Path(tempfile.mkdtemp())
    dirs = {k: root / k for k in ("subsample", "assemble", "deconcat", "reconcile", "predict")}
    for d in dirs.values():
        d.mkdir(parents=True, exist_ok=True)
    (dirs["predict"] / "predicted_sizes.tsv").write_text("barcode\tpredicted_size\n")
    kw = dict(subsamples=4, max_subsamples=4, assembler="miniasm", fallback_assembler="none")
    kw.update(cfg_over)
    with harness:
        rec = adaptive.run_adaptive(
            "barcode", root, PipelineConfig(**kw),
            trim_dir=root, predict_dir=dirs["predict"],
            subsample_dir=dirs["subsample"], assemble_dir=dirs["assemble"],
            deconcat_dir=dirs["deconcat"], reconcile_dir=dirs["reconcile"],
        )
    return rec, None
