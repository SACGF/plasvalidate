"""Unit tests for Feature 01 - ensemble/fallback assembly.

These are pure-stdlib tests: they run under plain Windows Python (no mappy, no Flye,
no miniasm) by faking the external tools. They cover the novel logic:

  * GFA parsing + circularity (self-link) detection            (assembly.parse_gfa)
  * miniasm+minipolish wrapper: graceful no-op on missing tool, and raw-graph
    fallback when only minipolish is missing        (assembly.miniasm_minipolish_assemble)
  * the fallback AssembleResult shape                (steps.assemble.assemble_barcode_fallback)
  * the adaptive TRIGGER: fallback fires on size_conflict AND on total failure,
    is skipped when disabled, and its on-size contig wins reconcile   (adaptive.run_adaptive)

Run:  python -m unittest tests.test_fallback_assembly -v
"""

from __future__ import annotations

import os
import random
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

from validation_engine import assembly as asm
from validation_engine.assembly import Contig
from validation_engine.steps.assemble import (
    AssembleResult, assemble_barcode, assemble_barcode_fallback,
)
from validation_engine.steps.deconcat import DeconcatResult
from validation_engine.steps.subsample import SubsampleResult
from validation_engine import adaptive
from validation_engine.config import PipelineConfig


def _fasta_len(path) -> int:
    """Length of the (single) sequence in a FASTA, or 0 if the file is absent/empty."""
    p = Path(path)
    if not p.exists():
        return 0
    return sum(len(ln.strip()) for ln in p.read_text().splitlines() if not ln.startswith(">"))


# --------------------------------------------------------------------------
# 1. GFA parsing + circularity
# --------------------------------------------------------------------------
class TestParseGfa(unittest.TestCase):
    def _write(self, text: str) -> Path:
        d = Path(tempfile.mkdtemp())
        gfa = d / "g.gfa"
        gfa.write_text(text, encoding="utf-8")
        return gfa

    def test_selflink_is_circular(self):
        seq = "ACGT" * 5  # 20 bp
        gfa = self._write(f"S\tu1\t{seq}\nL\tu1\t+\tu1\t+\t0M\n")
        contigs, seqs = asm.parse_gfa(gfa)
        self.assertEqual(len(contigs), 1)
        self.assertTrue(contigs[0].circular)
        self.assertEqual(contigs[0].length, 20)
        self.assertEqual(seqs["u1"], seq)

    def test_no_link_is_linear(self):
        gfa = self._write("S\ta\t" + "A" * 30 + "\nS\tb\t" + "C" * 40 + "\n")
        contigs, _ = asm.parse_gfa(gfa)
        self.assertEqual(len(contigs), 2)
        self.assertFalse(any(c.circular for c in contigs))

    def test_star_seq_uses_ln_tag(self):
        gfa = self._write("S\tu1\t*\tLN:i:5000\n")
        contigs, seqs = asm.parse_gfa(gfa)
        self.assertEqual(contigs[0].length, 5000)
        self.assertEqual(seqs["u1"], "")


# --------------------------------------------------------------------------
# 2. write_fasta
# --------------------------------------------------------------------------
class TestWriteFasta(unittest.TestCase):
    def test_writes_nonempty_and_wraps(self):
        d = Path(tempfile.mkdtemp())
        out = d / "a.fasta"
        asm.write_fasta(out, {"x": "A" * 100, "empty": ""})
        text = out.read_text()
        self.assertIn(">x", text)
        self.assertNotIn(">empty", text)          # empty segments skipped
        body = [ln for ln in text.splitlines() if not ln.startswith(">")]
        self.assertTrue(all(len(ln) <= 80 for ln in body))
        self.assertEqual("".join(body), "A" * 100)


# --------------------------------------------------------------------------
# 3. miniasm+minipolish wrapper: graceful degradation
# --------------------------------------------------------------------------
class TestMiniasmWrapper(unittest.TestCase):
    def test_missing_tool_is_noop(self):
        def boom(cmd, stdout, **kw):
            raise RuntimeError(f"'{cmd[0]}' not found on PATH")
        orig = asm.run_tool
        asm.run_tool = boom
        try:
            contigs, seqs = asm.miniasm_minipolish_assemble(
                Path("reads.fq"), Path(tempfile.mkdtemp()), "bc")
        finally:
            asm.run_tool = orig
        self.assertEqual(contigs, [])
        self.assertEqual(seqs, {})

    def test_minipolish_missing_uses_raw_graph(self):
        # minimap2 + miniasm succeed (miniasm writes a circular GFA); minipolish is absent.
        def fake(cmd, stdout, **kw):
            tool = cmd[0]
            if tool == "minimap2":
                return                                    # empty PAF is fine
            if tool == "miniasm":
                stdout.write("S\tu1\t" + "A" * 30 + "\nL\tu1\t+\tu1\t+\t0M\n")
                return
            if tool == "minipolish":
                raise RuntimeError("minipolish not found")
            raise AssertionError(tool)
        orig = asm.run_tool
        asm.run_tool = fake
        try:
            contigs, seqs = asm.miniasm_minipolish_assemble(
                Path("reads.fq"), Path(tempfile.mkdtemp()), "bc")
        finally:
            asm.run_tool = orig
        self.assertEqual(len(contigs), 1)
        self.assertTrue(contigs[0].circular)
        self.assertEqual(seqs["u1"], "A" * 30)


class TestAvaMask(unittest.TestCase):
    """Long simple repeats are N-masked for the all-vs-all overlaps only, unless the plasmid
    itself carries them (the guard)."""

    RAND = ("ACGTTGCAAGCTTCGATCGGATCCATGCAAGTCTAGCTAGGCTTAACGTACGATCGTTAGC" * 20)[:1200]

    @staticmethod
    def _plasmid(n=3000, seed=1):
        rng = random.Random(seed)
        return "".join(rng.choice("ACGT") for _ in range(n))

    @staticmethod
    def _noisy(seq, rate, seed):
        """*seq* with substitutions, insertions and deletions at *rate* in all."""
        rng = random.Random(seed)
        out = []
        for b in seq:
            r = rng.random()
            if r < rate / 3:
                out.append(rng.choice("ACGT"))
            elif r < 2 * rate / 3:
                out += [b, rng.choice("ACGT")]
            elif r >= rate:
                out.append(b)
        return "".join(out)

    def test_spans(self):
        f = asm._simple_repeat_spans
        self.assertEqual(f(self.RAND), [])
        # the run, give or take a flanking base that continues the unit
        [(s, e, p)] = f(self.RAND[:300] + "AG" * 400 + self.RAND)
        self.assertTrue(294 <= s <= 300 and 1100 <= e <= 1106, (s, e))
        self.assertEqual(p, 2)
        [(s, e, p)] = f(self.RAND[:50] + "T" * 600 + self.RAND)
        self.assertTrue(44 <= s <= 50 and 650 <= e <= 656, (s, e))
        self.assertEqual(p, 1)
        self.assertEqual(f(self.RAND[:50] + "GA" * 200 + self.RAND), [])      # 400 bp: kept

    def test_periodic_stretch_survives_sequencing_errors(self):
        plasmid = self._plasmid()
        repeat = self._noisy("GT" * 400, 0.04, seed=3)                  # 800 bp, 4% errors
        read = plasmid[:1000] + repeat + plasmid[1000:]
        self.assertEqual(asm._simple_repeat_spans(read), [])          # no exact 500 bp run
        self.assertGreaterEqual(asm._periodic_stretch(read, 2), 600)
        self.assertLess(asm._periodic_stretch(plasmid, 2), 100)

    def _write(self, seqs):
        work = Path(tempfile.mkdtemp())
        reads = work / "reads.fastq"
        with open(reads, "w") as fh:
            for i, s in enumerate(seqs):
                fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")
        return reads, work

    def _run(self, seqs):
        reads, work = self._write(seqs)
        seen = {}

        def fake(cmd, stdout, **kw):
            seen[cmd[0]] = cmd
            if cmd[0] == "minimap2":
                seen["ava_text"] = Path(cmd[-1]).read_text()
            if cmd[0] == "miniasm":
                stdout.write("S\tu1\t" + "A" * 30 + "\nL\tu1\t+\tu1\t+\t0M\n")
        orig = asm.run_tool
        asm.run_tool = fake
        try:
            asm.miniasm_minipolish_assemble(reads, work / "asm", "bc")
        finally:
            asm.run_tool = orig
        return reads, seen, work

    def test_masked_copy_for_overlaps_only(self):
        tail = self.RAND + "AG" * 1000
        reads, seen, work = self._run([self.RAND] * 9 + [tail])
        ava = seen["minimap2"][-1]
        self.assertNotEqual(ava, str(reads))
        self.assertEqual(seen["minimap2"][-2], ava)
        self.assertEqual(seen["miniasm"][-2], str(reads))         # -f the original reads
        self.assertEqual(seen["minipolish"][-2], str(reads))
        lines = seen["ava_text"].splitlines()
        self.assertEqual(lines[1], self.RAND)
        self.assertEqual(lines[36], "@r9")
        self.assertEqual(len(lines[37]), len(tail))               # same length, run as N
        self.assertTrue(lines[37].endswith("N" * 2000))
        self.assertEqual(lines[37][:1190], tail[:1190])
        self.assertEqual(lines[39], "I" * len(tail))              # qualities untouched
        self.assertFalse(Path(ava).exists())                      # removed after the overlaps

    def test_no_repeat_uses_original(self):
        reads, seen, _ = self._run([self.RAND, self.RAND[::-1]])
        self.assertEqual(seen["minimap2"][-1], str(reads))

    def test_switched_off(self):
        os.environ[asm._AVA_MASK_ENV] = "0"
        try:
            reads, seen, _ = self._run([self.RAND] * 9 + [self.RAND + "AG" * 1000])
        finally:
            os.environ.pop(asm._AVA_MASK_ENV, None)
        self.assertEqual(seen["minimap2"][-1], str(reads))

    def test_guard_a_plasmid_carrying_the_repeat_is_never_masked(self):
        # The plasmid has a 900 bp (GT)n: most reads read it with errors, some exactly. The
        # exact ones must not be masked, or their overlaps through the repeat would go.
        plasmid = self._plasmid()
        repeat = "GT" * 450
        reads = []
        for i in range(30):
            rep = repeat if i % 5 == 0 else self._noisy(repeat, 0.04, seed=i)
            body = self._noisy(plasmid[:1500], 0.02, seed=100 + i) + rep + \
                self._noisy(plasmid[1500:], 0.02, seed=200 + i)
            cut = (i * 397) % len(body)                 # each read a different linearisation
            reads.append(body[cut:] + body[:cut])
        self.assertTrue(any(asm._simple_repeat_spans(r) for r in reads))
        path, work = self._write(reads)
        self.assertIsNone(asm._ava_reads(path, work, "bc"))

    def test_guard_an_artefact_tail_is_masked(self):
        # The same plasmid without the repeat, and one read with a 3 kb (GT)n artefact tail.
        plasmid = self._plasmid()
        reads = [self._noisy(plasmid, 0.02, seed=i) for i in range(30)]
        reads[7] = reads[7][:2500] + "GT" * 1500
        path, work = self._write(reads)
        out = asm._ava_reads(path, work, "bc")
        self.assertIsNotNone(out)
        self.assertEqual(out.read_text().count("N" * 3000), 1)

    def test_guard_works_per_unit(self):
        # The plasmid carries a (GT)n, kept; an artefact poly-A tail on one read is masked.
        plasmid = self._plasmid()
        reads = [plasmid[:1500] + "GT" * 300 + plasmid[1500:] for _ in range(20)]
        reads[3] = reads[3] + "A" * 1200
        path, work = self._write(reads)
        out = asm._ava_reads(path, work, "bc")
        text = out.read_text().splitlines()
        self.assertTrue(text[13].endswith("N" * 1200))
        self.assertIn("GT" * 300, text[13])
        self.assertTrue(all("GT" * 300 in text[1 + 4 * i] for i in range(20)))


class TestMiniasmTimeout(unittest.TestCase):
    """One timeout for the whole miniasm assembly: minimap2, miniasm and minipolish share it,
    where each used to get all of it (one assembly could run three times the cap)."""

    def _run(self, costs, timeout=100):
        now = [0.0]
        given = []

        def fake(cmd, stdout, timeout=None, **kw):
            given.append((cmd[0], timeout))
            cost = costs.get(cmd[0], 0)
            if timeout is not None and cost > timeout:
                now[0] += timeout
                raise asm.ToolTimeout(f"'{cmd[0]}' ran out of time")
            now[0] += cost
            if cmd[0] == "miniasm":
                stdout.write("S\tu1\t" + "A" * 30 + "\nL\tu1\t+\tu1\t+\t0M\n")
            if cmd[0] == "minipolish":
                stdout.write("S\tu1\t" + "C" * 30 + "\nL\tu1\t+\tu1\t+\t0M\n")
        orig = asm.run_tool, asm.time.monotonic
        asm.run_tool, asm.time.monotonic = fake, lambda: now[0]
        try:
            with self.assertLogs(asm.log, level="DEBUG") as logs:
                asm.log.debug("start")
                res = asm.miniasm_minipolish_assemble(
                    Path("reads.fq"), Path(tempfile.mkdtemp()), "bc", timeout=timeout)
        finally:
            asm.run_tool, asm.time.monotonic = orig
        return res, given, logs.output

    def test_each_tool_gets_what_is_left(self):
        (contigs, seqs), given, _ = self._run({"minimap2": 30, "miniasm": 50, "minipolish": 5})
        self.assertEqual(given, [("minimap2", 100), ("miniasm", 70), ("minipolish", 20)])
        self.assertEqual(seqs["u1"], "C" * 30)

    def test_the_assembly_stops_at_the_one_budget(self):
        (contigs, seqs), given, logs = self._run({"minimap2": 60, "miniasm": 60})
        self.assertEqual(given, [("minimap2", 100), ("miniasm", 40)])   # killed at 100 s
        self.assertEqual((contigs, seqs), ([], {}))
        self.assertTrue(any("ran out of its 100s timeout" in m for m in logs), logs)
        self.assertFalse(any("fallback" in m for m in logs), logs)

    def test_no_time_left_for_minipolish_keeps_the_raw_graph(self):
        (contigs, seqs), given, _ = self._run({"minimap2": 40, "miniasm": 60})
        self.assertEqual([g[0] for g in given], ["minimap2", "miniasm"])
        self.assertEqual(seqs["u1"], "A" * 30)

    def test_a_failure_is_not_called_a_fallback(self):
        def boom(cmd, stdout, **kw):
            raise RuntimeError(f"'{cmd[0]}' failed (exit 1)")
        orig = asm.run_tool
        asm.run_tool = boom
        try:
            with self.assertLogs(asm.log, level="WARNING") as logs:
                asm.miniasm_minipolish_assemble(Path("reads.fq"), Path(tempfile.mkdtemp()), "bc")
        finally:
            asm.run_tool = orig
        self.assertIn("miniasm assembly failed", logs.output[0])
        self.assertNotIn("fallback", logs.output[0])


# --------------------------------------------------------------------------
# 4. assemble_barcode_fallback shape
# --------------------------------------------------------------------------
class TestAssembleBarcodeFallback(unittest.TestCase):
    def test_unknown_assembler_returns_none(self):
        self.assertIsNone(
            assemble_barcode_fallback("bc", Path("r.fq"), Path(tempfile.mkdtemp()), "raven"))

    def test_miniasm_result_shape(self):
        import validation_engine.steps.assemble as step
        orig = step.miniasm_minipolish_assemble
        step.miniasm_minipolish_assemble = lambda *a, **k: (
            [Contig("bc", 4690, True)], {"bc": "A" * 4690})
        try:
            res = assemble_barcode_fallback(
                "bc", Path("r.fq"), Path(tempfile.mkdtemp()), "miniasm", predicted=None)
        finally:
            step.miniasm_minipolish_assemble = orig
        self.assertIsInstance(res, AssembleResult)
        self.assertIsNotNone(res.output)
        self.assertTrue(res.circular)
        self.assertEqual(res.length, 4690)
        self.assertEqual(_fasta_len(res.output), 4690)

    def test_canu_result_shape(self):
        import validation_engine.steps.assemble as step
        orig = step.canu_assemble
        step.canu_assemble = lambda *a, **k: (
            [Contig("bc", 6361, True)], {"bc": "A" * 6361})
        try:
            res = assemble_barcode_fallback(
                "bc", Path("r.fq"), Path(tempfile.mkdtemp()), "canu",
                predicted=6361, deconcat_reads=False)
        finally:
            step.canu_assemble = orig
        self.assertIsInstance(res, AssembleResult)
        self.assertIsNotNone(res.output)
        self.assertTrue(res.circular)
        self.assertEqual(res.length, 6361)
        self.assertEqual(_fasta_len(res.output), 6361)

    def test_assemble_barcode_canu_primary_delegates(self):
        # assemble_barcode(assembler="canu") routes the PRIMARY assembly through canu,
        # returning the same shape as the Flye path.
        import validation_engine.steps.assemble as step
        orig = step.canu_assemble
        step.canu_assemble = lambda *a, **k: (
            [Contig("bc", 6361, True)], {"bc": "A" * 6361})
        try:
            res = assemble_barcode(
                "bc", Path("r.fq"), Path(tempfile.mkdtemp()),
                assembler="canu", predicted=6361, deconcat_reads=False)
        finally:
            step.canu_assemble = orig
        self.assertIsInstance(res, AssembleResult)
        self.assertIsNotNone(res.output)
        self.assertTrue(res.circular)
        self.assertEqual(res.length, 6361)


# --------------------------------------------------------------------------
# 5. adaptive TRIGGER: does the fallback fire (only) when it should, and win?
# --------------------------------------------------------------------------
class _Harness:
    """Monkeypatches adaptive's collaborators so run_adaptive runs with no real tools.

    Flye is faked to always emit `flye_len` (an off-size or absent contig); the fallback
    is faked to emit `fb_len` (the correct, circular contig) and counts its own calls.
    """

    def __init__(self, flye_len, flye_circular, fb_len, fb_circular, predicted=4690):
        self.flye_len = flye_len
        self.flye_circular = flye_circular
        self.fb_len = fb_len
        self.fb_circular = fb_circular
        self.predicted = predicted
        self.fallback_calls = 0
        self._orig = {}

    def _fake_subsample(self, barcode, in_path, subsample_dir, predicted, *,
                        subsamples, index_offset=0, **kw):
        outs = [Path(subsample_dir) / f"{barcode}.sub{index_offset + i + 1}.fastq"
                for i in range(subsamples)]
        return SubsampleResult(barcode, predicted, 1000, 60.0, status="ok",
                               outputs=outs, reads_per_subsample=[100] * subsamples)

    def _fake_flye(self, subname, reads_path, out_dir, **kw):
        if self.flye_len is None:
            return AssembleResult(subname, None, [], 0.0)     # 0-contig failure
        d = Path(out_dir) / subname
        d.mkdir(parents=True, exist_ok=True)
        f = d / "assembly.fasta"
        f.write_text(f">{subname}\n" + "A" * self.flye_len + "\n")
        return AssembleResult(subname, f, [Contig(subname, self.flye_len, self.flye_circular)], 0.0)

    def _fake_fallback(self, subname, reads_path, out_dir, assembler, **kw):
        self.fallback_calls += 1
        d = Path(out_dir) / subname
        d.mkdir(parents=True, exist_ok=True)
        f = d / "assembly.fasta"
        f.write_text(f">{subname}\n" + "C" * self.fb_len + "\n")
        return AssembleResult(subname, f, [Contig(subname, self.fb_len, self.fb_circular)], 0.0)

    def _fake_deconcat(self, subname, fasta_path, predicted, circular, out_dir, **kw):
        L = _fasta_len(fasta_path)
        return DeconcatResult(subname, L or None, L or None, 1, "unchanged", circular, None)

    def __enter__(self):
        pred = self.predicted
        self._orig = {
            "find_barcode_files": adaptive.find_barcode_files,
            "read_predicted_sizes": adaptive.read_predicted_sizes,
            "sub": adaptive.subsample_step.subsample_barcode,
            "flye": adaptive.assemble_step.assemble_barcode,
            "fb": adaptive.assemble_step.assemble_barcode_fallback,
            "dec": adaptive.deconcat_step.deconcat_subassembly,
        }
        adaptive.find_barcode_files = lambda d: [("bc", Path(d) / "bc.fastq")]
        adaptive.read_predicted_sizes = lambda p: {"barcode": pred}
        adaptive.subsample_step.subsample_barcode = self._fake_subsample
        adaptive.assemble_step.assemble_barcode = self._fake_flye
        adaptive.assemble_step.assemble_barcode_fallback = self._fake_fallback
        adaptive.deconcat_step.deconcat_subassembly = self._fake_deconcat
        return self

    def __exit__(self, *exc):
        adaptive.find_barcode_files = self._orig["find_barcode_files"]
        adaptive.read_predicted_sizes = self._orig["read_predicted_sizes"]
        adaptive.subsample_step.subsample_barcode = self._orig["sub"]
        adaptive.assemble_step.assemble_barcode = self._orig["flye"]
        adaptive.assemble_step.assemble_barcode_fallback = self._orig["fb"]
        adaptive.deconcat_step.deconcat_subassembly = self._orig["dec"]


def _run(harness, **cfg_over):
    root = Path(tempfile.mkdtemp())
    dirs = {k: root / k for k in ("subsample", "assemble", "deconcat", "reconcile", "predict")}
    for d in dirs.values():
        d.mkdir(parents=True, exist_ok=True)
    (dirs["predict"] / "predicted_sizes.tsv").write_text("barcode\tpredicted_size\n")
    cfg = PipelineConfig(subsamples=4, max_subsamples=4, **cfg_over)
    with harness:
        return adaptive.run_adaptive(
            "barcode", root, cfg,
            trim_dir=root, predict_dir=dirs["predict"],
            subsample_dir=dirs["subsample"], assemble_dir=dirs["assemble"],
            deconcat_dir=dirs["deconcat"], reconcile_dir=dirs["reconcile"],
        )


class TestAdaptiveTrigger(unittest.TestCase):
    def test_size_conflict_triggers_fallback_and_it_wins(self):
        # Flye keeps returning a half-length collapse (2349 = ~4690/2); fallback recovers 4690.
        h = _Harness(flye_len=2349, flye_circular=False, fb_len=4690, fb_circular=True)
        rec = _run(h)
        self.assertEqual(h.fallback_calls, 1)
        self.assertEqual(rec.status, "ok")
        self.assertEqual(rec.consensus_length, 4690)
        self.assertTrue(rec.circular)

    def test_total_failure_triggers_fallback(self):
        # Flye yields 0 contigs on every subsample; fallback is the only assembly.
        h = _Harness(flye_len=None, flye_circular=False, fb_len=4690, fb_circular=True)
        rec = _run(h)
        self.assertEqual(h.fallback_calls, 1)
        self.assertEqual(rec.status, "ok")
        self.assertEqual(rec.consensus_length, 4690)

    def test_fallback_disabled_stays_size_conflict(self):
        h = _Harness(flye_len=2349, flye_circular=False, fb_len=4690, fb_circular=True)
        rec = _run(h, fallback_assembler="none")
        self.assertEqual(h.fallback_calls, 0)
        self.assertEqual(rec.status, "size_conflict")

    def test_common_path_never_calls_fallback(self):
        # Flye already produces the on-size assembly -> status ok -> fallback must not fire.
        h = _Harness(flye_len=4690, flye_circular=True, fb_len=4690, fb_circular=True)
        rec = _run(h)
        self.assertEqual(h.fallback_calls, 0)
        self.assertEqual(rec.status, "ok")
        self.assertEqual(rec.consensus_length, 4690)


class _CountingHarness(_Harness):
    """_Harness that records the main pool draw size and every Flye call."""

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.draws = []
        self.flye_calls = 0

    def _fake_subsample(self, barcode, in_path, subsample_dir, predicted, *, subsamples,
                        index_offset=0, **kw):
        if index_offset == 0:
            self.draws.append(subsamples)
        return super()._fake_subsample(barcode, in_path, subsample_dir, predicted,
                                       subsamples=subsamples, index_offset=index_offset, **kw)

    def _fake_flye(self, subname, reads_path, out_dir, **kw):
        self.flye_calls += 1
        return super()._fake_flye(subname, reads_path, out_dir, **kw)


class TestAssemblerProvenance(unittest.TestCase):
    """reconcile_summary's assembler column must name the assembler that actually ran:
    SubAssembly defaulted to 'flye', so a --assembler canu run reported flye."""

    def test_canu_run_is_recorded_as_canu(self):
        h = _Harness(flye_len=4690, flye_circular=True, fb_len=4690, fb_circular=True)
        root = Path(tempfile.mkdtemp())
        dirs = {k: root / k for k in ("subsample", "assemble", "deconcat", "reconcile", "predict")}
        for d in dirs.values():
            d.mkdir(parents=True, exist_ok=True)
        (dirs["predict"] / "predicted_sizes.tsv").write_text("barcode\tpredicted_size\n")
        cfg = PipelineConfig(subsamples=2, max_subsamples=2, assembler="canu")
        with h:
            rec = adaptive.run_adaptive("barcode", root, cfg, trim_dir=root,
                                        predict_dir=dirs["predict"],
                                        subsample_dir=dirs["subsample"],
                                        assemble_dir=dirs["assemble"],
                                        deconcat_dir=dirs["deconcat"],
                                        reconcile_dir=dirs["reconcile"])
        self.assertEqual(rec.assembler, "canu")


class TestMaxSubsamplesIsAHardCap(unittest.TestCase):
    """--max-subsamples 3 used to draw and assemble 4 (the default batch)."""

    def _go(self, subsamples, max_subsamples, flye_len=4690):
        h = _CountingHarness(flye_len=flye_len, flye_circular=True, fb_len=4690, fb_circular=True)
        root = Path(tempfile.mkdtemp())
        dirs = {k: root / k for k in ("subsample", "assemble", "deconcat", "reconcile", "predict")}
        for d in dirs.values():
            d.mkdir(parents=True, exist_ok=True)
        (dirs["predict"] / "predicted_sizes.tsv").write_text("barcode\tpredicted_size\n")
        cfg = PipelineConfig(subsamples=subsamples, max_subsamples=max_subsamples,
                             fallback_assembler="none", hard_retry=False,
                             read_consensus_enabled=False)
        with h:
            adaptive.run_adaptive("barcode", root, cfg, trim_dir=root, predict_dir=dirs["predict"],
                                  subsample_dir=dirs["subsample"], assemble_dir=dirs["assemble"],
                                  deconcat_dir=dirs["deconcat"], reconcile_dir=dirs["reconcile"])
        return h

    def test_max_below_batch_caps_draw_and_assemblies(self):
        h = self._go(4, 3)
        self.assertEqual(h.draws, [3])
        self.assertEqual(h.flye_calls, 3)

    def test_max_above_batch_draws_the_pool_and_stops_early_when_agreed(self):
        h = self._go(4, 12)                      # all agree on 4690 -> stop after the first 4
        self.assertEqual(h.draws, [12])
        self.assertEqual(h.flye_calls, 4)

    def test_never_more_than_max_even_without_agreement(self):
        h = self._go(4, 6, flye_len=2349)       # off-size every time -> no early stop
        self.assertEqual(h.flye_calls, 6)


# --------------------------------------------------------------------------
# 6. run_tool: stderr preservation + opt-in timeout (pure stdlib, no bio tools)
# --------------------------------------------------------------------------
class TestRunTool(unittest.TestCase):
    """Exercise the real run_tool via sys.executable so it runs on any platform."""

    def test_nonzero_exit_surfaces_stderr(self):
        cmd = [sys.executable, "-c",
               "import sys; sys.stderr.write('boom\\n'); sys.exit(3)"]
        with self.assertRaises(RuntimeError) as ctx:
            asm.run_tool(cmd, subprocess.DEVNULL)
        msg = str(ctx.exception)
        self.assertIn("boom", msg)
        self.assertIn("exit 3", msg)

    def test_timeout_kills_runaway_tool(self):
        cmd = [sys.executable, "-c", "import time; time.sleep(30)"]
        orig = os.environ.get("PLASVALIDATE_FALLBACK_TIMEOUT")
        os.environ["PLASVALIDATE_FALLBACK_TIMEOUT"] = "1"
        start = time.monotonic()
        try:
            with self.assertRaises(RuntimeError) as ctx:
                asm.run_tool(cmd, subprocess.DEVNULL)
        finally:
            if orig is None:
                os.environ.pop("PLASVALIDATE_FALLBACK_TIMEOUT", None)
            else:
                os.environ["PLASVALIDATE_FALLBACK_TIMEOUT"] = orig
        elapsed = time.monotonic() - start
        self.assertIn("timeout", str(ctx.exception).lower())
        self.assertLess(elapsed, 15)          # killed near the 1s cap, not after 30s

    @unittest.skipUnless(os.path.isdir("/proc"), "process-tree kill is Linux/proc-only")
    def test_timeout_kills_the_whole_process_tree(self):
        # a tool that spawns a child and waits: both must be gone after the timeout fires
        import tempfile, time
        d = Path(tempfile.mkdtemp())
        script = d / "tool.sh"
        script.write_text("#!/bin/bash\nsleep 120 &\necho $! > %s\nwait\n" % (d / "child.pid"))
        script.chmod(0o755)
        os.environ["PLASVALIDATE_FALLBACK_TIMEOUT"] = "2"
        try:
            with open(d / "out", "wb") as out:
                with self.assertRaises(RuntimeError) as ctx:
                    asm.run_tool([str(script)], out)
            self.assertIn("timeout", str(ctx.exception).lower())
            time.sleep(0.3)
            child = int((d / "child.pid").read_text())
            with self.assertRaises(ProcessLookupError):
                os.kill(child, 0)
        finally:
            os.environ.pop("PLASVALIDATE_FALLBACK_TIMEOUT", None)

    def test_timeout_defaults_to_1800s_and_is_overridable(self):
        orig = os.environ.pop("PLASVALIDATE_FALLBACK_TIMEOUT", None)
        try:
            self.assertEqual(asm._fallback_timeout(), 1800.0)       # default cap
            os.environ["PLASVALIDATE_FALLBACK_TIMEOUT"] = "not-a-number"
            self.assertEqual(asm._fallback_timeout(), 1800.0)       # bad value -> default
            os.environ["PLASVALIDATE_FALLBACK_TIMEOUT"] = "0"
            self.assertIsNone(asm._fallback_timeout())              # 0 disables
            os.environ["PLASVALIDATE_FALLBACK_TIMEOUT"] = "45"
            self.assertEqual(asm._fallback_timeout(), 45.0)
        finally:
            if orig is None:
                os.environ.pop("PLASVALIDATE_FALLBACK_TIMEOUT", None)
            else:
                os.environ["PLASVALIDATE_FALLBACK_TIMEOUT"] = orig


if __name__ == "__main__":
    unittest.main(verbosity=2)
