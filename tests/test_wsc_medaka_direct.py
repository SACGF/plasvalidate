"""Polish runs Medaka's three steps directly instead of through medaka_consensus.

medaka_consensus starts Python and torch six times before it aligns a read (14.5 s of a 22 s
pass on the benchmark). Polish now resolves the model once per process and runs mini_align,
then ``medaka inference`` and ``medaka sequence`` in one Python process, with the wrapper's
own arguments, streaming the reads into mini_align. These tests put fake ``medaka`` and
``mini_align`` executables on PATH, a fake ``medaka.medaka`` module on PYTHONPATH (and a fake
interpreter for medaka's model check) and pin what reaches them: the same reads, in the same
order, that the wrapper path writes to disk; the wrapper's arguments; one model check per
process; the --bacteria retry; the fallbacks to the wrapper; a failure in either Medaka step;
and the time budget.

Run:  python -m unittest tests.test_wsc_medaka_direct -v
"""

from __future__ import annotations

import contextlib
import gzip
import json
import os
import random
import sys
import time
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

from validation_engine.steps import polish as P

try:
    import mappy  # noqa: F401
    _HAVE_MAPPY = True
except ImportError:
    _HAVE_MAPPY = False

RND = random.Random(99)
D = "".join(RND.choice("ACGT") for _ in range(3000))
RG = "RG:Z:ce156b_dna_r10.4.1_e8.2_400bps_sup@v5.0.0"
ALIGN_PARAMS = "-M 2 -S 4 -O 4,24 -E 2,1"

_LOG = """
def log(**entry):
    entry.update(pid=os.getpid(), cwd=os.getcwd())
    with open(os.environ["FAKE_LOG"], "a") as fh:
        fh.write(json.dumps(entry) + "\\n")
"""

FAKE_MINI_ALIGN = """
import json, os, sys, time
""" + _LOG + """
args = sys.argv[1:]
log(tool="mini_align", argv=args)
if os.environ.get("FAKE_ALIGN_SLEEP"):
    time.sleep(float(os.environ["FAKE_ALIGN_SLEEP"]))
data = sys.stdin.read() if args[args.index("-i") + 1] == "-" else open(args[args.index("-i") + 1]).read()
with open(args[args.index("-p") + 1] + ".bam", "w") as fh:
    fh.write(data)
open(args[args.index("-p") + 1] + ".bam.bai", "w").close()
with open("streamed_reads.fastq", "w") as fh:      # polish prunes the .bam afterwards
    fh.write(data)
sys.exit(int(os.environ.get("FAKE_ALIGN_RC", "0")))
"""

# Medaka's own entry point, and the main() it runs.
FAKE_MEDAKA = """
import sys
from medaka.medaka import main
sys.exit(main())
"""

FAKE_MEDAKA_MODULE = """
import hashlib, json, os, sys, tempfile, time
""" + _LOG + """
def control():
    # what the next step does, from a file, so a test can change it without changing the
    # environment Medaka runs in
    try:
        with open(os.environ["FAKE_CTRL"]) as fh:
            return json.load(fh)
    except (KeyError, OSError, ValueError):
        return {}


def main():
    args = sys.argv[1:]
    ctl = control()
    bam = None
    if args[0] == "inference":
        with open(args[1], "rb") as fh:
            bam = hashlib.md5(fh.read()).hexdigest()
    log(tool="medaka", argv=args, prog=os.path.basename(sys.argv[0]),
        omp=os.environ.get("OMP_NUM_THREADS"), tmp=tempfile.gettempdir(),
        leak=os.environ.get("FAKE_LEAK"), bam=bam)
    if args[0] == "inference":
        if ctl.get("fail_model") and ctl["fail_model"] in args[args.index("--model") + 1]:
            print(ctl.get("fail_message", "ERROR: fake inference failed on this model"))
            sys.exit(3)
        if ctl.get("oom"):                           # what a GPU in use elsewhere gives
            print("torch.OutOfMemoryError: CUDA out of memory. Tried to allocate 2.00 GiB")
            sys.exit(1)
        os.environ["FAKE_LEAK"] = "1"                # a step's own change to its environment
        if os.environ.get("FAKE_INFER_SLEEP") or ctl.get("infer_sleep"):
            time.sleep(float(os.environ.get("FAKE_INFER_SLEEP") or ctl["infer_sleep"]))
        if ctl.get("infer_exit"):
            print("ERROR: fake inference died", flush=True)
            os._exit(ctl["infer_exit"])
        rc = int(os.environ.get("FAKE_INFER_RC") or ctl.get("infer_rc", 0))
        if rc:
            print("ERROR: fake inference failed")
            sys.exit(rc)
        os.environ["OMP_NUM_THREADS"] = "2"          # as medaka's inference does
        open(args[2], "w").write(open(args[1]).read())
    elif args[0] == "sequence":
        if os.environ.get("FAKE_SEQ_RAISE") or ctl.get("seq_raise"):
            raise RuntimeError("fake sequence crashed")
        seq = "".join(l.strip() for l in open(args[2]) if not l.startswith(">"))
        open(args[3], "w").write(">bc\\n" + seq + "\\n")


def encoder_needs_dwells_and_haplotype(model):
    return os.environ.get("FAKE_RESOLVE") == "dwells", False


def is_rle_encoder(model):
    return os.environ.get("FAKE_RESOLVE") == "rle"


def get_alignment_params(model):
    if os.environ.get("FAKE_BACTERIAL_PARAMS") and "bacterial" in model:
        return os.environ["FAKE_BACTERIAL_PARAMS"]
    return "ALIGN_PARAMS"
""".replace("ALIGN_PARAMS\"", ALIGN_PARAMS + "\"")

# What polish's model check calls: resolve_model(name), and for an automatic choice
# model_from_basecaller(the first reads) first.
FAKE_MODELS_MODULE = """
import json, os, sys, time
""" + _LOG + """
def resolve_model(name):
    log(tool="resolve", model=name)
    if os.environ.get("FAKE_RESOLVE") == "error":
        raise RuntimeError("boom")
    path = os.path.join(os.environ["FAKE_MODELS"], name + ".tar.gz")
    open(path, "a").close()
    return path


def model_from_basecaller(data, variant=False, bacteria=False):
    heads = [l for i, l in enumerate(open(data)) if i % 4 == 0]
    log(tool="from_basecaller", bacteria=bacteria, heads=len(heads))
    mode = os.environ.get("FAKE_RESOLVE")
    if mode == "sleep":
        time.sleep(60)
    if mode == "crash":
        print("ERROR: fake model check crashed", flush=True)
        os._exit(3)
    if bacteria:
        if not any("RG:Z:" in h for h in heads):
            raise ValueError("Input file did not contain precisely 1 model")
        return "bacterial_auto"
    return "default"
"""

FAKE_OPTIONS_MODULE = 'default_models = {"consensus": "default"}\n'


def _exe(path: Path, body: str) -> Path:
    path.write_text(f"#!{sys.executable}\n{body}")
    path.chmod(0o755)
    return path


def _write_reads(path: Path, reads, header_tags=RG) -> Path:
    with gzip.open(path, "wt") as fh:
        for name, seq in reads:
            fh.write(f"@{name}\t{header_tags}\n{seq}\n+\n{'I' * len(seq)}\n"
                     if header_tags else f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")
    return path


def _records(text: str):
    lines = text.splitlines()
    return [tuple(lines[i:i + 4]) for i in range(0, len(lines), 4)]


class FakeMedaka:
    """Fake medaka and mini_align on PATH and PYTHONPATH, and a draft to polish."""

    HELPER = "0"        # these tests pin one Medaka process per polish (the helper's: below)

    def setUp(self):
        self._t = TemporaryDirectory()
        self.addCleanup(self._t.cleanup)
        self.tmp = Path(self._t.name)
        bin_dir = self.tmp / "bin"
        bin_dir.mkdir()
        _exe(bin_dir / "mini_align", FAKE_MINI_ALIGN)
        _exe(bin_dir / "medaka", FAKE_MEDAKA)
        lib = self.tmp / "lib" / "medaka"
        lib.mkdir(parents=True)
        (lib / "__init__.py").write_text("")
        (lib / "medaka.py").write_text(FAKE_MEDAKA_MODULE)
        (lib / "models.py").write_text(FAKE_MODELS_MODULE)
        (lib / "options.py").write_text(FAKE_OPTIONS_MODULE)
        (self.tmp / "models").mkdir()
        self.log = self.tmp / "tools.log"
        env = mock.patch.dict(os.environ, {
            "PATH": f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}",
            "PYTHONPATH": str(lib.parent),
            "FAKE_LOG": str(self.log), "FAKE_MODELS": str(self.tmp / "models"),
            "FAKE_CTRL": str(self.tmp / "control.json"), P._HELPER_ENV: self.HELPER})
        env.start()
        self.addCleanup(env.stop)
        os.environ.pop(P._FORCE_WRAPPER_ENV, None)
        os.environ.pop(P._HELPER_SOCKET_ENV, None)
        P._stop_helper()
        self.addCleanup(P._stop_helper)
        py = mock.patch.object(P, "_script_python", lambda script: sys.executable)
        py.start()
        self.addCleanup(py.stop)
        cache = mock.patch.object(P, "_RESOLVED", {})
        cache.start()
        self.addCleanup(cache.stop)
        self.draft = self.tmp / "bc.fasta"
        self.draft.write_text(f">bc\n{D}\n")

    def _calls(self, tool=None):
        if not self.log.exists():
            return []
        calls = [json.loads(line) for line in self.log.read_text().splitlines()]
        return [c for c in calls if tool is None or c["tool"] == tool]

    def _reads(self, n=60, name="r", tags=RG, path=None):
        reads = [(f"{name}{i}", D[(i * 37) % 3000:] + D[:(i * 37) % 3000]) for i in range(n)]
        reads += [(f"{name}in{i}", D[500:2000]) for i in range(n // 3)]      # never cross
        return _write_reads(path or self.tmp / "bc.fastq.gz", reads, tags)

    def _polish(self, reads, out="out", **kw):
        kw.setdefault("max_overlap", 0)
        return P.polish_barcode("bc", self.draft, reads, self.tmp / out, **kw)

    def _control(self, **what):
        (self.tmp / "control.json").write_text(json.dumps(what))


@unittest.skipUnless(_HAVE_MAPPY, "needs mappy (minimap2's Python binding)")
class DirectMedaka(FakeMedaka, unittest.TestCase):
    # -- what reaches Medaka --------------------------------------------------------------

    def test_streams_the_same_reads_the_wrapper_path_writes(self):
        reads = self._reads()
        res = self._polish(reads, max_depth=20.0, bacteria=True)
        self.assertEqual(res.status, "ok")
        # the wrapper path, run on its own: the depth sample, then the reads cut at the origin
        ref = self.tmp / "ref"
        ref.mkdir()
        sample, kept = P._depth_capped_reads("bc", reads, self.draft, ref, 20.0)
        split, _ = P._split_at_origin("bc", sample, self.draft, ref)
        with gzip.open(split, "rt") as fh:
            expected = _records(fh.read())
        streamed = _records((self.tmp / "out" / "bc" / "streamed_reads.fastq").read_text())
        self.assertGreater(kept, 0)
        self.assertEqual(res.reads_sampled, kept)
        self.assertEqual(streamed, expected)
        self.assertTrue(any("_o1" in r[0] for r in streamed))
        leftovers = [p.name for p in (self.tmp / "out").iterdir() if p.suffix == ".gz"]
        self.assertEqual(leftovers, [])

    def test_runs_the_wrappers_three_steps_with_its_arguments(self):
        self._polish(self._reads(), threads=3, bacteria=True)
        draft = os.path.realpath(self.draft)
        work = os.path.realpath(self.tmp / "out" / "bc")
        align, = self._calls("mini_align")
        self.assertEqual(align["argv"], ["-i", "-", "-r", draft, "-p", "calls_to_draft", "-t", "3",
                                         "-f", "-m", *ALIGN_PARAMS.split()])
        infer, seq = self._calls("medaka")
        model = str(self.tmp / "models" / "bacterial_auto.tar.gz")
        self.assertEqual(infer["argv"], ["inference", "calls_to_draft.bam", "consensus_probs.hdf",
                                         "--model", model, "--batch_size", "100", "--threads", "3"])
        self.assertEqual(seq["argv"], ["sequence", "consensus_probs.hdf", draft,
                                       "consensus.fasta", "--threads", "3"])
        self.assertTrue(all(os.path.realpath(c["cwd"]) == work for c in (align, infer, seq)))

    def test_the_model_check_and_both_steps_share_one_python_process(self):
        # Each medaka start-up imports torch (~2.9 CPU-s, 660 MB); one process pays it once.
        res = self._polish(self._reads(), threads=3, bacteria=True)
        self.assertEqual(res.status, "ok")
        align, = self._calls("mini_align")
        check, = self._calls("from_basecaller")
        infer, seq = self._calls("medaka")
        self.assertEqual({check["pid"], infer["pid"], seq["pid"]}, {infer["pid"]})
        self.assertNotEqual(infer["pid"], align["pid"])
        self.assertEqual((infer["prog"], seq["prog"]), ("medaka", "medaka"))
        # the check runs where polish runs, so a relative --medaka-model path means the same
        self.assertEqual(os.path.realpath(check["cwd"]), os.path.realpath(os.getcwd()))
        # each step starts from the environment polish gave it, whatever inference changed
        self.assertEqual((infer["omp"], seq["omp"]), ("3", "3"))
        time.sleep(0.2)
        with self.assertRaises(ProcessLookupError):
            os.kill(infer["pid"], 0)

    def test_a_model_already_checked_still_runs_both_steps_in_one_process(self):
        self._polish(self._reads(name="a"), out="o1", bacteria=True)
        self._polish(self._reads(name="b"), out="o2", bacteria=True)    # same basecaller
        self.assertEqual(len(self._calls("from_basecaller")), 1)
        infer, seq = self._calls("medaka")[2:]
        self.assertEqual(infer["pid"], seq["pid"])
        self.assertEqual(infer["argv"][0], "inference")

    # -- the model check ------------------------------------------------------------------

    def test_the_model_is_resolved_once_per_process(self):
        self._polish(self._reads(name="a"), out="o1", bacteria=True)
        self._polish(self._reads(name="b"), out="o2", bacteria=True)    # same basecaller
        self.assertEqual(len(self._calls("resolve")), 1)
        other = "RG:Z:ce156b_dna_r10.4.1_e8.2_400bps_hac@v5.0.0"
        self._polish(self._reads(name="c", tags=other), out="o3", bacteria=True)
        self.assertEqual(len(self._calls("resolve")), 2)
        self.assertEqual(self._calls("from_basecaller")[0]["heads"], P._MODEL_PEEK)

    def test_an_explicit_model_is_checked_once_whatever_the_reads(self):
        self._polish(self._reads(name="a"), out="o1", model="r1041_e82_400bps_sup_v5.0.0")
        self._polish(self._reads(name="b", tags=""), out="o2", model="r1041_e82_400bps_sup_v5.0.0")
        self.assertEqual(len(self._calls("resolve")), 1)

    def test_bacteria_refused_retries_with_the_named_bacterial_model(self):
        res = self._polish(self._reads(tags=""), bacteria=True)        # headers carry no model
        check, = self._calls("from_basecaller")
        named, = self._calls("resolve")
        self.assertTrue(check["bacteria"])
        self.assertEqual(named["model"], P._BACTERIAL_MODEL)
        self.assertEqual(check["pid"], named["pid"])                   # the same process
        infer = self._calls("medaka")[0]["argv"]
        self.assertEqual(infer[infer.index("--model") + 1],
                         str(self.tmp / "models" / f"{P._BACTERIAL_MODEL}.tar.gz"))
        self.assertEqual((res.status, res.model), ("ok", f"bacterial methylation ({P._BACTERIAL_MODEL})"))

    def test_labels_match_the_wrapper_path(self):
        self.assertEqual(self._polish(self._reads(), out="o1", bacteria=True).model,
                         "bacterial methylation (--bacteria)")
        self.assertEqual(self._polish(self._reads(), out="o2").model, "auto")
        self.assertEqual(self._polish(self._reads(), out="o3", model="m1").model, "m1")

    # -- falling back to medaka_consensus ------------------------------------------------

    def _wrapper_stub(self):
        seen = []

        def stub(*a, **kw):
            seen.append(kw.get("medaka_cmd"))
            a[4].mkdir(parents=True, exist_ok=True)              # the wrapper's consensus
            (a[4] / "consensus.fasta").write_text(f">bc\n{D}\n")
            return 0, "", kw["polisher"]
        patch = mock.patch.object(P, "_polish_wrapper", stub)
        patch.start()
        self.addCleanup(patch.stop)
        return seen

    def test_models_this_path_does_not_handle_fall_back(self):
        for mode in ("rle", "dwells", "error", "crash"):
            with self.subTest(mode=mode), mock.patch.dict(os.environ, {"FAKE_RESOLVE": mode}):
                P._RESOLVED.clear()
                seen = self._wrapper_stub()
                # a failed model check is said; a model only the wrapper runs is not news
                said = mode in ("error", "crash")
                with (self.assertLogs(P.log, "INFO") if said else contextlib.nullcontext()) as logs:
                    res = self._polish(self._reads(), out=f"o_{mode}", bacteria=True)
                self.assertEqual(seen, ["medaka_consensus"])
                self.assertEqual(self._calls("mini_align"), [])
                if mode in ("error", "crash"):
                    why = "boom" if mode == "error" else "fake model check crashed"
                    self.assertTrue(any("could not resolve the Medaka model directly" in m
                                        and why in m for m in logs.output))
                    self.assertTrue(any(m.startswith("WARNING") for m in logs.output))
                    # the same model, through the wrapper, and the polish says so
                    self.assertIn("Medaka's model check failed", res.note)
                    self.assertIn(why, res.note)
                else:
                    self.assertEqual(res.note, "")          # a model only the wrapper runs
                pid = self._calls("from_basecaller")[-1]["pid"]
                time.sleep(0.2)
                with self.assertRaises(ProcessLookupError):     # not left waiting
                    os.kill(pid, 0)

    def test_a_failed_model_check_then_a_failed_wrapper_says_both(self):
        def failing(*a, **kw):
            return 1, "ERROR: fake wrapper failed", kw["polisher"]
        with mock.patch.dict(os.environ, {"FAKE_RESOLVE": "error"}), \
                mock.patch.object(P, "_polish_wrapper", failing):
            res = self._polish(self._reads(), bacteria=True)
        self.assertEqual(res.status, "polish_failed")
        self.assertEqual(res.note, "Medaka exit 1: ERROR: fake wrapper failed; Medaka's model "
                                   "check failed (RuntimeError: boom), so it ran through "
                                   "medaka_consensus")

    def test_a_custom_command_or_the_switch_uses_the_wrapper(self):
        self.assertIsNone(P._direct_tools("/opt/medaka/bin/medaka_consensus"))
        self.assertIsNone(P._direct_tools("medaka_consensus -x"))
        with mock.patch.dict(os.environ, {P._FORCE_WRAPPER_ENV: "1"}):
            self.assertIsNone(P._direct_tools("medaka_consensus"))
        self.assertIsNotNone(P._direct_tools("medaka_consensus"))

    # -- failures and the time budget ----------------------------------------------------

    def test_running_out_of_time_kills_the_aligner_and_delivers_the_draft(self):
        with mock.patch.dict(os.environ, {"FAKE_ALIGN_SLEEP": "60"}):
            t0 = time.monotonic()
            res = self._polish(self._reads(n=400), timeout=2, bacteria=True)
            took = time.monotonic() - t0
        self.assertLess(took, 20)
        self.assertEqual(res.status, "polish_failed")
        self.assertIn("exceeded the 2s timeout", res.note)
        pid = self._calls("mini_align")[0]["pid"]
        time.sleep(0.2)
        with self.assertRaises(ProcessLookupError):
            os.kill(pid, 0)

    def test_running_out_of_time_in_the_model_check_kills_it(self):
        seen = self._wrapper_stub()
        with mock.patch.dict(os.environ, {"FAKE_RESOLVE": "sleep"}):
            t0 = time.monotonic()
            res = self._polish(self._reads(), timeout=3, bacteria=True)
            took = time.monotonic() - t0
        self.assertLess(took, 20)
        self.assertEqual(seen, [])                       # out of time, not a fallback
        self.assertEqual(res.status, "polish_failed")
        self.assertIn("exceeded the 3s timeout", res.note)
        pid = self._calls("from_basecaller")[0]["pid"]
        time.sleep(0.2)
        with self.assertRaises(ProcessLookupError):
            os.kill(pid, 0)

    def test_a_medaka_that_cannot_be_imported_falls_back_to_the_wrapper(self):
        broken = self.tmp / "broken" / "medaka"
        broken.mkdir(parents=True)
        (broken / "__init__.py").write_text("raise ImportError('fake broken medaka')\n")
        child = P._MedakaChild(sys.executable, dict(os.environ, PYTHONPATH=str(broken.parent)))
        child._started().wait(timeout=30)                 # gone before it is asked anything
        res = child.resolve(True, "", str(self.tmp / "none.fastq"), None)
        self.assertIn("fake broken medaka", res["error"])

    def test_medakas_python_missing_at_the_steps_is_a_failed_polish_that_says_so(self):
        P._RESOLVED[(True, "", P._basecaller_signature(
            [P.FastqRecord(f"@r\t{RG}", "A", "+", "I")]))] = {
            "model": str(self.draft), "rle": False, "align_params": ALIGN_PARAMS,
            "needs_dwells": False}
        with mock.patch.object(P, "_script_python", lambda script: str(self.tmp / "no_python")):
            res = self._polish(self._reads(), bacteria=True)
        self.assertEqual((res.status, res.polished_length), ("polish_failed", len(D)))
        self.assertIn("Medaka could not run: RuntimeError:", res.note)
        self.assertIn("no_python' not found", res.note)

    def test_unreadable_reads_deliver_the_draft(self):
        reads = self._reads(n=200)
        data = reads.read_bytes()
        reads.write_bytes(data[: len(data) // 2])                      # truncated gzip
        res = self._polish(reads, bacteria=True)
        self.assertEqual((res.status, res.polished_length), ("polish_failed", len(D)))
        self.assertIn("could not read the reads", res.note)
        self.assertEqual([p.name for p in (self.tmp / "out").iterdir() if p.suffix == ".gz"], [])

    def test_a_failing_step_delivers_the_draft(self):
        with mock.patch.dict(os.environ, {"FAKE_INFER_RC": "3"}):
            res = self._polish(self._reads(), bacteria=True)
        self.assertEqual(res.status, "polish_failed")
        self.assertIn("Medaka exit 3", res.note)
        self.assertIn("fake inference failed", res.note)
        self.assertEqual([c["argv"][0] for c in self._calls("medaka")], ["inference"])

    def test_a_crash_in_the_sequence_step_delivers_the_draft(self):
        with mock.patch.dict(os.environ, {"FAKE_SEQ_RAISE": "1"}):
            res = self._polish(self._reads(), bacteria=True)
        self.assertEqual((res.status, res.polished_length), ("polish_failed", len(D)))
        self.assertIn("Medaka exit 1", res.note)
        self.assertIn("RuntimeError: fake sequence crashed", res.note)

    def test_the_gpu_running_out_of_memory_delivers_the_draft_and_says_so(self):
        self._control(oom=True)
        res = self._polish(self._reads(), bacteria=True)
        self.assertEqual((res.status, res.polished_length), ("polish_failed", len(D)))
        self.assertIn("Medaka exit 1", res.note)
        self.assertIn("CUDA out of memory", res.note)

    def test_running_out_of_time_in_inference_kills_medaka(self):
        with mock.patch.dict(os.environ, {"FAKE_INFER_SLEEP": "60"}):
            t0 = time.monotonic()
            res = self._polish(self._reads(), timeout=3, bacteria=True)
            took = time.monotonic() - t0
        self.assertLess(took, 20)
        self.assertEqual(res.status, "polish_failed")
        self.assertIn("exceeded the 3s timeout", res.note)
        pid = self._calls("medaka")[0]["pid"]
        time.sleep(0.2)
        with self.assertRaises(ProcessLookupError):
            os.kill(pid, 0)

    # -- hac reads: the bacterial model reuses the hac model's alignment ------------------

    HAC = "RG:Z:ce156b_dna_r10.4.1_e8.2_400bps_hac@v5.0.0"

    def _hac(self, out="out"):
        return self._polish(self._reads(tags=self.HAC), out=out, bacteria=True, hac_hybrid=True)

    def _alignments_left(self):
        return sorted(str(p.relative_to(self.tmp)) for p in self.tmp.rglob("calls_to_draft*"))

    def test_the_second_hac_model_uses_the_first_models_alignment(self):
        res = self._hac()
        self.assertEqual(res.status, "ok")
        self.assertIn("strand rule", res.model)
        align, = self._calls("mini_align")                   # aligned once, for both models
        hac, bacterial = [c for c in self._calls("medaka") if c["argv"][0] == "inference"]
        model = lambda c: c["argv"][c["argv"].index("--model") + 1]    # noqa: E731
        self.assertEqual(model(hac), str(self.tmp / "models" / "default.tar.gz"))
        self.assertEqual(model(bacterial),
                         str(self.tmp / "models" / f"{P._BACTERIAL_MODEL}.tar.gz"))
        self.assertEqual(bacterial["argv"][1], "calls_to_draft.bam")
        self.assertEqual(os.path.realpath(bacterial["cwd"]),
                         os.path.realpath(self.tmp / "out" / "_bacterial" / "bc"))
        self.assertIsNotNone(hac["bam"])
        self.assertEqual(bacterial["bam"], hac["bam"])
        self.assertEqual(self._alignments_left(), [])       # used, then deleted

    def test_different_alignment_settings_align_again(self):
        reused = self._hac(out="reused")
        self.log.unlink()
        P._RESOLVED.clear()                                 # so the new settings are read
        with mock.patch.dict(os.environ, {"FAKE_BACTERIAL_PARAMS": "-M 3"}):
            again = self._hac(out="again")
        first, second = self._calls("mini_align")
        self.assertEqual(second["argv"][-2:], ["-M", "3"])
        self.assertEqual(os.path.realpath(second["cwd"]),
                         os.path.realpath(self.tmp / "again" / "_bacterial" / "bc"))
        self.assertEqual((reused.status, again.status), ("ok", "ok"))
        self.assertEqual((self.tmp / "reused" / "bc.fasta").read_bytes(),
                         (self.tmp / "again" / "bc.fasta").read_bytes())
        self.assertEqual(self._alignments_left(), [])

    def test_the_alignment_is_deleted_when_the_second_model_does_not_run(self):
        self._control(infer_rc=3)                           # the hac model's pass fails
        res = self._hac()
        self.assertEqual(res.status, "polish_failed")
        self.assertEqual(len([c for c in self._calls("medaka") if c["argv"][0] == "inference"]),
                         1)
        self.assertEqual(self._alignments_left(), [])

    def test_the_alignment_is_deleted_when_the_second_model_fails(self):
        self._control(fail_model="bacterial")
        res = self._hac()
        self.assertEqual(res.status, "ok")                   # the hac polish stands ...
        self.assertNotIn("strand rule", res.model)
        # ... and says the bacterial model's pass is missing (it was dropped silently)
        self.assertEqual(res.note, "bacterial-model pass failed (Medaka exit 3: ERROR: fake "
                                   "inference failed on this model); hac model only")
        self.assertTrue(res.model.endswith("; hac model only"), res.model)
        self.assertEqual(len(self._calls("mini_align")), 1)
        self.assertEqual(self._alignments_left(), [])


    def test_the_gpu_running_out_of_memory_in_the_second_model_is_said(self):
        self._control(fail_model="bacterial",
                      fail_message="torch.OutOfMemoryError: CUDA out of memory.")
        res = self._hac()
        self.assertEqual(res.status, "ok")
        self.assertTrue(res.note.startswith("bacterial-model pass failed (Medaka exit 3:"))
        self.assertIn("CUDA out of memory", res.note)


class TestHelpers(unittest.TestCase):
    def test_basecaller_signature(self):
        rec = lambda h: P.FastqRecord(h, "A", "+", "I")
        a = P._basecaller_signature([rec(f"@r1\t{RG}\tDS:Z:gpu:NVIDIA A100"), rec(f"@r2\t{RG}")])
        b = P._basecaller_signature([rec(f"@x9\t{RG}")])
        self.assertEqual(a, b)                       # read names and other tags don't matter
        minknow = P._basecaller_signature([rec("@r1 runid=1 basecall_model_version_id=dna_x@v5")])
        bare = P._basecaller_signature([rec("@r1")])
        self.assertEqual(len({a, minknow, bare}), 3)

    def test_script_python_reads_the_shebang(self):
        with TemporaryDirectory() as tmp:
            s = Path(tmp) / "tool"
            s.write_text(f"#!{sys.executable}\nprint(1)\n")
            self.assertEqual(P._script_python(str(s)), sys.executable)
            s.write_text("#!/usr/bin/env python3\n")
            self.assertEqual(P._script_python(str(s)), __import__("shutil").which("python3"))
            s.write_text("echo hi\n")
            self.assertIsNone(P._script_python(str(s)))
            self.assertIsNone(P._script_python(str(Path(tmp) / "missing")))


if __name__ == "__main__":
    unittest.main()
