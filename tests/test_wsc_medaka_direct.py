"""Polish runs Medaka's three steps directly instead of through medaka_consensus.

medaka_consensus starts Python and torch six times before it aligns a read (14.5 s of a 22 s
pass on the benchmark). Polish now resolves the model once per process and runs mini_align,
``medaka inference`` and ``medaka sequence`` with the wrapper's own arguments, streaming the
reads into mini_align. These tests put fake ``medaka`` and ``mini_align`` executables on PATH
(and a fake interpreter for medaka's model check) and pin what reaches them: the same reads,
in the same order, that the wrapper path writes to disk; the wrapper's arguments; one model
check per process; the --bacteria retry; the fallbacks to the wrapper; and the time budget.

Run:  python -m unittest tests.test_wsc_medaka_direct -v
"""

from __future__ import annotations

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
with open("streamed_reads.fastq", "w") as fh:      # polish prunes the .bam afterwards
    fh.write(data)
sys.exit(int(os.environ.get("FAKE_ALIGN_RC", "0")))
"""

FAKE_MEDAKA = """
import json, os, sys
""" + _LOG + """
args = sys.argv[1:]
log(tool="medaka", argv=args)
if args[0] == "inference":
    rc = int(os.environ.get("FAKE_INFER_RC", "0"))
    if rc:
        print("ERROR: fake inference failed")
        sys.exit(rc)
    open(args[2], "w").write(open(args[1]).read())
elif args[0] == "sequence":
    seq = "".join(l.strip() for l in open(args[2]) if not l.startswith(">"))
    open(args[3], "w").write(">bc\\n" + seq + "\\n")
"""

FAKE_PYTHON = """
import json, os, sys
""" + _LOG + """
args = sys.argv[1:]                         # -c <script> <bacteria> <model> <reads>
bacteria, model_arg, data = args[2], args[3], args[4]
heads = [l.rstrip("\\n") for i, l in enumerate(open(data)) if i % 4 == 0]
log(tool="resolve", bacteria=bacteria, model=model_arg, heads=len(heads))
mode = os.environ.get("FAKE_RESOLVE", "ok")
if mode == "error":
    print(json.dumps({"error": "RuntimeError: boom"}))
    sys.exit(0)
def path(name):
    p = os.path.join(os.environ["FAKE_MODELS"], name + ".tar.gz")
    open(p, "a").close()
    return p
if model_arg:
    model = path(model_arg)
elif bacteria == "1":
    if not any("RG:Z:" in h for h in heads):
        print(json.dumps({"incompatible": "Input file did not contain precisely 1 model"}))
        sys.exit(0)
    model = path("bacterial_auto")
else:
    model = path("default")
print(json.dumps({"model": model, "rle": mode == "rle", "align_params": "ALIGN_PARAMS",
                  "needs_dwells": mode == "dwells"}))
""".replace("ALIGN_PARAMS\"", ALIGN_PARAMS + "\"")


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


@unittest.skipUnless(_HAVE_MAPPY, "needs mappy (minimap2's Python binding)")
class DirectMedaka(unittest.TestCase):
    def setUp(self):
        self._t = TemporaryDirectory()
        self.addCleanup(self._t.cleanup)
        self.tmp = Path(self._t.name)
        bin_dir = self.tmp / "bin"
        bin_dir.mkdir()
        _exe(bin_dir / "mini_align", FAKE_MINI_ALIGN)
        _exe(bin_dir / "medaka", FAKE_MEDAKA)
        self.fake_python = _exe(self.tmp / "fake_python", FAKE_PYTHON)
        (self.tmp / "models").mkdir()
        self.log = self.tmp / "tools.log"
        env = mock.patch.dict(os.environ, {
            "PATH": f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}",
            "FAKE_LOG": str(self.log), "FAKE_MODELS": str(self.tmp / "models")})
        env.start()
        self.addCleanup(env.stop)
        os.environ.pop(P._FORCE_WRAPPER_ENV, None)
        py = mock.patch.object(P, "_script_python", lambda script: str(self.fake_python))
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

    # -- the model check ------------------------------------------------------------------

    def test_the_model_is_resolved_once_per_process(self):
        self._polish(self._reads(name="a"), out="o1", bacteria=True)
        self._polish(self._reads(name="b"), out="o2", bacteria=True)    # same basecaller
        self.assertEqual(len(self._calls("resolve")), 1)
        other = "RG:Z:ce156b_dna_r10.4.1_e8.2_400bps_hac@v5.0.0"
        self._polish(self._reads(name="c", tags=other), out="o3", bacteria=True)
        self.assertEqual(len(self._calls("resolve")), 2)
        self.assertEqual(self._calls("resolve")[0]["heads"], P._MODEL_PEEK)

    def test_an_explicit_model_is_checked_once_whatever_the_reads(self):
        self._polish(self._reads(name="a"), out="o1", model="r1041_e82_400bps_sup_v5.0.0")
        self._polish(self._reads(name="b", tags=""), out="o2", model="r1041_e82_400bps_sup_v5.0.0")
        self.assertEqual(len(self._calls("resolve")), 1)

    def test_bacteria_refused_retries_with_the_named_bacterial_model(self):
        res = self._polish(self._reads(tags=""), bacteria=True)        # headers carry no model
        first, second = self._calls("resolve")
        self.assertEqual((first["bacteria"], first["model"]), ("1", ""))
        self.assertEqual((second["bacteria"], second["model"]), ("0", P._BACTERIAL_MODEL))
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
            return 0, "", kw["polisher"]
        patch = mock.patch.object(P, "_polish_wrapper", stub)
        patch.start()
        self.addCleanup(patch.stop)
        return seen

    def test_models_this_path_does_not_handle_fall_back(self):
        for mode in ("rle", "dwells", "error"):
            with self.subTest(mode=mode), mock.patch.dict(os.environ, {"FAKE_RESOLVE": mode}):
                P._RESOLVED.clear()
                seen = self._wrapper_stub()
                self._polish(self._reads(), out=f"o_{mode}", bacteria=True)
                self.assertEqual(seen, ["medaka_consensus"])
                self.assertEqual(self._calls("mini_align"), [])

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
