"""Shared helpers for both test suites (``tests/`` and ``tests_web/``).

``temp_dir(test)`` gives a test a temporary directory that is removed when the test finishes.
``tempfile.mkdtemp`` on its own never cleans up, and the suites used to leave ~190
directories in /tmp on every run.

``requires(*modules)`` skips a test (or a whole class) when an import it needs is missing.
Most of the engine suite is tool-free, but some tests drive code that really needs the
minimap2 binding (mappy), numpy or abPOA (pyabpoa). In an environment without them those
tests say so and skip, instead of erroring out and hiding the rest of the run. It imports
the module rather than just looking for it, so a module blocked with
``sys.modules[name] = None`` (how CI-without-dependencies is simulated) counts as missing.

Not a test module itself: the name doesn't match ``test*.py``, so discovery skips it.
"""

from __future__ import annotations

import importlib
import shutil
import tempfile
import unittest
from pathlib import Path


def temp_dir(test: unittest.TestCase, prefix: str = "pv-test-") -> Path:
    """A fresh temporary directory, removed (with its contents) when *test* finishes."""
    path = Path(tempfile.mkdtemp(prefix=prefix))
    test.addCleanup(shutil.rmtree, path, True)
    return path


def has_module(name: str) -> bool:
    """True when ``import name`` succeeds in this interpreter."""
    try:
        importlib.import_module(name)
    except ImportError:
        return False
    return True


def requires(*modules: str):
    """Skip decorator: skip unless every module in *modules* imports."""
    missing = [m for m in modules if not has_module(m)]
    return unittest.skipIf(bool(missing), f"needs {', '.join(missing)} (not installed)")


requires_mappy = requires("mappy")
requires_numpy = requires("numpy")
requires_pyabpoa = requires("pyabpoa")


class FakeAdaptiveRun:
    """Run the real ``adaptive.run_adaptive`` with every tool faked, recording what each call
    was handed. Lets a test pin the WIRING (which settings reach which draw and assembler)
    instead of grepping the source for a string.

    The primary assembler returns ``primary_len`` for every subsample and the fallback (and
    the two-pass sketch) ``fallback_len``, so a ``primary_len`` off the ``predicted`` size
    drives the whole failure path: pool draw -> hard retry -> fallback assembler. Read
    consensus is left to the config; turn it off unless a test fakes it too.
    """

    def __init__(self, test: unittest.TestCase, *, primary_len: int | None = 2345,
                 fallback_len: int | None = 4690, predicted: int = 4690):
        self.test = test
        self.primary_len = primary_len
        self.fallback_len = fallback_len
        self.predicted = predicted
        self.subsample_calls: list[dict] = []      # kwargs of every subsample_barcode call
        self.primary_calls: list[dict] = []        # kwargs of every assemble_barcode call
        self.fallback_calls: list[tuple[str, dict]] = []   # (assembler, kwargs)
        import random
        self._seq = "".join(random.Random(7).choice("ACGT") for _ in range(20_000))

    # -- fakes ---------------------------------------------------------------------------
    def _subsample(self, barcode, in_path, subsample_dir, predicted, *, subsamples,
                   index_offset=0, **kw):
        from validation_engine.steps.subsample import SubsampleResult
        self.subsample_calls.append(dict(kw, subsamples=subsamples, index_offset=index_offset))
        outs = [Path(subsample_dir) / f"{barcode}.sub{index_offset + i + 1}.fastq"
                for i in range(subsamples)]
        return SubsampleResult(barcode, predicted, 1000, 60.0, status="ok",
                               outputs=outs, reads_per_subsample=[100] * subsamples)

    def _write(self, subname, out_dir, length):
        from validation_engine.assembly import Contig
        from validation_engine.steps.assemble import AssembleResult
        if length is None:
            return AssembleResult(subname, None, [], 0.0)
        d = Path(out_dir) / subname
        d.mkdir(parents=True, exist_ok=True)
        f = d / "assembly.fasta"
        f.write_text(f">{subname}\n{self._seq[:length]}\n")
        return AssembleResult(subname, f, [Contig(subname, length, True)], 0.0)

    def _primary(self, subname, reads_path, out_dir, **kw):
        self.primary_calls.append(kw)
        return self._write(subname, out_dir, self.primary_len)

    def _fallback(self, subname, reads_path, out_dir, assembler, **kw):
        self.fallback_calls.append((assembler, kw))
        return self._write(subname, out_dir, self.fallback_len)

    def _deconcat(self, subname, fasta_path, predicted, circular, out_dir, **kw):
        from validation_engine.steps.deconcat import DeconcatResult
        seq = "".join(Path(fasta_path).read_text().splitlines()[1:]) if fasta_path and \
            Path(fasta_path).exists() else ""
        d = Path(out_dir) / subname
        d.mkdir(parents=True, exist_ok=True)
        (d / "assembly.fasta").write_text(f">{subname}\n{seq}\n")
        n = len(seq) or None
        return DeconcatResult(subname, n, n, 1, "unchanged", circular, None)

    # -- driver --------------------------------------------------------------------------
    def run(self, **config_overrides):
        """``run_adaptive`` for one barcode with the given PipelineConfig overrides; returns
        its ReconcileResult."""
        from unittest import mock

        from validation_engine import adaptive
        from validation_engine.config import PipelineConfig

        root = temp_dir(self.test)
        dirs = {k: root / k for k in ("trim", "subsample", "assemble", "deconcat",
                                      "reconcile", "predict")}
        for d in dirs.values():
            d.mkdir()
        (dirs["predict"] / "predicted_sizes.tsv").write_text("barcode\tpredicted_size\n")
        cfg = PipelineConfig(**config_overrides)
        predicted = self.predicted
        with mock.patch.object(adaptive, "find_barcode_files",
                               lambda d: [("barcode", Path(d) / "barcode.fastq")]), \
                mock.patch.object(adaptive, "read_predicted_sizes",
                                  lambda p: {"barcode": predicted}), \
                mock.patch.object(adaptive.subsample_step, "subsample_barcode", self._subsample), \
                mock.patch.object(adaptive.assemble_step, "assemble_barcode", self._primary), \
                mock.patch.object(adaptive.assemble_step, "assemble_barcode_fallback",
                                  self._fallback), \
                mock.patch.object(adaptive.deconcat_step, "deconcat_subassembly", self._deconcat):
            return adaptive.run_adaptive(
                "barcode", root, cfg, trim_dir=dirs["trim"], predict_dir=dirs["predict"],
                subsample_dir=dirs["subsample"], assemble_dir=dirs["assemble"],
                deconcat_dir=dirs["deconcat"], reconcile_dir=dirs["reconcile"])
