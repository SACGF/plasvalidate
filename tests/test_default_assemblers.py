"""miniasm is the primary assembler and Flye the fallback, in both presets.

On the 384-clone benchmark miniasm+minipolish reproduced the design for 367 clones against
Flye's 362, never missed a clone Flye got right, ran 4.3x faster (37.6 against 163 min), had
none of Flye's 25 timeouts, and gave byte-identical output on identical re-runs where Flye's
answer on hard clones changed between runs. Flye stays as the fallback: a different
algorithm for the cases this benchmark does not cover, paid for only when miniasm fails or
conflicts with the size the reads show.

Flye picks its minimum overlap from the read N50, so the long-read-weighted draw the fallback
used to get (meant to help a repeat-collapsing assembler) raised the overlap Flye demanded,
sometimes past the plasmid's own length: in bench_v3, 40 of the 43 Flye runs asked for an
overlap at least the plasmid size produced nothing. Flye as the fallback gets an ordinary draw.

Run:  python -m unittest tests.test_default_assemblers -v
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from validation_engine import adaptive, cli
from validation_engine.assembly import Contig
from validation_engine.config import PipelineConfig
from validation_engine.steps.assemble import AssembleResult
from validation_engine.steps.subsample import SubsampleResult


class TestDefaults(unittest.TestCase):
    def test_engine_defaults(self):
        cfg = PipelineConfig()
        self.assertEqual((cfg.assembler, cfg.fallback_assembler), ("miniasm", "flye"))

    def test_cli_defaults(self):
        args = cli.build_parser().parse_args(["auto", "r", "-o", "o"])
        cfg = PipelineConfig.from_args(args)
        self.assertEqual((cfg.assembler, cfg.fallback_assembler), ("miniasm", "flye"))


class _Harness:
    """run_adaptive where every primary assembly comes back off size (so the fallback fires),
    recording each draw's length bias and the timing span names."""

    def __init__(self):
        self.draws = []
        self.spans = []

    def _subsample(self, barcode, in_path, subsample_dir, predicted, *, subsamples,
                   index_offset=0, length_bias=0.0, **kw):
        self.draws.append((index_offset, length_bias))
        outs = [Path(subsample_dir) / f"{barcode}.sub{index_offset + i + 1}.fastq"
                for i in range(subsamples)]
        return SubsampleResult(barcode, predicted, 1000, 60.0, status="ok",
                               outputs=outs, reads_per_subsample=[100] * subsamples)

    def _assemble(self, subname, reads_path, out_dir, **kw):
        d = Path(out_dir) / subname
        d.mkdir(parents=True, exist_ok=True)
        f = d / "assembly.fasta"
        f.write_text(f">{subname}\n" + "ACGT" * 700 + "\n")          # 2,800 bp: off size
        return AssembleResult(subname, f, [Contig(subname, 2800, True)], 0.0)

    def _fallback(self, subname, reads_path, out_dir, assembler, **kw):
        return None

    def __enter__(self):
        self._orig = (adaptive.find_barcode_files, adaptive.read_predicted_sizes,
                      adaptive.subsample_step.subsample_barcode,
                      adaptive.assemble_step.assemble_barcode,
                      adaptive.assemble_step.assemble_barcode_fallback, adaptive.timing.span)
        adaptive.find_barcode_files = lambda d: [("barcode", Path(d) / "barcode.fastq")]
        adaptive.read_predicted_sizes = lambda p: {"barcode": 7000}
        adaptive.subsample_step.subsample_barcode = self._subsample
        adaptive.assemble_step.assemble_barcode = self._assemble
        adaptive.assemble_step.assemble_barcode_fallback = self._fallback
        real_span = self._orig[-1]

        def span(name):
            self.spans.append(name)
            return real_span(name)
        adaptive.timing.span = span
        return self

    def __exit__(self, *exc):
        (adaptive.find_barcode_files, adaptive.read_predicted_sizes,
         adaptive.subsample_step.subsample_barcode, adaptive.assemble_step.assemble_barcode,
         adaptive.assemble_step.assemble_barcode_fallback, adaptive.timing.span) = self._orig


def _run(**cfg):
    root = Path(tempfile.mkdtemp())
    dirs = {k: root / k for k in ("subsample", "assemble", "deconcat", "reconcile", "predict")}
    for p in dirs.values():
        p.mkdir(parents=True, exist_ok=True)
    (dirs["predict"] / "predicted_sizes.tsv").write_text("barcode\tpredicted_size\n")
    h = _Harness()
    with h:
        adaptive.run_adaptive(
            "barcode", root, PipelineConfig(subsamples=4, max_subsamples=4,
                                            read_consensus_enabled=False, **cfg),
            trim_dir=root, predict_dir=dirs["predict"], subsample_dir=dirs["subsample"],
            assemble_dir=dirs["assemble"], deconcat_dir=dirs["deconcat"],
            reconcile_dir=dirs["reconcile"])
    return h


class TestFallbackDraw(unittest.TestCase):
    def test_flye_fallback_gets_an_ordinary_draw(self):
        h = _run()                                  # defaults: miniasm, Flye fallback
        cfg = PipelineConfig()
        fallback = [bias for offset, bias in h.draws if offset == 2 * 4]
        self.assertEqual(fallback, [cfg.length_bias])

    def test_a_miniasm_fallback_keeps_the_long_read_draw(self):
        h = _run(assembler="flye", fallback_assembler="miniasm")
        cfg = PipelineConfig()
        fallback = [bias for offset, bias in h.draws if offset == 2 * 4]
        self.assertEqual(fallback, [max(cfg.length_bias, cfg.hard_retry_length_bias)])


class TestSpanNames(unittest.TestCase):
    def test_assembly_spans_name_the_assembler_that_ran(self):
        h = _run()
        names = [n for n in h.spans if n.endswith(".sub1")]
        self.assertEqual(names[0], "miniasm:barcode.sub1")
        self.assertFalse([n for n in h.spans if n.startswith("flye:barcode.sub")])


if __name__ == "__main__":
    unittest.main()
