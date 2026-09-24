"""When a subsample assembles more than one contig, the one carried forward is the deepest.

The primary contig was the LONGEST, and de-concatenation read the longest record too. On a
two-plasmid mixture that ships the minority whenever it is the longer circle (the input
review's 60:40 mix of barcode20 and barcode37 came out as barcode37's exact design with a
PASS), and in the benchmark's own miniasm runs barcode26 picked its ~8 kb low-level second
plasmid (depth 6-9) over the 7,221 bp plasmid (depth ~47) in three subsamples. Assemblers
report each contig's read depth (minipolish's dp:f: tag, Flye's coverage column), so the
contig most of the reads support is carried forward; length decides only when depth is
unknown.

Run:  python -m unittest tests.test_contig_choice -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from validation_engine import adaptive
from validation_engine.assembly import Contig, parse_gfa
from validation_engine.config import PipelineConfig
from validation_engine.steps import deconcat as D
from validation_engine.steps.assemble import AssembleResult, parse_flye_info
from validation_engine.steps.subsample import SubsampleResult

RND = random.Random(26)
MAJOR = "".join(RND.choice("ACGT") for _ in range(7221))
MINOR = "".join(RND.choice("ACGT") for _ in range(7400))


class TestDepthIsParsed(unittest.TestCase):
    def test_minipolish_gfa_depth(self):
        d = Path(tempfile.mkdtemp())
        gfa = d / "a.gfa"
        gfa.write_text(f"S\tutg1c\t{MAJOR}\tdp:f:47.0\nS\tutg2c\t{MINOR}\tdp:f:9.5\n"
                       "L\tutg1c\t+\tutg1c\t+\t0M\n")
        contigs, _ = parse_gfa(gfa)
        depth = {c.name: c.depth for c in contigs}
        self.assertEqual(depth, {"utg1c": 47.0, "utg2c": 9.5})

    def test_flye_info_coverage(self):
        d = Path(tempfile.mkdtemp())
        info = d / "assembly_info.txt"
        info.write_text("#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path\n"
                        "contig_1\t7221\t47\tY\tN\t1\t*\t1\n"
                        "contig_2\t7400\t9\tY\tN\t1\t*\t2\n")
        contigs = parse_flye_info(info)
        self.assertEqual([(c.name, c.depth) for c in contigs],
                         [("contig_1", 47.0), ("contig_2", 9.0)])


class TestPrimaryContig(unittest.TestCase):
    def test_deepest_wins_over_longest(self):
        res = AssembleResult("bc", None, [Contig("minor", 7400, True, 9.5),
                                          Contig("major", 7221, True, 47.0)])
        self.assertEqual(res.primary.name, "major")
        self.assertEqual(res.length, 7221)

    def test_longest_when_depth_is_unknown(self):
        res = AssembleResult("bc", None, [Contig("a", 7400, True), Contig("b", 7221, True)])
        self.assertEqual(res.primary.name, "a")


class TestDeconcatUsesTheChosenContig(unittest.TestCase):
    def test_named_contig_is_used(self):
        d = Path(tempfile.mkdtemp())
        fa = d / "assembly.fasta"
        fa.write_text(f">minor\n{MINOR}\n>major\n{MAJOR}\n")
        res = D.deconcat_subassembly("bc.sub1", fa, 7200, True, d / "out", contig="major")
        self.assertEqual(res.length_before, 7221)

    def test_without_a_name_the_longest_is_used(self):
        d = Path(tempfile.mkdtemp())
        fa = d / "assembly.fasta"
        fa.write_text(f">minor\n{MINOR}\n>major\n{MAJOR}\n")
        res = D.deconcat_subassembly("bc.sub1", fa, 7200, True, d / "out")
        self.assertEqual(res.length_before, 7400)


class TestAdaptiveCarriesTheDeepestContig(unittest.TestCase):
    """Every subsample assembles both plasmids; the minority is the longer circle."""

    def test_the_majority_plasmid_is_emitted(self):
        def fake_subsample(barcode, in_path, subsample_dir, predicted, *, subsamples,
                           index_offset=0, **kw):
            outs = [Path(subsample_dir) / f"{barcode}.sub{index_offset + i + 1}.fastq"
                    for i in range(subsamples)]
            return SubsampleResult(barcode, predicted, 1000, 60.0, status="ok",
                                   outputs=outs, reads_per_subsample=[100] * subsamples)

        def fake_assemble(subname, reads_path, out_dir, **kw):
            d = Path(out_dir) / subname
            d.mkdir(parents=True, exist_ok=True)
            f = d / "assembly.fasta"
            f.write_text(f">minor\n{MINOR}\n>major\n{MAJOR}\n")
            return AssembleResult(subname, f, [Contig("minor", 7400, True, 9.5),
                                               Contig("major", 7221, True, 47.0)], 0.0)

        root = Path(tempfile.mkdtemp())
        dirs = {k: root / k for k in ("subsample", "assemble", "deconcat", "reconcile", "predict")}
        for p in dirs.values():
            p.mkdir(parents=True, exist_ok=True)
        (dirs["predict"] / "predicted_sizes.tsv").write_text("barcode\tpredicted_size\n")
        orig = (adaptive.find_barcode_files, adaptive.read_predicted_sizes,
                adaptive.subsample_step.subsample_barcode, adaptive.assemble_step.assemble_barcode)
        adaptive.find_barcode_files = lambda d: [("barcode", Path(d) / "barcode.fastq")]
        adaptive.read_predicted_sizes = lambda p: {"barcode": 7200}
        adaptive.subsample_step.subsample_barcode = fake_subsample
        adaptive.assemble_step.assemble_barcode = fake_assemble
        try:
            rec = adaptive.run_adaptive(
                "barcode", root, PipelineConfig(subsamples=4, max_subsamples=4,
                                                assembler="miniasm", fallback_assembler="none",
                                                read_consensus_enabled=False),
                trim_dir=root, predict_dir=dirs["predict"], subsample_dir=dirs["subsample"],
                assemble_dir=dirs["assemble"], deconcat_dir=dirs["deconcat"],
                reconcile_dir=dirs["reconcile"])
        finally:
            (adaptive.find_barcode_files, adaptive.read_predicted_sizes,
             adaptive.subsample_step.subsample_barcode,
             adaptive.assemble_step.assemble_barcode) = orig
        emitted = "".join(ln.strip() for ln in
                          (dirs["reconcile"] / "barcode.fasta").read_text().splitlines()[1:])
        self.assertEqual(rec.consensus_length, 7221)
        self.assertEqual(emitted, MAJOR)


if __name__ == "__main__":
    unittest.main()
