"""Unit tests for reference-free canonical rotation (Feature 05).

dnaapler is an external binary, so these exercise the orchestration in
``reorient.run_canonical`` / ``canonical_rotate_barcode`` with an INJECTED runner
(no dnaapler, no mappy) — the parts that must never break the pipeline:

  * dnaapler success  -> use its reoriented FASTA (length preserved, header normalised)
  * no start gene     -> pass the assembly through unchanged (never fabricate)
  * dnaapler failed   -> pass through unchanged
  * dnaapler missing  -> pass through unchanged
  * determinism       -> identical input -> byte-identical output (the acceptance property)

Run:  python -m unittest tests.test_reorient_canonical -v
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from validation_engine.steps import reorient
from validation_engine.steps.reorient import (
    _longest_seq,
    canonical_rotate_barcode,
    read_fasta_records,
    run_canonical,
)

SEQ = "ATGC" * 500 + "GGGGCCCCAAAATTTT"      # 2016 bp, non-repetitive tail


def _write(path: Path, name: str, seq: str) -> None:
    path.write_text(f">{name}\n{seq}\n", encoding="utf-8")


def runner_success(rotate_by: int = 37):
    """Fake dnaapler that rotates the sequence and writes <prefix>_reoriented.fasta."""
    def _runner(fasta_path, out_dir, prefix, threads):
        out_dir.mkdir(parents=True, exist_ok=True)
        seq = _longest_seq(fasta_path) or ""
        rot = seq[rotate_by:] + seq[:rotate_by]
        (out_dir / f"{prefix}_reoriented.fasta").write_text(
            f">{prefix}_reoriented rotated\n{rot}\n", encoding="utf-8")
        return subprocess.CompletedProcess([], 0, stdout="Reoriented contig to repA\n")
    return _runner


def runner_no_gene(fasta_path, out_dir, prefix, threads):
    """dnaapler ran cleanly but matched no start gene -> writes nothing, exit 0."""
    out_dir.mkdir(parents=True, exist_ok=True)
    return subprocess.CompletedProcess([], 0, stdout="No repA/dnaA/terL found\n")


def _write_summary(out_dir, prefix, gene):
    """Emit a dnaapler >=1.x *_reorientation_summary.tsv with the given Gene_Reoriented."""
    hdr = ("Contig\tGene_Reoriented\tStart\tStrand\tTop_Hit\tTop_Hit_Length\t"
           "Covered_Length\tCoverage\tIdentical_AAs\tIdentity_Percentage\tOverlapping_Contig_End")
    (out_dir / f"{prefix}_all_reorientation_summary.tsv").write_text(
        hdr + "\n" + f"{prefix}\t{gene}\t1\tforward\t-\t-\t-\t-\t-\t-\t-\n", encoding="utf-8")


def runner_no_gene_modern(fasta_path, out_dir, prefix, threads):
    """Real dnaapler >=1.x on a no-hit plasmid: writes a PASSTHROUGH _reoriented.fasta
    (byte-identical to input) AND a summary reading 'No_MMseqs2_hits', exit 0.

    This is the behaviour the bundled demo triggers (engineered vector, no dnaA/repA),
    and it must be classified 'no_gene', NOT 'canonical' -- nothing was rotated."""
    out_dir.mkdir(parents=True, exist_ok=True)
    seq = _longest_seq(fasta_path) or ""
    (out_dir / f"{prefix}_reoriented.fasta").write_text(
        f">{prefix}_reoriented\n{seq}\n", encoding="utf-8")
    _write_summary(out_dir, prefix, "No_MMseqs2_hits")
    return subprocess.CompletedProcess([], 0, stdout="There were 0 MMseqs2 hits.\n")


def runner_gene_with_summary(rotate_by=41, gene="repA"):
    """dnaapler that rotates AND writes a summary naming the matched gene (real success)."""
    def _runner(fasta_path, out_dir, prefix, threads):
        out_dir.mkdir(parents=True, exist_ok=True)
        seq = _longest_seq(fasta_path) or ""
        rot = seq[rotate_by:] + seq[:rotate_by]
        (out_dir / f"{prefix}_reoriented.fasta").write_text(
            f">{prefix}_reoriented\n{rot}\n", encoding="utf-8")
        _write_summary(out_dir, prefix, gene)
        return subprocess.CompletedProcess([], 0, stdout=f"Reoriented contig to {gene}\n")
    return _runner


def runner_failed(fasta_path, out_dir, prefix, threads):
    out_dir.mkdir(parents=True, exist_ok=True)
    return subprocess.CompletedProcess([], 1, stdout="Error: mmseqs2 crashed\n")


def runner_missing(fasta_path, out_dir, prefix, threads):
    return None                     # FileNotFoundError -> _run_dnaapler returns None


class TestCanonicalRotateBarcode(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.draft = self.tmp / "bc01.fasta"
        _write(self.draft, "bc01", SEQ)
        self.out = self.tmp / "out.fasta"
        self.work = self.tmp / "work"

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_success_uses_reoriented_length_preserved(self):
        r = canonical_rotate_barcode("bc01", self.draft, self.out, self.work,
                                     runner=runner_success(37))
        self.assertEqual(r.status, "canonical")
        self.assertEqual(r.length, len(SEQ))              # pure rotation: no length change
        (name, seq), = read_fasta_records(self.out)
        self.assertEqual(name, "bc01")                    # header normalised to the barcode
        self.assertEqual(seq, SEQ[37:] + SEQ[:37])        # dnaapler's rotation, adopted
        self.assertFalse(self.work.exists())              # scratch cleaned on success

    def test_no_gene_passes_through_unchanged(self):
        r = canonical_rotate_barcode("bc01", self.draft, self.out, self.work,
                                     runner=runner_no_gene)
        self.assertEqual(r.status, "no_gene")
        (_, seq), = read_fasta_records(self.out)
        self.assertEqual(seq, SEQ)                         # unchanged, not fabricated/dropped

    def test_no_gene_modern_dnaapler_is_not_mislabelled_canonical(self):
        # Real dnaapler >=1.x writes a passthrough _reoriented.fasta + a No_MMseqs2_hits
        # summary on a no-gene plasmid. Must classify no_gene (the demo's actual behaviour),
        # NOT canonical -- otherwise every engineered vector reports a rotation that never
        # happened. Regression guard for the summary-aware _dnaapler_found_gene fix.
        r = canonical_rotate_barcode("bc01", self.draft, self.out, self.work,
                                     runner=runner_no_gene_modern)
        self.assertEqual(r.status, "no_gene")
        (_, seq), = read_fasta_records(self.out)
        self.assertEqual(seq, SEQ)                         # byte-identical passthrough

    def test_gene_hit_with_summary_is_canonical(self):
        # dnaapler matched a real gene (summary names it) -> adopt the rotation.
        r = canonical_rotate_barcode("bc01", self.draft, self.out, self.work,
                                     runner=runner_gene_with_summary(41, "repA"))
        self.assertEqual(r.status, "canonical")
        self.assertEqual(r.length, len(SEQ))
        (_, seq), = read_fasta_records(self.out)
        self.assertEqual(seq, SEQ[41:] + SEQ[:41])         # dnaapler's rotation adopted

    def test_failed_passes_through_unchanged(self):
        r = canonical_rotate_barcode("bc01", self.draft, self.out, self.work,
                                     runner=runner_failed)
        self.assertEqual(r.status, "dnaapler_failed")
        (_, seq), = read_fasta_records(self.out)
        self.assertEqual(seq, SEQ)

    def test_run_dnaapler_timeout_becomes_failed_passthrough(self):
        # A wedged dnaapler must be killed at the cap and surface as a failed run, not
        # hang: _run_dnaapler catches TimeoutExpired -> non-zero CompletedProcess, and
        # the barcode keeps its existing orientation.
        with mock.patch.object(
            reorient.subprocess, "run",
            side_effect=subprocess.TimeoutExpired(cmd="dnaapler", timeout=1, output="partial\n"),
        ):
            proc = reorient._run_dnaapler(self.draft, self.work, "bc01", 1)
        self.assertIsNotNone(proc)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("timed out", proc.stdout)
        # ...and the caller degrades it to the passthrough path.
        r = canonical_rotate_barcode("bc01", self.draft, self.out, self.work,
                                     runner=lambda *a: proc)
        self.assertEqual(r.status, "dnaapler_failed")
        (_, seq), = read_fasta_records(self.out)
        self.assertEqual(seq, SEQ)

    def test_missing_passes_through_unchanged(self):
        r = canonical_rotate_barcode("bc01", self.draft, self.out, self.work,
                                     runner=runner_missing)
        self.assertEqual(r.status, "dnaapler_missing")
        (_, seq), = read_fasta_records(self.out)
        self.assertEqual(seq, SEQ)

    def test_empty_input_is_empty_status_no_output(self):
        _write(self.draft, "bc01", "")
        r = canonical_rotate_barcode("bc01", self.draft, self.out, self.work,
                                     runner=runner_success())
        self.assertEqual(r.status, "empty")
        self.assertFalse(self.out.exists())               # nothing written for an empty draft

    def test_deterministic_output_across_runs(self):
        # The acceptance property: same input -> byte-identical output. True for a
        # deterministic dnaapler AND for the passthrough fallbacks.
        for runner in (runner_success(37), runner_no_gene, runner_missing):
            a, b = self.tmp / "a.fasta", self.tmp / "b.fasta"
            canonical_rotate_barcode("bc01", self.draft, a, self.tmp / "wa", runner=runner)
            canonical_rotate_barcode("bc01", self.draft, b, self.tmp / "wb", runner=runner)
            self.assertEqual(a.read_bytes(), b.read_bytes())


class TestRunCanonical(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.indir = self.tmp / "in"
        self.indir.mkdir()
        _write(self.indir / "bc01.fasta", "bc01", SEQ)
        _write(self.indir / "bc02.fasta", "bc02", SEQ[100:] + SEQ[:100])
        self.outdir = self.tmp / "out"

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_run_writes_summary_and_outputs(self):
        results = run_canonical(self.indir, self.outdir, runner=runner_success(11))
        self.assertEqual({r.barcode for r in results}, {"bc01", "bc02"})
        self.assertTrue(all(r.status == "canonical" for r in results))
        self.assertTrue((self.outdir / "bc01.fasta").exists())
        self.assertTrue((self.outdir / reorient.SUMMARY_FILENAME).exists())
        self.assertFalse((self.outdir / "_dnaapler").exists())   # scratch removed
        # summary has a row per barcode
        rows = (self.outdir / reorient.SUMMARY_FILENAME).read_text().strip().splitlines()
        self.assertEqual(len(rows), 3)                            # header + 2

    def test_empty_input_dir_skips_gracefully(self):
        empty = self.tmp / "empty"
        empty.mkdir()
        results = run_canonical(empty, self.tmp / "out2", runner=runner_success())
        self.assertEqual(results, [])                             # no raise, no crash
        self.assertTrue((self.tmp / "out2" / reorient.SUMMARY_FILENAME).exists())

    def test_reference_run_on_failed_assembly_returns_empty_not_raise(self):
        # Regression: a barcode with no draft (failed assembly) must stay on the clean
        # no-assembly path, not raise FileNotFoundError and abort the whole run.
        empty = self.tmp / "empty_ref"
        empty.mkdir()
        out = self.tmp / "out3"
        results = reorient.run(empty, out)                       # reference-based run(), no drafts
        self.assertEqual(results, [])
        self.assertTrue((out / reorient.SUMMARY_FILENAME).exists())

    def test_pick_reoriented_globs_variant_names(self):
        d = self.tmp / "picks"
        d.mkdir()
        (d / "bc01_reoriented.fasta").write_text(">x\nACGT\n")
        self.assertEqual(reorient._pick_reoriented(d, "bc01").name, "bc01_reoriented.fasta")


class TestReadFastaRecords(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_whitespace_only_header_does_not_crash(self):
        # Regression: '>' followed by only spaces gave line[1:].split()[0] -> IndexError.
        fa = self.tmp / "ws.fasta"
        fa.write_text(">  \nACGTACGT\n")
        (name, seq), = read_fasta_records(fa)
        self.assertEqual(name, "")                    # empty name, not a crash
        self.assertEqual(seq, "ACGTACGT")

    def test_named_header_still_takes_first_token(self):
        fa = self.tmp / "ok.fasta"
        fa.write_text(">bc01 extra description\nACGT\n")
        (name, seq), = read_fasta_records(fa)
        self.assertEqual(name, "bc01")
        self.assertEqual(seq, "ACGT")


if __name__ == "__main__":
    unittest.main(verbosity=2)
