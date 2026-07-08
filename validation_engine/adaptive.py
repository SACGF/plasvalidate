"""Adaptive subsample → assemble → de-concat → reconcile for one barcode.

The standard flow draws a fixed 3 subsamples, assembles each, and reconciles by
majority length cluster. When those 3 disagree three ways — no size wins — the
consensus is a coin-flip. That is exactly how the pegRNA HDV plasmid failed its
expected-size check: 3 subsamples returned 3 different sizes, only one correct,
drawn from just 300 of ~2000 available reads.

This controller keeps drawing. It assembles in rounds of ``config.subsamples`` and,
after **de-concatenating** each new assembly (so a 2x dimer collapses to its
monomer *before* it's compared), checks whether one length cluster now holds a
strict majority of the assembled subsamples. It stops as soon as a majority is
reached, or when ``config.max_subsamples`` have been assembled — then it falls back
to the best-supported cluster (plain reconcile behaviour) and the agreement column
(e.g. ``4/9``) records that no clean majority was found.

Runs inside one barcode's isolated subtree and writes the same stage outputs
(``05_subsample`` … ``08_reconcile``) as the non-adaptive path, so ``publish`` /
``qc`` / ``benchmark`` are unchanged. Because the initial batch already stops at
the usual 2-of-3 agreement, barcodes that pass today do no extra work.
"""

from __future__ import annotations

import logging
import shutil
from pathlib import Path

from .config import PipelineConfig
from .fastq import find_barcode_files
from .steps import assemble as assemble_step
from .steps import deconcat as deconcat_step
from .steps import reconcile as reconcile_step
from .steps import subsample as subsample_step
from .steps.predict import read_predicted_sizes
from .steps.reconcile import ReconcileResult, SubAssembly

log = logging.getLogger(__name__)

_FASTQ_SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq")


def _subname(path: Path) -> str:
    """'barcode36.sub4.fastq.gz' -> 'barcode36.sub4'."""
    name = path.name
    for suf in _FASTQ_SUFFIXES:
        if name.endswith(suf):
            return name[: -len(suf)]
    return path.stem


def run_adaptive(
    barcode: str,
    subtree: Path,
    config: PipelineConfig,
    *,
    trim_dir: Path,
    predict_dir: Path,
    subsample_dir: Path,
    assemble_dir: Path,
    deconcat_dir: Path,
    reconcile_dir: Path,
) -> ReconcileResult | None:
    """Adaptively subsample/assemble/reconcile one barcode; write stage outputs."""
    for d in (subsample_dir, assemble_dir, deconcat_dir, reconcile_dir):
        d.mkdir(parents=True, exist_ok=True)

    files = find_barcode_files(trim_dir)
    if not files:
        return None
    in_path = files[0][1]

    sizes_file = predict_dir / "predicted_sizes.tsv"
    predicted = read_predicted_sizes(sizes_file).get(barcode) if sizes_file.exists() else None

    min_coverage = config.min_coverage_frac * config.target_coverage
    max_n = max(config.subsamples, config.max_subsamples)

    round_results: list = []          # SubsampleResult per round (for the aggregate row)
    asm_results: list = []            # AssembleResult per subsample
    dec_results: list = []            # DeconcatResult per subsample
    subassemblies: list[SubAssembly] = []

    drawn = 0
    majority = False
    while drawn < max_n:
        want = min(config.subsamples, max_n - drawn)
        sres = subsample_step.subsample_barcode(
            barcode, in_path, subsample_dir, predicted,
            min_plasmid_size=config.min_plasmid_size,
            target_coverage=config.target_coverage,
            min_coverage=min_coverage,
            subsamples=want, seed=config.seed, index_offset=drawn,
            window_low=config.read_window_low, window_high=config.read_window_high,
            compress=config.compress, progress=None,
        )
        round_results.append(sres)
        # Gated (too small / low coverage) or nothing drawn: nothing to assemble.
        if sres.status != "ok" or not sres.outputs:
            break

        for out_path in sres.outputs:
            subname = _subname(out_path)
            ares = assemble_step.assemble_barcode(
                subname, out_path, assemble_dir,
                threads=config.threads, predicted=predicted,
                deconcat_reads=config.deconcat_reads,
                deconcat_copy_tol=config.deconcat_read_copy_tol,
                progress=None,
            )
            asm_results.append(ares)
            fasta = ares.output or (assemble_dir / subname / "assembly.fasta")
            dres = deconcat_step.deconcat_subassembly(
                subname, fasta, predicted, ares.circular, deconcat_dir,
                size_tol=config.deconcat_tolerance, progress=None,
            )
            dec_results.append(dres)
            subassemblies.append(SubAssembly(subname, dres.length_after, dres.circular))

        drawn += len(sres.outputs)

        if reconcile_step.has_majority(subassemblies, config.reconcile_tolerance):
            majority = True
            break

    if drawn > config.subsamples:
        log.info(
            "%s: adaptive subsampling used %d subsamples (%s majority)",
            barcode, drawn, "reached" if majority else "no",
        )

    _write_stage_summaries(
        barcode, predicted, round_results, asm_results, dec_results,
        subsample_dir, assemble_dir, deconcat_dir,
    )
    return _reconcile(barcode, subassemblies, config, deconcat_dir, reconcile_dir)


def _write_stage_summaries(
    barcode, predicted, round_results, asm_results, dec_results,
    subsample_dir, assemble_dir, deconcat_dir,
):
    """Write the 05/06/07 summary TSVs, aggregating the adaptive rounds."""
    # Subsample: one aggregate row spanning all rounds.
    if round_results:
        first = round_results[0]
        agg = subsample_step.SubsampleResult(
            barcode=barcode,
            predicted_size=predicted,
            reads_in=first.reads_in,
            available_coverage=first.available_coverage,
            status=("ok" if any(r.status == "ok" for r in round_results) else first.status),
            outputs=[o for r in round_results for o in r.outputs],
            reads_per_subsample=[n for r in round_results for n in r.reads_per_subsample],
            achieved_coverage=first.achieved_coverage,
            reads_windowed=first.reads_windowed,
            windowed=first.windowed,
        )
        subsample_step.write_summary(subsample_dir / subsample_step.SUMMARY_FILENAME, [agg])

    assemble_step.write_summary(assemble_dir / assemble_step.SUMMARY_FILENAME, asm_results)
    deconcat_step.write_summaries(deconcat_dir, dec_results)


def _reconcile(barcode, subassemblies, config, deconcat_dir, reconcile_dir) -> ReconcileResult:
    """Choose the consensus over all assembled subsamples and copy it out."""
    lengths = [s.length for s in subassemblies]
    chosen = reconcile_step.choose_consensus(subassemblies, config.reconcile_tolerance)
    if chosen is None:
        rec = ReconcileResult(barcode, lengths, None, False, "0/0", "failed")
    else:
        consensus_len, rep, agreement = chosen
        out_path = reconcile_dir / f"{barcode}.fasta"
        src = deconcat_dir / rep.subname / "assembly.fasta"
        if src.exists():
            shutil.copyfile(src, out_path)
        else:
            out_path = None
        rec = ReconcileResult(
            barcode, lengths, consensus_len, rep.circular, agreement, "ok", out_path
        )
    reconcile_step.write_summary(reconcile_dir / reconcile_step.SUMMARY_FILENAME, [rec])
    return rec
