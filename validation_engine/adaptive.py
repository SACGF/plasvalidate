"""Adaptive subsample → assemble → de-concat → reconcile for one barcode.

The standard flow draws a fixed 3 subsamples, assembles each, and reconciles by
majority length cluster. When those 3 disagree three ways — no size wins — the
consensus is a coin-flip. That is exactly how the pegRNA HDV plasmid failed its
expected-size check: 3 subsamples returned 3 different sizes, only one correct,
drawn from just 300 of ~2000 available reads.

This controller draws the whole candidate pool up front (up to
``config.max_subsamples``) — cheap, since drawing is just read selection — then
assembles **lazily, best batch first**: it ranks the pool by read count and assembles
``config.subsamples`` at a time, de-concatenating each (so a 2x dimer collapses to its
monomer *before* it's compared) and checking whether one length cluster now holds a
strict majority. It stops as soon as a majority is reached, only reaching into the
rest of the pool when the first batch disagrees; if the whole pool is exhausted
without a majority it falls back to the best-supported cluster (plain reconcile
behaviour) and the agreement column (e.g. ``4/9``) records that no clean majority
was found. Assembly — the expensive part — is thus kept to the minimum needed, while
the subsample stage's timing reflects only the (fast) drawing.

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
    pool_size = max(config.subsamples, config.max_subsamples)

    # 1. Draw the FULL candidate pool up front in one call (cheap — it's just read
    #    selection). Writing the subsample summary once, here, keeps this stage's
    #    timing honest: it no longer absorbs the slow Flye assembly that used to be
    #    interleaved between draws (which made "Subsample" wrongly show ~2m).
    pool = subsample_step.subsample_barcode(
        barcode, in_path, subsample_dir, predicted,
        min_plasmid_size=config.min_plasmid_size,
        target_coverage=config.target_coverage,
        min_coverage=min_coverage,
        subsamples=pool_size, seed=config.seed, index_offset=0,
        window_low=config.read_window_low, window_high=config.read_window_high,
        compress=config.compress, progress=None,
    )
    subsample_step.write_summary(subsample_dir / subsample_step.SUMMARY_FILENAME, [pool])

    asm_results: list = []            # AssembleResult per assembled subsample
    dec_results: list = []            # DeconcatResult per assembled subsample
    subassemblies: list[SubAssembly] = []

    if pool.status == "ok" and pool.outputs:
        # 2. Rank the pool best-first (most reads -> most reliable assembly) so the
        #    first batch we assemble is the strongest ``config.subsamples``.
        reads = (pool.reads_per_subsample
                 if len(pool.reads_per_subsample) == len(pool.outputs)
                 else [0] * len(pool.outputs))
        ranked = [p for _, p in sorted(zip(reads, pool.outputs),
                                       key=lambda x: x[0], reverse=True)]

        # 3. Assemble lazily, best batch first, stopping as soon as a length majority
        #    emerges — assembly is the expensive part, so we do the minimum needed and
        #    only reach into the rest of the pool when the first 4 don't agree.
        batch = max(1, config.subsamples)
        assembled = 0
        majority = False
        for start in range(0, len(ranked), batch):
            for out_path in ranked[start:start + batch]:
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
            assembled += len(ranked[start:start + batch])
            if reconcile_step.has_majority(subassemblies, config.reconcile_tolerance):
                majority = True
                break

        if assembled > config.subsamples:
            log.info(
                "%s: adaptive assembly used %d of %d pooled subsamples (%s majority)",
                barcode, assembled, len(ranked), "reached" if majority else "no",
            )

    # 4. Assembly-stage summaries written once, at the end, so their mtime marks when
    #    assembly actually finished — giving the Assemble stage its true duration.
    assemble_step.write_summary(assemble_dir / assemble_step.SUMMARY_FILENAME, asm_results)
    deconcat_step.write_summaries(deconcat_dir, dec_results)
    return _reconcile(barcode, subassemblies, config, deconcat_dir, reconcile_dir)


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
