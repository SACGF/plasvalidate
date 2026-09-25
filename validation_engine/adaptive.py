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

from . import timing
from .config import PipelineConfig
from .fastq import find_barcode_files
from .steps import assemble as assemble_step
from .steps import deconcat as deconcat_step
from .steps import read_consensus as read_consensus_step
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
    approx_size: int | None = None,
) -> ReconcileResult | None:
    """Adaptively subsample/assemble/reconcile one barcode; write stage outputs.

    ``approx_size`` (the operator's declared design size) and the read-length
    ``predicted`` size are the two **size anchors**: assembly keeps drawing while the
    current majority is off-size, and reconcile prefers the cluster that matches them.
    """
    if config.ensemble:
        log.warning(
            "%s: --ensemble is not yet implemented; running the standard adaptive path "
            "with the on-failure fallback assembler (%s) only",
            barcode, config.fallback_assembler,
        )

    for d in (subsample_dir, assemble_dir, deconcat_dir, reconcile_dir):
        d.mkdir(parents=True, exist_ok=True)

    files = find_barcode_files(trim_dir)
    if not files:
        return None
    in_path = files[0][1]

    sizes_file = predict_dir / "predicted_sizes.tsv"
    predicted = read_predicted_sizes(sizes_file).get(barcode) if sizes_file.exists() else None
    expected = approx_size

    min_coverage = config.min_coverage_frac * config.target_coverage
    # max_subsamples is a hard cap on assemblies. It used to be max(subsamples, max), so
    # --max-subsamples 3 with the default batch of 4 silently drew and assembled 4.
    pool_size = max(1, config.max_subsamples) if config.max_subsamples > 0 else max(1, config.subsamples)

    # Feature 11 (opt-in): a cheap miniasm sketch estimates the plasmid length, then the
    # pool draw below is re-depthed to `sketch_redepth_coverage` x THAT length. This only
    # changes the coverage BUDGET of the draw; the read-length `predicted` size still
    # anchors reconcile/deconcat (passed unchanged into the Flye loop). Off by default, so
    # `draw_size == predicted` and `draw_cov == target_coverage` -> byte-identical behaviour.
    draw_size = predicted
    draw_cov = config.target_coverage
    if config.two_pass_sketch and predicted:
        sketch_len = _sketch_length(
            barcode, in_path, config, predicted, min_coverage,
            subsample_dir, assemble_dir, index_offset=pool_size * 3)
        if sketch_len:
            # Re-depth the pool draw to sketch_redepth_coverage x the SKETCH length, but do
            # it by scaling the coverage BUDGET, not by passing the (possibly multimer)
            # sketch length as draw_size. draw_size also anchors the low-coverage skip gate
            # (available = total_bases / draw_size) and the reconcile prior; feeding a dimer
            # length there halves apparent coverage and wrongly skips well-covered barcodes.
            # With draw_size=predicted, target_bases (= draw_cov * predicted) still equals
            # the intended sketch_redepth_coverage * sketch_len budget.
            draw_cov = config.sketch_redepth_coverage * sketch_len / predicted
            log.info("%s: two-pass sketch length %d bp — re-depthing pool draw to %.0fx of monomer",
                     barcode, sketch_len, draw_cov)

    # 1. Draw the FULL candidate pool up front in one call (cheap — it's just read
    #    selection). Writing the subsample summary once, here, keeps this stage's
    #    timing honest: it no longer absorbs the slow Flye assembly that used to be
    #    interleaved between draws (which made "Subsample" wrongly show ~2m).
    with timing.span("subsample.draw"):
        pool = subsample_step.subsample_barcode(
            barcode, in_path, subsample_dir, draw_size,
            min_plasmid_size=config.min_plasmid_size,
            target_coverage=draw_cov,
            min_coverage=min_coverage,
            subsamples=pool_size, seed=config.seed, index_offset=0,
            window_low=config.read_window_low, window_high=config.read_window_high,
            length_bias=config.length_bias, auto_length_bias=config.auto_length_bias,
            max_read_multiple=config.max_read_multiple,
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

        # 3. Assemble lazily, best batch first, stopping once a length majority emerges
        #    THAT ALSO MATCHES A SIZE ANCHOR — assembly is the expensive part, so we do
        #    the minimum needed, but we keep drawing while the current majority is
        #    off-size (a cluster of shorter dimer-halved assemblies) so the correct,
        #    design-sized cluster still in the pool gets a chance to be assembled.
        batch = max(1, min(config.subsamples, pool_size))
        assembled = 0
        stopped = False
        for out_path in ranked:
            subname = _subname(out_path)
            with timing.span(f"{config.assembler}:" + subname):
                ares = assemble_step.assemble_barcode(
                    subname, out_path, assemble_dir,
                    threads=config.threads, predicted=predicted,
                    deconcat_reads=config.deconcat_reads,
                    deconcat_copy_tol=config.deconcat_read_copy_tol,
                    timeout=config.flye_timeout,
                    flye_max_gb=config.flye_max_gb,
                    progress=None,
                    assembler=config.assembler,
                )
            asm_results.append(ares)
            fasta = ares.output or (assemble_dir / subname / "assembly.fasta")
            with timing.span("deconcat:" + subname):
                dres = deconcat_step.deconcat_subassembly(
                    subname, fasta, predicted, ares.circular, deconcat_dir,
                    size_tol=config.deconcat_tolerance, progress=None,
                    contig=ares.primary.name if ares.primary else None,
                )
            dec_results.append(dres)
            subassemblies.append(SubAssembly(
                subname, dres.length_after, dres.circular, getattr(dres, "copies", 1),
                assembler=config.assembler))
            assembled += 1
            # Stop the moment a size-majority/anchor is reached, checking after EACH
            # assembly rather than only at batch boundaries — otherwise a barcode that
            # concords part-way through a round still pays for the rest of that round of
            # Flye. The first ``batch`` are always assembled before the first check, so the
            # common batch-of-N agreement is unchanged.
            if assembled >= batch and (
                    _size_concordant_majority(subassemblies, config, predicted, expected)
                    or _anchor_confirmed(subassemblies, config, predicted, expected)):
                stopped = True
                break

        if assembled > batch:
            log.info(
                "%s: adaptive assembly used %d of %d pooled subsamples (%s size-majority)",
                barcode, assembled, len(ranked), "reached" if stopped else "no",
            )

    def _flush_and_reconcile(prefer: str | None = None) -> ReconcileResult:
        # Assembly-stage summaries written here (again after any retry) so their mtime
        # marks when assembly actually finished — giving Assemble its true duration.
        assemble_step.write_summary(assemble_dir / assemble_step.SUMMARY_FILENAME, asm_results)
        deconcat_step.write_summaries(deconcat_dir, dec_results)
        return _reconcile(barcode, subassemblies, config, deconcat_dir, reconcile_dir,
                          predicted=predicted, expected=expected, prefer=prefer)

    rec = _flush_and_reconcile()

    # 5. Hard-case retry: the consensus genuinely matched NO size anchor (size_conflict)
    #    — make ONE extra high-coverage attempt (Flye sometimes needs more reads to
    #    resolve a difficult plasmid), then reconcile once more with it included.
    if (rec.status == "size_conflict" and config.hard_retry and (predicted or expected)
            and pool.status == "ok" and pool.outputs):
        extra = _hard_retry_assembly(
            barcode, in_path, config, predicted, min_coverage,
            subsample_dir, assemble_dir, deconcat_dir, index_offset=pool_size)
        if extra is not None:
            ares, dres, sub = extra
            asm_results.append(ares)
            dec_results.append(dres)
            subassemblies.append(sub)
            log.info("%s: hard-retry produced a %s bp assembly", barcode, sub.length)
            rec = _flush_and_reconcile()

    # 6. Fallback assembler: Flye (even after the hard-retry) still couldn't produce an
    #    on-size assembly (size_conflict) or produced nothing usable (failed) — try a
    #    DIFFERENT assembler that circularises where Flye collapses (miniasm+minipolish),
    #    feed its contig through the same de-concat -> reconcile path so the size anchor
    #    can pick it. Fires only on failure, so the common Flye path is untouched and
    #    fast; a missing fallback tool is a non-fatal no-op (rec stays as-is).
    if (config.fallback_assembler and config.fallback_assembler != "none"
            and rec.status in ("size_conflict", "failed")
            and pool.status == "ok" and pool.outputs):
        extra = _fallback_assembly(
            barcode, in_path, config, predicted, min_coverage,
            subsample_dir, assemble_dir, deconcat_dir, index_offset=pool_size * 2)
        if extra is not None:
            ares, dres, sub = extra
            asm_results.append(ares)
            dec_results.append(dres)
            subassemblies.append(sub)
            log.info("%s: fallback assembler (%s) produced a %s bp assembly",
                     barcode, config.fallback_assembler, sub.length)
            rec = _flush_and_reconcile()

    # 7. Read-guided consensus (Feature 13): the assemblers STILL can't produce an on-size
    #    contig (size_conflict), but the reads may themselves be full-length (Flye collapsed
    #    a repeat/dimer). Build an abPOA consensus of the oriented full-length reads and feed
    #    it through the same reconcile → anchor check: it recovers the molecule or stays
    #    honestly size_conflict. Last resort, so the common path is untouched; needs a size
    #    anchor to know what "full-length" is.
    #    It also runs when most replicates collapsed a long repeat (their length is 1/2, 1/3
    #    or 1/4 of a size anchor) and the on-size ones are a minority: an on-size replicate is
    #    then most likely the collapsed copy doubled (miniasm on barcode75), with identical
    #    junctions no later stage can separate, so an on-size read consensus is preferred to
    #    it. When most replicates are on size the assembler resolved the repeat, and stands.
    #    The full-length window is anchored on the reads' own peak first: an operator's size
    #    that is a little off must not move it off the molecules.
    collapsed = (reconcile_step.has_repeat_collapse(
        subassemblies, config.reconcile_tolerance, predicted=predicted, expected=expected)
        and reconcile_step.on_size_minority(
            subassemblies, predicted=predicted, expected=expected,
            anchor_tol=config.size_anchor_tol))
    # Only for a barcode the draw accepted: one it refused (too little coverage, or below the
    # minimum plasmid size) is skipped on purpose, and a few crosstalk reads in an unused
    # barcode must not come back as a plausible plasmid.
    if (config.read_consensus_enabled
            and (rec.status in ("size_conflict", "failed") or collapsed)
            and (predicted or expected)
            and pool.status == "ok"):
        sub = _read_consensus_fallback(barcode, in_path, config,
                                       predicted or expected, deconcat_dir)
        if sub is not None:
            subassemblies.append(sub)
            log.info("%s: read-guided consensus produced a %s bp draft (%s)%s",
                     barcode, sub.length, "circular" if sub.circular else "linear",
                     "; replicates show a repeat collapse" if collapsed else "")
            rec = _flush_and_reconcile(prefer=sub.subname if collapsed else None)
    if collapsed:
        # Record whether the collapse was rescued, so QC can warn when it was not (the read
        # consensus switched off, failed, or came back off size).
        rec.repeat_collapse = "rescued" if rec.assembler == "read-poa" else "unrescued"
        reconcile_step.write_summary(reconcile_dir / reconcile_step.SUMMARY_FILENAME, [rec])
    return rec


def _read_consensus_fallback(barcode, in_path, config, anchor, deconcat_dir):
    """Build a full-length draft from the reads (abPOA) and stage it as a subassembly so the
    reconcile/anchor check can adopt it. Returns a :class:`SubAssembly` or None."""
    params = read_consensus_step.ReadConsensusParams(
        min_reads=config.read_consensus_min_reads,
        min_fraction=config.read_consensus_min_fraction,
    )
    with timing.span("read_consensus:" + barcode):
        result = read_consensus_step.build_read_consensus(barcode, in_path, anchor, params)
    if result.status != "ok" or not result.sequence:
        log.info("%s: read-guided consensus not applicable (%s; %d full-length reads)",
                 barcode, result.status, result.n_full_length)
        return None
    subname = f"{barcode}.readpoa"
    sub_dir = deconcat_dir / subname
    sub_dir.mkdir(parents=True, exist_ok=True)
    seq = result.sequence
    with open(sub_dir / "assembly.fasta", "w", encoding="utf-8") as fh:
        fh.write(f">{subname}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i:i + 80] + "\n")
    return SubAssembly(subname, result.length, result.circular, 1, assembler="read-poa")


def _anchor_confirmed(subassemblies, config, predicted, expected) -> bool:
    """Enough independent subsamples landed right on the expected/predicted size to be
    conclusive, even before a >50% majority — so a handful of scattered short
    mis-assemblies can't force draining the whole pool once several subsamples already
    nailed the design size. Counts subsamples within the tight ``reconcile_tolerance``
    of an anchor; ``config.anchor_confirm`` of them stops the loop.
    """
    anchors = [a for a in (expected, predicted) if a]
    if not anchors or config.anchor_confirm <= 0:
        return False
    tol = config.reconcile_tolerance
    hits = sum(1 for s in subassemblies
               if s.length and any(abs(s.length - a) / a <= tol for a in anchors))
    return hits >= config.anchor_confirm


def _size_concordant_majority(subassemblies, config, predicted, expected) -> bool:
    """True when one length cluster holds a majority AND matches a size anchor.

    The adaptive stop condition: an off-size majority (e.g. shorter dimer-halved
    assemblies) does NOT stop drawing, so the correct design-sized cluster still in the
    pool gets assembled. Without anchors this is just the plain majority.
    """
    if not reconcile_step.has_majority(subassemblies, config.reconcile_tolerance):
        return False
    if not (predicted or expected):
        return True
    chosen = reconcile_step.choose_consensus(
        subassemblies, config.reconcile_tolerance,
        predicted=predicted, expected=expected, anchor_tol=config.size_anchor_tol)
    return bool(chosen and chosen[3])          # size_ok


def _hard_retry_assembly(barcode, in_path, config, predicted, min_coverage,
                         subsample_dir, assemble_dir, deconcat_dir, *, index_offset):
    """One extra high-coverage subsample → assemble → deconcat. Returns
    ``(AssembleResult, DeconcatResult, SubAssembly)`` or None if nothing assembled."""
    hi_cov = config.target_coverage * config.hard_retry_coverage
    sres = subsample_step.subsample_barcode(
        barcode, in_path, subsample_dir, predicted,
        min_plasmid_size=config.min_plasmid_size,
        target_coverage=hi_cov, min_coverage=min_coverage,
        subsamples=1, seed=config.seed + 997, index_offset=index_offset,
        window_low=config.read_window_low, window_high=config.read_window_high,
        # Strong length bias here: a size_conflict is very likely a large-repeat collapse,
        # so front-load the longest (repeat-spanning) reads to give Flye its best chance.
        length_bias=max(config.length_bias, config.hard_retry_length_bias),
        max_read_multiple=config.max_read_multiple,
        compress=config.compress, progress=None,
    )
    if sres.status != "ok" or not sres.outputs:
        return None
    out_path = sres.outputs[0]
    subname = _subname(out_path)
    with timing.span(f"{config.assembler}:retry:" + subname):
        ares = assemble_step.assemble_barcode(
            subname, out_path, assemble_dir,
            threads=config.threads, predicted=predicted,
            deconcat_reads=config.deconcat_reads,
            deconcat_copy_tol=config.deconcat_read_copy_tol,
            timeout=config.flye_timeout, flye_max_gb=config.flye_max_gb, progress=None,
            assembler=config.assembler,
        )
    fasta = ares.output or (assemble_dir / subname / "assembly.fasta")
    with timing.span("deconcat:retry:" + subname):
        dres = deconcat_step.deconcat_subassembly(
            subname, fasta, predicted, ares.circular, deconcat_dir,
            size_tol=config.deconcat_tolerance, progress=None,
            contig=ares.primary.name if ares.primary else None,
        )
    return ares, dres, SubAssembly(subname, dres.length_after, dres.circular,
                                   getattr(dres, "copies", 1), assembler=config.assembler)


def _fallback_assembly(barcode, in_path, config, predicted, min_coverage,
                       subsample_dir, assemble_dir, deconcat_dir, *, index_offset):
    """One high-coverage subsample assembled with the FALLBACK assembler (miniasm+
    minipolish), then de-concatenated. Mirrors :func:`_hard_retry_assembly` but swaps
    the assembler. Returns ``(AssembleResult, DeconcatResult, SubAssembly)`` or None if
    nothing assembled (including the fallback tool being unavailable)."""
    hi_cov = config.target_coverage * config.hard_retry_coverage
    sres = subsample_step.subsample_barcode(
        barcode, in_path, subsample_dir, predicted,
        min_plasmid_size=config.min_plasmid_size,
        target_coverage=hi_cov, min_coverage=min_coverage,
        subsamples=1, seed=config.seed + 5003, index_offset=index_offset,
        window_low=config.read_window_low, window_high=config.read_window_high,
        # An overlap-layout fallback gets the hard-retry's strong length bias (a size_conflict
        # is very likely a repeat collapse, so front-load the repeat-spanning long reads). Flye
        # does not: it picks its minimum overlap from the read N50, so long-read-weighted
        # draws raised the overlap it demanded, sometimes past the plasmid itself (bench_v3:
        # 40 of the 43 Flye runs asking for an overlap at least the plasmid size produced
        # nothing). Flye as the fallback gets an ordinary draw.
        length_bias=(config.length_bias if config.fallback_assembler == "flye"
                     else max(config.length_bias, config.hard_retry_length_bias)),
        max_read_multiple=config.max_read_multiple,
        compress=config.compress, progress=None,
    )
    if sres.status != "ok" or not sres.outputs:
        return None
    out_path = sres.outputs[0]
    subname = _subname(out_path)
    with timing.span("fallback:" + subname):
        ares = assemble_step.assemble_barcode_fallback(
            subname, out_path, assemble_dir, config.fallback_assembler,
            threads=config.threads, predicted=predicted,
            deconcat_reads=config.deconcat_reads,
            deconcat_copy_tol=config.deconcat_read_copy_tol,
            timeout=config.flye_timeout, flye_max_gb=config.flye_max_gb,
        )
    if ares is None or ares.output is None:
        return None
    with timing.span("deconcat:fallback:" + subname):
        dres = deconcat_step.deconcat_subassembly(
            subname, ares.output, predicted, ares.circular, deconcat_dir,
            size_tol=config.deconcat_tolerance, progress=None,
            contig=ares.primary.name if ares.primary else None,
        )
    return ares, dres, SubAssembly(subname, dres.length_after, dres.circular,
                                   getattr(dres, "copies", 1),
                                   assembler=config.fallback_assembler)


def _sketch_length(barcode, in_path, config, predicted, min_coverage,
                   subsample_dir, assemble_dir, *, index_offset):
    """Feature 11: cheap miniasm sketch -> estimated plasmid length (bp), or None.

    Draws ONE low-coverage subsample and assembles it with the lean miniasm+minipolish
    fallback, returning the primary contig length. Any missing tool / failure -> None, so
    the caller safely falls back to the read-length ``predicted`` size. This is a length
    estimate for the COVERAGE BUDGET only — it never becomes the reconcile/anchor prior
    (a miniasm contig can be a dimer; the tall read-length peak is the true monomer)."""
    sres = subsample_step.subsample_barcode(
        barcode, in_path, subsample_dir, predicted,
        min_plasmid_size=config.min_plasmid_size,
        target_coverage=config.sketch_coverage, min_coverage=min_coverage,
        subsamples=1, seed=config.seed + 7919, index_offset=index_offset,
        window_low=config.read_window_low, window_high=config.read_window_high,
        length_bias=config.length_bias,
        max_read_multiple=config.max_read_multiple,
        compress=config.compress, progress=None,
    )
    if sres.status != "ok" or not sres.outputs:
        return None
    out_path = sres.outputs[0]
    subname = _subname(out_path)
    with timing.span("sketch:" + subname):
        ares = assemble_step.assemble_barcode_fallback(
            subname, out_path, assemble_dir, "miniasm",
            threads=config.threads, predicted=predicted,
            deconcat_reads=config.deconcat_reads,
            deconcat_copy_tol=config.deconcat_read_copy_tol,
            # the same per-assembly limits as every other assembly in the run
            timeout=config.flye_timeout, flye_max_gb=config.flye_max_gb,
        )
    if ares is None or ares.length is None:
        return None
    return ares.length


def _reconcile(barcode, subassemblies, config, deconcat_dir, reconcile_dir,
               *, predicted=None, expected=None, prefer=None) -> ReconcileResult:
    """Choose the consensus over all assembled subsamples and copy it out."""
    lengths = [s.length for s in subassemblies]
    names = [s.subname for s in subassemblies]
    chosen = reconcile_step.choose_consensus(
        subassemblies, config.reconcile_tolerance,
        predicted=predicted, expected=expected, anchor_tol=config.size_anchor_tol,
        prefer=prefer)
    if chosen is None:
        rec = ReconcileResult(barcode, lengths, None, False, "0/0", "failed",
                              subsample_names=names)
    else:
        consensus_len, rep, agreement, size_ok = chosen
        # Orientation consensus (inverted-repeat fix): if the winning cluster's members split
        # on orientation and choose_consensus picked the minority one, swap to the majority.
        # Not for a preferred member: the assemblies it outranks are what it replaces.
        if rep.subname != prefer:
            rep = reconcile_step.reorient_representative(
                rep, subassemblies, deconcat_dir, config.reconcile_tolerance)
        consensus_len = rep.length          # rep may have changed
        out_path = reconcile_dir / f"{barcode}.fasta"
        src = deconcat_dir / rep.subname / "assembly.fasta"
        circular = rep.circular
        if src.exists():
            shutil.copyfile(src, out_path)
            circular, trimmed = reconcile_step.recover_circularity(out_path, rep.circular)
            consensus_len -= trimmed
            # Always re-score the size verdict on the length we ACTUALLY emit. choose_consensus
            # scored it on its own pick's pre-trim length, which is stale after the orientation
            # swap above (a different member, possibly a different length) or a seam trim (e.g.
            # 3150 bp trimming to a 3000 bp anchor) - otherwise a correct molecule can ship
            # flagged size_conflict, or an off-size one as ok.
            size_ok = reconcile_step.size_matches_anchor(
                consensus_len, expected, predicted, config.size_anchor_tol)
        else:
            out_path = None
        rec = ReconcileResult(
            barcode, lengths, consensus_len, circular, agreement,
            "ok" if size_ok else "size_conflict", out_path, subsample_names=names,
            assembler=rep.assembler,
        )
    reconcile_step.write_summary(reconcile_dir / reconcile_step.SUMMARY_FILENAME, [rec])
    return rec
