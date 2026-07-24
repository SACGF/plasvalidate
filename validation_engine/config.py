"""Pipeline configuration — a plain, serialisable bundle of every stage tunable.

``PipelineConfig`` is the single object threaded through :func:`validation_engine.pipeline.run_barcode`.
It deliberately holds *only* stage parameters (not orchestration concerns like the
run folder, output dir, process count, or start stage) so that one barcode's run is
fully described by ``(barcode, input, workdir, config)`` — the exact shape a Celery
task will take. Being a plain dataclass of primitives, it pickles cleanly across a
process pool today and a Celery broker tomorrow.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any


@dataclass
class PipelineConfig:
    """Every knob a single-barcode pipeline run needs, and nothing else."""

    # -- output encoding --------------------------------------------------
    compress: bool = True

    # -- trim (length/quality filtering) ----------------------------------
    min_length: int = 0
    max_length: int = 0
    min_quality: float = 9.0
    hist_bin: int = 100

    # -- host filter ------------------------------------------------------
    host_min_coverage: float = 0.5

    # -- predict ----------------------------------------------------------
    min_size: int = 500

    # -- subsample --------------------------------------------------------
    min_plasmid_size: int = 1000
    target_coverage: float = 60.0
    min_coverage_frac: float = 0.8
    subsamples: int = 4            # initial batch, and the increment per adaptive round
    max_subsamples: int = 12       # adaptive cap: stop drawing once this many are assembled
    seed: int = 0
    read_window_low: float = 0.0
    read_window_high: float = 0.0
    # Length-biased draw: weight = length**length_bias. 0 = uniform (default, unchanged).
    # A soft preference for longer reads that helps span large internal repeats; the
    # main draw stays uniform by default (no regression to well-behaved plasmids), and
    # the hard-retry deploys a strong bias where a size_conflict (likely repeat collapse)
    # has already been detected.
    length_bias: float = 0.0
    hard_retry_length_bias: float = 2.0
    # Proactive length-bias: when the main pool draw sees abundant near-full-length
    # reads that are nonetheless a MINORITY of the pool (uniform sampling would dilute
    # them among short fragments), auto front-load them at this bias so Flye gets the
    # repeat-spanning reads it needs on pass 1 — instead of collapsing a tandem array and
    # only recovering it on the hard-retry. Gated by detection (see subsample.py), so it
    # leaves well-behaved plasmids uniform. 0 disables.
    auto_length_bias: float = 2.0

    # -- two-pass sketch -> re-depth (Feature 11) -------------------------
    # Opt-in. A cheap miniasm sketch estimates the plasmid length first, then the pool
    # draw is re-depthed to sketch_redepth_coverage x THAT length before Flye
    # (the Plasmidsaurus pattern; self-calibrates coverage and helps repeats). OFF by
    # default: the extra miniasm pass costs ~a minute on the modest 4 vCPU / 8 GB target,
    # so it stays opt-in. The read-length `predicted` size remains the reconcile/anchor
    # prior; the sketch sets ONLY the coverage BUDGET, never the emitted length.
    two_pass_sketch: bool = False
    sketch_coverage: float = 40.0            # coverage of the cheap miniasm sketch draw
    sketch_redepth_coverage: float = 100.0   # re-depth the real pool draw to this x sketch_len

    # -- assemble (Flye) --------------------------------------------------
    # threads is the ONLY per-stage parallelism: handed to the external
    # multi-threaded tools (Flye, Medaka). Everything else stays single-threaded
    # Python, so one barcode = one CPU-bound thread + optional tool threads.
    threads: int = 1
    deconcat_reads: bool = True
    deconcat_read_copy_tol: float = 0.15
    # Per-Flye-assembly wall-clock cap (seconds). A pathological read set can wedge Flye
    # (flye-modules) for hours; with no cap it blocks the whole batch (the barcode45 hang).
    # A healthy plasmid assembles in well under a minute, so this only ever kills a runaway;
    # on timeout the adaptive loop treats it as no-assembly and moves to the next
    # subsample / fallback. 0 disables the cap.
    flye_timeout: int = 600

    # -- deconcat (assembly-level) ----------------------------------------
    deconcat_tolerance: float = 0.2

    # -- reconcile --------------------------------------------------------
    # How close two subsample assembly lengths must be to count as "the same
    # size" (a strict >50% cluster of these = consensus). Tight on purpose: same
    # plasmid subsamples differ by a handful of bp; 2% rejects real outliers.
    reconcile_tolerance: float = 0.02
    # Size anchoring: a subsample-length cluster within this fraction of a size anchor
    # (operator ``approx_size`` — weighted highest — and/or the read-length prediction)
    # is "size-concordant". Reconcile prefers a concordant cluster over a mere count-
    # majority, so a small cluster matching the expected size beats a larger cluster of
    # shorter, noisier (e.g. dimer-halved) assemblies. If the best cluster is beyond
    # this from every anchor, the consensus is flagged ``size_conflict``.
    size_anchor_tol: float = 0.03
    # Early-stop the adaptive assembly loop once this many subsamples land right on the
    # expected/predicted size (within reconcile_tolerance) — conclusive even before a
    # >50% majority, so scattered short mis-assemblies can't force draining the whole
    # pool when several subsamples already nailed the design size.
    anchor_confirm: int = 3
    # On a size_conflict after the subsample pool is exhausted, make ONE extra
    # high-coverage assembly attempt (Flye sometimes needs more reads to resolve a hard
    # plasmid) before giving up. hard_retry_coverage is a multiple of target_coverage.
    hard_retry: bool = True
    hard_retry_coverage: float = 3.0

    # -- fallback / ensemble assembly (Feature 01) ------------------------
    # When Flye (even after the hard-retry) yields no on-size assembly (size_conflict)
    # or nothing usable, retry that barcode with a DIFFERENT assembler that circularises
    # where Flye collapses. "miniasm" = miniasm+minipolish; "none" disables. Fires only
    # on failure, so the common Flye path is unchanged.
    fallback_assembler: str = "miniasm"
    # Opt-in multi-assembler consensus: run the fallback on EVERY barcode and reconcile
    # across assemblers as well as subsamples (Autocycler-style). WIRED but NOT YET
    # IMPLEMENTED — off by default; the on-failure fallback above still applies.
    ensemble: bool = False

    # -- read-guided consensus (Feature 13) -------------------------------
    # Last-resort recovery for a size_conflict where Flye collapsed but the reads ARE
    # full-length (e.g. bc75, ~54% span the molecule): orient the full-length reads and take
    # an abPOA (pyabpoa) consensus as the draft, then let refine+Medaka finish it and the
    # size anchor re-check it. Fires only AFTER the assembler fallbacks, so the common path
    # is untouched; needs pyabpoa+mappy. Honest by construction: an off-size POA result stays
    # size_conflict (never ships the collapsed length as confident).
    read_consensus_enabled: bool = True
    read_consensus_min_reads: int = 10       # need >= this many full-length reads to attempt
    read_consensus_min_fraction: float = 0.15  # ...and >= this fraction of all reads

    # -- polish (Medaka) --------------------------------------------------
    medaka_model: str | None = "r1041_e82_400bps_sup_v5.0.0"
    medaka_cmd: str = "medaka_consensus"
    polish_max_overlap: int = 1000
    # Methylation-aware polishing (Feature 02): route Medaka through its bacterial
    # methylation model (medaka_consensus --bacteria), which corrects the systematic
    # Dam/Dcm-context miscalls plain models can't AND improves homopolymer-length accuracy.
    # ON by default: the FBC24981 benchmark confirmed it fixes single-base homopolymer indels
    # (e.g. barcodes 18/22/24/25) with zero regressions on any IDENTICAL/CLEANER sample.
    # Disable with --no-bacteria; when on, the bacterial model is used and `medaka_model`
    # is ignored.
    medaka_bacteria: bool = True

    # -- refine (read-anchored consensus) ---------------------------------
    # A consensus column "agrees" when at least this fraction of the covering reads support
    # the consensus base. Data-level knob (drives the read-anchored consensus + the report's
    # agreement track); QC's "enough columns agree" check is measured against this floor.
    refine_min_agreement: float = 0.7

    # -- read-alignment gate (read-anchored consensus + support pileup) ---
    # Quality a read must clear to count toward the consensus / per-base support.
    align_min_mapq: int = 0            # min mapping quality; 0 = keep all. mapq is unreliable on
                                       # the DOUBLED circular reference (a body read matches both
                                       # copies -> low mapq), so identity + read-fraction are the
                                       # real quality signals.
    align_min_identity: float = 0.9    # min matched-bases / alignment-length
    align_min_read_frac: float = 0.8   # min fraction of the read that aligns
    refine_use_all_reads: bool = True  # pile up ALL reads, not just the 0.8–1.5x full-length window
    # Cap the read-anchored consensus pileup at this fold-coverage of the draft. Realigning
    # every read is the slow part and past a few hundred x the consensus is unchanged, so this
    # bounds refine runtime on high-read barcodes. 0 (or negative) = no cap (infinite).
    refine_max_coverage: float = 1000.0

    # -- heterogeneity / mixed-clone verdict (Feature 04) -----------------
    # Detect a two-species prep from CO-SEGREGATING minority SNPs (the same reads carrying an
    # alternate base across many positions) and emit a mixed/homogeneous verdict + population
    # fraction, instead of silently averaging two plasmids into one confident-but-wrong consensus.
    het_enabled: bool = True
    het_purity: float = 0.90        # flag "mixed" when majority-species purity drops below this
    het_min_variable: int = 3       # min co-segregating variable positions required to call mixed
    het_minor_lo: float = 0.20      # a variable position's alternate base holds lo..hi of the reads
    het_minor_hi: float = 0.50
    # The support pileup (base-support viewer / Sanger chromatogram) is DIAGNOSTIC, so it uses
    # looser thresholds than the consensus gate above — more reads are included and read
    # disagreements are visible (the consensus itself still uses the stricter align_* values).
    support_min_identity: float = 0.7
    support_min_read_frac: float = 0.4

    # -- structural-variant verdict (Feature 10) --------------------------
    # Detect large deletions/insertions/rearrangements carried by a SUBPOPULATION of reads
    # (a recombinant the consensus averaged away) by clustering large CIGAR indels across
    # reads and reporting an approximate breakpoint + supporting fraction. On by default
    # (the sibling of the mixed-clone verdict — the gaps nobody else fills).
    structural_enabled: bool = True
    structural_min_len: int = 50            # only cluster indels at least this long (bp)
    structural_min_fraction: float = 0.15   # a called SV must be carried by this share of reads

    # -- reorient / variants (reference-based, optional) ------------------
    reorient_min_coverage: float = 0.5
    # Variant-caller backend (Feature 09). "python" (default) diffs the ASSEMBLY vs the
    # reference (pure mappy, no deps). "clair3" instead calls variants from the READS with
    # Clair3 (per-call quality/depth; the field-leading ONT caller). Clair3 is a heavy
    # subprocess and OPT-IN; it degrades to the python diff if not installed.
    variants_backend: str = "python"       # "python" | "clair3"
    clair3_model: str | None = None        # --model_path for Clair3 (None = its default)
    clair3_cmd: str = "run_clair3.sh"
    # Reference-free canonical rotation (Feature 05): when no --references is given, rotate
    # each circular assembly to a canonical start with dnaapler (repA/dnaA/terL) so the output
    # is deterministic run-to-run. Ignored when a reference is supplied (that path rotates to
    # the reference instead). No-op passthrough if dnaapler isn't installed.
    canonical_rotation: bool = True
    # Rotate-then-repolish (Feature 08): after rotation moves the circular seam internal,
    # run ONE more Medaka pass so the indel-prone old breakpoint is repaired mid-contig
    # (the Hybracter pattern). Pure repair: no length change. On by default; a no-op when
    # nothing was rotated (no reference and canonical rotation off / no start gene) and a
    # safe fail-loud fall back to the reoriented draft if the extra Medaka pass fails.
    repolish: bool = True

    # -- QC verdict thresholds --------------------------------------------
    # WARN when the assembled length diverges from the READ-length prediction by more than
    # this fraction (the reads indicate one size, the assembly is very different).
    qc_predict_size_warn: float = 0.30
    # The OPERATOR expected-size window: FAIL when the assembly length falls outside
    # [expected * qc_size_window_lo, expected * qc_size_window_hi].
    qc_size_window_lo: float = 0.8
    qc_size_window_hi: float = 1.5
    # FAIL when fewer than this fraction of covered consensus columns meet the agreement
    # floor (refine_min_agreement) — i.e. the reads don't broadly support the consensus.
    qc_min_agree_columns: float = 0.9
    # NOTE: read support is failed on consensus DEPTH, not on the fraction of window reads
    # that aligned — the reads that aligned must reach ``target_coverage`` (above). A low
    # aligned-fraction is fine on its own; too little depth from those reads is the failure.
    # Don't FAIL when the assembly is a tandem repeat (k identical copies of one unit — a
    # concatemer / self-ligation); leave True to flag them, set False... (see qc.py) — this
    # toggle lets a genuinely repeated design pass instead of failing.
    qc_disable_tandem_fail: bool = False

    # -- Report sections: which parts of the report to produce/show. A section that's OFF
    # is hidden AND its pipeline stage is skipped — UNLESS another selected section needs it
    # (e.g. Annotation ON forces assembly to run even with Assembly OFF; it just isn't shown).
    # Read-QC is always produced (it's the cheap foundation); its toggle only hides the panel.
    report_read_qc: bool = True
    report_assembly: bool = True
    report_annotation: bool = True
    report_base_support: bool = True

    @property
    def assembly_needed(self) -> bool:
        """Whether the assembly (+ polish) must run: any section that depends on the
        recovered sequence is selected."""
        return bool(self.report_assembly or self.report_annotation or self.report_base_support)

    @classmethod
    def from_args(cls, args: Any) -> "PipelineConfig":
        """Build a config from an ``auto`` argparse namespace.

        Orchestration-level options (run, output, processes, start,
        host_reference, references, sample_sheet, include_unclassified) are read
        by the orchestrator, not carried in the config.
        """
        return cls(
            compress=not getattr(args, "uncompressed", False),
            min_length=args.min_length,
            max_length=args.max_length,
            min_quality=args.min_quality,
            hist_bin=args.hist_bin,
            host_min_coverage=args.host_min_coverage,
            min_size=args.min_size,
            min_plasmid_size=args.min_plasmid_size,
            target_coverage=args.target_coverage,
            min_coverage_frac=args.min_coverage_frac,
            subsamples=args.subsamples,
            max_subsamples=args.max_subsamples,
            seed=args.seed,
            read_window_low=args.read_window_low,
            read_window_high=args.read_window_high,
            length_bias=getattr(args, "length_bias", 0.0),
            hard_retry_length_bias=getattr(args, "hard_retry_length_bias", 2.0),
            auto_length_bias=getattr(args, "auto_length_bias", 2.0),
            two_pass_sketch=getattr(args, "two_pass_sketch", False),
            sketch_coverage=getattr(args, "sketch_coverage", 40.0),
            sketch_redepth_coverage=getattr(args, "sketch_redepth_coverage", 100.0),
            threads=args.threads,
            deconcat_reads=not args.no_deconcat_reads,
            deconcat_read_copy_tol=args.deconcat_read_copy_tol,
            deconcat_tolerance=args.deconcat_tolerance,
            reconcile_tolerance=args.reconcile_tolerance,
            size_anchor_tol=getattr(args, "size_anchor_tol", 0.03),
            anchor_confirm=getattr(args, "anchor_confirm", 3),
            hard_retry=not getattr(args, "no_hard_retry", False),
            hard_retry_coverage=getattr(args, "hard_retry_coverage", 3.0),
            fallback_assembler=getattr(args, "fallback_assembler", "miniasm"),
            ensemble=getattr(args, "ensemble", False),
            read_consensus_enabled=not getattr(args, "no_read_consensus", False),
            read_consensus_min_reads=getattr(args, "read_consensus_min_reads", 10),
            read_consensus_min_fraction=getattr(args, "read_consensus_min_fraction", 0.15),
            medaka_model=args.medaka_model,
            medaka_cmd=args.medaka_cmd,
            polish_max_overlap=args.polish_max_overlap,
            medaka_bacteria=not getattr(args, "no_bacteria", False),
            flye_timeout=getattr(args, "flye_timeout", 600),
            refine_min_agreement=getattr(args, "refine_min_agreement", 0.7),
            align_min_mapq=getattr(args, "align_min_mapq", 0),
            align_min_identity=getattr(args, "align_min_identity", 0.9),
            align_min_read_frac=getattr(args, "align_min_read_frac", 0.8),
            refine_use_all_reads=not getattr(args, "no_all_reads", False),
            refine_max_coverage=getattr(args, "refine_max_coverage", 1000.0),
            het_enabled=not getattr(args, "no_heterogeneity", False),
            het_purity=getattr(args, "het_purity", 0.90),
            het_min_variable=getattr(args, "het_min_variable", 3),
            het_minor_lo=getattr(args, "het_minor_lo", 0.20),
            het_minor_hi=getattr(args, "het_minor_hi", 0.50),
            support_min_identity=getattr(args, "support_min_identity", 0.7),
            support_min_read_frac=getattr(args, "support_min_read_frac", 0.4),
            structural_enabled=not getattr(args, "no_structural", False),
            structural_min_len=getattr(args, "structural_min_len", 50),
            structural_min_fraction=getattr(args, "structural_min_fraction", 0.15),
            reorient_min_coverage=args.reorient_min_coverage,
            canonical_rotation=not getattr(args, "no_canonical_rotation", False),
            repolish=not getattr(args, "no_repolish", False),
            variants_backend=getattr(args, "variants_backend", "python"),
            clair3_model=getattr(args, "clair3_model", None),
            clair3_cmd=getattr(args, "clair3_cmd", "run_clair3.sh"),
            qc_predict_size_warn=getattr(args, "qc_predict_size_warn", 0.30),
            qc_size_window_lo=getattr(args, "qc_size_window_lo", 0.8),
            qc_size_window_hi=getattr(args, "qc_size_window_hi", 1.5),
            qc_min_agree_columns=getattr(args, "qc_min_agree_columns", 0.9),
            qc_disable_tandem_fail=getattr(args, "qc_disable_tandem_fail", False),
            report_read_qc=getattr(args, "report_read_qc", True),
            report_assembly=getattr(args, "report_assembly", True),
            report_annotation=getattr(args, "report_annotation", True),
            report_base_support=getattr(args, "report_base_support", True),
        )
