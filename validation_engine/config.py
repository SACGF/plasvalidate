"""Pipeline configuration — a plain, serialisable bundle of every stage tunable.

``PipelineConfig`` is the single object threaded through :func:`validation_engine.pipeline.run_barcode`.
It deliberately holds *only* stage parameters (not orchestration concerns like the
run folder, output dir, process count, or start stage) so that one barcode's run is
fully described by ``(barcode, input, workdir, config)`` — the exact shape a Celery
task will take. Being a plain dataclass of primitives, it pickles cleanly across a
process pool today and a Celery broker tomorrow.
"""

from __future__ import annotations

from dataclasses import dataclass, fields
from typing import Any

# The mixed-clone check phases only reads that cover at least this many variable positions,
# since fewer can't tell two plasmids from basecalling error (on the benchmark 58 of 768 runs
# of clean clones had 1 or 2 such positions, in the same places every run). A minimum below it
# can never call anything, so the engine, the CLI and the portal all hold het_min_variable to it.
HET_MIN_SITES = 3

# How a polish note starts when the bacterial-model pass of the hac strand hybrid failed and
# the hac model's polish was kept alone (polish writes it; QC and the CLI find it by it).
HYBRID_PASS_FAILED = "bacterial-model pass failed"
# What in a Medaka failure says the GPU was the cause (out of memory, cuDNN or CUDA errors).
GPU_ERRORS = ("CUDA out of memory", "OutOfMemoryError", "cuDNN", "CUDNN", "cudaError",
              "CUDA error")

COMPRESS_CHOICES = ("auto", "on", "off")


def _compress_from_args(args: Any) -> str:
    """The ``compress`` setting from ``--compress`` and the older ``--uncompressed`` (kept as
    an alias for ``off`` so existing scripts work)."""
    chosen = getattr(args, "compress", None)
    if getattr(args, "uncompressed", False):
        if chosen not in (None, "off"):
            raise ValueError(f"--uncompressed contradicts --compress {chosen}")
        return "off"
    return chosen or "auto"


def _env_on(name: str) -> bool:
    """An environment flag: 1, true, yes or on."""
    import os
    return os.environ.get(name, "").strip().lower() in ("1", "true", "yes", "on")


# Settings that change what QC decides, not only what is drawn. A run records them
# (qc_config.json) and the report names any that differ from the default next to the verdict:
# reports are shared by link, and whoever reads one never saw the settings page.
QC_SETTINGS = (
    "target_coverage", "qc_min_consensus_depth", "qc_predict_size_warn", "qc_size_window_lo",
    "qc_size_window_hi", "qc_min_agree_columns", "refine_min_agreement",
    "qc_disable_tandem_fail", "het_enabled", "het_purity", "het_min_variable",
    "structural_enabled", "structural_min_fraction", "structural_min_len",
    "support_min_identity", "support_min_read_frac",
    # the reads the consensus is built from, which the depth and agreement checks measure
    "align_min_mapq", "align_min_identity", "align_min_read_frac", "refine_use_all_reads",
    "refine_max_coverage", "refine_selection", "refine_strand_x",
    # 1.3.1: the minority-clone test and the read checks' depth (the Fast preset lowers both)
    "het_coseg", "support_check_depth",
)

# The values each numeric QC setting can take while its check still means something; the
# portal's form and the command line refuse anything else. Outside them a threshold switches
# its check off or fails every sample: a purity of 0.5 or less can never call a mixed clone
# (the minority is at most half the reads, and 0 or 1 made the minority share 1.0 or 0), nor
# can a structural share above 0.5; an agreement floor of 0 passes every column; a size window
# of 0 to 10 times the expected size passes any length; a depth floor of 1x passes any
# consensus; a read filter at 0 lets in reads from anything, and at 1 lets in none.
QC_SETTING_RANGES: dict[str, tuple[float, float]] = {
    "target_coverage": (20.0, 10_000.0),
    "qc_min_consensus_depth": (20.0, 10_000.0),
    "qc_predict_size_warn": (0.05, 1.0),
    "qc_size_window_lo": (0.5, 0.95),
    "qc_size_window_hi": (1.05, 2.0),
    "qc_min_agree_columns": (0.5, 0.99),
    "refine_min_agreement": (0.5, 0.9),
    "het_purity": (0.6, 0.99),
    "het_min_variable": (HET_MIN_SITES, 20),
    "structural_min_fraction": (0.01, 0.5),
    "structural_min_len": (30, 200),
    "support_min_identity": (0.6, 0.9),
    "support_min_read_frac": (0.2, 0.8),
    "align_min_mapq": (0, 60),
    "align_min_identity": (0.6, 0.99),
    "align_min_read_frac": (0.3, 0.99),
    "refine_max_coverage": (100.0, 100_000.0),
    "refine_strand_x": (50.0, 10_000.0),
    # the read checks judge a share of the reads at each base, which needs depth (see
    # pipeline.QC_PILEUP_MIN_DEPTH)
    "support_check_depth": (500.0, 100_000.0),
}
# Where each setting can be changed. Every PipelineConfig field is on the command line
# (validation-engine auto / run-barcode) and on the portal's configuration page, except these;
# tests.test_cli_settings and tests_web.test_config_coverage hold the lists to the code.
#
# Not offered anywhere: knobs the pipeline sets itself, or settled by the benchmark.
INTERNAL_SETTINGS = (
    "hard_retry_length_bias",   # the hard retry's own draw; length_bias is the user's
    "free_consumed_reads",      # the portal sets it (its scratch is RAM); the CLI keeps copies
    "refine_s4",                # lost clones at scale; kept off
    "het_minor_lo", "het_minor_hi",   # what counts as a variable position; het_purity is
                                       # the user's threshold
    "annotate_cache_scope",     # the portal sets it per owner when the cache is per user
    "medaka_model_explicit",    # the command line sets it: --medaka-model was given
)
# Not on the portal's configuration page. Server-wide on the portal (set by its operator
# through environment variables: threads, the annotation cache), tied to inputs the portal
# doesn't take (a host genome) or takes per run (references), EPI2ME-parity read filters the
# size prediction makes unnecessary, experimental, or assembly internals the A/B of every
# setting found nothing in.
CLI_ONLY_SETTINGS = (
    "compress", "threads", "medaka_cmd",
    "annotate_cache", "annotate_cache_dir", "annotate_cache_max_gb", "annotate_cache_max_days",
    "host_min_coverage", "reorient_min_coverage",
    "min_length", "max_length", "hist_bin", "min_size", "seed",
    "read_window_low", "read_window_high", "ensemble",
    "auto_length_bias", "max_read_multiple", "sketch_coverage", "deconcat_reads",
    "deconcat_read_copy_tol", "deconcat_tolerance", "anchor_confirm", "hard_retry_coverage",
    "polish_max_overlap",
    "second_plasmid",           # labels only, on by default; new in 1.2, not yet on the portal
    "basecaller_model",         # 1.3.1: for reads whose headers don't name it
    "offline",                  # server-wide on the portal (PLASVALIDATE_OFFLINE)
    # the portal sets these from a run's references (New run and the configure screen),
    # not from a configuration
    "reference_match", "reference_inserts",
    # the portal searches a run's primers with the default (EPI2ME's 2); a label only
    "primer_mismatches",
    # 1.3.1: set on the portal only by its built-in Fast configuration (see PRESETS)
    "preset", "annotate_fast", "het_coseg", "support_check_depth",
)
# The portal only: which panels a report shows. The command line writes every output.
PORTAL_ONLY_SETTINGS = (
    "report_read_qc", "report_assembly", "report_annotation", "report_base_support",
)

# Outside its range, the one value that keeps a meaning of its own: 0 = keep every read (target
# coverage), hold the consensus to the target coverage (minimum consensus depth), no cap
# (consensus coverage, first-reads choice).
QC_SETTING_OFF: dict[str, float] = {
    "target_coverage": 0.0, "qc_min_consensus_depth": 0.0, "refine_max_coverage": 0.0,
}


@dataclass
class PipelineConfig:
    """Every knob a single-barcode pipeline run needs, and nothing else."""

    # -- preset (1.3.1) ----------------------------------------------------
    # The built-in starting point the other settings came from: "default" or "fast" (PRESETS
    # below). It changes nothing by itself; the report, provenance.json and QC name it, and QC
    # lists the checks it doesn't run (PRESET_NOT_RUN).
    preset: str = "default"

    # -- output encoding --------------------------------------------------
    # Intermediate read files (concat, trim, subsample draws): "auto" gzips them only when
    # the filesystem holding the barcode's subtree is at least half full (plain files cost
    # 2-3x the disk; gzip costs CPU, about 2.5 times less through ISA-L than Python's gzip), "on" always, "off" never. True/False
    # are accepted as on/off. pipeline.run_barcode resolves it to a bool once per barcode,
    # so every stage below it only ever sees True or False.
    compress: bool | str = "auto"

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
    # Assemble a barcode once its plasmid-length reads reach this share of target_coverage
    # (0.4 x 60 = 24x). EPI2ME stops at 0.8, as this did up to 1.0; on the benchmark copies
    # thinned to 30x that assembled none of the 384 clones, where 0.4 gets 362 exactly
    # right. QC still holds every consensus to target_coverage, so those samples FAIL on
    # depth: a thin sample gets a sequence to check instead of none. At full depth the two
    # floors give identical results.
    min_coverage_frac: float = 0.4
    subsamples: int = 4            # initial batch, and the increment per adaptive round
    max_subsamples: int = 12       # hard cap on assemblies (also caps the first batch)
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
    # Delete a stage's read copy once the next stage has consumed it (concat/filter, once
    # trim has written its own filtered copy). The portal turns this on: its scratch is tmpfs
    # (RAM), and the concat copy is ~250 MB per running barcode that nothing reads again. Off
    # for the CLI, where the copies are what ``--start trim`` resumes from.
    free_consumed_reads: bool = False
    # Leave reads longer than this multiple of the predicted size out of the assembly
    # subsamples (see subsample.py). 0 disables. On FBC27737's 41 affected barcodes this
    # removed 44 of 50 Flye timeouts: same exact-match count, 63% less compute.
    max_read_multiple: float = 4.0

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

    # -- assemble ---------------------------------------------------------
    # Primary assembler for each subsample. "miniasm" (miniasm + minipolish) is the default:
    # on the 384-clone benchmark it reproduced the design for 367 clones against Flye's 362,
    # never missed a clone Flye got right, ran 4.3x faster, had none of Flye's timeouts, and
    # gave identical output on identical re-runs where Flye's answer on hard clones changed.
    # "flye" (--nano-hq) and "canu" (needs canu on PATH) remain selectable. The
    # fallback_assembler below still applies on failure regardless of this choice.
    assembler: str = "miniasm"
    # threads is the ONLY per-stage parallelism: handed to the external
    # multi-threaded tools (Flye, Medaka). Everything else stays single-threaded
    # Python, so one barcode = one CPU-bound thread + optional tool threads.
    threads: int = 1
    deconcat_reads: bool = True
    deconcat_read_copy_tol: float = 0.15
    # Per-assembly wall-clock cap (seconds), whichever assembler runs: one budget for the whole
    # of a miniasm assembly (minimap2, miniasm and minipolish share it), and for each Flye run.
    # A pathological read set can wedge an assembler for hours; with no cap it blocks the
    # whole batch (the barcode45 hang). A healthy plasmid's miniasm assembly takes seconds, so
    # this only ever kills a runaway; on timeout the adaptive loop treats it as no-assembly and
    # moves to the next subsample / fallback. 0 disables the cap.
    flye_timeout: int = 600
    # Per-Flye-assembly address-space (RLIMIT_AS) cap in GB. A pathological read set can make
    # Flye's minimap2 balloon to tens of GB (observed ~46 GB) and OOM-kill the whole batch; a
    # cap makes the runaway hit its own limit (malloc fails, Flye exits non-zero) so the
    # adaptive loop treats it as no-assembly, exactly like the timeout. 0 disables the cap (the
    # default, unchanged for existing runs; the legacy PLASVALIDATE_FLYE_MAX_GB env var still
    # applies when this is 0). Unix only.
    flye_max_gb: float = 0.0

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
    # When the primary (even after the hard-retry) yields no on-size assembly (size_conflict)
    # or nothing usable, retry that barcode with a DIFFERENT assembler. The default is Flye
    # behind miniasm: a different algorithm (a repeat graph, not overlap-layout) for the
    # cases the benchmark does not cover, such as large or repeat-rich plasmids, paid for only
    # where miniasm failed or disagreed with the read-length size prior. "miniasm" and "canu"
    # (needs canu on PATH) are the choices behind a Flye primary; "none" disables.
    fallback_assembler: str = "flye"
    # Opt-in multi-assembler consensus: run the fallback on EVERY barcode and reconcile
    # across assemblers as well as subsamples (Autocycler-style). WIRED but NOT YET
    # IMPLEMENTED: off by default and left out of --help; the on-failure fallback above still
    # applies.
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
    # Per-Medaka-pass wall-clock cap (seconds), the polish analogue of flye_timeout. A
    # pathological input can wedge medaka_consensus (its minimap2 / inference children) and
    # block the whole batch; on timeout the pass is killed (its subtree only, horse-safe) and
    # treated as a polish failure, so the fail-loud fallback delivers the un-polished draft.
    # 0 disables the cap (the default — output byte-identical to existing runs).
    medaka_timeout: int = 0
    # Methylation-aware polishing (Feature 02): route Medaka through its bacterial
    # methylation model (medaka_consensus --bacteria), which corrects the systematic
    # Dam/Dcm-context miscalls plain models can't AND improves homopolymer-length accuracy.
    # ON by default: the FBC24981 benchmark confirmed it fixes single-base homopolymer indels
    # (e.g. barcodes 18/22/24/25) with zero regressions on any IDENTICAL/CLEANER sample.
    # Disable with --no-bacteria. When on, the bacterial model is used and `medaka_model` is
    # used only when it was given (medaka_model_explicit, from --medaka-model): then it
    # polishes every barcode in one pass, in place of the bacterial and hac models
    # (polish_bacteria). Before 1.3.1 a --medaka-model under --bacteria was silently ignored.
    medaka_bacteria: bool = True
    medaka_model_explicit: bool = False
    # The basecaller model the reads came from, for reads whose headers don't name it (or name
    # it wrongly): Medaka's model is picked from it (medaka_models.basecaller_plan). "" = read
    # the headers, as before 1.3.1.
    basecaller_model: str = ""
    # Stop before the run when a Medaka model the reads need isn't installed, instead of
    # letting Medaka download it (medaka_models); PLASVALIDATE_OFFLINE=1 does the same.
    offline: bool = False
    # Depth handed to Medaka, as a multiple of the draft length. A plasmid run is thousands
    # of x deep (8,856x on a typical benchmark barcode) and Medaka's per-position call stops
    # moving long before that, so everything past the cap is minimap2 and feature-generation
    # time for nothing. Reads are taken as an even every-k-th sample over the whole run.
    # 0 = hand Medaka every read. Counted on all bases, so a host-heavy sample is polished on less
    # plasmid (about 80x at 80% E. coli). For 1.2 (#25) a limit on plasmid depth was tested at
    # 400x, 800x and 1200x on 48 samples (32 benchmark barcodes, 16 clones with 50% and 80%
    # simulated E. coli): no sequence changed at any level and polishing took 2-3x as long
    # (median 3.9 s -> 8.1 / 11.0 / 12.1 s), so 400x of all bases stays.
    medaka_max_depth: float = 400.0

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
    # every read is the slow part and the majority consensus plateaus by a few hundred x; the
    # 1000x default keeps headroom above that plateau (deliberately higher than the het/
    # structural DETECTION caps, since a consensus-PRODUCING pass wants the depth) so a real
    # signal is never clipped, and it is the benchmark-locked value. This bounds refine runtime
    # on high-read barcodes. 0 (or negative) = no cap (infinite).
    refine_max_coverage: float = 1000.0
    # Which reads refine takes. 'v3' = whole-plasmid reads first, in a fixed pseudo-random order
    # (a hash of the read ID), ~refine_strand_x of aligned bases per strand (refine_max_coverage
    # is then unused); 'file' = the first reads in the file up to refine_max_coverage, as before.
    # On the benchmark it changes no sup result and takes read order out of knife-edge calls.
    # refine_s4 re-calls each homopolymer from the cleaner strand; it lost clones at scale, so
    # it is off.
    refine_selection: str = "v3"
    refine_strand_x: float = 600.0
    # S4 lost clones at scale (hac working half: -7; sup barcode91 on two flow cells): off.
    refine_s4: bool = False
    # hac reads only: polish with the hac AND the bacterial model and combine them by the full
    # strand rule (steps/strand_hybrid). sup reads are polished as before.
    polish_hac_hybrid: bool = True

    # -- heterogeneity / mixed-clone verdict (Feature 04) -----------------
    # Detect a two-species prep from CO-SEGREGATING minority SNPs (the same reads carrying an
    # alternate base across many positions) and emit a mixed/homogeneous verdict + population
    # fraction, instead of silently averaging two plasmids into one confident-but-wrong consensus.
    het_enabled: bool = True
    het_purity: float = 0.90        # flag "mixed" when majority-species purity drops below this
    het_min_variable: int = HET_MIN_SITES   # co-segregating variable positions to call mixed;
                                            # never below HET_MIN_SITES (see there)
    het_minor_lo: float = 0.20      # a variable position's alternate base holds lo..hi of the reads
    het_minor_hi: float = 0.50
    # The exact co-segregation test (steps/coseg.py, 1.2 #8): differences that travel together
    # on the same reads in a few % of the molecules, under the mixed-clone check's ~10% floor,
    # WARN as a possible minority clone. Off only in the Fast preset (about 2% of a run's CPU).
    het_coseg: bool = True
    # split the non-plasmid read share into E. coli (the bundled K-12 genome) and other DNA
    ecoli_split: bool = True
    # The support pileup (base-support viewer / Sanger chromatogram) is DIAGNOSTIC, so it uses
    # looser thresholds than the consensus gate above — more reads are included and read
    # disagreements are visible (the consensus itself still uses the stricter align_* values).
    # Base-support viewer depth: pile up an even sample of ~this many x (every k-th read)
    # instead of every read. 0 = every read. The read checks QC runs on the same pileup never
    # get fewer than pipeline.QC_PILEUP_MIN_DEPTH (2000x), so the verdict doesn't depend on it.
    # support_min_identity / support_min_read_frac filter the reads for the pileup AND for the
    # mixed-clone and structural checks: expert QC settings, labelled as such in the portal.
    support_max_depth: float = 2000.0
    # The read checks' own floor on that depth (pipeline.qc_pileup_depth): the pileup never
    # takes fewer reads than this, whatever the viewer's limit. The Fast preset halves it.
    support_check_depth: float = 2000.0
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

    # -- second plasmid (1.2 #42) -------------------------------------------
    # A sample that is two plasmids (the mixed-clone pass's second-species share over 10%,
    # from 25 reads) has the reads its delivered sequence leaves assembled as <barcode>_2,
    # matched to the designs and the run's other plasmids. Labels only: no verdict changes.
    second_plasmid: bool = True

    # -- reorient / variants (reference-based, optional) ------------------
    reorient_min_coverage: float = 0.5
    # Reference-free canonical rotation: when no --references is given, rotate each plasmid
    # so its origin of replication starts at base 1 on the forward strand (pLannotate's
    # rotate_to_origin), or into a fixed sequence-based frame when no origin is recognised,
    # so the same plasmid is written the same way on every run. Ignored when a reference is
    # supplied (that path rotates to the reference instead).
    canonical_rotation: bool = True
    # Which reference each barcode is checked against when --references holds several:
    # "name", the one named after its barcode or alias (or the only one); "closest", the
    # design the polished plasmid differs from least (validation_engine.reference_match).
    reference_match: str = "name"
    # References to check as inserts (a region of the plasmid) whatever their length, by
    # name; otherwise one under half the plasmid's length is an insert.
    reference_inserts: tuple = ()
    # Rotate-then-repolish (Feature 08): after rotation moves the circular seam internal, run
    # ONE more Medaka pass over the rotated sequence. OFF by default since the first pass cuts
    # reads at the draft's origin (so it polishes the seam like any other stretch): on the 16
    # profile barcodes, rotated to their origin of replication, the second pass changed not a
    # single base, and it would cost a whole Medaka pass per barcode. Opt in with --repolish.
    repolish: bool = False
    # -- inserts (--primers): most mismatches allowed in each primer's match, as EPI2ME's
    # primer_mismatch. A label only, so it is in no QC setting and not in qc_config.json.
    primer_mismatches: int = 2
    # -- linearisation (1.3.4, #43): the site a sample was cut at, an enzyme's name or 5-30
    # bases; "" = not measured. Giving one turns the measure on: the support step counts the
    # reads it piles up by where they end (linearisation.py). Information only, so it is in no
    # QC setting; a sample sheet's cut_site column wins over it for that sample.
    cut_site: str = ""

    # -- annotate (pLannotate) cache ----------------------------------------
    # Copy a sequence's annotation from a cache when the same pLannotate, databases and options
    # have annotated the same bases before (see annotate_cache.py): 6-9 s of pLannotate per
    # barcode, and repeats are common. annotate_cache_max_gb caps its size (least recently used
    # entries go first; 0 = no cap), annotate_cache_max_days drops entries unused for longer (0
    # = never). The portal puts the cache under its data directory, and sets
    # annotate_cache_scope to the owner when the cache is per user ("" = shared).
    # pLannotate's own fast mode (its --fast): only its SnapGene and FPbase feature sets, no
    # SwissProt protein names and no Rfam, and no doubled query across the origin. Off by
    # default; the Fast preset turns it on. It is in the annotation cache's key.
    annotate_fast: bool = False
    # Rfam (Infernal's cmscan) in pLannotate's full search: structured non-coding RNAs. Off by
    # default since 1.3.2: on the benchmark's clones it kept no feature (its one hit, RNAI,
    # always loses to SnapGene's ori) yet cost about 11-13% of a run, up to a minute on an
    # insert that folds into hairpins. --rfam (or the portal setting) runs it. In the cache key.
    annotate_rfam: bool = False
    annotate_cache: bool = True
    annotate_cache_dir: str = "~/.cache/plasvalidate/plannotate"
    annotate_cache_max_gb: float = 2.0
    annotate_cache_max_days: float = 0.0
    annotate_cache_scope: str = ""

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
    # FAIL when fewer reads than this support the consensus (its read-anchored depth).
    # 0 = the target coverage, or 60x when the target is 0 ("keep every read").
    qc_min_consensus_depth: float = 0.0

    # -- Report sections: which parts of the report to produce/show. A section that's OFF
    # is hidden AND its pipeline stage is skipped — UNLESS another selected section needs it
    # (e.g. Annotation ON forces assembly to run even with Assembly OFF; it just isn't shown).
    # Read-QC is always produced (it's the cheap foundation); its toggle only hides the panel.
    report_read_qc: bool = True
    report_assembly: bool = True
    report_annotation: bool = True
    report_base_support: bool = True

    def polish_bacteria(self) -> bool:
        """Polish with the bacterial methylation model: on by default, off with --no-bacteria
        or when a --medaka-model was given (it then polishes in its place)."""
        return self.medaka_bacteria and not self.medaka_model_explicit

    @property
    def assembly_needed(self) -> bool:
        """Whether the assembly (+ polish) must run: any section that depends on the
        recovered sequence is selected."""
        return bool(self.report_assembly or self.report_annotation or self.report_base_support)

    # Config fields whose value comes from a differently-named argparse attribute — the
    # CLI's opt-out flags (--uncompressed, --no-<feature>). Everything else is taken from
    # a same-named namespace attribute (see ``from_args``). ``compress`` and the eight
    # ``--no-<feature>`` negations are opt-in-guarded (an absent flag falls back to the
    # field default); ``deconcat_reads`` mirrors the original's REQUIRED bare read of
    # ``args.no_deconcat_reads`` (a namespace missing it raises, as before).
    _SPECIAL_ARGS = {
        "compress": lambda a: _compress_from_args(a),
        "deconcat_reads": lambda a: not a.no_deconcat_reads,
        "hard_retry": lambda a: not getattr(a, "no_hard_retry", False),
        "read_consensus_enabled": lambda a: not getattr(a, "no_read_consensus", False),
        "medaka_bacteria": lambda a: not getattr(a, "no_bacteria", False),
        "refine_use_all_reads": lambda a: not getattr(a, "no_all_reads", False),
        "het_enabled": lambda a: not getattr(a, "no_heterogeneity", False),
        "ecoli_split": lambda a: not getattr(a, "no_ecoli_split", False),
        "polish_hac_hybrid": lambda a: not getattr(a, "no_hac_hybrid", False),
        "structural_enabled": lambda a: not getattr(a, "no_structural", False),
        "second_plasmid": lambda a: not getattr(a, "no_second_plasmid", False),
        "het_coseg": lambda a: not getattr(a, "no_coseg", False),
        "preset": lambda a: getattr(a, "preset", None) or "default",
        "canonical_rotation": lambda a: not getattr(a, "no_canonical_rotation", False),
        "reference_inserts": lambda a: tuple(getattr(a, "insert_reference", None) or ()),
        "annotate_cache": lambda a: not getattr(a, "no_annotate_cache", False),
        "repolish": lambda a: bool(getattr(a, "repolish", False))
                              and not getattr(a, "no_repolish", False),
        # None = not given (the field's default); a bare read, as before
        "medaka_model": lambda a: (a.medaka_model if a.medaka_model is not None
                                   else PipelineConfig.medaka_model),
        "medaka_model_explicit": lambda a: getattr(a, "medaka_model", None) is not None,
        "basecaller_model": lambda a: getattr(a, "basecaller_model", None) or "",
        "offline": lambda a: bool(getattr(a, "offline", False)) or _env_on("PLASVALIDATE_OFFLINE"),
    }

    # Fields the original read as a REQUIRED bare attribute (``args.<field>``, no getattr
    # guard): a namespace missing one is a programming error and must surface as
    # AttributeError, exactly as before — the CLI always supplies these for auto/run-barcode.
    _REQUIRED_ARGS = frozenset({
        "min_length", "max_length", "min_quality", "hist_bin", "host_min_coverage",
        "min_size", "min_plasmid_size", "target_coverage", "min_coverage_frac",
        "subsamples", "max_subsamples", "seed", "read_window_low", "read_window_high",
        "threads", "deconcat_read_copy_tol", "deconcat_tolerance", "reconcile_tolerance",
        "medaka_cmd", "polish_max_overlap", "reorient_min_coverage",
    })

    @classmethod
    def from_args(cls, args: Any) -> "PipelineConfig":
        """Build a config from an ``auto`` argparse namespace.

        Each dataclass field is sourced in one of three ways: a ``_SPECIAL_ARGS`` entry
        (the CLI's --uncompressed / --no-<feature> opt-outs), a required same-named
        attribute (``_REQUIRED_ARGS`` — raises if absent, as the original did), or a
        same-named attribute falling back to the field's own dataclass default when the
        optional flag was not supplied. Keeping the dataclass the single source of truth
        for defaults, this is byte-identical to the previous hand-written mapping.

        Orchestration-level options (run, output, processes, start,
        host_reference, references, sample_sheet, include_unclassified) are read
        by the orchestrator, not carried in the config.
        """
        values = {}
        for f in fields(cls):
            special = cls._SPECIAL_ARGS.get(f.name)
            if special is not None:
                values[f.name] = special(args)
            elif f.name in cls._REQUIRED_ARGS:
                values[f.name] = getattr(args, f.name)  # bare: raises if absent (as before)
            else:
                values[f.name] = getattr(args, f.name, f.default)
        return cls(**values)


# -- built-in presets (1.3.1) ------------------------------------------------------------------
# A preset is a named set of settings over the defaults. "default" is PipelineConfig as it is.
# "fast" gives up some accuracy, some annotation and two optional checks for speed. It keeps
# every check that decides whether the sequence is right (assembly, circularity and the reads
# across the seam, size, depth, agreement, most reads disagreeing, the comparison with a
# design) and the mixed-clone FAIL. The CLI's --preset and the portal's built-in Fast both take
# these values. Medaka stays at 400x: at 200x one benchmark clone (FBC27848 barcode18) came out
# with 10 C where the reads and the design have 9, for about 3% of a run's CPU.
PRESETS: dict[str, dict[str, Any]] = {
    "default": {},
    "fast": {
        "subsamples": 3,                # agreement out of 3 assemblies (more drawn if they disagree)
        "refine_strand_x": 300.0,       # the consensus from about 600x of reads, not 1,200x
        "support_max_depth": 1000.0,    # the viewer and the read checks from 1,000x, not 2,000x
        "support_check_depth": 1000.0,
        "annotate_fast": True,          # pLannotate --fast: no SwissProt or Rfam names
        "het_coseg": False,             # the minority-clone test (a WARN only)
        "second_plasmid": False,        # the second plasmid's own assembly (labels only)
    },
}
PRESET_LABELS = {"default": "Default", "fast": "Fast"}
# The checks a preset doesn't run: (the setting that runs it, what QC and the report call it).
# A check counts as not run only while its setting is off: a flag or a configuration that
# turns it back on runs it.
PRESET_NOT_RUN: dict[str, tuple[tuple[str, str], ...]] = {
    "default": (),
    "fast": (("het_coseg", "minority-clone test"),
             ("second_plasmid", "second-plasmid assembly")),
}
# What a preset gives up, in plain words (the portal's configuration page, the report).
PRESET_GIVES_UP = {
    "default": "",
    "fast": ("Quicker, less thorough: it skips the minority-clone test and the second "
             "plasmid's own assembly, names fewer features (no SwissProt protein names or Rfam "
             "RNAs), and builds the consensus and the read checks from about half the reads. Assembly agreement is out of 3 subsamples, not 4."),
}


def preset_key(name: str | None) -> str:
    """A preset's key ("default" for none); ValueError for one that doesn't exist."""
    key = (name or "default").strip().lower()
    if key not in PRESETS:
        raise ValueError(f"unknown preset {name!r} (choose from {', '.join(PRESETS)})")
    return key


def preset_values(name: str | None) -> dict[str, Any]:
    """The settings preset *name* sets, with ``preset`` itself."""
    key = preset_key(name)
    return {**PRESETS[key], "preset": key}


def preset_config(name: str | None, **overrides: Any) -> PipelineConfig:
    """A PipelineConfig for preset *name*, with *overrides* on top."""
    return PipelineConfig(**{**preset_values(name), **overrides})


def not_run_checks(preset: str | None, settings: dict) -> list[str]:
    """The checks *preset* skips that *settings* (setting -> value) still has off."""
    return [words for key, words in PRESET_NOT_RUN.get((preset or "default").lower(), ())
            if key in settings and not settings[key]]
