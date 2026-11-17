"""Named pipeline configurations - create, edit, assign to samples, and merge.

A ``Configuration`` row stores only the knobs it overrides (as JSON); at run time the
worker merges those over the engine's ``PipelineConfig`` defaults. One row is the
editable **default**, applied to any sample without an explicit assignment. Fields are
declared once in ``FIELDS`` and drive both validation here and the form in the UI.
"""

from __future__ import annotations

import functools
import json
import logging
import math
from dataclasses import dataclass, fields as dc_fields, replace
from typing import Any, Callable

from sqlalchemy.exc import IntegrityError
from sqlalchemy.orm import Session

from validation_engine.config import HET_MIN_SITES, QC_SETTING_OFF, QC_SETTING_RANGES

from . import models

log = logging.getLogger("plasvalidate")

# The built-in configurations. Default is the engine's hardcoded PipelineConfig, shown as a
# read-only non-row: a sample with no configuration runs it. Fast (1.3.1) is the engine's Fast
# preset (validation_engine.config.PRESETS): a row owned by no one, marked ``builtin``, offered
# to every user, read-only, and always run with the engine's values whatever the row holds.
# Before 1.3.1 the name "Fast" resolved to Default; a sample sheet naming it now gets Fast.
# Both names are reserved, so nothing else can be mistaken for them.
DEFAULT_NAME = "Default"
BUILTIN_CONFIGS = {"fast": "Fast"}          # engine preset key -> name on the portal
RESERVED_NAMES = {DEFAULT_NAME.lower(), *BUILTIN_CONFIGS}

# Starting points seeded for each user (editable and deletable like any other configuration).
# None: the built-ins above are not copies.
BUILTIN_PRESETS: dict[str, tuple[dict, str]] = {}

# Presets the portal used to seed and no longer offers: name -> the overrides it was seeded
# with. "Fast" was 3 subsamples, now the benchmark's fast_legacy.
LEGACY_PRESETS: dict[str, dict] = {"fast": {"subsamples": 3, "max_subsamples": 3}}
LEGACY_SUFFIX = " (legacy)"


# Safety caps every portal job runs with, under any configuration's own overrides. The
# engine leaves both off so CLI and benchmark output is unchanged; a public server should
# not. The longest Medaka pass seen on the 384-clone benchmark took 116 s, so 10 minutes is
# ample; it also has to stay under the watchdog's stall limit (jobs.STALL_TIMEOUT, 40 min),
# which would otherwise stop a pass Medaka's own timeout still allows, and leave room in the
# 4 h job timeout for two passes per candidate size. One benchmark barcode drove Flye to
# ~46 GB, enough to take the host down.
# The Flye cap limits address space (RLIMIT_AS), not resident memory. Measured with
# /usr/bin/time -v and /proc on the read draw the Flye fallback gets (180x, one thread), Flye
# held 0.20 GB on 6.3 and 7.2 kb plasmids, 0.21 GB on an 11.7 kb one and 0.77 GB on the
# largest to hand (22 kb, ELP p12; 1.08 GB given all its reads, 335x), but reserved 4.6-4.9
# GB of address space on every one, at 1 or 4 threads (its samtools sort asks for 4 threads
# x 1 GB); under a 2 GB cap it fails every time. Twice the largest need is ~10 GB, so 16 GB
# has room to spare. A sample left with no assembly
# after Flye hit the cap fails with "Flye ran out of its 16 GB memory limit"
# (assemble.MEMORY_LIMIT_FILE); the cap holds Flye's own processes, so the worker carries on.
PORTAL_DEFAULTS: dict[str, Any] = {
    "medaka_timeout": 600,
    "flye_max_gb": 16.0,
}

# The ranges a portal job always runs within, whatever a configuration asks: (lowest,
# highest). A non-positive value (the engine's "off" / "every read") runs at the highest, so
# a configuration can tighten these but never lift or switch them off on a public server.
PORTAL_LIMITS: dict[str, tuple] = {
    "flye_max_gb": (1.0, 16.0),
    "flye_timeout": (60, 1800),
    "medaka_timeout": (60, 600),
    "medaka_max_depth": (50.0, 1000.0),
    "refine_strand_x": (50.0, 1200.0),
}


@dataclass(frozen=True)
class Field:
    key: str
    label: str
    kind: str            # "int" | "float" | "bool" | "str" | "choice"
    help: str = ""
    choices: tuple[str, ...] = ()
    cast: Callable[[str], Any] | None = None
    section: str = "Pipeline"    # "Pipeline" (data knobs) | "QC" (verdict thresholds)
    minimum: float | None = None  # lowest value the engine can use (the form refuses less)
    maximum: float | None = None  # highest value that makes sense (the form refuses more)
    group: str = ""              # heading within the Pipeline section (see GROUPS)
    choice_labels: tuple = ()    # ((value, words shown), ...) for a "choice"
    off_value: float | None = None  # a value outside the range with a meaning of its own (0)
    placeholder: str = "default"     # what an empty text field shows

    def label_of(self, value) -> str:
        """How a value reads on the page: On/Off, a choice's words, or the value."""
        if self.kind == "bool":
            return "On" if value else "Off"
        return dict(self.choice_labels).get(value, value if value is not None else "-")


# Config screen sections, in display order, and the headings within Pipeline.
SECTIONS = ["Report", "Pipeline", "QC"]
GROUPS = ["Reads and sampling", "Assembly", "Consensus", "Polishing", "Read checks",
          "Orientation"]


def _cut_site(raw: str) -> str:
    """A cut site as the engine takes it: an enzyme's name or 5-30 bases (ValueError if not)."""
    from validation_engine.linearisation import check_cut_site
    return check_cut_site(raw)


def _qc_range(key: str) -> dict:
    """A QC setting's range, from the engine (QC_SETTING_RANGES), which the command line
    holds it to as well."""
    lo, hi = QC_SETTING_RANGES[key]
    return {"minimum": lo, "maximum": hi, "off_value": QC_SETTING_OFF.get(key)}


# The curated knobs a configuration may override. ``key`` matches a
# ``validation_engine.PipelineConfig`` field EXCEPT ``default_approx_size`` (a
# Configuration column, handled separately) - so unknown/future keys (a forward-looking key
# the engine does not yet have) are stored but ignored on merge.
FIELDS: list[Field] = [
    # -- Report sections (Report section) - what the report includes for this run --------
    # A section that's OFF is hidden and its stage is skipped, unless another selected
    # section needs it (Annotation/Base-support force the assembly to run, just hidden).
    Field("report_read_qc", "Read QC", "bool",
          "Read-level QC panel: read counts, quality, length distribution and coverage. "
          "Always computed (it's the cheap foundation) - this only shows/hides the panel.",
          section="Report"),
    Field("report_assembly", "Assembly & plasmid map", "bool",
          "The recovered plasmid: assembled length, topology, circular map. Turning this off "
          "skips assembly entirely UNLESS annotation or base-support is on (they need it).",
          section="Report"),
    Field("report_annotation", "Annotation (features)", "bool",
          "pLannotate feature detection + the feature table. Off skips the (slow) annotation "
          "step; the assembly still runs if anything else needs it.", section="Report"),
    Field("annotate_rfam", "Annotation: Rfam RNA search", "bool",
          "Also search Rfam for structured non-coding RNAs (riboswitches, ribozymes, tRNAs). "
          "Off by default: on cloning vectors it rarely adds a feature (its usual hit, RNAI, "
          "is already named as part of the ori) and it is the slowest part of annotation, up "
          "to a minute on an insert that folds into hairpins. Turn it on for RNA constructs.",
          section="Report"),
    Field("report_base_support", "Base-support viewer", "bool",
          "The Sanger-style per-base read-support / chromatogram viewer. Off hides it; the "
          "read checks behind the verdict still run.", section="Report"),
    Field("support_max_depth", "Base-support depth limit (×)", "float",
          "The viewer counts reads spread across the whole run (in a fixed order) until its "
          "depth reaches about this, instead of every read, and says so on the viewer. Deep "
          "barcodes (5,000-20,000×) otherwise spend most of this step re-aligning reads that "
          "don't change what is shown. Default 2000; 0 = unlimited (every read). Display "
          "only: the read checks never use fewer than 2,000×, so it never changes the "
          "sequence or the verdict.", section="Report",
          minimum=0, maximum=100_000),
    Field("cut_site", "Linearisation: cut site or enzyme", "str",
          "Measure how much of each sample was cut (linearised) at this site: an enzyme's name, "
          "such as BsaI or EcoRI, or the site's 5 to 30 bases (A, C, G and T), as EPI2ME's "
          "cut_site. The site is found on the delivered sequence, on both strands and across "
          "base 1. The reads ending at the site are set against the reads running through it, "
          "and the report shows the share in a Linearisation section. Information only: it "
          "changes no verdict. Empty (the default) measures nothing. A sample sheet's "
          "cut_site column wins for its sample.", section="Report", cast=_cut_site,
          placeholder="none (e.g. BsaI or GGTCTC)"),
    Field("assembler", "Assembler", "choice",
          "Primary assembly backend for each subsample: miniasm (miniasm+minipolish, the "
          "default; on the benchmark it reproduced more clones than Flye in about a quarter of "
          "the time) or Flye. Canu is offered only where the canu binary is installed. The "
          "fallback assembler below still applies when this one fails.",
          choices=("flye", "miniasm", "canu")),
    Field("fallback_assembler", "Fallback assembler", "choice",
          "Assembler tried when the primary produces no assembly at all, or none matching the "
          "size the reads show: Flye, miniasm or (where installed) Canu; 'none' disables the "
          "fallback. It fires only on failure, so the common path is unchanged.",
          choices=("flye", "miniasm", "canu", "none")),
    Field("read_consensus_enabled", "Read-guided draft (when assembly fails)", "bool",
          "Build the draft from the full-length reads themselves (an abPOA consensus of the "
          "oriented reads; refine and Medaka then finish it and the size check re-tests it). "
          "Used when the assemblers can't produce an on-size contig, and when the replicate "
          "assemblies show a long repeat collapsed to one copy. An off-size result stays a "
          "size conflict, so it never ships a collapsed length. On by default."),
    Field("read_consensus_min_reads", "Read-guided draft: min full-length reads", "int",
          "Minimum full-length reads required before the read-guided consensus is attempted "
          "(default 10).",
          minimum=3, maximum=10_000),
    Field("read_consensus_min_fraction", "Read-guided draft: min full-length fraction", "float",
          "The full-length reads must also be at least this fraction of all reads (default "
          "0.15) before the read-guided consensus is attempted.",
          minimum=0, maximum=0.9),
    Field("target_coverage", "Target coverage (×)", "float",
          "Fold depth each subsample is downsampled to (0 = keep all). The consensus-depth "
          "FAIL follows it unless the QC 'Minimum consensus depth' is set.",
          **_qc_range("target_coverage")),
    Field("min_coverage_frac", "Assemble from (share of target coverage)", "float",
          "Assemble a barcode once its plasmid-length reads reach this share of the target "
          "coverage (default 0.4, so 24× of a 60× target). QC still holds the consensus to "
          "the target coverage, so a sample between the two FAILs on depth: it gets a "
          "sequence to check instead of none.",
          minimum=0.2, maximum=1),
    Field("subsamples", "Subsamples per batch", "int",
          "How many independent subsamples to assemble per adaptive round. At least 2, so "
          "the replicate assemblies can be compared.",
          minimum=2, maximum=24),
    Field("max_subsamples", "Max subsamples", "int",
          "Adaptive cap - stop drawing once this many are assembled. Below the "
          "subsamples per batch, the first batch is this many.",
          minimum=2, maximum=48),
    Field("min_quality", "Min read quality (Q)", "float",
          "Reads below this mean quality are filtered before assembly.",
          minimum=0, maximum=40),
    Field("reconcile_tolerance", "Reconcile tolerance", "float",
          "Relative length tolerance for two subsamples to count as the same size.",
          minimum=0, maximum=0.1),
    Field("size_anchor_tol", "Size-anchor tolerance", "float",
          "How close a cluster must be to the expected size to be size-concordant.",
          minimum=0, maximum=0.2),
    Field("length_bias", "Length bias", "float",
          "Soft preference for longer reads in the draw (0 = uniform).",
          minimum=0, maximum=4),
    Field("hard_retry", "Hard retry on size conflict", "bool",
          "One extra high-coverage attempt when no cluster matches the expected size."),
    Field("two_pass_sketch", "Two-pass sketch re-depth", "bool",
          "Opt-in: a cheap miniasm sketch estimates the plasmid length, then the pool draw "
          "is re-depthed to a fixed coverage of that length before assembly (self-calibrates "
          "coverage, helps repeats). Costs one extra assembly; off by default."),
    Field("sketch_redepth_coverage", "Two-pass re-depth coverage (×)", "float",
          "When two-pass sketch is on, re-depth the pool draw to this fold-coverage of the "
          "sketch length before assembly (default 100).",
          minimum=20, maximum=1_000),
    Field("medaka_model", "Medaka model", "choice",
          "Polishing model used only when methylation-aware polishing is off; 'auto' lets "
          "Medaka choose from the read headers. Only the models installed on this server are "
          "offered."),
    Field("medaka_bacteria", "Methylation-aware polishing", "bool",
          "PlasValidate reads the basecalling model from the read headers. sup reads (and reads "
          "whose headers don't name one) are polished with Medaka's bacterial methylation "
          "model, which fixes Dam/Dcm-context miscalls and single-base homopolymer errors plain "
          "models leave in. hac reads are polished with their own hac model (see the hac "
          "setting below). On by default; overrides the Medaka model above. Needs Medaka "
          ">= 2.0."),
    Field("polish_hac_hybrid", "hac reads: also polish with the bacterial model", "bool",
          "For hac reads only: polish with the matching hac model and also with the bacterial "
          "methylation model, and combine the two strand by strand (a homopolymer length "
          "changes only when reads of both strands back the change). On the 384 hac benchmark "
          "clones it raised exact sequences from 343 to 352 with none lost, at about twice the "
          "polishing time for hac samples. sup reads are unaffected. On by default."),
    Field("medaka_max_depth", "Medaka depth limit (×)", "float",
          "Hand Medaka an even sample of about this fold-depth of the draft (default 400) "
          "instead of every read. A plasmid run is thousands of × deep and the polished "
          "consensus stops changing well below that, so the surplus is alignment time for "
          "nothing. Between 50 and 1000 on this server."),
    Field("medaka_timeout", "Polishing timeout (s)", "int",
          "Wall-clock cap in seconds on each Medaka pass (default 600). On timeout the pass is "
          "stopped and the sample FAILs, with the un-polished draft delivered and named as "
          "such. Between 60 and 600 on this server."),
    Field("flye_timeout", "Assembly timeout (s)", "int",
          "Wall-clock cap in seconds on each assembly, whichever assembler runs (default 600). "
          "A pathological read set can wedge an assembler for hours; on timeout it is killed "
          "and treated as no-assembly. Between 60 and 1800 on this server."),
    Field("flye_max_gb", "Assembly memory cap (GB)", "float",
          "Memory cap in GB (address space) on each assembly, whichever assembler runs. A "
          "pathological read set can drive an assembler to tens of GB (one benchmark barcode "
          "took Flye to ~46 GB) and OOM-kill the whole batch; with a cap the runaway is "
          "treated as no-assembly, like the timeout. Default 16; between 1 and 16 on this "
          "server."),
    Field("min_plasmid_size", "Min plasmid size (bp)", "int",
          "Skip barcodes whose predicted size is below this.",
          minimum=100, maximum=100_000),
    Field("refine_min_agreement", "Consensus agreement floor", "float",
          "A consensus base 'agrees' when at least this fraction of the covering reads "
          "support it. Drives the read-anchored consensus + the agreement diagram.",
          **_qc_range("refine_min_agreement")),
    Field("align_min_mapq", "Read alignment min MAPQ", "int",
          "Min mapping quality for a read to count toward the consensus / support pileup. "
          "0 = keep all (MAPQ is unreliable on the doubled circular reference). The consensus "
          "depth and agreement checks are measured on these reads.",
          **_qc_range("align_min_mapq")),
    Field("align_min_identity", "Read alignment min identity", "float",
          "Min matched-bases / alignment-length for a read to count toward the consensus. "
          "The consensus depth and agreement checks are measured on these reads.",
          **_qc_range("align_min_identity")),
    Field("align_min_read_frac", "Read alignment min read fraction", "float",
          "Min fraction of the read that must align for it to count toward the consensus. "
          "The consensus depth and agreement checks are measured on these reads.",
          **_qc_range("align_min_read_frac")),
    Field("refine_selection", "Consensus read choice", "choice",
          "Which reads the read-anchored consensus realigns. Whole-plasmid reads first (the "
          "default): reads 0.9-1.1× the draft length come first, in a fixed random order (a "
          "hash of each read's name), filled to the reads-per-strand figure on each strand, so "
          "the result doesn't depend on the order the basecaller wrote the reads. First reads "
          "in the file: the reads in file order, up to the max consensus coverage, as before "
          "1.0.", choices=("v3", "file"),
          choice_labels=(("v3", "Whole-plasmid reads first, both strands"),
                         ("file", "First reads in the file"))),
    Field("refine_strand_x", "Consensus reads per strand (×)", "float",
          "With whole-plasmid reads first: how many × of aligned bases the consensus takes from "
          "each strand (default 600, so about 1,200× in all). More costs time without changing "
          "any benchmark result; fewer makes close homopolymer calls less stable. Between 50 "
          "and 1,200 on this server."),
    Field("refine_use_all_reads", "Consensus: reads of any length", "bool",
          "Let the consensus use reads of any length, not only those 0.8-1.5× the plasmid. The "
          "consensus depth and agreement checks are measured on these reads. On by default."),
    Field("refine_max_coverage", "Max consensus coverage, first-reads choice (×)", "float",
          "Only used when the consensus read choice is 'First reads in the file': cap the "
          "consensus at this fold-coverage of the draft (default 1000). 0 = no cap.",
          **_qc_range("refine_max_coverage")),
    Field("het_enabled", "Mixed-clone detection", "bool",
          "Fail a prep holding two versions of the plasmid (co-segregating minority SNPs) "
          "instead of averaging them into one confident-but-wrong consensus, and fail a sample "
          "when more than 10% of its plasmid-length reads come from a second, different "
          "plasmid. On by default."),
    Field("het_purity", "Mixed-clone purity threshold", "float",
          "Flag a sample 'mixed' when the majority species' purity drops below this (default 0.90 "
          "= a second population above ~10%). Above 0.5: the second population is the "
          "minority, so it can't be more than half the reads.",
          **_qc_range("het_purity")),
    Field("het_min_variable", "Mixed-clone min variable sites", "int",
          f"Minimum co-segregating variable positions required to call a sample mixed (default "
          f"and lowest {HET_MIN_SITES}). The check needs reads that cover at least "
          f"{HET_MIN_SITES} such positions to tell two plasmids from basecalling error, so a "
          "mixture of two versions differing at only 1 or 2 bases isn't caught here.",
          **_qc_range("het_min_variable")),
    Field("structural_enabled", "Structural-variant verdict", "bool",
          "Flag large deletions/insertions carried by a subpopulation of reads (a recombinant "
          "the consensus averaged away), reported with an approximate breakpoint and fraction. "
          "On by default."),
    Field("structural_min_fraction", "Structural-variant min fraction", "float",
          "A structural variant must be carried by at least this fraction of reads to be called "
          "(default 0.15). At most 0.5: a variant in more than half the reads is in the "
          "consensus itself.",
          **_qc_range("structural_min_fraction")),
    Field("structural_min_len", "Structural-variant min length (bp)", "int",
          "Only insertions and deletions at least this long count toward a structural variant "
          "(default 50); shorter ones are the per-base checks' business.",
          **_qc_range("structural_min_len")),
    Field("ecoli_split", "E. coli share of non-plasmid reads", "bool",
          "Split the report's non-plasmid reads into E. coli (mapped to the bundled K-12 MG1655 "
          "genome) and other DNA. Informative only: it never changes a verdict. On by "
          "default."),
    Field("support_min_identity", "Read-check min identity", "float",
          "Reads less alike than this (0–1) are left out of the base-support viewer and of the "
          "read checks: most reads disagree, mixed clone and structural variant. Default 0.7, "
          "looser than the consensus's own. Lowering it can hide a mixture or structural "
          "variant.",
          **_qc_range("support_min_identity")),
    Field("support_min_read_frac", "Read-check min read fraction", "float",
          "Reads aligned over less than this fraction of their length (0–1) are left out of "
          "the base-support viewer and the read checks. Default 0.4. Lowering it can hide a "
          "mixture or structural variant.",
          **_qc_range("support_min_read_frac")),
    Field("canonical_rotation", "Canonical rotation (reference-free)", "bool",
          "With no reference supplied, rotate each plasmid so its origin of replication starts "
          "at base 1 on the forward strand (or into a fixed sequence-based frame when no origin "
          "is recognised), so the same plasmid is written the same way on every run. Ignored "
          "when a reference is given (it rotates to the reference instead). On by default."),
    Field("repolish", "Rotate-then-repolish", "bool",
          "After rotation, run one more Medaka pass over the rotated sequence. Off by default: "
          "the first pass already polishes the circular seam, and in testing a second pass "
          "changed no base while doubling the polishing time."),
    # -- QC verdict thresholds (QC section) --------------------------------
    Field("qc_predict_size_warn", "Size-vs-prediction WARN", "float",
          "WARN when the assembly length differs from the read-length prediction by more "
          "than this fraction (e.g. reads predict 1.3 kb, assembly is 10 kb).", section="QC",
          **_qc_range("qc_predict_size_warn")),
    Field("qc_size_window_lo", "Expected-size window (low ×)", "float",
          "FAIL when the assembly length is below expected_size × this.", section="QC",
          **_qc_range("qc_size_window_lo")),
    Field("qc_size_window_hi", "Expected-size window (high ×)", "float",
          "FAIL when the assembly length is above expected_size × this.", section="QC",
          **_qc_range("qc_size_window_hi")),
    Field("qc_min_agree_columns", "Min agreeing columns", "float",
          "FAIL when fewer than this fraction of consensus columns clear the agreement "
          "floor - the reads don't broadly support the consensus.", section="QC",
          **_qc_range("qc_min_agree_columns")),
    Field("qc_disable_tandem_fail", "Disable tandem-repeat FAIL", "bool",
          "When on, don't FAIL an assembly made of near-identical copies of one sequence: "
          "neither a concatemer (the reads show whole molecules of the single unit) nor a "
          "duplicated molecule (the reads show the doubled length, as a collapsed repeat "
          "doubled by the assembler also does). Leave off to flag them.", section="QC"),
    Field("qc_min_consensus_depth", "Minimum consensus depth (×)", "float",
          "FAIL when fewer reads than this support the consensus (its read-anchored depth). "
          "0 = the target coverage, or 60× when the target is 0 (keep every read).",
          section="QC", **_qc_range("qc_min_consensus_depth")),
    # Read support is failed on consensus DEPTH, not on an aligned-read fraction: the reads
    # that align to the consensus must reach the minimum consensus depth above. A low
    # aligned fraction is fine; too little depth from the aligned reads is the failure.
]
# The heading each Pipeline setting sits under, then the list in section and heading order
# (within a heading, the order above).
_GROUP_OF = {
    **dict.fromkeys(("min_quality", "target_coverage", "min_coverage_frac", "subsamples",
                     "max_subsamples", "length_bias", "min_plasmid_size"), "Reads and sampling"),
    **dict.fromkeys(("assembler", "fallback_assembler", "reconcile_tolerance",
                     "size_anchor_tol", "hard_retry", "two_pass_sketch",
                     "sketch_redepth_coverage", "read_consensus_enabled",
                     "read_consensus_min_reads", "read_consensus_min_fraction",
                     "flye_timeout", "flye_max_gb"), "Assembly"),
    **dict.fromkeys(("refine_selection", "refine_strand_x", "refine_max_coverage",
                     "refine_use_all_reads", "refine_min_agreement", "align_min_mapq",
                     "align_min_identity", "align_min_read_frac"), "Consensus"),
    **dict.fromkeys(("medaka_bacteria", "polish_hac_hybrid", "medaka_model",
                     "medaka_max_depth", "medaka_timeout", "repolish"), "Polishing"),
    **dict.fromkeys(("het_enabled", "het_purity", "het_min_variable", "structural_enabled",
                     "structural_min_fraction", "structural_min_len", "support_min_identity",
                     "support_min_read_frac", "ecoli_split"), "Read checks"),
    "canonical_rotation": "Orientation",
}
FIELDS = [replace(f, group=_GROUP_OF.get(f.key, "")) if f.section == "Pipeline" else f
          for f in FIELDS]
FIELDS.sort(key=lambda f: (SECTIONS.index(f.section),
                           GROUPS.index(f.group) if f.group in GROUPS else -1))
FIELDS_BY_KEY = {f.key: f for f in FIELDS}

# keys that are real PipelineConfig dataclass fields (merge target)
def _pipeline_field_names() -> set[str]:
    from validation_engine.config import PipelineConfig
    return {f.name for f in dc_fields(PipelineConfig)}


# Choices that need an optional tool on the server, and the executable that must be on PATH.
_CHOICE_NEEDS = {"canu": "canu"}


# Asked in Medaka's own interpreter, as polish asks it to resolve a model (Medaka is a
# tool of the environment, not a dependency of this package): its model names and the
# directories it keeps model files in.
@functools.lru_cache(maxsize=1)
def _medaka_catalogue() -> tuple[tuple[str, ...], tuple[str, ...]]:
    """(Medaka's model names, its model stores), or two empty tuples without Medaka."""
    from validation_engine import medaka_models
    cat = medaka_models.catalogue()      # one call in Medaka's Python, shared with the engine
    if cat is None:
        if medaka_models.medaka_python():
            log.warning("could not list Medaka's models; offering only the default")
        return (), ()
    return cat.known, cat.stores


def installed_medaka_models() -> tuple[str, ...]:
    """The Medaka consensus models whose files are in one of Medaka's model stores on this
    server, by Medaka's own list of model names (what ``medaka tools list_models`` offers),
    less the variant-calling ones. Medaka takes any existing path as a model file, so the
    form offers only these names. Without Medaka to ask, only the engine's default model."""
    import os
    from validation_engine.config import PipelineConfig
    names, stores = _medaka_catalogue()
    if not names:
        return (PipelineConfig().medaka_model,)
    files: set[str] = set()
    for store in stores:
        try:
            files.update(os.listdir(store))
        except OSError:
            continue
    # a model's file is <name><suffix>, every suffix starting "_model" (_model_pt.tar.gz);
    # a variant-calling model is for medaka_variant, not the consensus polish
    return tuple(m for m in names if "_variant" not in m
                 and any(f.startswith(m + "_model") for f in files))


# Choices read from the server at the time they are offered, not fixed in FIELDS.
_DYNAMIC_CHOICES: dict[str, Callable[[], tuple[str, ...]]] = {
    "medaka_model": lambda: ("auto", *installed_medaka_models()),
}


def available_choices(field: Field) -> tuple[str, ...]:
    """The choices this server can actually run: an option whose tool isn't installed (Canu)
    or a Medaka model that isn't is neither offered nor accepted."""
    import shutil
    if field.key in _DYNAMIC_CHOICES:
        return _DYNAMIC_CHOICES[field.key]()
    return tuple(c for c in field.choices
                 if c not in _CHOICE_NEEDS or shutil.which(_CHOICE_NEEDS[c]))


def value_range(field: Field) -> tuple:
    """(lowest, highest) a numeric setting may be set to: the server's limits where it has
    them (PORTAL_LIMITS), else the field's own range."""
    if field.key in PORTAL_LIMITS:
        return PORTAL_LIMITS[field.key]
    return field.minimum, field.maximum


def _num(v) -> str:
    """A bound as the form's message shows it: 1,000,000, 0.5."""
    return f"{int(v):,}" if float(v).is_integer() else f"{v:g}"


def range_text(field: Field) -> str:
    """'between 0.6 and 0.99', or '0 or between 20 and 10,000' for a setting whose 0 has a
    meaning of its own: what the form says a setting may be."""
    lo, hi = value_range(field)
    span = f"between {_num(lo)} and {_num(hi)}"
    return f"{_num(field.off_value)} or {span}" if field.off_value is not None else span


def help_text(field: Field) -> str:
    """A setting's help on the form, ending with the values it may take (a server limit's
    help already says its own)."""
    if field.kind not in ("int", "float") or field.key in PORTAL_LIMITS:
        return field.help
    return f"{field.help} Allowed: {range_text(field)}."


def coerce(field: Field, raw: str):
    """Parse a form string into the field's type, or None to unset. Raises ValueError, with
    the field named, for anything the server wouldn't run: a non-number, a number outside the
    portal's limits (PORTAL_LIMITS), or a choice that isn't offered."""
    raw = (raw or "").strip()
    if field.kind == "bool":
        return raw.lower() in ("1", "true", "on", "yes")
    if raw == "":
        return None
    if field.kind in ("int", "float"):
        try:
            v = float(raw)
        except ValueError:
            raise ValueError(f"{field.label}: expected a number, got '{raw}'.")
        # Reject nan/inf: for int, int(float('inf')) raises OverflowError (an uncaught 500);
        # for float, nan/inf would silently poison the run (e.g. inf coverage / nan window).
        if not math.isfinite(v):
            raise ValueError(f"{field.label}: expected a finite number")
        if field.kind == "int" and not v.is_integer():
            raise ValueError(f"{field.label}: must be a whole number.")
        lo, hi = value_range(field)
        where = " on this server" if field.key in PORTAL_LIMITS else ""
        if not lo <= v <= hi and v != field.off_value:   # every numeric field has both
            raise ValueError(f"{field.label}: must be {range_text(field)}{where}.")
        return int(v) if field.kind == "int" else v
    if field.kind == "choice":
        offered = available_choices(field)
        if raw not in offered:
            # never echo the value back: a model name may be a path
            raise ValueError(f"{field.label}: that choice isn't available on this server "
                             f"(choose from {', '.join(offered)}).")
    if field.cast is not None:          # a text setting the engine checks (the cut site)
        try:
            return field.cast(raw)
        except ValueError as exc:
            raise ValueError(f"{field.label}: {exc}.") from None
    return raw          # str / choice


def overrides_of(config: "models.Configuration") -> dict:
    try:
        return json.loads(config.settings_json or "{}")
    except (ValueError, TypeError):
        return {}


def merge_pipeline_config(config: "models.Configuration | None", *, threads: int):
    """Build a ``PipelineConfig`` = engine defaults + ``PORTAL_DEFAULTS`` + this config's
    overrides + threads.

    Only keys that are genuine PipelineConfig fields are applied (so a forward-looking key the
    engine does not yet have is safely ignored until it grows that field).
    """
    from validation_engine.config import PipelineConfig

    kw: dict = {"threads": threads, **PORTAL_DEFAULTS}
    if config is not None:
        valid = _pipeline_field_names()
        stored = builtin_overrides(config) if config.builtin else overrides_of(config)
        for k, v in stored.items():
            if k in valid and v is not None:
                kw[k] = v
    # A Medaka model saved before the form offered only the installed ones runs the default:
    # Medaka takes any existing path as a model file.
    if "medaka_model" in kw and kw["medaka_model"] not in available_choices(
            FIELDS_BY_KEY["medaka_model"]):
        del kw["medaka_model"]
    # A value saved before its setting had a range, or before the range narrowed, runs at
    # the nearest end of it: outside it a threshold switches its check off or breaks the run.
    # One that isn't a number at all runs the default. Either is logged.
    name = getattr(config, "name", None)
    for key in list(kw):
        f = FIELDS_BY_KEY.get(key)
        if f is None or f.kind not in ("int", "float") or key in PORTAL_LIMITS:
            continue
        v = kw[key]
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
            log.warning("configuration %r: %s=%r is not a number, so the run uses the "
                        "default", name, key, v)
            del kw[key]
            continue
        lo, hi = value_range(f)
        if lo <= v <= hi or v == f.off_value:
            continue
        held = min(max(v, lo), hi)
        held = int(round(held)) if f.kind == "int" else float(held)
        log.warning("configuration %r: %s=%r is outside %s-%s, so the run uses %s",
                    name, key, v, _num(lo), _num(hi), _num(held))
        kw[key] = held
    # The safety caps hold whatever a configuration stored, including values saved before
    # the form checked them: a configuration can lower a cap, never lift or disable it.
    for key, (lo, hi) in PORTAL_LIMITS.items():
        v = kw.get(key)
        if isinstance(v, (int, float)) and not isinstance(v, bool):
            v = hi if v <= 0 else min(max(v, lo), hi)
            kw[key] = type(hi)(v)
    return PipelineConfig(**kw)


def resolve_for_sample(sample: "models.Sample", db: Session) -> "models.Configuration | None":
    """The configuration governing a sample: its own, else the default."""
    if sample.configuration is not None:
        return sample.configuration
    return get_default(db)


def resolve_approx_size(sample: "models.Sample", config: "models.Configuration | None") -> int | None:
    """Expected plasmid size for a sample: its own, else the config's default."""
    if sample.approx_size:
        return sample.approx_size
    return config.default_approx_size if config is not None else None


# --------------------------------------------------------------------------- #
# CRUD
# --------------------------------------------------------------------------- #
def builtin_overrides(config: "models.Configuration") -> dict:
    """A built-in configuration's settings: always the engine preset's, never the row's (the
    row only names it), so each release runs its own Fast."""
    from validation_engine.config import preset_values
    try:
        return preset_values(config.builtin)
    except ValueError:                   # a built-in this release doesn't know: the default
        return {}


def builtin_settings(key: str) -> dict:
    """The settings built-in *key* changes from the default, as the configuration page shows
    them (the engine preset less ``preset`` itself and what the portal sets server-wide)."""
    from validation_engine.config import preset_values
    return {k: v for k, v in preset_values(key).items() if k not in ("preset", "compress")}


def builtin_config(db: Session, key: str = "fast") -> "models.Configuration":
    """The built-in configuration *key* (an engine preset), made on first use."""
    row = db.query(models.Configuration).filter(models.Configuration.builtin == key).first()
    if row is not None:
        return row
    row = models.Configuration(owner_id=None, lab_id=None, name=BUILTIN_CONFIGS[key],
                               builtin=key, settings_json=json.dumps(builtin_settings(key)))
    db.add(row)
    try:
        db.commit()
    except IntegrityError:               # another worker made it at the same moment
        db.rollback()
        row = db.query(models.Configuration).filter(models.Configuration.builtin == key).one()
    return row


# How the configuration page names the settings a built-in changes that it doesn't offer one by
# one (they have no field of their own), and how it shows their values.
_BUILTIN_ONLY_LABELS = {
    "support_check_depth": "Read-check depth (×)",
    "annotate_fast": "Annotation: pLannotate fast mode",
    "het_coseg": "Minority-clone test",
    "second_plasmid": "Second plasmid's own assembly",
}


def builtin_notes(key: str) -> dict:
    """What the configuration page says about built-in *key*: what it gives up, the checks it
    doesn't run, and each setting it changes as (label, the default's value, its value)."""
    from validation_engine.config import PRESET_GIVES_UP, PRESET_NOT_RUN, PipelineConfig
    base = PipelineConfig()

    def shown(x, f):
        if isinstance(x, bool):
            return "On" if x else "Off"
        if isinstance(x, (int, float)):
            return _num(x)
        return f.label_of(x) if f is not None else str(x)

    changes = []
    for k, v in builtin_settings(key).items():
        f = FIELDS_BY_KEY.get(k)
        label = f.label if f is not None else _BUILTIN_ONLY_LABELS.get(k, k)
        changes.append((label, shown(getattr(base, k), f), shown(v, f)))
    return {"gives_up": PRESET_GIVES_UP.get(key, ""),
            "not_run": [words for _k, words in PRESET_NOT_RUN.get(key, ())],
            "changes": changes}


def builtin_configs(db: Session) -> list["models.Configuration"]:
    """Every built-in configuration (Fast), in the order offered after Default."""
    return [builtin_config(db, key) for key in BUILTIN_CONFIGS]


def preset_note(preset: "str | None") -> str:
    """What the run page says about a sample run with a preset other than the default: its
    name and the checks it did not run, or "" for the default."""
    from validation_engine.config import PRESET_LABELS, PRESET_NOT_RUN
    if not preset or preset == "default":
        return ""
    name = PRESET_LABELS.get(preset, preset)
    checks = [words for _key, words in PRESET_NOT_RUN.get(preset, ())]
    return (f"Run with the {name} preset, quicker and less thorough than Default"
            + (f". Not run ({name}): " + ", ".join(checks) if checks else "") + ".")


def get_default(db: Session) -> "models.Configuration | None":
    """There is no editable default any more - the default is the engine's hardcoded
    ``PipelineConfig`` (see :func:`engine_defaults`), applied to any sample without an
    assigned config. Always None."""
    return None


def owns_config(db: Session, config_id: "int | None", user: "models.User", *,
                manage: bool = False) -> bool:
    """True if *user* may use config *config_id* on a sample (its owner, a superuser, or a
    member of the lab it is saved to); with *manage* (edit or delete it), a lab member must be
    a manager."""
    if not config_id:
        return False
    from . import labs
    cfg = db.get(models.Configuration, config_id)
    if cfg is not None and cfg.builtin:              # every user's to use, no one's to change
        return user is not None and not manage
    return cfg is not None and labs.may(db, user, cfg.owner_id, cfg.lab_id, manage=manage)


def ensure_builtin_configs(db: Session, owner_id: "int | None") -> None:
    """Seed this user's built-in presets (see BUILTIN_PRESETS) if they don't have them.

    Matched by NAME, so editing one keeps your version, but deleting it brings the stock
    preset back next time the configurations are listed. Rename it to keep it gone."""
    if owner_id is None:
        return
    from sqlalchemy import func
    _retire_legacy_presets(db, owner_id)
    have = {n.lower() for (n,) in db.query(models.Configuration.name)
            .filter(models.Configuration.owner_id == owner_id).all()}
    for name, (overrides, notes) in BUILTIN_PRESETS.items():
        if name.lower() in have:
            continue
        try:
            create_config(db, owner_id, name, overrides, None, notes)
        except (ValueError, IntegrityError):        # raced with another worker
            db.rollback()


def _retire_legacy_presets(db: Session, owner_id: int) -> None:
    """Take a preset the portal no longer offers out of this user's list. A copy still exactly
    as seeded and assigned to no sample is deleted; one the user edited or used is theirs, so
    it is kept and renamed, since its old name now belongs to a built-in."""
    rows = (db.query(models.Configuration)
            .filter(models.Configuration.owner_id == owner_id).all())
    changed = False
    for cfg in rows:
        stock = LEGACY_PRESETS.get((cfg.name or "").strip().lower())
        if stock is None:
            continue
        if overrides_of(cfg) == stock and not cfg.samples:
            db.delete(cfg)
        else:
            cfg.name = cfg.name.strip() + LEGACY_SUFFIX
        changed = True
    if changed:
        db.commit()


def list_configs(db: Session, owner_id: "int | None" = None,
                 all_users: bool = False, lab_ids=()) -> list["models.Configuration"]:
    """A user's own configurations and those saved to their labs (``lab_ids``), or everyone's
    for a superuser. The built-in default is NOT a row - it's rendered separately as
    read-only."""
    from sqlalchemy import or_
    q = db.query(models.Configuration).filter(models.Configuration.builtin.is_(None))
    if not all_users:
        mine = models.Configuration.owner_id == owner_id
        q = q.filter(or_(mine, models.Configuration.lab_id.in_(list(lab_ids))) if lab_ids
                     else mine)
    return q.order_by(models.Configuration.name).all()


def get_by_name(db: Session, name: str, owner_id: "int | None" = None) -> "models.Configuration | None":
    """Look up one of *owner_id*'s configurations by name (case-insensitive), for sample-sheet
    imports. 'default'/'' resolves to None → the built-in engine default, and 'fast' to the
    built-in Fast (it meant the default before 1.3.1)."""
    name = (name or "").strip()
    if name.lower() in BUILTIN_CONFIGS:
        return builtin_config(db, name.lower())
    if not name or name.lower() in RESERVED_NAMES:
        return None
    from sqlalchemy import func
    return (db.query(models.Configuration)
            .filter(models.Configuration.owner_id == owner_id,
                    func.lower(models.Configuration.name) == name.lower()).first())


def config_name_for_sample(sample: "models.Sample") -> str:
    """The config name to write into a downloaded sample sheet (blank → built-in default)."""
    cfg = sample.configuration
    return "" if cfg is None else cfg.name


def engine_defaults() -> dict:
    """The value a portal run uses for every editable field (the engine default, or the
    portal's own where ``PORTAL_DEFAULTS`` sets one), so the Default config can carry the
    full concrete settings (not an empty override set) and new configs can clone a
    complete starting point."""
    from validation_engine.config import PipelineConfig
    pc = PipelineConfig()
    out: dict = {}
    for f in FIELDS:
        if f.key in PORTAL_DEFAULTS:
            out[f.key] = PORTAL_DEFAULTS[f.key]
        elif hasattr(pc, f.key):
            out[f.key] = getattr(pc, f.key)
    return out


def ensure_default() -> None:
    """Make the built-in configurations' rows (Fast) if they are missing. The default itself
    is the engine's hardcoded ``PipelineConfig``, not a row, so there is nothing to seed for
    it. ``init_db`` calls this on every start."""
    from .db import SessionLocal
    with SessionLocal() as db:
        builtin_configs(db)


def default_prefill(db: Session) -> tuple[dict, "int | None"]:
    """Starting values for a NEW config = a clone of the built-in engine default."""
    return engine_defaults(), None


def _clean_overrides(raw: dict) -> str:
    """Keep only known field keys with non-None values; serialise to JSON."""
    out = {}
    for f in FIELDS:
        if f.key in raw and raw[f.key] is not None:
            out[f.key] = raw[f.key]
    return json.dumps(out)


def create_config(db: Session, owner_id: int, name: str, overrides: dict,
                  default_approx_size: int | None, notes: str | None) -> "models.Configuration":
    from sqlalchemy import func
    name = (name or "").strip()
    if not name:
        raise ValueError("Configuration needs a name.")
    if name.lower() in RESERVED_NAMES:
        raise ValueError(f"'{name}' is reserved for a built-in configuration.")
    dup = (db.query(models.Configuration)
           .filter(models.Configuration.owner_id == owner_id,
                   func.lower(models.Configuration.name) == name.lower()).first())
    if dup is not None:
        raise ValueError(f"You already have a configuration named '{name}'.")
    cfg = models.Configuration(
        owner_id=owner_id, name=name, settings_json=_clean_overrides(overrides),
        default_approx_size=default_approx_size, notes=(notes or None),
    )
    db.add(cfg)
    db.commit()
    return cfg


def update_config(db: Session, config_id: int, *, name: str | None, overrides: dict,
                  default_approx_size: int | None, notes: str | None) -> "models.Configuration":
    cfg = db.get(models.Configuration, config_id)
    if cfg is None:
        raise ValueError("Configuration not found.")
    if cfg.builtin:
        raise ValueError(f"{cfg.name} is a built-in configuration and can't be changed.")
    if name:
        nm = name.strip()
        if nm.lower() in RESERVED_NAMES:
            raise ValueError(f"'{nm}' is reserved for a built-in configuration.")
        # Reject a name already taken by another of this owner's configs (case-insensitive),
        # mirroring create_config. models.Configuration.name has no unique constraint, so the
        # IntegrityError guard below never fires on a collision - this pre-check is what
        # actually prevents duplicate names (and the non-deterministic get_by_name they cause).
        from sqlalchemy import func
        dup = (db.query(models.Configuration)
               .filter(models.Configuration.owner_id == cfg.owner_id,
                       models.Configuration.id != cfg.id,
                       func.lower(models.Configuration.name) == nm.lower()).first())
        if dup is not None:
            raise ValueError(f"You already have a configuration named '{nm}'.")
        cfg.name = nm
    cfg.settings_json = _clean_overrides(overrides)
    cfg.default_approx_size = default_approx_size
    cfg.notes = (notes or None)
    try:
        db.commit()
    except IntegrityError:
        db.rollback()
        raise ValueError("That name is already taken.")
    return cfg


def delete_config(db: Session, config_id: int) -> None:
    cfg = db.get(models.Configuration, config_id)
    if cfg is None:
        return
    if cfg.is_default:
        raise ValueError("The default configuration can't be deleted.")
    if cfg.builtin:
        raise ValueError(f"{cfg.name} is a built-in configuration and can't be deleted.")
    # detach any samples using it (they fall back to the default)
    for s in list(cfg.samples):
        s.configuration_id = None
    db.delete(cfg)
    db.commit()


def bulk_set_config(db: Session, sample_ids: list[int], config_id: int | None) -> int:
    """Assign a configuration (or None → default) to the given samples."""
    if not sample_ids:
        return 0
    q = db.query(models.Sample).filter(models.Sample.id.in_(sample_ids))
    n = q.update({models.Sample.configuration_id: config_id}, synchronize_session=False)
    db.commit()
    return n
