"""Named pipeline configurations - create, edit, assign to samples, and merge.

A ``Configuration`` row stores only the knobs it overrides (as JSON); at run time the
worker merges those over the engine's ``PipelineConfig`` defaults. One row is the
editable **default**, applied to any sample without an explicit assignment. Fields are
declared once in ``FIELDS`` and drive both validation here and the form in the UI.
"""

from __future__ import annotations

import json
import logging
import math
from dataclasses import dataclass, fields as dc_fields
from typing import Any, Callable

from sqlalchemy.exc import IntegrityError
from sqlalchemy.orm import Session

from validation_engine.config import HET_MIN_SITES

from . import models

log = logging.getLogger("plasvalidate")

# The one built-in configuration: the engine's hardcoded PipelineConfig, shown as a read-only
# non-row. The Fast/Thorough A/B found no setting worth a second one. "Fast", its name before
# release (and the old 3-subsample preset's before that), is reserved too and resolves to it,
# so an older sample sheet naming it still works and nothing else can be mistaken for it.
DEFAULT_NAME = "Default"
RESERVED_NAMES = {DEFAULT_NAME.lower(), "fast"}

# Built-in starting points seeded for each user (editable and deletable like any other
# configuration). None: the default is the only built-in.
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
# 2 h job timeout for two passes per candidate size. One benchmark barcode drove Flye to
# ~46 GB, enough to take the host down.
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


# Config screen sections, in display order.
SECTIONS = ["Report", "Pipeline", "QC"]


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
    Field("report_base_support", "Base-support viewer", "bool",
          "The Sanger-style per-base read-support / chromatogram viewer. Off hides it; the "
          "read checks behind the verdict still run.", section="Report"),
    Field("support_max_depth", "Base-support depth limit (×)", "float",
          "The viewer counts an even sample of reads (every k-th read across the whole run) up "
          "to about this depth, instead of every read, and says so on the viewer. Deep barcodes "
          "(5,000-20,000×) otherwise spend most of this step re-aligning reads that don't change "
          "what is shown. Default 2000; 0 = unlimited (every read). Display only: the read "
          "checks never use fewer than 2,000×, so it never changes the sequence or the "
          "verdict.", section="Report"),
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
    Field("read_consensus_enabled", "Read-guided consensus", "bool",
          "Build the draft from the full-length reads themselves (an abPOA consensus of the "
          "oriented reads; refine and Medaka then finish it and the size check re-tests it). "
          "Used when the assemblers can't produce an on-size contig, and when the replicate "
          "assemblies show a long repeat collapsed to one copy. An off-size result stays a "
          "size conflict, so it never ships a collapsed length. On by default."),
    Field("read_consensus_min_reads", "Read-consensus min full-length reads", "int",
          "Minimum full-length reads required before the read-guided consensus is attempted "
          "(default 10)."),
    Field("read_consensus_min_fraction", "Read-consensus min full-length fraction", "float",
          "The full-length reads must also be at least this fraction of all reads (default "
          "0.15) before the read-guided consensus is attempted."),
    Field("target_coverage", "Target coverage (×)", "float",
          "Fold depth each subsample is downsampled to (0 = keep all). The consensus-depth "
          "FAIL follows it unless the QC 'Minimum consensus depth' is set."),
    Field("subsamples", "Subsamples per batch", "int",
          "How many independent subsamples to assemble per adaptive round."),
    Field("max_subsamples", "Max subsamples", "int",
          "Adaptive cap - stop drawing once this many are assembled."),
    Field("min_quality", "Min read quality (Q)", "float",
          "Reads below this mean quality are filtered before assembly."),
    Field("reconcile_tolerance", "Reconcile tolerance", "float",
          "Relative length tolerance for two subsamples to count as the same size."),
    Field("size_anchor_tol", "Size-anchor tolerance", "float",
          "How close a cluster must be to the expected size to be size-concordant."),
    Field("length_bias", "Length bias", "float",
          "Soft preference for longer reads in the draw (0 = uniform)."),
    Field("hard_retry", "Hard retry on size conflict", "bool",
          "One extra high-coverage attempt when no cluster matches the expected size."),
    Field("two_pass_sketch", "Two-pass sketch re-depth", "bool",
          "Opt-in: a cheap miniasm sketch estimates the plasmid length, then the pool draw "
          "is re-depthed to a fixed coverage of that length before assembly (self-calibrates "
          "coverage, helps repeats). Costs one extra assembly; off by default."),
    Field("sketch_redepth_coverage", "Two-pass re-depth coverage (×)", "float",
          "When two-pass sketch is on, re-depth the pool draw to this fold-coverage of the "
          "sketch length before assembly (default 100)."),
    Field("medaka_model", "Medaka model", "str",
          "Polishing model; 'auto' lets Medaka choose."),
    Field("medaka_bacteria", "Methylation-aware polishing", "bool",
          "Polish with Medaka's bacterial methylation model, which fixes systematic "
          "Dam/Dcm-context miscalls and single-base homopolymer indels plain models leave in. "
          "On by default (benchmark-confirmed, zero regressions); overrides the Medaka model "
          "above. Needs Medaka >= 2.0."),
    Field("medaka_max_depth", "Medaka depth limit (×)", "float",
          "Hand Medaka an even sample of about this fold-depth of the draft (default 400) "
          "instead of every read. A plasmid run is thousands of × deep and the polished "
          "consensus stops changing well below that, so the surplus is alignment time for "
          "nothing. Between 50 and 1000 on this server."),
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
          "Skip barcodes whose predicted size is below this."),
    Field("refine_min_agreement", "Read-consensus agreement floor", "float",
          "A consensus base 'agrees' when at least this fraction of the covering reads "
          "support it (0–1). Drives the read-anchored consensus + the agreement diagram."),
    Field("align_min_mapq", "Read alignment min MAPQ", "int",
          "Min mapping quality for a read to count toward the consensus / support pileup. "
          "0 = keep all (MAPQ is unreliable on the doubled circular reference)."),
    Field("align_min_identity", "Read alignment min identity", "float",
          "Min matched-bases / alignment-length for a read to count (0–1)."),
    Field("align_min_read_frac", "Read alignment min read fraction", "float",
          "Min fraction of the read that must align for it to count (0–1)."),
    Field("refine_use_all_reads", "Use all reads for consensus", "bool",
          "Pile up ALL reads, not just the 0.8–1.5× full-length window."),
    Field("refine_max_coverage", "Max consensus coverage (×)", "float",
          "Cap the read-anchored consensus at this fold-coverage of the draft (default 1000). "
          "Realigning every read is slow and past a few hundred × the consensus is unchanged, "
          "so this bounds runtime on high-read samples. 0 = no cap (use all reads)."),
    Field("het_enabled", "Mixed-clone detection", "bool",
          "Fail a prep holding two versions of the plasmid (co-segregating minority SNPs) "
          "instead of averaging them into one confident-but-wrong consensus, and fail a sample "
          "when more than 10% of its plasmid-length reads come from a second, different "
          "plasmid. On by default."),
    Field("het_purity", "Mixed-clone purity threshold", "float",
          "Flag a sample 'mixed' when the majority species' purity drops below this (default 0.90 "
          "= a second population above ~10%)."),
    Field("het_min_variable", "Mixed-clone min variable sites", "int",
          f"Minimum co-segregating variable positions required to call a sample mixed (default "
          f"and lowest {HET_MIN_SITES}). The check needs reads that cover at least "
          f"{HET_MIN_SITES} such positions to tell two plasmids from basecalling error, so a "
          "mixture of two versions differing at only 1 or 2 bases isn't caught here.",
          minimum=HET_MIN_SITES),
    Field("structural_enabled", "Structural-variant verdict", "bool",
          "Flag large deletions/insertions carried by a subpopulation of reads (a recombinant "
          "the consensus averaged away), reported with an approximate breakpoint and fraction. "
          "On by default."),
    Field("structural_min_fraction", "Structural-variant min fraction", "float",
          "A structural variant must be carried by at least this fraction of reads to be called "
          "(default 0.15)."),
    Field("support_min_identity", "Read-check min identity", "float",
          "Reads less alike than this (0–1) are left out of the base-support viewer and of the "
          "read checks: most reads disagree, mixed clone and structural variant. Default 0.7, "
          "looser than the consensus's own. Lowering it can hide a mixture or structural "
          "variant."),
    Field("support_min_read_frac", "Read-check min read fraction", "float",
          "Reads aligned over less than this fraction of their length (0–1) are left out of "
          "the base-support viewer and the read checks. Default 0.4. Lowering it can hide a "
          "mixture or structural variant."),
    Field("canonical_rotation", "Canonical rotation (reference-free)", "bool",
          "With no reference supplied, rotate each plasmid so its origin of replication starts "
          "at base 1 on the forward strand (or into a fixed sequence-based frame when no origin "
          "is recognised), so the same plasmid is written the same way on every run. Ignored "
          "when a reference is given (it rotates to the reference instead). On by default."),
    Field("repolish", "Rotate-then-repolish", "bool",
          "After rotation, run one more Medaka pass over the rotated sequence. Off by default: "
          "the first pass already polishes the circular seam, and in testing a second pass "
          "changed no base while doubling the polishing time."),
    Field("variants_backend", "Variant caller", "choice",
          "With a reference: 'python' diffs the assembly vs the reference (default); 'clair3' "
          "calls read-level variants with Clair3 (per-call quality/depth). Clair3 is opt-in and "
          "experimental: it falls back to the python diff if it isn't installed, and its calls "
          "come without plasmid positions or read shares.",
          choices=("python", "clair3")),
    # -- QC verdict thresholds (QC section) --------------------------------
    Field("qc_predict_size_warn", "Size-vs-prediction WARN", "float",
          "WARN when the assembly length differs from the read-length prediction by more "
          "than this fraction (e.g. reads predict 1.3 kb, assembly is 10 kb).", section="QC"),
    Field("qc_size_window_lo", "Expected-size window (low ×)", "float",
          "FAIL when the assembly length is below expected_size × this.", section="QC"),
    Field("qc_size_window_hi", "Expected-size window (high ×)", "float",
          "FAIL when the assembly length is above expected_size × this.", section="QC"),
    Field("qc_min_agree_columns", "Min agreeing columns", "float",
          "FAIL when fewer than this fraction of consensus columns clear the agreement "
          "floor (0–1) - the reads don't broadly support the consensus.", section="QC"),
    Field("qc_disable_tandem_fail", "Disable tandem-repeat FAIL", "bool",
          "When on, don't FAIL an assembly made of near-identical copies of one sequence: "
          "neither a concatemer (the reads show whole molecules of the single unit) nor a "
          "duplicated molecule (the reads show the doubled length, as a collapsed repeat "
          "doubled by the assembler also does). Leave off to flag them.", section="QC"),
    Field("qc_min_consensus_depth", "Minimum consensus depth (×)", "float",
          "FAIL when fewer reads than this support the consensus (its read-anchored depth). "
          "0 = the target coverage, or 60× when the target is 0 (keep every read).",
          section="QC", minimum=0.0),
    # Read support is failed on consensus DEPTH, not on an aligned-read fraction: the reads
    # that align to the consensus must reach the minimum consensus depth above. A low
    # aligned fraction is fine; too little depth from the aligned reads is the failure.
]
FIELDS_BY_KEY = {f.key: f for f in FIELDS}

# keys that are real PipelineConfig dataclass fields (merge target)
def _pipeline_field_names() -> set[str]:
    from validation_engine.config import PipelineConfig
    return {f.name for f in dc_fields(PipelineConfig)}


# Choices that need an optional tool on the server, and the executable that must be on PATH.
# (Clair3 isn't listed: the engine falls back to its own diff when Clair3 is missing, whereas
# a primary assembler that isn't installed would fail every assembly.)
_CHOICE_NEEDS = {"canu": "canu"}


def available_choices(field: Field) -> tuple[str, ...]:
    """The choices this server can actually run: an option whose tool isn't installed (Canu,
    Clair3) is neither offered nor accepted."""
    import shutil
    return tuple(c for c in field.choices
                 if c not in _CHOICE_NEEDS or shutil.which(_CHOICE_NEEDS[c]))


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
        if field.minimum is not None and v < field.minimum:
            raise ValueError(f"{field.label}: must be at least {field.minimum:g}.")
        if field.key in PORTAL_LIMITS:
            lo, hi = PORTAL_LIMITS[field.key]
            if not lo <= v <= hi:
                raise ValueError(f"{field.label}: must be between {lo:g} and {hi:g} "
                                 "on this server.")
        return int(v) if field.kind == "int" else v
    if field.kind == "choice":
        offered = available_choices(field)
        if raw not in offered:
            raise ValueError(f"{field.label}: '{raw}' isn't available on this server "
                             f"(choose from {', '.join(offered)}).")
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
        for k, v in overrides_of(config).items():
            if k in valid and v is not None:
                kw[k] = v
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
def get_default(db: Session) -> "models.Configuration | None":
    """There is no editable default any more - the default is the engine's hardcoded
    ``PipelineConfig`` (see :func:`engine_defaults`), applied to any sample without an
    assigned config. Always None."""
    return None


def owns_config(db: Session, config_id: "int | None", user: "models.User") -> bool:
    """True if *user* may edit/delete config *config_id* (its owner, or a superuser)."""
    if not config_id:
        return False
    cfg = db.get(models.Configuration, config_id)
    return cfg is not None and (user.is_superuser or cfg.owner_id == user.id)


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
                 all_users: bool = False) -> list["models.Configuration"]:
    """A user's own configurations (or everyone's, for a superuser). The built-in default
    is NOT a row - it's rendered separately as read-only."""
    q = db.query(models.Configuration)
    if not all_users:
        q = q.filter(models.Configuration.owner_id == owner_id)
    return q.order_by(models.Configuration.name).all()


def get_by_name(db: Session, name: str, owner_id: "int | None" = None) -> "models.Configuration | None":
    """Look up one of *owner_id*'s configurations by name (case-insensitive), for sample-sheet
    imports. 'default'/'' resolves to None → the built-in engine default."""
    name = (name or "").strip()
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
    """No-op. The default configuration is the engine's hardcoded ``PipelineConfig`` - not
    a DB row - so there is nothing to seed. Kept so ``init_db`` can call it unconditionally."""
    return None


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
