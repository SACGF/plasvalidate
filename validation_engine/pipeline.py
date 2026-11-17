"""Per-barcode pipeline orchestration.

This module runs **one barcode through all stages**, single-threaded in Python —
the unit of work that a Celery task will wrap. Concurrency across barcodes is the
orchestrator's job (a process pool today via ``-p``; a Celery ``group`` later), not
something any stage does internally.

Design contract (built for Celery, CLI for now):

* :func:`run_barcode` fully describes one sample's run as
  ``(barcode, raw_dir, subtree, config)`` — no argparse, no globals, no shared
  mutable state. It works inside an isolated per-barcode directory tree
  (``<out>/barcodes/<barcode>/01_concat … 14_heterogeneity``) so two barcodes never
  touch the same file. That isolation is exactly what lets a broker fan the work
  out across machines.
* Every stage runs with ``processes=1`` (no inner ``mp.Pool``). The only
  parallelism handed downward is ``config.threads``, and only to the external
  tools that genuinely thread — Flye (assemble) and Medaka (polish). At the end
  of a run of many barcodes the support pileup and pLannotate may be given more,
  the cores of workers left without a barcode (:func:`stage_threads`).
* :func:`publish` collects the isolated per-barcode outputs back into the
  canonical top-level layout (merged summary TSVs + copied final artifacts) that
  ``qc`` / ``export`` / ``benchmark`` already read, so nothing downstream changes.
"""

from __future__ import annotations

import contextlib
import dataclasses
import importlib.metadata
import importlib.util
import json
import logging
import platform
import re
import shutil
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path

from . import __version__
from . import adaptive
from . import annotate_cache, design_features
from . import reference_match
from .samplesheet import ROLE_NEGATIVE
from . import timing
from .config import COMPRESS_CHOICES, HET_MIN_SITES, QC_SETTINGS, PipelineConfig, not_run_checks
from .fastq import barcode_name, is_fastq, shared_reads
from .tsv import read_tsv
from .steps import annotate as annotate_step
from .steps import concat as concat_step
from .steps import control as control_step
from .steps import heterogeneity as heterogeneity_step
from .steps import hostfilter as hostfilter_step
from .steps import inserts as inserts_step
from .steps import polish as polish_step
from .steps import predict as predict_step
from .steps import refine as refine_step
from .steps import second_plasmid as second_step
from .steps import second_version as version_step
from .steps import reorient as reorient_step
from .steps import support as support_step
from .steps import stats as stats_step
from .steps import structural as structural_step
from .steps import variants as variants_step

log = logging.getLogger(__name__)

# Ordered stages (mirrors cli.AUTO_STAGES; kept here so pipeline has no CLI import).
STAGES = [
    "concat", "filter", "trim", "predict", "subsample", "assemble", "deconcat",
    "reconcile", "refine", "polish", "reorient", "repolish", "annotate", "variants", "support",
]

# Per-barcode subtree stage directory names.
_DIRS = {
    "concat": "01_concat",
    "filter": "02_filter",
    "trim": "03_trim",
    "predict": "04_predict",
    "subsample": "05_subsample",
    "assemble": "06_assemble",
    "deconcat": "07_deconcat",
    "reconcile": "08_reconcile",
    "refine": "08b_refine",
    "polish": "09_polish",
    "reorient": "10_reorient",
    "reference": "10a_reference",
    "repolish": "10b_polish",
    "annotate": "11_annotate",
    "variants": "12_variants",
    "inserts": "12b_inserts",
    "support": "13_support",
    "heterogeneity": "14_heterogeneity",
    "structural": "15_structural",
    "second": "16_second",
}

# Directories a stage writes besides its own: the support stage also produces the
# mixed-clone and structural verdicts.
_EXTRA_DIRS = {"support": ("heterogeneity", "structural", "second"),
               # which reference the barcode is checked against, picked as reorient starts
               "reorient": ("reference",),
               # the inserts found by --primers are found right after the variants
               "variants": ("inserts",)}
# subsample -> reconcile run as one adaptive unit, which redraws and reassembles all four
# whichever of them the run starts at.
_ADAPTIVE_UNIT = ("subsample", "assemble", "deconcat", "reconcile")


def _stale_stage_dirs(subtree: Path, start: str) -> list[Path]:
    """The stage directories a run starting at *start* is about to (re)write."""
    stages = STAGES[STAGES.index(start):]
    if start in _ADAPTIVE_UNIT:
        stages = list(_ADAPTIVE_UNIT) + stages
    names: list[str] = []
    for stage in stages:
        for s in (stage,) + _EXTRA_DIRS.get(stage, ()):
            if _DIRS[s] not in names:
                names.append(_DIRS[s])
    return [subtree / n for n in names]


def _clear_stale_stages(subtree: Path, start: str) -> None:
    """Remove what an earlier run left in the stages this run is about to write.

    The final-sequence pick takes the most-processed stage that has a FASTA, so a 10b_polish
    left by an earlier run that rotated out-ranked this run's own sequence; a 12_variants
    from a run with --references was still reported after one without; a 02_filter from a
    run with a host reference fed trim; and Medaka reused an index left beside a changed
    draft. Stages before *start* are kept: that is what resuming with --start means.
    """
    for path in _stale_stage_dirs(subtree, start):
        if path.is_symlink() or path.is_file():
            path.unlink()
        elif path.is_dir():
            shutil.rmtree(path)


# compress="auto" gzips intermediate read files once the filesystem is this full.
AUTO_GZIP_AT_PCT = 50.0


def disk_used_pct(path: Path) -> float | None:
    """Used share (%) of the filesystem holding *path*, measured at its nearest existing
    ancestor (the subtree may not exist yet). None if it can't be measured."""
    p = Path(path).resolve()
    while not p.exists() and p != p.parent:
        p = p.parent
    try:
        usage = shutil.disk_usage(p)
    except OSError:
        return None
    return round(100.0 * usage.used / usage.total, 1) if usage.total else None


def resolve_compress(setting, path: Path) -> tuple[bool, float | None]:
    """Resolve the ``compress`` setting for output written under *path*.

    Returns ``(gzip_intermediates, disk_used_pct)``. "on"/True and "off"/False are fixed;
    "auto" writes plain files while the filesystem is under half full (fast: no gzip on
    write and none on every later re-read) and gzip at half full or more (2-3x less disk).
    An unmeasurable filesystem is treated as full: gzip is the safe side."""
    pct = disk_used_pct(path)
    if setting is True or setting == "on":
        return True, pct
    if setting is False or setting == "off":
        return False, pct
    if setting == "auto":
        return (pct is None or pct >= AUTO_GZIP_AT_PCT), pct
    raise ValueError(f"compress must be one of {', '.join(COMPRESS_CHOICES)}, not {setting!r}")


# Tool versions for provenance.json, by the cheapest lookup each tool offers: for the Python
# tools the version their own __init__.py declares, read without importing it (medaka's
# --version imports torch, ~2.4 s), else package metadata; a version flag for the binaries.
# Looked up once per process.
PROVENANCE_FILENAME = "provenance.json"
_PY_TOOLS = ("medaka", "mappy", "pyabpoa", "pLannotate", "minipolish", "numpy")
_BIN_TOOLS = (("minimap2", "--version"), ("miniasm", "-V"), ("racon", "--version"),
              ("flye", "--version"), ("samtools", "--version"))
_TOOL_VERSIONS: dict[str, str] | None = None


_DECLARED_VERSION = re.compile(r"""^__version__\s*=\s*['"]([^'"]+)['"]""", re.MULTILINE)


def _declared_version(module: str) -> str | None:
    """The version a Python package's own ``__init__.py`` declares, or None. Read from the
    source, not by importing it. Package metadata can name a different install than the one
    that runs: a pip install over a conda one leaves both dist-info folders, and metadata
    returns whichever it finds first (medaka 2.2.2's leftover beside the 2.2.1 that runs)."""
    try:
        spec = importlib.util.find_spec(module)
    except (ImportError, ValueError):
        return None
    origin = getattr(spec, "origin", None) if spec else None
    if not origin or not origin.endswith(".py"):
        return None
    try:
        match = _DECLARED_VERSION.search(Path(origin).read_text(encoding="utf-8",
                                                                  errors="replace"))
    except OSError:
        return None
    return match.group(1) if match else None


def tool_versions() -> dict[str, str]:
    """{tool: version} for the tools this machine has; missing ones are left out."""
    global _TOOL_VERSIONS
    if _TOOL_VERSIONS is None:
        found: dict[str, str] = {}
        for pkg in _PY_TOOLS:
            declared = _declared_version(pkg)
            if declared:
                found[pkg] = declared
                continue
            try:
                found[pkg] = importlib.metadata.version(pkg)
            except importlib.metadata.PackageNotFoundError:
                pass
        for name, flag in _BIN_TOOLS:
            exe = shutil.which(name)
            if exe is None:
                continue
            try:
                out = subprocess.run([exe, flag], capture_output=True, text=True, timeout=30)
            except (OSError, subprocess.SubprocessError):
                continue
            lines = (out.stdout or out.stderr).strip().splitlines()
            if lines:
                found[name] = lines[0].split()[-1]         # "samtools 1.23.1" -> "1.23.1"
        _TOOL_VERSIONS = found
    return dict(_TOOL_VERSIONS)


# provenance.json's layout. Adding a key keeps the version; renaming or removing one moves it
# on. A file without "schema_version" was written before 1.3.1.
PROVENANCE_SCHEMA = 1
# Settings left out of provenance.json's "settings": a server path, the owner the annotation
# cache is kept for, and the Medaka command (a path on some installs). The file can be
# downloaded through a share link, so it names no server path or account.
PROVENANCE_PRIVATE = ("annotate_cache_dir", "annotate_cache_scope", "medaka_cmd")
# Settings added since that are written only when set, so a run without them writes the file
# byte for byte as before: the cut site (1.3.4), whose result goes in "linearisation".
PROVENANCE_WHEN_SET = ("cut_site",)


def _setting_value(name: str, value):
    """A setting as provenance.json records it: JSON's own types, and a Medaka model given as
    a file by its file name only (its folder is a path on the machine that ran it)."""
    if name == "medaka_model" and isinstance(value, str) and ("/" in value or "\\" in value):
        return Path(value).name
    if isinstance(value, tuple):
        return list(value)
    if value is None or isinstance(value, (bool, int, float, str, list, dict)):
        return value
    return str(value)


def provenance_settings(config: PipelineConfig) -> dict:
    """Every pipeline setting the run used, less ``PROVENANCE_PRIVATE`` and any of
    ``PROVENANCE_WHEN_SET`` left unset."""
    return {f.name: _setting_value(f.name, getattr(config, f.name))
            for f in dataclasses.fields(config) if f.name not in PROVENANCE_PRIVATE
            and (f.name not in PROVENANCE_WHEN_SET or getattr(config, f.name))}


def _record_linearisation(subtree: Path, barcode: str, support_dir: Path) -> None:
    """Add the barcode's linearisation (linearisation.py, information only) to its
    provenance.json as a key of its own, after the support step has measured it. Best-effort,
    as the file is: it never fails the run."""
    from . import linearisation
    rec = linearisation.record(linearisation.read(linearisation.path_for(support_dir, barcode)))
    path = subtree / PROVENANCE_FILENAME
    if rec is None or not path.is_file():
        return
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
        payload["linearisation"] = rec
        path.write_text(json.dumps(payload, indent=1), encoding="utf-8")
    except (OSError, TypeError, ValueError):
        pass


def _primers_record(primers: Path | None, config: PipelineConfig) -> dict | None:
    """What provenance.json says about --primers: the file, its sha256, the mismatches."""
    if primers is None:
        return None
    import hashlib
    try:
        digest = hashlib.sha256(Path(primers).read_bytes()).hexdigest()
    except OSError:
        digest = None
    return {"file": Path(primers).name, "sha256": digest,
            "max_mismatches": config.primer_mismatches}


def _write_provenance(subtree: Path, gzip_reads: bool, disk_pct: float | None,
                      config: PipelineConfig, barcode: str = "",
                      primers: Path | None = None) -> None:
    """Record what produced this subtree. Best-effort: never fails the run. The report reads
    ``config`` to tell the primary assembler from the fallback. ``settings`` holds every
    setting as given (``compress`` as asked; ``intermediates`` says what it came to)."""
    payload = {
        "schema_version": PROVENANCE_SCHEMA,
        "plasvalidate": __version__,        # the running code, not (possibly stale) metadata
        "barcode": barcode,
        "preset": config.preset,            # the built-in starting point (config.PRESETS)
        "python": platform.python_version(),
        "tools": tool_versions(),
        "intermediates": "gzip" if gzip_reads else "plain",
        "disk_used_pct": disk_pct,
        "config": {"assembler": config.assembler,
                   "fallback_assembler": config.fallback_assembler},
        "settings": provenance_settings(config),
    }
    if primers is not None:                 # only with --primers: the default file is as before
        payload["primers"] = _primers_record(primers, config)
    try:
        (subtree / PROVENANCE_FILENAME).write_text(json.dumps(payload, indent=1),
                                                    encoding="utf-8")
    except (OSError, TypeError, ValueError):
        pass


def _write_qc_config(subtree: Path, config: PipelineConfig) -> None:
    """Persist the QC verdict thresholds into the subtree so BOTH the worker's stored
    verdict and the report's checklist evaluate against the same (config-driven) values."""
    import json
    payload = {
        "qc_predict_size_warn": config.qc_predict_size_warn,
        "qc_size_window_lo": config.qc_size_window_lo,
        "qc_size_window_hi": config.qc_size_window_hi,
        "qc_min_agree_columns": config.qc_min_agree_columns,
        "target_coverage": config.target_coverage,   # consensus-depth floor for QC
        "min_quality": config.min_quality,            # read-quality floor (for the report methods)
        "refine_min_agreement": config.refine_min_agreement,
        # which reads refine realigned (the report's section subtitle states them)
        "refine_selection": config.refine_selection,
        "refine_strand_x": config.refine_strand_x,
        "refine_max_coverage": config.refine_max_coverage,
        "qc_disable_tandem_fail": config.qc_disable_tandem_fail,
        "qc_min_consensus_depth": config.qc_min_consensus_depth,
        "qc_settings": {k: getattr(config, k) for k in QC_SETTINGS},   # for the report's note
        # the preset, and the checks it didn't run (QC and the report say "not run (Fast)")
        "preset": config.preset,
        "not_run": not_run_checks(config.preset, {f.name: getattr(config, f.name)
                                                   for f in dataclasses.fields(config)}),
        # which report sections to SHOW (display follows selection; a section can be hidden
        # even though its stage ran because another section needed it).
        "report_read_qc": config.report_read_qc,
        "report_assembly": config.report_assembly,
        "report_annotation": config.report_annotation,
        "report_base_support": config.report_base_support,
    }
    try:
        (subtree / "qc_config.json").write_text(json.dumps(payload), encoding="utf-8")
    except OSError:
        pass


@dataclass
class BarcodeResult:
    """Lightweight, picklable outcome of one barcode's run (the task return)."""

    barcode: str
    subtree: Path
    produced: bool = False
    length: int | None = None
    circular: bool = False
    agreement: str = ""         # majority-cluster / assembled subsamples, e.g. "4/9"
    status: str = "ok"          # ok | error
    error: str | None = None
    seconds: float = 0.0
    control: bool = False       # a blank well: counted and matched, not assembled


SALVAGE_FILENAME = "salvaged_chunks.tsv"
# Written when a barcode errors, read by QC as the FAIL reason (errored barcodes otherwise
# vanished from qc_summary.tsv); removed at the start of every run of that barcode.
ERROR_FILENAME = "_error.json"

# The read checks QC runs on the support pileup need depth to judge a share of the reads: at
# a viewer limit of 10, a base 88% of the reads disagree with drops under the 20-read floor
# and the FAIL became a PASS. The limit can raise the depth, never lower it below this.
QC_PILEUP_MIN_DEPTH = 2000.0


def qc_pileup_depth(viewer_limit: float, floor: float = QC_PILEUP_MIN_DEPTH) -> float:
    """The support pileup's depth cap: the viewer's limit, but never below *floor* (the
    read checks' depth, ``support_check_depth``: QC_PILEUP_MIN_DEPTH by default, half that in
    the Fast preset) (0 = every read)."""
    if not viewer_limit or viewer_limit <= 0:
        return 0.0
    return max(float(viewer_limit), float(floor))


def _write_error_marker(subtree: Path, error: str | None, stage: str | None) -> None:
    """Best-effort: a marker that cannot be written must not mask the original error."""
    try:
        (subtree / ERROR_FILENAME).write_text(
            json.dumps({"error": error, "stage": stage}), encoding="utf-8")
    except OSError:
        pass


def _write_salvage_note(concat_dir: Path, salvaged: list[tuple[str, int, str]]) -> None:
    """Record which raw chunks were damaged and how many complete reads each kept."""
    with open(concat_dir / SALVAGE_FILENAME, "w", encoding="utf-8") as fh:
        fh.write("chunk\treads_kept\terror\n")
        for name, kept, err in salvaged:
            fh.write(f"{name}\t{kept}\t{err.replace(chr(9), ' ')}\n")


def _has_fastq(directory: Path) -> bool:
    return directory.is_dir() and any(
        is_fastq(p) for p in directory.iterdir() if p.is_file()
    )


def _reorient_changed_sequence(polish_dir: Path, reorient_dir: Path, barcode: str) -> bool:
    """True if reorient emitted a sequence that DIFFERS from the polished draft.

    Reorient always writes a FASTA (with a reference it may pass the draft through
    unchanged, e.g. when the reference doesn't cover it), so the file's mere
    presence is not proof anything was rotated. Compare the emitted sequences: when they
    are identical, rotation (or revcomp / overlap-trim) was a no-op, the circular seam
    never moved internal, and the 2nd Medaka pass (repolish) has no new breakpoint to
    repair. A missing/unreadable file returns True (keep repolish; never skip on doubt).
    """
    from .steps.reorient import _longest_seq
    pol = polish_dir / f"{barcode}.fasta"
    rot = reorient_dir / f"{barcode}.fasta"
    if not (pol.is_file() and rot.is_file()):
        return True
    return (_longest_seq(rot) or "") != (_longest_seq(pol) or "")


def run_barcode(
    barcode: str,
    raw_dir: Path,
    subtree: Path,
    config: PipelineConfig,
    *,
    host_reference: Path | None = None,
    references: Path | None = None,
    approx_size: int | None = None,
    force_size: int | None = None,
    start: str = "concat",
    alias: str | None = None,
    reference_name: str | None = None,
    role: str = "",
    primers: Path | None = None,
    insert_references: Path | None = None,
    run_started: float | None = None,
) -> BarcodeResult:
    """Run every active stage for a single barcode inside its own subtree.

    ``raw_dir`` is the barcode's raw MinKNOW directory (``fastq_pass/<barcode>``),
    used only by the concat stage. Later stages read the subtree. Each stage is a
    batch of exactly one barcode, so the existing batch-shaped stages (predict,
    reconcile) work unchanged. ``approx_size`` is this barcode's operator-declared
    size (from the sample sheet), used as predict's fallback; ``alias`` its sample-sheet
    alias, which is how a reference named after the sample is found. ``reference_name`` is
    its sheet's reference cell: the design to check it against, or "none" for no check.
    ``role`` is its sheet's type: ROLE_NEGATIVE for a blank well, which is not assembled (its
    reads are counted and kept for the run-level check, ``steps/control``).
    ``primers`` is a primers file (``--primers``): each pair's insert is then found on the
    final sequence (``12b_inserts``), a label only; ``insert_references`` a FASTA of the
    designs' own inserts by design name, placed beside it. Without primers nothing of it runs.
    ``run_started`` is when the whole run began (seconds since the epoch): an annotation
    another barcode of this run put in the cache is reported as made in this run, not as
    taken from the cache, so which of two identical samples ran first changes nothing.
    """
    if reference_name and reference_name.strip().lower() in reference_match.NO_REFERENCE:
        references = None                     # the sheet asks for no check of this barcode
    subtree = Path(subtree)
    subtree.mkdir(parents=True, exist_ok=True)
    _clear_stale_stages(subtree, start)       # an earlier run's output must not feed this one
    (subtree / ERROR_FILENAME).unlink(missing_ok=True)   # nor an earlier run's failure
    # nor its end: the report takes _timings.json to mean this barcode is over
    (subtree / timing.TIMINGS_FILENAME).unlink(missing_ok=True)
    # Resolve compress="auto" once, here, from this barcode's own filesystem; every stage
    # below (including the adaptive unit) then sees a plain bool.
    gzip_reads, disk_pct = resolve_compress(config.compress, subtree)
    log.info("%s: %s intermediates (compress=%s, disk %s%% used)", barcode,
             "gzip" if gzip_reads else "plain", config.compress,
             "?" if disk_pct is None else disk_pct)
    _write_provenance(subtree, gzip_reads, disk_pct, config, barcode, primers)
    config = dataclasses.replace(config, compress=gzip_reads)
    _write_qc_config(subtree, config)          # thresholds QC reads (worker + report agree)
    start_i = STAGES.index(start)

    def active(stage: str) -> bool:
        return STAGES.index(stage) >= start_i

    def d(stage: str) -> Path:
        return subtree / _DIRS[stage]

    ext = ".fastq.gz" if config.compress else ".fastq"
    t0 = time.perf_counter()
    rec = timing.Recorder()   # fine-grained step timings -> <subtree>/_timings.json

    try:
        with timing.use(rec), contextlib.ExitStack() as held:
            concat_out = d("concat") / f"{barcode}{ext}"

            def salvage_concat() -> None:
                # A damaged chunk (a truncated gzip from an interrupted copy, a record cut
                # short): the byte-level concat can't see where, so re-read every chunk
                # record by record, keep every complete read and name the damaged chunks.
                # The fast path's copy goes first: it may be a plain link under another
                # name, and trim would otherwise read both.
                for old in d("concat").iterdir():
                    if is_fastq(old) and barcode_name(old) == barcode:
                        old.unlink()
                res = concat_step.concat_barcode(raw_dir, concat_out, compress=config.compress,
                                                 salvage=True, progress=None)
                _write_salvage_note(d("concat"), res.salvaged)

            def host_filter() -> None:
                hostfilter_step.run(
                    d("concat"), d("filter"), host_reference,
                    processes=1, min_coverage=config.host_min_coverage,
                    compress=config.compress, progress=None,
                )

            def trim(trim_input: Path) -> None:
                stats_step.run(
                    trim_input, d("trim"),
                    processes=1,
                    min_length=config.min_length,
                    max_length=config.max_length,
                    min_quality=config.min_quality,
                    hist_bin=config.hist_bin,
                    compress=config.compress, progress=None,
                )

            # -- concat (per-barcode worker; the one stage whose input is raw) -----
            if active("concat"):
                with timing.span("concat"):
                    d("concat").mkdir(parents=True, exist_ok=True)
                    try:
                        concat_step.concat_barcode(raw_dir, concat_out,
                                                   compress=config.compress, progress=None)
                    except concat_step.ChunkReadError as exc:
                        log.warning("%s; salvaging the complete reads", exc)
                        salvage_concat()

            # -- filter (host, optional) ------------------------------------------
            if active("filter") and host_reference is not None:
                with timing.span("filter"):
                    try:
                        host_filter()
                    except concat_step.READ_ERRORS as exc:
                        if not active("concat"):
                            raise
                        log.warning("%s: reads unreadable at filter (%s: %s); salvaging",
                                    barcode, type(exc).__name__, exc)
                        salvage_concat()
                        host_filter()

            # reads for trim = host-filtered when a host reference was given, else concat
            # output (a resume without -r must not pick up an earlier run's filtered reads).
            trim_input = (d("filter") if host_reference is not None and _has_fastq(d("filter"))
                          else d("concat"))

            # -- trim (length/quality + read-length histogram) --------------------
            if active("trim"):
                with timing.span("trim"):
                    try:
                        trim(trim_input)
                    except concat_step.READ_ERRORS as exc:
                        # Raw gzip chunks are copied without decompressing, so a truncated
                        # one first shows up here. Salvage needs the raw reads (a concat run).
                        if not active("concat"):
                            raise
                        log.warning("%s: reads unreadable at trim (%s: %s); salvaging",
                                    barcode, type(exc).__name__, exc)
                        salvage_concat()
                        if host_reference is not None and active("filter"):
                            host_filter()
                        trim(trim_input)

            # The concat (and host-filter) copies have now been consumed by trim, which
            # wrote its own filtered copy. Free them if asked, leaving a marker so the
            # stage still reads as done (the UI and the report stepper test the directory
            # for ANY file, so an empty dir would read as "never ran").
            if config.free_consumed_reads and active("trim"):
                for stage in ("concat", "filter"):
                    _free_stage_reads(d(stage), barcode)

            # From here on every stage reads the trimmed reads: they are parsed once, by the
            # first stage to read them, and kept in memory until this barcode is done
            # (fastq.shared_reads), instead of each stage gunzipping and parsing them again.
            held.enter_context(shared_reads(d("trim")))

            # -- a blank well: count its reads and keep the long ones; no assembly ---
            control = role == ROLE_NEGATIVE
            if control:
                with timing.span("control"):
                    reads = next(iter(sorted(d("trim").glob(f"{barcode}.fastq*"))), None)
                    control_step.run(barcode, reads, d("heterogeneity"),
                                     ecoli_fasta=(str(heterogeneity_step.ECOLI_FASTA)
                                                  if config.ecoli_split else None))
                # every later stage is about the sequence a blank doesn't have
                config = dataclasses.replace(config, report_assembly=False,
                                             report_annotation=False, report_base_support=False)

            # -- predict (read-length size estimate) ------------------------------
            if active("predict") and not control:
                with timing.span("predict"):
                    approx = {barcode: approx_size} if approx_size else None
                    forced = {barcode: force_size} if force_size else None
                    predict_step.run(
                        d("trim"), d("predict"),
                        min_size=config.min_size,
                        approx_sizes=approx,
                        force_sizes=forced,
                    )

            # -- subsample → assemble → deconcat → reconcile (ADAPTIVE unit) -------
            # Coupled stages; adaptive.py emits its own per-subsample child spans
            # (draw, each Flye, each de-concat, reconcile) under this "assemble" span.
            if STAGES.index(start) <= STAGES.index("reconcile") and config.assembly_needed:
                with timing.span("assemble"):
                    adaptive.run_adaptive(
                        barcode, subtree, config,
                        trim_dir=d("trim"), predict_dir=d("predict"),
                        subsample_dir=d("subsample"), assemble_dir=d("assemble"),
                        deconcat_dir=d("deconcat"), reconcile_dir=d("reconcile"),
                        approx_size=approx_size,
                    )

            # -- refine (read-anchored consensus) — BEFORE Medaka -----------------
            # Realign every full-length-window read to the reconciled draft and take the
            # per-base majority WITH INDELS as the read-anchored consensus, so the plasmid
            # can grow/shrink to what the reads support (then the circular seam is re-trimmed
            # inside the step). Medaka polishes this read-anchored consensus next.
            if active("refine") and config.assembly_needed:
                with timing.span("refine"):
                    refine_step.run(
                        d("reconcile"), d("trim"), d("refine"), d("predict"),
                        approx_sizes=({barcode: approx_size} if approx_size else None),
                        low_agree=config.refine_min_agreement,
                        min_mapq=config.align_min_mapq, min_identity=config.align_min_identity,
                        min_read_frac=config.align_min_read_frac,
                        use_all_reads=config.refine_use_all_reads,
                        max_coverage=config.refine_max_coverage,
                        selection=config.refine_selection,
                        strand_x=config.refine_strand_x,
                        s4=config.refine_s4,
                        threads=config.threads,
                    )

            # Medaka polishes the read-anchored consensus (or the raw reconcile draft if
            # refine produced nothing).
            polish_input = (
                d("refine")
                if (d("refine").is_dir() and any(d("refine").glob("*.fasta")))
                else d("reconcile")
            )

            # -- polish (Medaka) --------------------------------------------------
            if active("polish") and config.assembly_needed:
                with timing.span("polish"):
                    polish_step.run(
                        polish_input, d("trim"), d("polish"),
                        processes=1, model=config.medaka_model,
                        threads=config.threads, medaka_cmd=config.medaka_cmd,
                        max_overlap=config.polish_max_overlap,
                        bacteria=config.polish_bacteria(),
                        timeout=config.medaka_timeout,
                        max_depth=config.medaka_max_depth,
                        progress=None,
                        hac_hybrid=config.polish_hac_hybrid and not config.medaka_model_explicit,
                        basecaller=("" if config.medaka_model_explicit
                                    else config.basecaller_model), offline=config.offline,
                    )

            # -- reorient (rotate/strand-normalise) -------------------------------
            # With a reference: rotate to it (EPI2ME-style). Without one: rotate to the
            # plasmid's origin of replication (pLannotate's rotate_to_origin), or to a fixed
            # sequence-based frame when no origin is recognised, so the same plasmid is
            # written with the same start and strand on every run. Both are pure rotations.
            # Which reference: the one named for this barcode, or (--reference-match closest)
            # the design the polished plasmid differs from least. Written to 10a_reference,
            # so reorient and variants check the same one; a resumed run reuses it.
            bc_reference = references
            if references is not None and config.assembly_needed:
                picked = d("reference") / f"{barcode}.{reference_match.REFERENCE_SUFFIX}"
                polished = d("polish") / f"{barcode}.fasta"
                if active("reorient"):
                    # no polished plasmid (it didn't assemble): no design to pick, and the
                    # sample fails as it does without references instead of erroring here
                    if polished.is_file():
                        with timing.span("reference"):
                            draft = reorient_step._longest_seq(polished) or ""
                            bc_reference = reference_match.resolve(
                                references, barcode, draft, d("reference"),
                                mode=config.reference_match, alias=alias,
                                inserts=config.reference_inserts,
                                named=reference_name) or references
                elif picked.exists():
                    bc_reference = picked
            if active("reorient") and config.assembly_needed:
                if references is not None:
                    with timing.span("reorient"):
                        reorient_step.run(
                            d("polish"), d("reorient"), bc_reference,
                            processes=1, min_coverage=config.reorient_min_coverage,
                            aliases={barcode: alias} if alias else None, progress=None,
                        )
                elif config.canonical_rotation:
                    with timing.span("reorient"):
                        reorient_step.run_canonical(
                            d("polish"), d("reorient"), threads=config.threads,
                            progress=None,
                        )

            # -- repolish (2nd Medaka pass after rotation, Feature 08; opt-in) -----
            # Rotation moves the circular seam internal; one more Medaka pass over the ROTATED
            # sequence repairs that old breakpoint (Hybracter pattern). Off by default: polish
            # cuts reads at the draft's origin, so the first pass already handles the seam, and
            # on the profile barcodes a second pass changed no base. Only fires when reorient
            # actually CHANGED the
            # sequence: a no-op rotation (already in its canonical frame)
            # leaves the seam where the first Medaka pass already handled it, so a 2nd pass
            # is pure wasted work. The draft handed in is the reoriented sequence, so
            # polish's fail-loud fallback (Feature 02) delivers that rotated draft if the
            # extra Medaka fails — never nothing, never the pre-rotation sequence.
            if (active("repolish") and config.assembly_needed and config.repolish
                    and d("reorient").is_dir() and any(d("reorient").glob("*.fasta"))
                    and _reorient_changed_sequence(d("polish"), d("reorient"), barcode)):
                with timing.span("repolish"):
                    # refine's read calls, carried to the rotated sequence, so this pass is
                    # guarded like the first: without them a substitution the first pass
                    # undid against the reads came back here
                    polish_step.transfer_base_calls(
                        polish_input / f"{barcode}.fasta", d("reorient") / f"{barcode}.fasta")
                    polish_step.run(
                        d("reorient"), d("trim"), d("repolish"),
                        processes=1, model=config.medaka_model,
                        threads=config.threads, medaka_cmd=config.medaka_cmd,
                        max_overlap=config.polish_max_overlap,
                        bacteria=config.polish_bacteria(),
                        timeout=config.medaka_timeout,
                        max_depth=config.medaka_max_depth, progress=None,
                        # as the first pass: without it a hac sample's repolish replaced the
                        # strand hybrid with the hac model alone
                        hac_hybrid=config.polish_hac_hybrid and not config.medaka_model_explicit,
                        basecaller=("" if config.medaka_model_explicit
                                    else config.basecaller_model), offline=config.offline,
                    )

            # most-processed sequence: repolish > reorient > polish (first that produced a FASTA).
            final_dir = next(
                (d(s) for s in ("repolish", "reorient", "polish")
                 if d(s).is_dir() and any(d(s).glob("*.fasta"))),
                d("polish"),
            )

            # -- annotate (pLannotate) --------------------------------------------
            if active("annotate") and config.report_annotation:
                with timing.span("annotate"):
                    annotate_step.run(
                        final_dir, d("annotate"),
                        processes=1, threads=stage_threads(config.threads), progress=None,
                        cache=annotate_cache.from_config(config), fast=config.annotate_fast,
                        rfam=config.annotate_rfam, run_started=run_started,
                    )

            # -- variants (vs reference, optional) --------------------------------
            if active("variants") and references is not None:
                with timing.span("variants"):
                    variants_step.run(
                        final_dir, d("variants"), bc_reference,
                        processes=1, min_coverage=config.reorient_min_coverage,
                        aliases={barcode: alias} if alias else None,
                        annotate_dir=d("annotate"), inserts=config.reference_inserts,
                        progress=None,
                        # the design's own features (its GenBank's, or pLannotate's on it,
                        # cached as the samples' are) name where each difference falls
                        design_annotator=design_features.DesignAnnotator(
                            references, cache=annotate_cache.from_config(config),
                            threads=config.threads, out_dir=d("annotate") / "designs",
                            plannotate=bool(config.report_annotation),
                            fast=config.annotate_fast, rfam=config.annotate_rfam),
                    )

            # -- inserts (--primers only): each primer pair's insert on the final sequence --
            # A label: QC reads none of it. A blank well and an unassembled sample have no
            # sequence to search; the second plasmid is not searched.
            if (active("variants") and primers is not None and config.assembly_needed
                    and not control):
                with timing.span("inserts"):
                    inserts_step.run(
                        final_dir / f"{barcode}.fasta", d("inserts"), primers,
                        barcode=barcode, alias=alias,
                        max_mismatches=config.primer_mismatches,
                        variants_dir=d("variants") if references is not None else None,
                        insert_reference=insert_references)

            # -- base support (pileup vs the FINAL sequence for the report viewer) --
            # Per-final-position A/C/G/T read counts + depth, in the SAME coordinates as the
            # published sequence/map/annotations, so the report's base-support viewer can
            # overlay letters, per-column support, and features on one axis.
            # Runs whether or not the viewer is shown: QC's read checks (most reads disagree,
            # split sites) read this pileup, and turning the viewer off skipped them, so the
            # sample could pass without them. The viewer switch only hides it in the report.
            # The mixed-clone and structural checks walk the same reads, in the same hash
            # order, against the same doubled final sequence as the support pileup, each to
            # its own depth: the pileup maps each read once for all three (support's passes).
            hp = sp = None
            if active("support") and config.het_enabled and config.assembly_needed:
                hp = heterogeneity_step.HetParams(
                    # a configuration saved with 1 or 2 runs as the floor it always
                    # behaved as: fewer sites than a read must cover can't call anything
                    min_variable=max(config.het_min_variable, HET_MIN_SITES),
                    minor_lo=config.het_minor_lo, minor_hi=config.het_minor_hi,
                    min_fraction=round(max(0.0, 1.0 - config.het_purity), 4),
                    min_mapq=config.align_min_mapq,
                    min_identity=config.support_min_identity,
                    min_read_frac=config.support_min_read_frac,
                    coseg_test=config.het_coseg,
                    **({} if config.ecoli_split else {"ecoli_fasta": None}),
                )
            if active("support") and config.structural_enabled and config.assembly_needed:
                sp = structural_step.StructuralParams(
                    min_sv_len=config.structural_min_len,
                    min_fraction=config.structural_min_fraction,
                    min_mapq=config.align_min_mapq,
                    min_identity=config.support_min_identity,
                    min_read_frac=config.support_min_read_frac,
                )
            het_walks: dict = {}
            sv_walks: dict = {}

            def read_check_passes(bc: str, fasta: Path) -> list:
                seq = support_step._load_single_fasta(fasta)
                if not seq:
                    return []
                if hp is not None:
                    het_walks[bc] = heterogeneity_step.HetPass(seq, hp)
                if sp is not None:
                    # judged at the assembly's own ends (09_polish, before any rotation)
                    sv_walks[bc] = structural_step.StructuralPass(
                        seq, sp, structural_step._draft_of(d("polish") / fasta.name))
                return [w[bc] for w in (het_walks, sv_walks) if bc in w]

            # the second-plasmid step's first reads, placed on the same sequence by the same
            # walk (second_plasmid.Placements): it maps only the reads the walk never met
            placements: dict = {}

            def read_observers(bc: str, fasta: Path) -> list:
                if hp is None or not config.second_plasmid:
                    return []
                seq = support_step._load_single_fasta(fasta)
                if not seq:
                    return []
                placements[bc] = second_step.Placements(seq)
                return [placements[bc]]

            if active("support") and config.assembly_needed:
                with timing.span("support"):
                    support_step.run(final_dir, d("trim"), d("support"),
                                     passes_for=read_check_passes,
                                     observers_for=read_observers,
                                     draft_dir=polish_input,   # pre-Medaka draft -> flag changes
                                     # measure the reads over each difference from a reference
                                     differences_dir=(d("variants") if references is not None
                                                      else None),
                                     min_mapq=config.align_min_mapq,
                                     min_identity=config.support_min_identity,
                                     min_read_frac=config.support_min_read_frac,
                                     threads=stage_threads(config.threads),
                                     max_depth=qc_pileup_depth(config.support_max_depth,
                                                               config.support_check_depth),
                                     # where the reads end, with a cut site (information only)
                                     cut_site=config.cut_site, design_dir=d("reference"))
                if config.cut_site:
                    _record_linearisation(subtree, barcode, d("support"))

            het_results = []                          # the second-plasmid step reads them
            # -- heterogeneity / mixed-clone verdict (Feature 04) -----------------
            # Reuse the read alignment against the FINAL sequence to ask whether the minority
            # disagreement CO-SEGREGATES (a second plasmid species) rather than being scattered
            # basecall error, and emit a mixed/homogeneous verdict + population fraction.
            if active("support") and config.het_enabled and config.assembly_needed:
                with timing.span("heterogeneity"):
                    peaks: dict = {}
                    try:                              # multimodality = independent corroboration
                        hists = predict_step.read_length_hist(
                            d("trim") / predict_step.LENGTH_HIST_FILENAME)
                        for _bc, h in hists.items():
                            peaks[_bc] = max(1, len(predict_step.find_candidate_peaks(
                                h, min_size=config.min_size)))
                    except Exception:
                        peaks = {}
                    het_results = heterogeneity_step.run(final_dir, d("trim"),
                                                         d("heterogeneity"), params=hp,
                                                         peaks_by_bc=peaks, walked=het_walks)

            # -- structural-variant verdict (Feature 10) --------------------------
            # Reuse the read alignment again to cluster LARGE CIGAR indels across reads: a
            # deletion/insertion carried by a subpopulation is a recombinant the consensus
            # averaged away. Reported with an approximate breakpoint + supporting fraction.
            sv_results: list = []                     # the second-version step reads them
            if active("support") and config.structural_enabled and config.assembly_needed:
                with timing.span("structural"):
                    # judged at the assembly's own ends (09_polish, before any rotation)
                    sv_results = structural_step.run(final_dir, d("trim"), d("structural"),
                                                     params=sp, draft_dir=d("polish"),
                                                     walked=sv_walks)

            # -- second plasmid (1.2 #42) -------------------------------------
            # A sample that is two plasmids: the reads the delivered sequence leaves are
            # assembled as <barcode>_2 in 16_second, with QC of their own. Labels only.
            if (active("support") and config.het_enabled and config.second_plasmid
                    and config.assembly_needed):
                het = next((h for h in het_results or [] if h.barcode == barcode), None)
                reads = next(iter(sorted(d("trim").glob(f"{barcode}.fastq*"))), None)
                final = final_dir / f"{barcode}.fasta"
                if het is not None and reads is not None and final.is_file():
                    with timing.span("second_plasmid"):
                        second_step.run(
                            barcode, final, reads, d("second"), config,
                            share=het.second_species_share,
                            informative=het.reads_informative, references=references,
                            ecoli_fasta=(hp.ecoli_fasta if config.ecoli_split else None),
                            placements=placements.get(barcode))

            # -- second version (1.3.4) -------------------------------------------
            # A sample holding two versions of the plasmid (a split site, a site most reads
            # disagree with, a mixed clone or a structural variant in part of the molecules):
            # the other version is built from the reads that carry it, in 16_second. Labels
            # only. A sample none of the checks flagged gets no files.
            if active("support") and config.het_enabled and config.assembly_needed:
                try:                                  # labels only: never fail the barcode
                    final = final_dir / f"{barcode}.fasta"
                    reads = next(iter(sorted(d("trim").glob(f"{barcode}.fastq*"))), None)
                    het = next((h for h in het_results or [] if h.barcode == barcode), None)
                    sv = next((s for s in sv_results or [] if s.barcode == barcode), None)
                    seq = support_step._load_single_fasta(final) if final.is_file() else ""
                    # the split sites as QC reads them, from the support summary
                    split = ""
                    summary = d("support") / support_step.SUMMARY_FILENAME
                    if summary.is_file():
                        header, rows = read_tsv(summary)
                        if "split_sites" in header:
                            col = header.index("split_sites")
                            split = next((r[col] for r in rows if r and r[0] == barcode
                                          and col < len(r)), "")
                    sites = version_step.sites_from(
                        seq, support_step.decode_sites(split), het=het,
                        het_walk=het_walks.get(barcode), het_params=hp, reads_path=reads,
                        structural=sv) if seq and reads is not None else []
                    if sites:
                        with timing.span("second_version"):
                            version_step.run(
                                barcode, final, reads, d("second"), config, sites=sites,
                                max_depth=qc_pileup_depth(config.support_max_depth,
                                                          config.support_check_depth),
                                sv_params=sp,
                                features=variants_step.load_features(d("annotate"), barcode))
                except Exception as exc:
                    log.warning("%s: second version not built (%s: %s)", barcode,
                                type(exc).__name__, exc)

        produced, length, circular, agreement = _final_stats(subtree, barcode)
        result = BarcodeResult(
            barcode=barcode, subtree=subtree, produced=produced,
            length=length, circular=circular, agreement=agreement, status="ok",
            seconds=time.perf_counter() - t0, control=control,
        )
    except Exception as exc:  # a failed barcode must not sink the whole batch
        result = BarcodeResult(
            barcode=barcode, subtree=subtree, status="error",
            error=f"{type(exc).__name__}: {exc}",
            seconds=time.perf_counter() - t0,
        )
        # Every stage runs inside a timing span, so the last top-level span started is the
        # one that failed.
        stage = next((s["name"] for s in reversed(rec.spans) if s.get("depth") == 0), None)
        _write_error_marker(subtree, result.error, stage)
    finally:
        timing.write(rec, subtree / timing.TIMINGS_FILENAME)   # best-effort
    return result


# --------------------------------------------------------------------------
# Pool entry point + finalisation ("publish" the isolated subtrees).
# --------------------------------------------------------------------------

# Cores a run of many barcodes leaves idle at its end (cli._run_barcodes). Each worker runs one
# barcode at a time on --threads; once no barcode is left to hand out, a worker that finishes
# has nothing more to do, and its cores are shared out among the barcodes still running. Only
# the stages whose output is the same at any thread count take them: the support pileup (it
# adds up each thread's counts, and its read checks meet the reads in the same order) and
# pLannotate's searches (diamond, blastn and, with Rfam, cmscan, whose hits don't depend on
# their threads). The threads setting provenance.json records stays --threads, as asked for.
_IDLE_WORKERS = None          # (count of the run's workers left without a barcode, workers)


def share_idle_cores(idle, workers: int) -> None:
    """In each worker of a run of many barcodes: *idle* (a shared ``multiprocessing.Value``)
    counts the run's *workers* left without a barcode, for :func:`stage_threads`."""
    global _IDLE_WORKERS
    _IDLE_WORKERS = (idle, max(1, int(workers)))


def stage_threads(threads: int) -> int:
    """Threads for a stage whose output is the same at any thread count: *threads* (--threads),
    or, once workers have run out of barcodes, this barcode's share of the run's cores
    (workers x threads over the barcodes still running), as it stands when the stage starts."""
    threads = max(1, int(threads))
    if _IDLE_WORKERS is None:
        return threads
    idle, workers = _IDLE_WORKERS
    running = max(1, workers - int(idle.value))
    return max(threads, threads * workers // running)


def _run_barcode_task(task: tuple) -> BarcodeResult:
    """Picklable process-pool entry point (spawn-safe on Windows). The task is
    ``(barcode, raw_dir, subtree, config, host_reference, references, approx, start)``
    with an optional ninth element, the barcode's sample-sheet alias, tenth, its sheet's
    reference cell, eleventh, its sheet's role, twelfth, the primers file, and thirteenth,
    when the run began."""
    barcode, raw_dir, subtree, config, host_reference, references, approx, start = task[:8]
    alias = task[8] if len(task) > 8 else None
    ref_name = task[9] if len(task) > 9 else None
    role = task[10] if len(task) > 10 else ""
    primers = task[11] if len(task) > 11 else None
    run_started = task[12] if len(task) > 12 else None
    return run_barcode(
        barcode, raw_dir, subtree, config,
        host_reference=host_reference, references=references,
        approx_size=approx, start=start, alias=alias, reference_name=ref_name, role=role or "",
        primers=primers, run_started=run_started,
    )


# Summary TSVs to merge from each subtree into the top-level canonical layout.
_SUMMARY_FILES = [
    ("02_filter", "hostfilter_summary.tsv"),
    ("03_trim", "stats.tsv"),
    ("03_trim", "length_hist.tsv"),
    ("04_predict", "predicted_sizes.tsv"),
    ("05_subsample", "subsample_summary.tsv"),
    ("06_assemble", "assembly_summary.tsv"),
    ("07_deconcat", "deconcat_summary.tsv"),
    ("08_reconcile", "reconcile_summary.tsv"),
    ("08b_refine", "refine_summary.tsv"),
    ("09_polish", "polish_summary.tsv"),
    ("10_reorient", "reorient_summary.tsv"),
    ("10b_polish", "polish_summary.tsv"),
    ("11_annotate", "annotation_summary.tsv"),
    ("12_variants", "variant_summary.tsv"),
    ("12b_inserts", "insert_summary.tsv"),
    ("13_support", "support_summary.tsv"),
    ("14_heterogeneity", "heterogeneity_summary.tsv"),
    ("14_heterogeneity", "control_summary.tsv"),
    ("15_structural", "structural_summary.tsv"),
    ("16_second", "second_plasmid_summary.tsv"),
    ("16_second", "second_version_summary.tsv"),
]

# Known summary filenames (excluded when copying per-barcode artifacts).
_KNOWN_SUMMARIES = {name for _, name in _SUMMARY_FILES} | {"readdeconcat_summary.tsv"}

# Stage dirs whose per-barcode *final* files are republished to the top level
# (small deliverables only — big intermediates stay in the subtree).
_ARTIFACT_DIRS = ["08_reconcile", "08b_refine", "09_polish", "10_reorient", "10a_reference",
                  "10b_polish", "11_annotate", "12_variants", "12b_inserts", "16_second"]


def _free_stage_reads(stage_dir: Path, barcode: str) -> int:
    """Delete a consumed stage's FASTQ copies, leaving a small summary file behind.

    Returns the bytes freed. The marker matters: ``services.current_stage`` and the report's
    stage stepper both test the directory for any file at all, so emptying it would make the
    stage look like it never ran (and the report would never complete)."""
    if not stage_dir.is_dir():
        return 0
    freed = n = 0
    for f in sorted(stage_dir.glob(f"{barcode}*")):
        if f.is_file() and any(str(f).endswith(s) for s in (".fastq", ".fastq.gz", ".fq", ".fq.gz")):
            try:
                freed += f.stat().st_size
                f.unlink()
                n += 1
            except OSError:
                pass
    if n:
        (stage_dir / "freed_summary.tsv").write_text(
            "barcode\tfiles_freed\tbytes_freed\n" f"{barcode}\t{n}\t{freed}\n",
            encoding="utf-8")
    return freed


def _final_stats(subtree: Path, barcode: str) -> tuple[bool, int | None, bool, str]:
    """Read the barcode's final length, circularity, and consensus agreement."""
    from .steps.reorient import _longest_seq

    final = None
    for sub in ("10b_polish", "10_reorient", "09_polish"):
        for suffix in (".fasta", ".fa", ".fna"):
            cand = subtree / sub / f"{barcode}{suffix}"
            if cand.exists():
                final = cand
                break
        if final:
            break

    circular = False
    agreement = ""
    rec = subtree / "08_reconcile" / "reconcile_summary.tsv"
    if rec.exists():
        header, rows = read_tsv(rec)
        ci = header.index("circular") if "circular" in header else None
        ai = header.index("agreement") if "agreement" in header else None
        for parts in rows:
            if parts and parts[0] == barcode:
                if ci is not None and ci < len(parts):
                    circular = parts[ci].strip().lower() == "yes"
                if ai is not None and ai < len(parts):
                    agreement = parts[ai].strip()
                break

    # The same rule QC uses: reads across the assembly's ends decide when there are enough
    # of them, and only otherwise the assembler's flag. The CLI printed "non-circular" beside
    # a QC that said circular, and the portal ranked candidate sizes on the stale flag.
    sv = subtree / "15_structural" / "structural_summary.tsv"
    if sv.exists():
        header, rows = read_tsv(sv)
        if "circular" in header:
            ci = header.index("circular")
            for parts in rows:
                if parts and parts[0] == barcode and ci < len(parts) \
                        and parts[ci].strip() in ("yes", "no"):
                    circular = parts[ci].strip() == "yes"
                    break

    if final is None:
        return False, None, circular, agreement
    seq = _longest_seq(final) or ""
    length = len(seq) or None
    return length is not None, length, circular, agreement


def _merge_tsv(sources: list[Path], dest: Path) -> None:
    """Concatenate TSVs sharing a header into one (header written once). When no source
    exists any more the old merged file is removed: a 12_variants summary from an earlier
    run with --references was otherwise still read by QC after a run without."""
    existing = [p for p in sources if p.exists()]
    if not existing:
        if dest.is_file():
            dest.unlink()
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    header_written = False
    with open(dest, "w", encoding="utf-8") as out:
        for src in existing:
            with open(src, encoding="utf-8") as fh:
                lines = fh.read().splitlines()
            if not lines:
                continue
            if not header_written:
                out.write(lines[0] + "\n")
                header_written = True
            for line in lines[1:]:
                if line.strip():
                    out.write(line + "\n")


def publish(out_dir: Path) -> None:
    """Collect the isolated per-barcode subtrees into the canonical top layout.

    Merges each stage's summary TSV across barcodes and copies the small final
    deliverables (consensus/polished/reoriented FASTA, annotations, VCFs) up to
    ``<out>/<stage_dir>/`` — the layout ``qc`` / ``export`` / ``benchmark`` read.
    Idempotent: safe to re-run after adding more barcodes.
    """
    out_dir = Path(out_dir)
    barcodes_root = out_dir / "barcodes"
    if not barcodes_root.is_dir():
        return
    subtrees = sorted(p for p in barcodes_root.iterdir() if p.is_dir())

    # 1. merge summary TSVs.
    for stage_dir, name in _SUMMARY_FILES:
        sources = [st / stage_dir / name for st in subtrees]
        _merge_tsv(sources, out_dir / stage_dir / name)
    # each barcode's linearisation, one table for the run: none without a cut site
    from . import linearisation
    _merge_tsv([linearisation.path_for(st / _DIRS["support"], st.name) for st in subtrees],
               out_dir / _DIRS["support"] / linearisation.SUMMARY_FILENAME)

    # 2. copy per-barcode final artifacts (skip summary TSVs; files only). A barcode's
    # previously published files go first: its stages may no longer produce them (a 10b_polish
    # from an earlier run that rotated would otherwise stay the "final" sequence QC reads).
    for stage_dir in _ARTIFACT_DIRS:
        dest_dir = out_dir / stage_dir
        if not dest_dir.is_dir():
            continue
        for st in subtrees:
            bc = st.name
            for f in dest_dir.iterdir():
                if f.is_file() and f.name not in _KNOWN_SUMMARIES and (
                        f.name == bc or f.name.startswith((bc + ".", bc + "_"))):
                    f.unlink()
    for stage_dir in _ARTIFACT_DIRS:
        dest_dir = out_dir / stage_dir
        for st in subtrees:
            src_dir = st / stage_dir
            if not src_dir.is_dir():
                continue
            for f in src_dir.iterdir():
                if f.is_file() and f.name not in _KNOWN_SUMMARIES:
                    dest_dir.mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(f, dest_dir / f.name)
