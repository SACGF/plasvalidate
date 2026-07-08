"""Per-barcode pipeline orchestration.

This module runs **one barcode through all stages**, single-threaded in Python —
the unit of work that a Celery task will wrap. Concurrency across barcodes is the
orchestrator's job (a process pool today via ``-p``; a Celery ``group`` later), not
something any stage does internally.

Design contract (built for Celery, CLI for now):

* :func:`run_barcode` fully describes one sample's run as
  ``(barcode, raw_dir, subtree, config)`` — no argparse, no globals, no shared
  mutable state. It works inside an isolated per-barcode directory tree
  (``<out>/barcodes/<barcode>/01_concat … 12_variants``) so two barcodes never
  touch the same file. That isolation is exactly what lets a broker fan the work
  out across machines.
* Every stage runs with ``processes=1`` (no inner ``mp.Pool``). The only
  parallelism handed downward is ``config.threads``, and only to the external
  tools that genuinely thread — Flye (assemble) and Medaka (polish).
* :func:`publish` collects the isolated per-barcode outputs back into the
  canonical top-level layout (merged summary TSVs + copied final artifacts) that
  ``qc`` / ``export`` / ``benchmark`` already read, so nothing downstream changes.
"""

from __future__ import annotations

import shutil
import time
from dataclasses import dataclass
from pathlib import Path

from .config import PipelineConfig
from .fastq import is_fastq
from .steps import annotate as annotate_step
from .steps import assemble as assemble_step
from .steps import concat as concat_step
from .steps import deconcat as deconcat_step
from .steps import hostfilter as hostfilter_step
from .steps import polish as polish_step
from .steps import predict as predict_step
from .steps import reconcile as reconcile_step
from .steps import reorient as reorient_step
from .steps import stats as stats_step
from .steps import subsample as subsample_step
from .steps import variants as variants_step

# Ordered stages (mirrors cli.AUTO_STAGES; kept here so pipeline has no CLI import).
STAGES = [
    "concat", "filter", "trim", "predict", "subsample", "assemble", "deconcat",
    "reconcile", "polish", "reorient", "annotate", "variants",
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
    "polish": "09_polish",
    "reorient": "10_reorient",
    "annotate": "11_annotate",
    "variants": "12_variants",
}


@dataclass
class BarcodeResult:
    """Lightweight, picklable outcome of one barcode's run (the task return)."""

    barcode: str
    subtree: Path
    produced: bool = False
    length: int | None = None
    circular: bool = False
    status: str = "ok"          # ok | error
    error: str | None = None
    seconds: float = 0.0


def _has_fastq(directory: Path) -> bool:
    return directory.is_dir() and any(
        is_fastq(p) for p in directory.iterdir() if p.is_file()
    )


def run_barcode(
    barcode: str,
    raw_dir: Path,
    subtree: Path,
    config: PipelineConfig,
    *,
    host_reference: Path | None = None,
    references: Path | None = None,
    approx_size: int | None = None,
    start: str = "concat",
) -> BarcodeResult:
    """Run every active stage for a single barcode inside its own subtree.

    ``raw_dir`` is the barcode's raw MinKNOW directory (``fastq_pass/<barcode>``),
    used only by the concat stage. Later stages read the subtree. Each stage is a
    batch of exactly one barcode, so the existing batch-shaped stages (predict,
    reconcile) work unchanged. ``approx_size`` is this barcode's operator-declared
    size (from the sample sheet), used as predict's fallback.
    """
    subtree = Path(subtree)
    start_i = STAGES.index(start)

    def active(stage: str) -> bool:
        return STAGES.index(stage) >= start_i

    def d(stage: str) -> Path:
        return subtree / _DIRS[stage]

    ext = ".fastq.gz" if config.compress else ".fastq"
    t0 = time.perf_counter()

    try:
        # -- concat (per-barcode worker; the one stage whose input is raw) -----
        if active("concat"):
            d("concat").mkdir(parents=True, exist_ok=True)
            concat_step.concat_barcode(
                raw_dir, d("concat") / f"{barcode}{ext}",
                compress=config.compress, progress=None,
            )

        # -- filter (host, optional) ------------------------------------------
        if active("filter") and host_reference is not None:
            hostfilter_step.run(
                d("concat"), d("filter"), host_reference,
                processes=1, min_coverage=config.host_min_coverage,
                compress=config.compress, progress=None,
            )

        # reads for trim = host-filtered if present, else concat output.
        trim_input = d("filter") if _has_fastq(d("filter")) else d("concat")

        # -- trim (length/quality + read-length histogram) --------------------
        if active("trim"):
            stats_step.run(
                trim_input, d("trim"),
                processes=1,
                min_length=config.min_length,
                max_length=config.max_length,
                min_quality=config.min_quality,
                hist_bin=config.hist_bin,
                compress=config.compress, progress=None,
            )

        # -- predict (read-length size estimate) ------------------------------
        if active("predict"):
            approx = {barcode: approx_size} if approx_size else None
            predict_step.run(
                d("trim"), d("predict"),
                min_size=config.min_size,
                approx_sizes=approx,
            )

        sizes_path = d("predict") / predict_step.PREDICTED_SIZES_FILENAME

        # -- subsample (coverage-target using predicted size) -----------------
        if active("subsample"):
            subsample_step.run(
                d("trim"), sizes_path, d("subsample"),
                processes=1,
                min_plasmid_size=config.min_plasmid_size,
                target_coverage=config.target_coverage,
                min_coverage_frac=config.min_coverage_frac,
                subsamples=config.subsamples,
                seed=config.seed,
                window_low=config.read_window_low,
                window_high=config.read_window_high,
                compress=config.compress, progress=None,
            )

        # -- assemble (Flye per subsample; read-deconcat pre-pass) ------------
        if active("assemble"):
            asm_sizes = (
                predict_step.read_predicted_sizes(sizes_path)
                if sizes_path.exists() else None
            )
            assemble_step.run(
                d("subsample"), d("assemble"),
                processes=1, threads=config.threads,
                sizes=asm_sizes,
                deconcat_reads=config.deconcat_reads,
                deconcat_copy_tol=config.deconcat_read_copy_tol,
                progress=None,
            )

        # -- deconcat (collapse concatemer assemblies) ------------------------
        if active("deconcat"):
            deconcat_step.run(
                d("assemble"), sizes_path, d("deconcat"),
                processes=1, size_tol=config.deconcat_tolerance,
                progress=None,
            )

        # -- reconcile (majority-length consensus of the subsamples) ----------
        if active("reconcile"):
            reconcile_step.run(
                d("deconcat"), d("reconcile"),
                tolerance=config.reconcile_tolerance,
            )

        # -- polish (Medaka) --------------------------------------------------
        if active("polish"):
            polish_step.run(
                d("reconcile"), d("trim"), d("polish"),
                processes=1, model=config.medaka_model,
                threads=config.threads, medaka_cmd=config.medaka_cmd,
                max_overlap=config.polish_max_overlap,
                progress=None,
            )

        # -- reorient (rotate/strand to reference, optional) ------------------
        if active("reorient") and references is not None:
            reorient_step.run(
                d("polish"), d("reorient"), references,
                processes=1, min_coverage=config.reorient_min_coverage,
                progress=None,
            )

        # most-processed sequence: reorient if it ran, else polish.
        final_dir = (
            d("reorient")
            if (d("reorient").is_dir() and any(d("reorient").glob("*.fasta")))
            else d("polish")
        )

        # -- annotate (pLannotate) --------------------------------------------
        if active("annotate"):
            annotate_step.run(
                final_dir, d("annotate"),
                processes=1, progress=None,
            )

        # -- variants (vs reference, optional) --------------------------------
        if active("variants") and references is not None:
            variants_step.run(
                final_dir, d("variants"), references,
                processes=1, min_coverage=config.reorient_min_coverage,
                progress=None,
            )

        produced, length, circular = _final_stats(subtree, barcode)
        return BarcodeResult(
            barcode=barcode, subtree=subtree, produced=produced,
            length=length, circular=circular, status="ok",
            seconds=time.perf_counter() - t0,
        )
    except Exception as exc:  # a failed barcode must not sink the whole batch
        return BarcodeResult(
            barcode=barcode, subtree=subtree, status="error",
            error=f"{type(exc).__name__}: {exc}",
            seconds=time.perf_counter() - t0,
        )


# --------------------------------------------------------------------------
# Pool entry point + finalisation ("publish" the isolated subtrees).
# --------------------------------------------------------------------------

def _run_barcode_task(task: tuple) -> BarcodeResult:
    """Picklable process-pool entry point (spawn-safe on Windows)."""
    barcode, raw_dir, subtree, config, host_reference, references, approx, start = task
    return run_barcode(
        barcode, raw_dir, subtree, config,
        host_reference=host_reference, references=references,
        approx_size=approx, start=start,
    )


# Summary TSVs to merge from each subtree into the top-level canonical layout.
_SUMMARY_FILES = [
    ("03_trim", "stats.tsv"),
    ("03_trim", "length_hist.tsv"),
    ("04_predict", "predicted_sizes.tsv"),
    ("05_subsample", "subsample_summary.tsv"),
    ("06_assemble", "assembly_summary.tsv"),
    ("07_deconcat", "deconcat_summary.tsv"),
    ("08_reconcile", "reconcile_summary.tsv"),
    ("09_polish", "polish_summary.tsv"),
    ("10_reorient", "reorient_summary.tsv"),
    ("11_annotate", "annotation_summary.tsv"),
    ("12_variants", "variant_summary.tsv"),
]

# Known summary filenames (excluded when copying per-barcode artifacts).
_KNOWN_SUMMARIES = {name for _, name in _SUMMARY_FILES} | {"readdeconcat_summary.tsv"}

# Stage dirs whose per-barcode *final* files are republished to the top level
# (small deliverables only — big intermediates stay in the subtree).
_ARTIFACT_DIRS = ["08_reconcile", "09_polish", "10_reorient", "11_annotate", "12_variants"]


def _final_stats(subtree: Path, barcode: str) -> tuple[bool, int | None, bool]:
    """Read the barcode's final length + circularity from its subtree."""
    from .steps.reorient import _longest_seq

    final = None
    for sub in ("10_reorient", "09_polish"):
        for suffix in (".fasta", ".fa", ".fna"):
            cand = subtree / sub / f"{barcode}{suffix}"
            if cand.exists():
                final = cand
                break
        if final:
            break
    if final is None:
        return False, None, False
    seq = _longest_seq(final) or ""
    length = len(seq) or None

    circular = False
    rec = subtree / "08_reconcile" / "reconcile_summary.tsv"
    if rec.exists():
        with open(rec, encoding="utf-8") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            ci = header.index("circular") if "circular" in header else None
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if parts and parts[0] == barcode and ci is not None and ci < len(parts):
                    circular = parts[ci].strip().lower() == "yes"
                    break
    return length is not None, length, circular


def _merge_tsv(sources: list[Path], dest: Path) -> None:
    """Concatenate TSVs sharing a header into one (header written once)."""
    existing = [p for p in sources if p.exists()]
    if not existing:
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

    # 2. copy per-barcode final artifacts (skip summary TSVs; files only).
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
