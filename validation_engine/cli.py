"""Command-line interface for validation_engine.

Usage::

    python -m validation_engine [-p N] concat -i <fastq_pass> -o <outdir>
    python -m validation_engine [-p N] stats  -i <concat_dir> -o <outdir>
    python -m validation_engine [-p N] auto   <run_dir>       -o <outdir>

``-p/--processes`` is a pipeline-wide option and precedes the subcommand.
"""

from __future__ import annotations

import argparse
import json
import logging
import math
import sys
import time
from pathlib import Path

import multiprocessing as mp

from . import __version__
from . import annotate_cache
from . import pipeline as pipeline_mod
from .config import (COMPRESS_CHOICES, GPU_ERRORS, HET_MIN_SITES, HYBRID_PASS_FAILED,
                     PRESET_GIVES_UP, PRESETS, QC_SETTING_OFF, QC_SETTING_RANGES,
                     PipelineConfig, _compress_from_args, preset_values)
from .fastq import barcode_name, find_barcode_files, is_reads, peek_lengths
from .progress import BarcodeProgress
from .tsv import read_tsv
from .steps import annotate as annotate_step
from .steps import assemble as assemble_step
from .steps import concat as concat_step
from .steps import deconcat as deconcat_step
from .steps import hostfilter as hostfilter_step
from .steps import polish as polish_step
from .steps import predict as predict_step
from . import crosscheck as crosscheck_mod
from . import benchmark as benchmark_mod
from . import export as export_mod
from . import qc as qc_mod
from . import samplesheet as samplesheet_mod
from .steps import readdeconcat as readdeconcat_step
from .steps import reconcile as reconcile_step
from .steps import reorient as reorient_step
from .steps import stats as stats_step
from .steps import subsample as subsample_step
from .steps import variants as variants_step

# Ordered pipeline stages for `auto` (the stage vocabulary used by --start).
AUTO_STAGES = [
    "concat", "filter", "trim", "predict", "subsample", "assemble", "deconcat",
    "reconcile", "refine", "polish", "reorient", "repolish", "annotate", "variants", "support",
]
_START_HELP = (
    "start at this stage, one of: " + ", ".join(AUTO_STAGES) + ". The stages before it are "
    "reused from -o; it and every later stage are re-run, and what an earlier run left in "
    "them is cleared first (default: concat)"
)


def _barcode_worker(conn, fn, idle=None, workers: int = 1) -> None:
    """A barcode worker: run each task the parent sends, send back its result, until None.
    *idle* counts the run's workers left without a barcode (pipeline.share_idle_cores)."""
    if idle is not None:
        pipeline_mod.share_idle_cores(idle, workers)
    while True:
        task = conn.recv()
        if task is None:
            return
        t0 = time.perf_counter()
        try:
            res = fn(task)
        except Exception as exc:             # run_barcode catches its own; this is a backstop
            res = pipeline_mod.BarcodeResult(barcode=task[0], subtree=task[2], status="error",
                                             error=f"{type(exc).__name__}: {exc}",
                                             seconds=time.perf_counter() - t0)
        conn.send(res)


def _run_barcodes(tasks: list, workers: int, fn, on_result) -> None:
    """Run *fn* on every task across *workers* long-lived processes, calling *on_result* with
    each result as it comes. multiprocessing.Pool never returns a task whose worker was killed
    (an out-of-memory kill), so the whole run hung on it. Here each worker is handed one task
    at a time over its own pipe, so the parent knows what a dead worker held: that barcode is
    recorded as an error, with the marker QC fails it on, and a fresh worker takes the rest.
    Workers live across barcodes, so per-worker state (a loaded model) is kept."""
    from multiprocessing.connection import wait

    ctx = mp.get_context()
    pending = list(tasks)
    slots: dict = {}                         # sentinel -> [process, conn, task, started]
    # workers left without a barcode once none is left to hand out (and those never started):
    # the barcodes still running share their cores (pipeline.stage_threads)
    idle = ctx.Value("i", max(0, workers - len(pending)))

    def start_worker() -> None:
        parent, child = ctx.Pipe()
        proc = ctx.Process(target=_barcode_worker, args=(child, fn, idle, workers),
                           daemon=True)
        proc.start()
        child.close()
        slots[proc.sentinel] = [proc, parent, None, 0.0]

    def hand_out(slot) -> None:
        if pending:
            slot[2], slot[3] = pending.pop(0), time.perf_counter()
            slot[1].send(slot[2])
        else:
            slot[2] = None
            slot[1].send(None)
            with idle.get_lock():
                idle.value += 1

    for _ in range(min(workers, len(pending))):
        start_worker()
    for slot in list(slots.values()):
        hand_out(slot)
    while slots:
        ready = wait([s[1] for s in slots.values()] + list(slots))
        for key, slot in list(slots.items()):
            proc, conn, task, started = slot
            if conn in ready or (key in ready and conn.poll()):
                try:
                    res = conn.recv()
                except EOFError:             # died mid-send: handled as a death below
                    res = None
                if res is not None:
                    on_result(res)
                    hand_out(slot)
                    continue
            if key in ready or not proc.is_alive():
                del slots[key]
                conn.close()
                proc.join()
                if task is not None:         # it died holding a barcode
                    error = (f"the worker process was killed (exit {proc.exitcode}), most "
                             f"likely out of memory")
                    Path(task[2]).mkdir(parents=True, exist_ok=True)
                    pipeline_mod._write_error_marker(task[2], error, None)
                    on_result(pipeline_mod.BarcodeResult(
                        barcode=task[0], subtree=task[2], status="error", error=error,
                        seconds=time.perf_counter() - started))
                if pending:
                    start_worker()
                    hand_out(slots[list(slots)[-1]])
                elif task is not None:       # no barcode is left for its cores either
                    with idle.get_lock():
                        idle.value += 1


def _polish_rows(out: Path, stage: str) -> list[tuple[str, str, str]]:
    """``(barcode, status, note)`` from *stage*'s polish summary in the run at *out*."""
    path = Path(out) / stage / "polish_summary.tsv"
    if not path.exists():
        return []
    header, rows = read_tsv(path)
    col = {name: i for i, name in enumerate(header)}

    def cell(row, name):
        return row[col[name]] if name in col and len(row) > col[name] else ""
    return [(cell(row, "barcode"), cell(row, "status"), cell(row, "note")) for row in rows]


def _polish_failures(out: Path) -> list[tuple[str, str]]:
    """``(barcode, note)`` for every barcode whose Medaka polish failed in the run at *out*."""
    return [(bc, note) for bc, status, note in _polish_rows(out, "09_polish")
            if status == "polish_failed"]


def _partial_polish_failures(out: Path) -> list[tuple[str, str]]:
    """``(barcode, what failed)`` for every barcode that lost a Medaka pass while a polished
    sequence was still delivered (each WARNs QC): the hac strand hybrid's bacterial-model
    pass, or the re-polish after rotation."""
    partial = []
    for stage, where in (("09_polish", ""), ("10b_polish", "re-polish: ")):
        for bc, status, note in _polish_rows(out, stage):
            if stage == "10b_polish" and status in ("polish_failed", "failed"):
                partial.append((bc, f"re-polish after rotation failed ({note})"))
            elif status == "ok" and HYBRID_PASS_FAILED in note:
                partial.append((bc, where + note[note.find(HYBRID_PASS_FAILED):]))
    return partial


def _report_polish_failures(out: Path) -> int:
    """Say loudly, at the end of a run, which samples Medaka failed to polish (each FAILs QC)
    and which lost one of its passes (each WARNs); returns how many. Silent when none did."""
    failed, partial = _polish_failures(out), _partial_polish_failures(out)
    if not failed and not partial:
        return 0
    bar = "!" * 78
    print(f"\n{bar}")
    if failed:
        print(f"!! MEDAKA POLISHING FAILED FOR {len(failed)} SAMPLE(S): each FAILs QC and its "
              f"delivered\n!! sequence is the un-polished draft.")
        for barcode, note in failed:
            print(f"!!   {barcode}: {note[:120]}")
    if partial:
        print(f"!! MEDAKA FAILED PART OF THE POLISH FOR {len(partial)} SAMPLE(S): each WARNs "
              f"QC and its\n!! delivered sequence lacks that pass.")
        for barcode, what in partial:
            print(f"!!   {barcode}: {what[:120]}")
    if any(k in note for _, note in failed + partial for k in GPU_ERRORS):
        print("!! The GPU ran out of memory (another job was using it). Run again with the GPU "
              "free,\n!! or hide it from Medaka with CUDA_VISIBLE_DEVICES=''.")
    print(bar)
    return len(failed) + len(partial)


def _format_duration(seconds: float) -> str:
    total = int(round(seconds))
    h, rem = divmod(total, 3600)
    m, s = divmod(rem, 60)
    if h:
        return f"{h}h {m}m {s}s"
    if m:
        return f"{m}m {s}s"
    return f"{s}s"


def _cli_compress(args: argparse.Namespace) -> bool:
    """--compress/--uncompressed for a standalone step, resolved against its -o folder."""
    return pipeline_mod.resolve_compress(_compress_from_args(args), args.output)[0]


def _qc_setting(key: str):
    """The argparse type of a QC setting's flag: a number inside its range
    (config.QC_SETTING_RANGES, the portal's form uses the same), or the one value outside it
    that keeps a meaning of its own (QC_SETTING_OFF). Outside, a threshold switches its check
    off or fails every sample, so it is refused with the range named."""
    lo, hi = QC_SETTING_RANGES[key]
    off = QC_SETTING_OFF.get(key)
    whole = type(getattr(PipelineConfig, key)) is int

    def parse(text: str):
        try:
            value = float(text)
        except ValueError:
            raise argparse.ArgumentTypeError(f"expected a number, got {text!r}")
        if not math.isfinite(value) or (whole and not value.is_integer()):
            raise argparse.ArgumentTypeError(
                f"expected a {'whole ' if whole else ''}number, got {text!r}")
        if not (lo <= value <= hi or value == off):
            span = f"between {lo:g} and {hi:g}"
            raise argparse.ArgumentTypeError(
                f"must be {off:g} or {span}" if off is not None else f"must be {span}")
        return int(value) if whole else value

    parse.__name__ = key
    return parse


def _primer_mismatches(text: str) -> int:
    try:
        n = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"{text!r} is not a whole number") from None
    if not 0 <= n <= 6:
        raise argparse.ArgumentTypeError("must be 0 to 6")
    return n


def _cut_site(text: str) -> str:
    """--cut-site: an enzyme's name or 5 to 30 bases (linearisation.parse_cut_site)."""
    from .linearisation import check_cut_site
    try:
        return check_cut_site(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from None


def _het_min_sites(text: str) -> int:
    """--het-min-variable: a whole number no lower than the check can use, up to its range."""
    try:
        value = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"expected a whole number, got {text!r}")
    if value < HET_MIN_SITES:
        raise argparse.ArgumentTypeError(
            f"must be at least {HET_MIN_SITES}: the mixed-clone check only phases reads that "
            f"cover {HET_MIN_SITES} variable positions, so fewer can never call a mixture")
    return _qc_setting("het_min_variable")(text)


# Preset settings whose flag is the negation of the setting (--no-second-plasmid sets
# no_second_plasmid, and second_plasmid is its opposite).
_NEGATED_ARGS = {"second_plasmid": "no_second_plasmid", "het_coseg": "no_coseg"}


def _preset_arg_defaults(preset: str | None) -> dict:
    """The argparse defaults preset *preset* gives auto and run-barcode: its settings, by
    flag. Defaults, so a flag given on the command line still wins."""
    values = preset_values(preset)
    out = {}
    for key, value in values.items():
        if key in _NEGATED_ARGS:
            out[_NEGATED_ARGS[key]] = not value
        else:
            out[key] = value
    return out


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse the command line, with a --preset's settings as the defaults (main uses this).
    Parsed once to find the preset, then again with its values as the defaults, so each
    setting is the flag given, else the preset's, else the engine's default."""
    args = build_parser().parse_args(argv)
    preset = getattr(args, "preset", None)
    if preset and preset != "default":
        args = build_parser(preset=preset).parse_args(argv)
    return args


def build_parser(preset: str | None = None) -> argparse.ArgumentParser:
    preset_defaults = _preset_arg_defaults(preset) if preset else {}
    parser = argparse.ArgumentParser(
        prog="validation-engine",
        description="Pure-Python ONT plasmid validation pipeline.",
    )
    parser.add_argument("--version", action="version", version=f"PlasValidate {__version__}")
    parser.add_argument("-v", "--verbose", action="store_true", help="show info-level logs")
    # Pipeline-wide option, placed before the subcommand:
    #   python -m validation_engine -p 6 concat -i ... -o ...
    parser.add_argument(
        "-p", "--processes", type=int, default=1, metavar="N",
        help="number of barcodes to process in parallel (default: 1)",
    )

    # -- shared option groups ---------------------------------------------
    preset_opt = argparse.ArgumentParser(add_help=False)
    preset_opt.add_argument(
        "--preset", choices=list(PRESETS), default="default",
        help="the built-in settings to start from (default: %(default)s). 'fast': "
             + PRESET_GIVES_UP["fast"].replace("%", "%%") + " Any setting given on the "
             "command line wins over the preset's.",
    )

    prog_opt = argparse.ArgumentParser(add_help=False)
    prog_opt.add_argument(
        "--no-progress", action="store_true",
        help="disable inline per-barcode progress output",
    )

    comp_opt = argparse.ArgumentParser(add_help=False)
    comp_opt.add_argument(
        "--compress", choices=COMPRESS_CHOICES, default=None,
        help="intermediate read files: 'auto' (default) writes plain .fastq while the output "
             "filesystem is under half full and .fastq.gz from half full up (plain costs 2-3x "
             "the disk, gzip costs CPU, less with ISA-L), 'on' always gzips, 'off' never does",
    )
    comp_opt.add_argument(
        "--uncompressed", action="store_true",
        help="same as --compress off (kept for existing scripts)",
    )

    filt_opt = argparse.ArgumentParser(add_help=False)
    filt_opt.add_argument(
        "--min-length", type=int, default=PipelineConfig.min_length, metavar="BP",
        help="drop reads shorter than this (default: %(default)s = off)",
    )
    filt_opt.add_argument(
        "--max-length", type=int, default=PipelineConfig.max_length, metavar="BP",
        help="drop reads longer than this (default: %(default)s = off)",
    )
    filt_opt.add_argument(
        "--min-quality", type=float, default=PipelineConfig.min_quality, metavar="Q",
        help="drop reads with mean quality below this (default: %(default)s)",
    )

    host_opt = argparse.ArgumentParser(add_help=False)
    host_opt.add_argument(
        "--host-min-coverage", type=float, default=PipelineConfig.host_min_coverage, metavar="F",
        help="drop reads whose best host alignment covers >= this fraction of the "
             "read (default: %(default)s; use 0 for EPI2ME's any-alignment-drops behaviour)",
    )

    hist_opt = argparse.ArgumentParser(add_help=False)
    hist_opt.add_argument(
        "--hist-bin", type=int, default=PipelineConfig.hist_bin, metavar="BP",
        help="read-length histogram bin width in bp (default: %(default)s)",
    )

    asm_opt = argparse.ArgumentParser(add_help=False)
    asm_opt.add_argument(
        "--threads", type=int, default=PipelineConfig.threads, metavar="N",
        help="assembler threads per barcode (default: %(default)s; combine with -p for "
             "barcode-level parallelism)",
    )
    asm_opt.add_argument(
        "--no-deconcat-reads", action="store_true",
        help="disable read-level de-concatenation (collapsing tandem-concatemeric "
             "reads to a monomer before Flye). Requires predicted sizes; on by default.",
    )
    asm_opt.add_argument(
        "--deconcat-read-copy-tol", type=float, default=PipelineConfig.deconcat_read_copy_tol, metavar="F",
        help="how close a read length must be to a whole-number multiple of the "
             "predicted size to be treated as a tandem concatemer (default: %(default)s)",
    )
    asm_opt.add_argument(
        "--flye-timeout", type=int, default=PipelineConfig.flye_timeout, metavar="SEC",
        help="per-Flye-assembly wall-clock cap in seconds (default: %(default)s). A pathological "
             "read set can wedge Flye for hours and block the whole batch; on timeout the "
             "assembly is killed and treated as no-assembly (the adaptive loop moves on). "
             "0 disables the cap.",
    )
    asm_opt.add_argument(
        "--flye-max-gb", type=float, default=PipelineConfig.flye_max_gb, metavar="GB",
        help="per-Flye-assembly memory cap in GB (address space / RLIMIT_AS; default: "
             "%(default)s = off). A pathological read set can make Flye's minimap2 balloon to "
             "tens of GB and OOM-kill the whole batch; with a cap the runaway hits its own limit "
             "and is treated as no-assembly (the adaptive loop moves on). 0 disables the cap. "
             "Unix only.",
    )

    deconcat_opt = argparse.ArgumentParser(add_help=False)
    deconcat_opt.add_argument(
        "--deconcat-tolerance", type=float, default=PipelineConfig.deconcat_tolerance, metavar="F",
        help="collapse a concatemer only if its implied unit is within this "
             "fraction of the predicted size (default: %(default)s)",
    )

    # --reconcile-tolerance is the one reconcile option the standalone `reconcile` step uses;
    # everything in reconcile_opt below is the adaptive size logic, which only `auto` and
    # `run-barcode` run.
    reconcile_tol_opt = argparse.ArgumentParser(add_help=False)
    reconcile_tol_opt.add_argument(
        "--reconcile-tolerance", type=float, default=PipelineConfig.reconcile_tolerance, metavar="F",
        help="relative length tolerance for treating two subsample assembly "
             "lengths as the same size (default: %(default)s = 2%%). A strict >50%% "
             "cluster within this tolerance is required for a size consensus; "
             "loosen it if genuine same-plasmid subsamples vary more.",
    )

    reconcile_opt = argparse.ArgumentParser(add_help=False)
    reconcile_opt.add_argument(
        "--size-anchor-tol", type=float, default=PipelineConfig.size_anchor_tol, metavar="F",
        help="how close a subsample-length cluster must be to a size anchor "
             "(operator approx_size, or the read-length prediction) to count as "
             "size-concordant (default: %(default)s = 3%%). Reconcile prefers a concordant "
             "cluster over a mere count-majority; beyond this from every anchor the "
             "consensus is flagged size_conflict.",
    )
    reconcile_opt.add_argument(
        "--anchor-confirm", type=int, default=PipelineConfig.anchor_confirm, metavar="N",
        help="stop the adaptive assembly loop early once N subsamples land within the "
             "reconcile tolerance of the expected/predicted size (default: %(default)s) — "
             "conclusive without waiting for a >50%% majority. 0 disables the early stop.",
    )
    reconcile_opt.add_argument(
        "--no-hard-retry", action="store_true",
        help="disable the extra high-coverage assembly attempt made when no subsample "
             "cluster matches the expected size (a hard/failed plasmid).",
    )
    reconcile_opt.add_argument(
        "--hard-retry-coverage", type=float, default=PipelineConfig.hard_retry_coverage, metavar="X",
        help="coverage multiple (of --target-coverage) for the hard-retry draw "
             "(default: %(default)s).",
    )
    reconcile_opt.add_argument(
        "--assembler", default=PipelineConfig.assembler,
        choices=["flye", "miniasm", "canu"], metavar="NAME",
        help="primary assembler for each subsample: 'miniasm' (miniasm + minipolish, the "
             "default: more accurate, faster and reproducible on the 384-clone benchmark), "
             "'flye' (--nano-hq) or 'canu' (needs canu on PATH). The "
             "--fallback-assembler still applies on failure regardless (default: %(default)s).",
    )
    reconcile_opt.add_argument(
        "--fallback-assembler", default=PipelineConfig.fallback_assembler,
        choices=["miniasm", "canu", "flye", "none"],
        metavar="NAME",
        help="assembler to retry a barcode with when the primary yields no on-size (or "
             "no) assembly after the hard-retry: 'flye' (the default behind miniasm: its "
             "repeat graph is paid for only where miniasm failed or conflicted with the "
             "read-length size prior), 'miniasm' or 'canu' (behind a Flye primary), or "
             "'none' to disable (default: %(default)s). Fires only on failure, so the common "
             "path is unchanged. A missing tool is a non-fatal no-op.",
    )
    # Not yet implemented (it logs a warning and runs the standard path), so it is left out of
    # the help; still accepted so existing scripts that pass it keep working.
    reconcile_opt.add_argument("--ensemble", action="store_true", help=argparse.SUPPRESS)
    reconcile_opt.add_argument(
        "--no-read-consensus", dest="no_read_consensus", action="store_true",
        help="disable the last-resort read-guided consensus (Feature 13): on a persistent "
             "size_conflict where the reads are full-length, orient them and take an abPOA "
             "(pyabpoa) consensus as the draft. Fires only after the assembler fallbacks; an "
             "off-size result stays size_conflict, so it never ships the collapsed length.",
    )
    reconcile_opt.add_argument(
        "--read-consensus-min-reads", type=int, default=PipelineConfig.read_consensus_min_reads, metavar="N",
        help="minimum full-length reads required to attempt the read-guided consensus "
             "(default: %(default)s).",
    )
    reconcile_opt.add_argument(
        "--read-consensus-min-fraction", type=float, default=PipelineConfig.read_consensus_min_fraction, metavar="F",
        help="the full-length reads must also be at least this fraction of all reads to "
             "attempt the read-guided consensus (default: %(default)s).",
    )

    polish_opt = argparse.ArgumentParser(add_help=False)
    polish_opt.add_argument(
        "--no-hac-hybrid", action="store_true",
        help="hac reads: polish with the hac model only, not also with the bacterial model "
             "combined strand by strand (on by default; sup reads are unaffected).",
    )
    polish_opt.add_argument(
        "--medaka-model", default=None, metavar="MODEL",
        help="Medaka model to polish with: a name Medaka knows, a model file, or 'auto' to let "
             "Medaka choose from the read headers. Given, it is used for every barcode in place "
             "of the bacterial methylation model and the hac model, in one pass (no hac "
             "hybrid). Not given: Medaka's bacterial methylation model (hac reads: their hac "
             f"model, then the bacterial model), or {PipelineConfig.medaka_model} with "
             "--no-bacteria.",
    )
    polish_opt.add_argument(
        "--basecaller-model", default=None, metavar="NAME",
        help="the basecaller model the reads came from (for example "
             "dna_r10.4.1_e8.2_400bps_sup@v4.3.0), for reads whose headers don't name it or "
             "name it wrongly. PlasValidate then picks Medaka's model from it and tells hac "
             "reads from sup by it. It must be a name Medaka knows.",
    )
    polish_opt.add_argument(
        "--offline", action="store_true",
        help="stop before the run if a Medaka model the reads need isn't installed, instead of "
             "trying to download it (the same as PLASVALIDATE_OFFLINE=1). Install models with "
             "'validation-engine models fetch'.",
    )
    polish_opt.add_argument(
        "--medaka-cmd", default=PipelineConfig.medaka_cmd, metavar="CMD",
        help="command to invoke Medaka (default: %(default)s). Use e.g. "
             "'conda run -n medaka medaka_consensus' to run it from a separate env.",
    )
    polish_opt.add_argument(
        "--medaka-timeout", type=int, default=PipelineConfig.medaka_timeout, metavar="SEC",
        help="per-Medaka-pass wall-clock cap in seconds (default: %(default)s; 0 disables). The "
             "polish analogue of --flye-timeout: a pathological input can wedge Medaka and block "
             "the whole batch; on timeout the pass is killed and treated as a polish failure "
             "(the un-polished draft is delivered).",
    )
    polish_opt.add_argument(
        "--medaka-max-depth", type=float, default=PipelineConfig.medaka_max_depth, metavar="X",
        help="hand Medaka an even sample of about this fold-depth of the draft (every k-th read "
             "across the whole file) instead of every read (default: %(default)s). A plasmid run "
             "is thousands of x deep and the consensus stops moving well below that, so the "
             "surplus is alignment time for nothing. 0 = every read.",
    )
    polish_opt.add_argument(
        "--polish-max-overlap", type=int, default=PipelineConfig.polish_max_overlap, metavar="BP",
        help="trim terminal self-overlap (wrap-around circular redundancy: the "
             "sequence's end repeating its start) up to this many bp from the "
             "polished output (default: %(default)s; 0 disables). Exact + tolerant "
             "(alignment) detection; internal duplications are left for de-concat.",
    )
    polish_opt.add_argument(
        "--no-bacteria", dest="no_bacteria", action="store_true",
        help="don't use Medaka's bacterial methylation model. By default polishing uses it "
             "(medaka_consensus --bacteria), which fixes the systematic Dam/Dcm-context "
             "miscalls and single-base homopolymer indels that plain models leave in "
             "(benchmark-confirmed, zero regressions). Needs Medaka >= 2.0.",
    )

    reorient_opt = argparse.ArgumentParser(add_help=False)
    reorient_opt.add_argument(
        "--references", type=Path, default=None, metavar="PATH",
        help="reference FASTA, or directory of <barcode>.fasta references, to "
             "reorient assemblies to. Skipped if omitted (matches EPI2ME).",
    )
    reorient_opt.add_argument(
        "--reference-match", choices=("name", "closest"),
        default=PipelineConfig.reference_match,
        help="with several references: 'name' checks each barcode against the one named "
             "after it or its alias; 'closest' against the design its plasmid differs from "
             "least, so the references need no naming (default: %(default)s)",
    )
    reorient_opt.add_argument(
        "--insert-reference", action="append", default=None, metavar="NAME",
        help="check the reference NAME (its header's first word) as an insert, a region of "
             "the plasmid, unless it is within 5%% of the plasmid's own length (then it is "
             "the whole design). Repeat for several. Otherwise a reference under half the "
             "plasmid's length is an insert.",
    )
    reorient_opt.add_argument(
        "--reorient-min-coverage", type=float, default=PipelineConfig.reorient_min_coverage, metavar="F",
        help="skip reorientation if the reference aligns to less than this "
             "fraction of its length (default: %(default)s, like EPI2ME)",
    )
    reorient_opt.add_argument(
        "--no-canonical-rotation", dest="no_canonical_rotation", action="store_true",
        help="with no --references, don't rotate the plasmid to its origin of replication "
             "(or to a fixed sequence-based frame when none is recognised); leave it at the "
             "assembler's arbitrary start/strand.",
    )
    reorient_opt.add_argument(
        "--repolish", dest="repolish", action="store_true",
        help="run a second Medaka pass after rotation. Off by default: the first pass already "
             "polishes the circular seam (reads are cut at the draft's origin), and on the "
             "profile barcodes a second pass changed no base.",
    )
    reorient_opt.add_argument(
        "--no-repolish", dest="no_repolish", action="store_true",
        help="don't run the second Medaka pass after rotation (the default; kept so existing "
             "scripts still work).",
    )

    annotate_cache_opt = argparse.ArgumentParser(add_help=False)
    annotate_cache_opt.add_argument(
        "--annotate-fast", dest="annotate_fast", action="store_true",
        default=PipelineConfig.annotate_fast,
        help="annotate with pLannotate's own fast mode (on in --preset fast): its SnapGene and "
             "FPbase features only, so no SwissProt protein names and no Rfam RNAs.",
    )
    annotate_cache_opt.add_argument(
        "--no-annotate-fast", dest="annotate_fast", action="store_false",
        help="annotate in full even under --preset fast.",
    )
    annotate_cache_opt.add_argument(
        "--rfam", dest="annotate_rfam", action="store_true",
        default=PipelineConfig.annotate_rfam,
        help="also search Rfam for structured non-coding RNAs (riboswitches, ribozymes, "
             "tRNAs). Off by default: it rarely adds a feature to a cloning vector and is "
             "pLannotate's slowest search. Ignored with --annotate-fast, which never runs it.",
    )
    annotate_cache_opt.add_argument(
        "--no-rfam", dest="annotate_rfam", action="store_false",
        help="don't search Rfam (the default).",
    )
    annotate_cache_opt.add_argument(
        "--no-annotate-cache", dest="no_annotate_cache", action="store_true",
        help="run pLannotate on every plasmid. By default a sequence already annotated by the "
             "same pLannotate, databases and options is copied from a cache instead (6-9 s "
             "saved per barcode).",
    )
    annotate_cache_opt.add_argument(
        "--annotate-cache-dir", default=PipelineConfig.annotate_cache_dir, metavar="DIR",
        help="where the annotation cache lives (default: %(default)s)",
    )
    annotate_cache_opt.add_argument(
        "--annotate-cache-gb", dest="annotate_cache_max_gb", type=float,
        default=PipelineConfig.annotate_cache_max_gb, metavar="GB",
        help="cap on the annotation cache's size; the least recently used entries go first "
             "(default: %(default)s; 0 = no cap)",
    )
    annotate_cache_opt.add_argument(
        "--annotate-cache-days", dest="annotate_cache_max_days", type=float,
        default=PipelineConfig.annotate_cache_max_days, metavar="DAYS",
        help="drop annotation cache entries unused for this many days "
             "(default: %(default)s = keep them)",
    )

    predict_opt = argparse.ArgumentParser(add_help=False)
    predict_opt.add_argument(
        "--min-size", type=int, default=PipelineConfig.min_size, metavar="BP",
        help="ignore read lengths below this when predicting plasmid size "
             "(default: %(default)s)",
    )
    predict_opt.add_argument(
        "--sample-sheet", type=Path, default=None, metavar="PATH",
        help="EPI2ME sample sheet (barcode,alias,approx_size). Its approx_size is "
             "used as a fallback when read-length prediction fails or is implausible "
             "(e.g. large plasmids with few full-length reads).",
    )

    subsample_opt = argparse.ArgumentParser(add_help=False)
    subsample_opt.add_argument(
        "--min-plasmid-size", type=int, default=PipelineConfig.min_plasmid_size, metavar="BP",
        help="skip barcodes whose predicted size is below this, before assembly "
             "(default: %(default)s; filters empty/non-sample barcodes)",
    )
    subsample_opt.add_argument(
        "--target-coverage", type=_qc_setting("target_coverage"),
        default=PipelineConfig.target_coverage, metavar="X",
        help="downsample each subsample to this fold coverage of the predicted size; the "
             "consensus-depth FAIL follows it unless --qc-min-consensus-depth is set "
             "(default: %(default)s; 0 = keep all; otherwise 20-10000)",
    )
    subsample_opt.add_argument(
        "--subsamples", type=int, default=PipelineConfig.subsamples, metavar="N",
        help="independent subsamples per barcode (default: %(default)s; EPI2ME uses 3). In "
             "'auto' this is also the batch size added per adaptive round.",
    )
    subsample_opt.add_argument(
        "--max-subsamples", type=int, default=PipelineConfig.max_subsamples, metavar="N",
        help="'auto' only: cap on adaptive subsampling. If the first --subsamples "
             "assemblies don't reach a majority size consensus, keep drawing more "
             "(in batches of --subsamples) until a majority is reached or this many "
             "have been assembled (default: %(default)s).",
    )
    subsample_opt.add_argument(
        "--min-coverage-frac", type=float, default=PipelineConfig.min_coverage_frac, metavar="F",
        help="skip (flag insufficient) barcodes below this fraction of "
             "--target-coverage, before assembly (default: %(default)s, i.e. 24x; EPI2ME "
             "uses 0.8). QC still holds the consensus to --target-coverage, so a barcode "
             "between the two FAILs on depth",
    )
    subsample_opt.add_argument(
        "--seed", type=int, default=PipelineConfig.seed, metavar="N",
        help="random seed for subsampling (default: %(default)s)",
    )
    subsample_opt.add_argument(
        "--read-window-low", type=float, default=PipelineConfig.read_window_low, metavar="F",
        help="EXPERIMENTAL, default OFF (0). Keep only reads at least this fraction "
             "of the predicted plasmid size before the coverage draw. Benchmarked as "
             "a REGRESSION for small circular plasmids (removing shorter reads makes "
             "Flye fail to circularise -> dimers), so left off; set e.g. 0.5 to try it.",
    )
    subsample_opt.add_argument(
        "--read-window-high", type=float, default=PipelineConfig.read_window_high, metavar="F",
        help="with --read-window-low, also drop reads longer than this fraction of the "
             "predicted size (default: %(default)s = no upper bound). Has no effect on its own; "
             "the always-on upper cap is --max-read-multiple.",
    )
    subsample_opt.add_argument(
        "--length-bias", type=float, default=PipelineConfig.length_bias, metavar="P",
        help="soft preference for longer reads in the coverage draw (weight = "
             "length**P; 0 = uniform, the default). Unlike --read-window it doesn't "
             "drop short reads, so it's safe for small circular plasmids; raise it "
             "(e.g. 1-2) to pull more repeat-spanning reads into every subsample. The "
             "hard-retry already applies a strong bias where a repeat collapse is "
             "detected, so the global default stays 0.",
    )
    subsample_opt.add_argument(
        "--auto-length-bias", type=float, default=PipelineConfig.auto_length_bias, metavar="P",
        help="auto-apply this length bias to the main draw ONLY when the reads show the "
             "concatemer/tandem signature — abundant near-full-length reads that are a "
             "minority of the pool, which a uniform draw would dilute and let Flye "
             "collapse (default: %(default)s). 0 disables; well-behaved plasmids stay uniform "
             "regardless.",
    )
    subsample_opt.add_argument(
        "--max-read-multiple", type=float, default=PipelineConfig.max_read_multiple, metavar="X",
        help="leave reads longer than X times the predicted size out of the ASSEMBLY "
             "subsamples (default: %(default)s; 0 disables). A single giant read (an "
             "irregular concatemer, or a low-complexity artefact such as a 50-200 kb poly-G "
             "read) can eat a subsample's coverage budget and wedge Flye until its timeout. "
             "Refine, polish and support still use every read.",
    )
    subsample_opt.add_argument(
        "--two-pass-sketch", action="store_true",
        help="Feature 11 (opt-in): run a cheap miniasm sketch first to estimate the plasmid "
             "length, then re-depth the pool draw to ~100x of THAT length before Flye. "
             "Self-calibrates coverage and helps repeats; costs one extra assembly, so it is "
             "off by default on modest hardware. The read-length prediction still anchors "
             "reconcile — the sketch sets only the coverage budget.",
    )
    subsample_opt.add_argument(
        "--sketch-coverage", type=float, default=PipelineConfig.sketch_coverage, metavar="X",
        help="--two-pass-sketch: coverage of the cheap miniasm sketch draw (default: %(default)s).",
    )
    subsample_opt.add_argument(
        "--sketch-redepth-coverage", type=float, default=PipelineConfig.sketch_redepth_coverage, metavar="X",
        help="--two-pass-sketch: re-depth the real pool draw to this fold-coverage of the "
             "sketch length before Flye (default: %(default)s).",
    )

    refine_opt = argparse.ArgumentParser(add_help=False)
    refine_opt.add_argument(
        "--refine-selection", choices=("v3", "file"), default=PipelineConfig.refine_selection,
        help="which reads the read-anchored consensus realigns: v3 = whole-plasmid reads "
             "first, in a fixed random order, up to --refine-strand-x per strand; file = the "
             "first reads in the file up to --refine-max-coverage, as before 1.0 "
             "(default: %(default)s).",
    )
    refine_opt.add_argument(
        "--refine-strand-x", type=_qc_setting("refine_strand_x"),
        default=PipelineConfig.refine_strand_x, metavar="X",
        help="with --refine-selection v3: fold-coverage of aligned bases the consensus takes "
             "from each strand (default: %(default)s; 50-10000).",
    )
    refine_opt.add_argument(
        "--refine-max-coverage", type=_qc_setting("refine_max_coverage"),
        default=PipelineConfig.refine_max_coverage, metavar="X",
        help="with --refine-selection file: cap the read-anchored consensus (refine) pileup "
             "at this fold-coverage of the draft (default: %(default)s; 0 = no cap; otherwise "
             "100-100000).",
    )
    refine_opt.add_argument(
        "--refine-min-agreement", type=_qc_setting("refine_min_agreement"),
        default=PipelineConfig.refine_min_agreement, metavar="F",
        help="a consensus column agrees when at least this fraction of its reads carry the "
             "consensus base; drives the consensus, the agreement track and the agreeing-"
             "columns check (default: %(default)s; 0.5-0.9).",
    )
    refine_opt.add_argument(
        "--align-min-mapq", type=_qc_setting("align_min_mapq"),
        default=PipelineConfig.align_min_mapq, metavar="N",
        help="minimum mapping quality for a read to count toward the consensus; the consensus "
             "depth and agreement checks are measured on these reads (default: %(default)s = "
             "keep all, as MAPQ is unreliable on the doubled circular reference; 0-60).",
    )
    refine_opt.add_argument(
        "--align-min-identity", type=_qc_setting("align_min_identity"),
        default=PipelineConfig.align_min_identity, metavar="F",
        help="minimum matched bases / alignment length for a read to count toward the "
             "consensus (default: %(default)s; 0.6-0.99).",
    )
    refine_opt.add_argument(
        "--align-min-read-frac", type=_qc_setting("align_min_read_frac"),
        default=PipelineConfig.align_min_read_frac, metavar="F",
        help="minimum fraction of a read that must align for it to count toward the consensus "
             "(default: %(default)s; 0.3-0.99).",
    )
    refine_opt.add_argument(
        "--no-all-reads", action="store_true",
        help="build the consensus only from reads 0.8-1.5x the plasmid's length, not reads of "
             "any length (the default).",
    )
    refine_opt.add_argument(
        "--support-max-depth", type=float, default=PipelineConfig.support_max_depth, metavar="X",
        help="base-support viewer: pile up an even sample of about this fold-depth (every k-th "
             "read across the whole file) instead of every read (default: %(default)s). "
             "The read checks (most reads disagree, split sites) use the same sample, never "
             "below --support-check-depth, so the verdict doesn't depend on it; 0 = every "
             "read.",
    )
    refine_opt.add_argument(
        "--support-check-depth", type=_qc_setting("support_check_depth"),
        default=PipelineConfig.support_check_depth, metavar="X",
        help="the fewest x of reads the read checks (most reads disagree, split sites, "
             "homopolymer lengths) pile up, whatever --support-max-depth says "
             "(default: %(default)s; 500-100000).",
    )

    het_opt = argparse.ArgumentParser(add_help=False)
    het_opt.add_argument(
        "--no-heterogeneity", action="store_true",
        help="disable the mixed-clone / heterogeneity verdict (on by default). It flags a prep "
             "with two plasmid species from co-segregating minority SNPs, instead of averaging "
             "them into one confident-but-wrong consensus.",
    )
    het_opt.add_argument(
        "--no-coseg", dest="no_coseg", action="store_true",
        help="don't run the minority-clone test (on by default; off in --preset fast). It "
             "WARNs when differences travel together on the same reads in a few %% of the "
             "molecules, below the mixed-clone check's floor.",
    )
    het_opt.add_argument(
        "--coseg", dest="no_coseg", action="store_false",
        help="run the minority-clone test even under --preset fast.",
    )
    het_opt.add_argument(
        "--no-ecoli-split", action="store_true",
        help="don't split the non-plasmid reads into E. coli (the bundled K-12 MG1655 genome) "
             "and other DNA (on by default; informative only).",
    )
    het_opt.add_argument(
        "--het-purity", type=_qc_setting("het_purity"), default=PipelineConfig.het_purity,
        metavar="F",
        help="flag a sample 'mixed' when the majority-species purity drops below this fraction "
             "(default: %(default)s = a >=10%% second population; 0.6-0.99: at 0.5 or less the "
             "second population would have to be the majority).",
    )
    het_opt.add_argument(
        "--het-min-variable", type=_het_min_sites, default=PipelineConfig.het_min_variable,
        metavar="N",
        help="minimum co-segregating variable positions required to call a sample mixed "
             f"(default and lowest: {HET_MIN_SITES}; highest "
             f"{QC_SETTING_RANGES['het_min_variable'][1]}). The check needs reads that cover at least "
             f"{HET_MIN_SITES} such positions to tell two plasmids from basecalling error, so a "
             "mixture of two versions differing at only 1 or 2 bases isn't caught here.",
    )

    structural_opt = argparse.ArgumentParser(add_help=False)
    structural_opt.add_argument(
        "--no-second-plasmid", action="store_true",
        help="don't assemble a second plasmid (on by default). When more than 10%% of a "
             "sample's plasmid-length reads, from 25 or more, come from a molecule its "
             "sequence does not explain, those reads are assembled as <barcode>_2 and "
             "matched to the designs and the run's other plasmids. Labels only.",
    )
    structural_opt.add_argument(
        "--second-plasmid", dest="no_second_plasmid", action="store_false",
        help="assemble a second plasmid even under --preset fast.",
    )
    structural_opt.add_argument(
        "--no-structural", action="store_true",
        help="disable the structural-variant verdict (on by default). It flags large "
             "deletions/insertions carried by a subpopulation of reads (a recombinant the "
             "consensus averaged away) with an approximate breakpoint and fraction.",
    )
    structural_opt.add_argument(
        "--structural-min-len", type=_qc_setting("structural_min_len"),
        default=PipelineConfig.structural_min_len, metavar="BP",
        help="minimum indel length (bp) to treat as a structural event (default: %(default)s; "
             "30-200; below this is per-base variant territory).",
    )
    structural_opt.add_argument(
        "--structural-min-fraction", type=_qc_setting("structural_min_fraction"),
        default=PipelineConfig.structural_min_fraction, metavar="F",
        help="a structural variant must be carried by at least this fraction of reads to be "
             "called (default: %(default)s; 0.01-0.5: a variant in more than half the reads is "
             "in the consensus itself).",
    )

    # QC verdict thresholds and the reads the read checks use: the portal's QC section
    qc_opt = argparse.ArgumentParser(add_help=False)
    qc_opt.add_argument(
        "--support-min-identity", type=_qc_setting("support_min_identity"),
        default=PipelineConfig.support_min_identity, metavar="F",
        help="reads less alike than this are left out of the base-support viewer and the read "
             "checks (most reads disagree, mixed clone, structural variant); looser than the "
             "consensus's own (default: %(default)s; 0.6-0.9).",
    )
    qc_opt.add_argument(
        "--support-min-read-frac", type=_qc_setting("support_min_read_frac"),
        default=PipelineConfig.support_min_read_frac, metavar="F",
        help="reads aligned over less than this fraction of their length are left out of the "
             "base-support viewer and the read checks (default: %(default)s; 0.2-0.8).",
    )
    qc_opt.add_argument(
        "--qc-predict-size-warn", type=_qc_setting("qc_predict_size_warn"),
        default=PipelineConfig.qc_predict_size_warn, metavar="F",
        help="WARN when the assembly length differs from the read-length prediction by more "
             "than this fraction (default: %(default)s; 0.05-1).",
    )
    qc_opt.add_argument(
        "--qc-size-window-lo", type=_qc_setting("qc_size_window_lo"),
        default=PipelineConfig.qc_size_window_lo, metavar="F",
        help="FAIL when the assembly is shorter than the expected size times this "
             "(default: %(default)s; 0.5-0.95).",
    )
    qc_opt.add_argument(
        "--qc-size-window-hi", type=_qc_setting("qc_size_window_hi"),
        default=PipelineConfig.qc_size_window_hi, metavar="F",
        help="FAIL when the assembly is longer than the expected size times this "
             "(default: %(default)s; 1.05-2).",
    )
    qc_opt.add_argument(
        "--qc-min-agree-columns", type=_qc_setting("qc_min_agree_columns"),
        default=PipelineConfig.qc_min_agree_columns, metavar="F",
        help="FAIL when fewer than this fraction of consensus columns reach the agreement "
             "floor (--refine-min-agreement) (default: %(default)s; 0.5-0.99).",
    )
    qc_opt.add_argument(
        "--qc-min-consensus-depth", type=_qc_setting("qc_min_consensus_depth"),
        default=PipelineConfig.qc_min_consensus_depth, metavar="X",
        help="FAIL when fewer reads than this support the consensus (default: %(default)s = "
             "the target coverage, or 60x when it is 0; otherwise 20-10000).",
    )
    qc_opt.add_argument(
        "--qc-disable-tandem-fail", action="store_true",
        help="don't FAIL an assembly made of near-identical copies of one sequence (a "
             "concatemer, or a duplicated molecule); the sample WARNs that the check was off.",
    )

    # the insert between a pair of primers (validation_engine.inserts), a label only
    inserts_opt = argparse.ArgumentParser(add_help=False)
    inserts_opt.add_argument(
        "--primers", type=Path, default=None, metavar="FILE",
        help="primer pairs to find the insert by: a tab-separated file of name, 5' primer and "
             "3' primer (each as ordered, 5' to 3'), no header, as EPI2ME wf-clone-validation "
             "reads. Each pair is looked for on both strands of the circular final sequence. "
             "The stretch from one primer to the other, primers included, is written as "
             "<alias>.insert.fasta, and where it sits goes in inserts.tsv. A label only: no "
             "verdict changes.",
    )
    inserts_opt.add_argument(
        "--primer-mismatches", type=_primer_mismatches, default=PipelineConfig.primer_mismatches,
        metavar="N",
        help="most mismatches allowed in each primer's match. Insertions and deletions are not "
             "allowed (default: %(default)s, as EPI2ME).",
    )

    # where the sample was cut, to measure how much of it was (validation_engine.linearisation)
    linear_opt = argparse.ArgumentParser(add_help=False)
    linear_opt.add_argument(
        "--cut-site", type=_cut_site, default=PipelineConfig.cut_site, metavar="SITE",
        help="measure how much of each sample was linearised at this site: an enzyme's name "
             "(BsaI, EcoRI, ...) or its 5 to 30 bases, as EPI2ME's cut_site. Found on the "
             "delivered sequence, both strands and across base 1; the reads ending at the "
             "site are set against those running through it (13_support/<barcode>."
             "linearisation.tsv). A sample sheet's cut_site column wins for its sample. "
             "Information only: no verdict changes. Off unless given.",
    )

    subparsers = parser.add_subparsers(dest="command", required=True)

    # --- Step 1: concat ---------------------------------------------------
    concat = subparsers.add_parser(
        "concat", parents=[prog_opt, comp_opt],
        help="Step 1: concatenate FASTQ chunks per barcode",
        description="Merge each barcode's FASTQ chunks into one file per barcode.",
    )
    concat.add_argument(
        "-i", "--input", required=True, type=Path,
        help="fastq_pass directory (or a run folder containing one)",
    )
    concat.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for per-barcode FASTQ files",
    )
    concat.add_argument(
        "--include-unclassified", action="store_true",
        help="also process the 'unclassified' barcode (excluded by default)",
    )
    concat.set_defaults(func=cmd_concat)

    # --- filter: host filtering (Step 2) ---------------------------------
    filt = subparsers.add_parser(
        "filter", parents=[prog_opt, comp_opt, host_opt],
        help="remove reads matching a host reference",
        description="Align reads to a host genome and drop host-derived reads.",
    )
    filt.add_argument(
        "-i", "--input", required=True, type=Path,
        help="directory of per-barcode FASTQ files (concat output)",
    )
    filt.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for host-depleted FASTQ",
    )
    filt.add_argument(
        "-r", "--host-reference", required=True, type=Path,
        help="host genome FASTA to filter against",
    )
    filt.set_defaults(func=cmd_filter)

    # --- trim: per-read stats + length/quality filtering (Step 3) --------
    trim = subparsers.add_parser(
        "trim", parents=[prog_opt, comp_opt, filt_opt, hist_opt],
        help="per-read stats + length/quality filtering",
        description="Compute per-read length/quality and filter reads per barcode.",
    )
    trim.add_argument(
        "-i", "--input", required=True, type=Path,
        help="directory of per-barcode FASTQ files",
    )
    trim.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for filtered FASTQ + stats.tsv + length_hist.tsv",
    )
    trim.set_defaults(func=cmd_trim)

    # --- predict: read-length plasmid size estimate ----------------------
    predict = subparsers.add_parser(
        "predict", parents=[predict_opt],
        help="predict plasmid length per barcode from the read-length histogram",
        description="Estimate each barcode's plasmid size from trim's length_hist.tsv.",
    )
    predict.add_argument(
        "-i", "--input", required=True, type=Path,
        help="trim output directory (containing length_hist.tsv)",
    )
    predict.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for predicted_sizes.tsv",
    )
    predict.set_defaults(func=cmd_predict)

    # --- subsample: coverage-target reads for assembly -------------------
    subsample = subparsers.add_parser(
        "subsample", parents=[prog_opt, comp_opt, subsample_opt],
        help="coverage-target reads per barcode for assembly",
        description="Coverage-target reads using predict's plasmid-size estimate.",
    )
    subsample.add_argument(
        "-i", "--input", required=True, type=Path,
        help="directory of per-barcode FASTQ files (trim output)",
    )
    subsample.add_argument(
        "-s", "--sizes", required=True, type=Path,
        help="predicted_sizes.tsv from the predict step",
    )
    subsample.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for subsampled FASTQ + subsample_summary.tsv",
    )
    subsample.set_defaults(func=cmd_subsample)

    # --- assemble: refined de novo assembly (Flye) -----------------------
    assemble = subparsers.add_parser(
        "assemble", parents=[prog_opt, asm_opt],
        help="assemble reads per barcode (Flye)",
        description="Refined de novo assembly with Flye; reports contig length + circularity. "
                    "This standalone step always uses Flye: --assembler (miniasm, canu), the "
                    "fallback assembler and the adaptive size logic run inside 'auto' and "
                    "'run-barcode'.",
    )
    assemble.add_argument(
        "-i", "--input", required=True, type=Path,
        help="directory of per-barcode FASTQ files (subsample output)",
    )
    assemble.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for assemblies + assembly_summary.tsv",
    )
    assemble.add_argument(
        "--predicted-sizes", type=Path, default=None, metavar="PATH",
        help="predicted_sizes.tsv (predict output); enables read-level "
             "de-concatenation before Flye. Skipped if omitted.",
    )
    assemble.set_defaults(func=cmd_assemble)

    # --- deconcat-reads: read-level de-concatenation (standalone) --------
    deconcat_reads = subparsers.add_parser(
        "deconcat-reads", parents=[prog_opt],
        help="collapse tandem-concatemeric reads to a monomer (pre-assembly)",
        description="Trim each tandem-concatemeric read to one plasmid copy, using "
                    "the predicted monomer size. Normally run inside 'assemble'; "
                    "this standalone form is for inspection/testing.",
    )
    deconcat_reads.add_argument(
        "-i", "--input", required=True, type=Path,
        help="directory of per-barcode/subsample FASTQ files",
    )
    deconcat_reads.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for de-concatenated FASTQ + readdeconcat_summary.tsv",
    )
    deconcat_reads.add_argument(
        "--predicted-sizes", required=True, type=Path, metavar="PATH",
        help="predicted_sizes.tsv (predict output), for the monomer size per barcode",
    )
    deconcat_reads.add_argument(
        "--copy-tol", type=float, default=PipelineConfig.deconcat_read_copy_tol, metavar="F",
        help="how close a read length must be to a whole-number multiple of the "
             "predicted size to be treated as a tandem concatemer (default: %(default)s)",
    )
    deconcat_reads.set_defaults(func=cmd_deconcat_reads)

    # --- deconcat: collapse concatemer assemblies to one unit ------------
    deconcat = subparsers.add_parser(
        "deconcat", parents=[prog_opt, deconcat_opt],
        help="collapse tandem-repeat (concatemer) assemblies to one plasmid unit",
        description="Predicted-size-guided de-concatenation of subsample assemblies.",
    )
    deconcat.add_argument(
        "-i", "--input", required=True, type=Path,
        help="assemble output directory (subassemblies + assembly_summary.tsv)",
    )
    deconcat.add_argument(
        "-s", "--sizes", required=True, type=Path,
        help="predicted_sizes.tsv from the predict step",
    )
    deconcat.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for de-concatenated assemblies + summaries",
    )
    deconcat.set_defaults(func=cmd_deconcat)

    # --- reconcile: consensus of the per-barcode subsample assemblies ----
    reconcile = subparsers.add_parser(
        "reconcile", parents=[reconcile_tol_opt],
        help="reconcile per-subsample assemblies into one consensus per barcode",
        description="Majority-length consensus across a barcode's subsample assemblies. "
                    "The size anchors (expected and read-length sizes), the hard retry, the "
                    "fallback assembler and the read-guided consensus are not part of this "
                    "standalone step; they run inside 'auto' and 'run-barcode'.",
    )
    reconcile.add_argument(
        "-i", "--input", required=True, type=Path,
        help="assemble output directory (with assembly_summary.tsv + subsample assemblies)",
    )
    reconcile.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for consensus FASTAs + reconcile_summary.tsv",
    )
    reconcile.set_defaults(func=cmd_reconcile)

    # --- polish: Medaka polish of the consensus --------------------------
    polish = subparsers.add_parser(
        "polish", parents=[prog_opt, asm_opt, polish_opt],
        help="polish per-barcode consensus with Medaka",
        description="Medaka-polish each reconcile consensus using the barcode's reads.",
    )
    polish.add_argument(
        "-i", "--input", required=True, type=Path,
        help="reconcile output directory (per-barcode consensus FASTAs)",
    )
    polish.add_argument(
        "-r", "--reads", required=True, type=Path,
        help="reads directory to polish with (e.g. trim output)",
    )
    polish.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for polished FASTAs + polish_summary.tsv",
    )
    polish.set_defaults(func=cmd_polish)

    # --- reorient: rotate/strand-normalize to a reference ----------------
    reorient = subparsers.add_parser(
        "reorient", parents=[prog_opt, reorient_opt],
        help="reorient assemblies to a reference (rotate + strand)",
        description="Rotate each circular assembly to a reference's start, like EPI2ME.",
    )
    reorient.add_argument(
        "-i", "--input", required=True, type=Path,
        help="directory of assembly FASTAs (polish or reconcile output)",
    )
    reorient.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for reoriented FASTAs + reorient_summary.tsv",
    )
    reorient.set_defaults(func=cmd_reorient)

    # --- annotate: pLannotate feature annotation -------------------------
    annotate = subparsers.add_parser(
        "annotate", parents=[prog_opt, annotate_cache_opt],
        help="annotate plasmids with pLannotate",
        description="Annotate each assembly's features (GenBank + plasmid-map HTML).",
    )
    annotate.add_argument(
        "-i", "--input", required=True, type=Path,
        help="directory of final assembly FASTAs (reorient or polish output)",
    )
    annotate.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for annotations (.gbk/.html/.csv) + summary",
    )
    annotate.set_defaults(func=cmd_annotate)

    # --- variants: call variants vs an expected reference ----------------
    variants = subparsers.add_parser(
        "variants", parents=[prog_opt, reorient_opt],
        help="call SNPs/indels of each assembly vs an expected reference",
        description="Align each final assembly to its reference and write a VCF of "
                    "SNPs/insertions/deletions (circular-aware, pure-Python).",
    )
    variants.add_argument(
        "-i", "--input", required=True, type=Path,
        help="directory of final assembly FASTAs (reorient or polish output)",
    )
    variants.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for per-barcode .vcf + variant_summary.tsv",
    )
    variants.set_defaults(func=cmd_variants)

    # --- benchmark: compare our run to an EPI2ME run ---------------------
    benchmark = subparsers.add_parser(
        "benchmark", parents=[prog_opt],
        help="compare our pipeline output to an EPI2ME run, per sample",
        description="For every plasmid EPI2ME assembled, compare ours (circular-aware) "
                    "and report metrics + a cleaner/same/differs verdict.",
    )
    benchmark.add_argument(
        "--run", required=True, type=Path,
        help="our pipeline output directory (the -o from 'auto')",
    )
    benchmark.add_argument(
        "--epi2me", required=True, type=Path,
        help="EPI2ME wf-clone-validation output directory (holds <alias>.final.fasta)",
    )
    benchmark.add_argument(
        "--sample-sheet", type=Path, default=None,
        help="sample sheet mapping barcode->alias->approx_size "
             "(default: <epi2me>/sample_sheet.csv)",
    )
    benchmark.add_argument(
        "-o", "--output", type=Path, default=None,
        help="write the per-sample benchmark table here (default: <run>/benchmark.tsv)",
    )
    benchmark.set_defaults(func=cmd_benchmark)

    # --- qc: per-barcode PASS/WARN/FAIL verdict --------------------------
    qc = subparsers.add_parser(
        "qc", parents=[prog_opt],
        help="per-barcode QC verdict (PASS/WARN/FAIL) from the run's outputs",
        description="Aggregate the pipeline's stage summaries into a per-sample QC "
                    "verdict using EPI2ME's thresholds (identity 99, coverage 95).",
    )
    qc.add_argument(
        "--run", required=True, type=Path,
        help="our pipeline output directory (the -o from 'auto')",
    )
    qc.add_argument(
        "--sample-sheet", type=Path, default=None,
        help="sample sheet (barcode,alias,approx_size); restricts QC to listed "
             "samples and supplies expected sizes + aliases",
    )
    qc.add_argument(
        "-o", "--output", type=Path, default=None,
        help="write the QC table here (default: <run>/qc_summary.tsv)",
    )
    qc.set_defaults(func=cmd_qc)

    # --- export: EPI2ME-style alias-named deliverables -------------------
    export = subparsers.add_parser(
        "export", parents=[prog_opt],
        help="export per-sample FASTA + annotation, alias-named like EPI2ME",
        description="Repackage the run's outputs into <alias>.final.fasta + "
                    "<alias>.annotations.gbk/.csv + <alias>.plasmid_map.html.",
    )
    export.add_argument(
        "--run", required=True, type=Path,
        help="our pipeline output directory (the -o from 'auto')",
    )
    export.add_argument(
        "--sample-sheet", type=Path, default=None,
        help="sample sheet (barcode,alias,...) for alias naming; without it, "
             "files are named by barcode",
    )
    export.add_argument(
        "-o", "--output", type=Path, default=None,
        help="output directory (default: <run>/export)",
    )
    export.set_defaults(func=cmd_export)

    # --- validate: the validation report for one barcode ------------------
    val = subparsers.add_parser(
        "validate", parents=[prog_opt],
        help="the validation report for one barcode of a finished run: what each "
             "difference from the design does",
        description="Check one barcode's delivered plasmid against designs, as the portal's "
                    "Validate does, and write <barcode>.validation.html (what each difference "
                    "does, against the runner-up design too, the library positions, the "
                    "alignment) and <barcode>.differences.csv.",
    )
    val.add_argument("--run", required=True, type=Path,
                     help="the run folder (the -o from 'auto', or a run-barcode folder)")
    val.add_argument("--barcode", required=True, help="the barcode to validate")
    val.add_argument("--references", type=Path, default=None,
                     help="the designs: a FASTA or GenBank file of any number of records, or "
                          "a folder of them; the closest is used (default: the design the "
                          "run checked the barcode against)")
    val.add_argument("--reference", default=None, metavar="NAME",
                     help="validate against this design of --references, closest or not")
    val.add_argument("--sample-sheet", type=Path, default=None,
                     help="the run's sample sheet, for the QC by step (default: the run's "
                          "sample_sheet.used.csv, else the expected sizes in qc_summary.tsv)")
    val.add_argument("-o", "--output", type=Path, default=None,
                     help="output directory (default: <run>/validation)")
    val.set_defaults(func=cmd_validate)

    # --- models: Medaka's models, for an offline site ---------------------
    models = subparsers.add_parser(
        "models", help="install or check Medaka's models before an offline run",
        description="Install or check the Medaka models a run can need, so an offline run "
                    "(--offline) finds them.")
    models_sub = models.add_subparsers(dest="models_command", metavar="ACTION")
    models_sub.required = True
    for action, text in (
            ("fetch", "install Medaka's models before an offline run. By default it downloads "
                      "them into Medaka's model folder, which needs the network. With --from it "
                      "copies them from DIR instead: a folder of *_model_pt.tar.gz files, such "
                      "as another install's medaka/data."),
            ("check", "list the models with installed or missing; exits 1 if any are missing")):
        sp = models_sub.add_parser(action, help=text.split(". ")[0], description=text)
        sp.add_argument("--set", dest="model_set", choices=["default", "all"], default="default",
                        help="default: the bacterial model, PlasValidate's --no-bacteria model, "
                             "Medaka's default and every hac basecaller's model; all: every "
                             "consensus model Medaka knows (default: %(default)s)")
        sp.add_argument("--model", action="append", default=[], metavar="NAME",
                        help="a model to add to the set (repeat for several)")
        if action == "fetch":
            sp.add_argument("--from", dest="source_dir", type=Path, default=None, metavar="DIR",
                            help="copy the models from DIR instead of downloading them")
        sp.set_defaults(func=cmd_models)

    # --- run-barcode: the per-barcode pipeline (one sample, flat output) --
    run_bc = subparsers.add_parser(
        "run-barcode",
        parents=[preset_opt, comp_opt, filt_opt, host_opt, hist_opt, predict_opt,
                 subsample_opt, asm_opt, deconcat_opt, reconcile_tol_opt, reconcile_opt, polish_opt,
                 reorient_opt, annotate_cache_opt, refine_opt, het_opt, structural_opt,
                 qc_opt, inserts_opt, linear_opt],
        help="run the whole pipeline for ONE named barcode into a flat output dir",
        description="Run every stage for a single barcode, isolated and "
                    "single-threaded (external-tool threads via --threads). This is "
                    "the per-barcode unit a Celery task (or the live console) wraps; "
                    "outputs land flat in -o (01_concat … 15_structural), no 'barcodes/' "
                    "nesting, so a report can read it directly as it fills.",
    )
    run_bc.add_argument("barcode", help="barcode to run, e.g. barcode33")
    run_bc.add_argument(
        "-i", "--input", type=Path, default=None,
        help="fastq_pass (or run folder) containing a <barcode>/ subdirectory; "
             "required unless resuming with --start past concat",
    )
    run_bc.add_argument(
        "-o", "--output", required=True, type=Path,
        help="flat output directory for this barcode's stages",
    )
    run_bc.add_argument(
        "-r", "--host-reference", type=Path, default=None,
        help="host genome FASTA; enables host filtering. Skipped if omitted, unless the "
             "sample sheet's host_reference column names one for the barcode (which wins).",
    )
    run_bc.add_argument(
        "-s", "--start", choices=AUTO_STAGES, default="concat", metavar="STAGE",
        help=_START_HELP,
    )
    run_bc.add_argument("--ignore-sheet-references", action="store_true",
                        help=_IGNORE_SHEET_HELP)
    run_bc.set_defaults(func=cmd_run_barcode, **preset_defaults)

    # --- auto: whole pipeline --------------------------------------------
    auto = subparsers.add_parser(
        "auto",
        parents=[preset_opt, prog_opt, comp_opt, filt_opt, host_opt, hist_opt, predict_opt,
                 subsample_opt, asm_opt, deconcat_opt, reconcile_tol_opt, reconcile_opt, polish_opt,
                 reorient_opt, annotate_cache_opt, refine_opt, het_opt, structural_opt,
                 qc_opt, inserts_opt, linear_opt],
        help="run the whole pipeline on a run folder",
        description="Run every stage for every barcode: concat -> filter (with -r) -> trim -> "
                    "predict -> subsample, assemble, deconcat and reconcile (the adaptive "
                    "unit) -> refine -> polish -> reorient -> repolish -> annotate -> "
                    "variants (with --references) -> support (base support, mixed-clone and "
                    "structural checks), then publish the per-barcode results and write the "
                    "qc verdicts.",
    )
    auto.add_argument(
        "run", type=Path, nargs="?", default=None,
        help="MinKNOW run folder (or a fastq_pass directory); "
             "required when starting at concat, ignored when resuming with --start",
    )
    auto.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for the run",
    )
    auto.add_argument(
        "-r", "--host-reference", type=Path, default=None,
        help="host genome FASTA; enables host filtering (Step 2). Skipped if omitted. A "
             "barcode whose sample-sheet row names one (host_reference) is filtered against "
             "that instead.",
    )
    auto.add_argument(
        "-s", "--start", choices=AUTO_STAGES, default="concat", metavar="STAGE",
        help=_START_HELP,
    )
    auto.add_argument(
        "--include-unclassified", action="store_true",
        help="also process the 'unclassified' barcode",
    )
    auto.add_argument("--ignore-sheet-references", action="store_true",
                      help=_IGNORE_SHEET_HELP)
    auto.add_argument(
        "--no-crosscheck", action="store_true",
        help="don't look for where a second plasmid comes from among the run's other plasmids "
             "(on by default; needs the mixed-clone check). It only labels, and changes no "
             "verdict.",
    )
    auto.add_argument(
        "--line-up-plasmids", action="store_true",
        help="line up the delivered plasmids that have no design but are within 2%% of each "
             "other, and list where they differ (lineup/ and run_lineup.tsv). A label only. "
             "With --primers the inserts are lined up anyway.",
    )
    auto.set_defaults(func=cmd_auto, **preset_defaults)

    return parser


# --------------------------------------------------------------------------
# Command handlers
# --------------------------------------------------------------------------

_IGNORE_SHEET_HELP = ("don't read the sample sheet's full_reference, insert_reference and "
                      "host_reference columns (as before 1.3.1)")


def cmd_concat(args: argparse.Namespace) -> int:
    progress = None if args.no_progress else BarcodeProgress()
    results = concat_step.run(
        args.input, args.output,
        processes=args.processes,
        include_unclassified=args.include_unclassified,
        compress=_cli_compress(args),
        progress=progress,
    )

    total_bytes = sum(r.n_bytes for r in results)
    empty = [r.barcode for r in results if r.n_chunks == 0]

    print(f"\nConcatenated {len(results)} barcode(s) -> {args.output}")
    print(f"{'barcode':<16}{'chunks':>8}{'size (MB)':>12}")
    print("-" * 36)
    for r in results:
        print(f"{r.barcode:<16}{r.n_chunks:>8}{r.n_bytes / 1e6:>12.2f}")
    print("-" * 36)
    print(f"{'TOTAL':<16}{'':>8}{total_bytes / 1e6:>12.2f}")
    if empty:
        print(f"\nWarning: {len(empty)} barcode(s) had no FASTQ chunks: {', '.join(empty)}")
    return 0


def _print_stats_summary(results, output: Path) -> None:
    reads_in = sum(r.reads_in for r in results)
    reads_out = sum(r.reads_out for r in results)

    print(f"\nFiltered {len(results)} barcode(s) -> {output}")
    print(f"{'barcode':<14}{'reads_in':>10}{'reads_out':>11}{'%kept':>8}{'mean_len':>10}{'mean_q':>8}")
    print("-" * 61)
    for r in results:
        print(
            f"{r.barcode:<14}{r.reads_in:>10}{r.reads_out:>11}"
            f"{r.frac_kept * 100:>7.1f}%{r.mean_len_out:>10.0f}{r.mean_q_out:>8.1f}"
        )
    print("-" * 61)
    kept = (reads_out / reads_in * 100) if reads_in else 0.0
    print(f"{'TOTAL':<14}{reads_in:>10}{reads_out:>11}{kept:>7.1f}%")
    print(f"\nstats.tsv -> {output / 'stats.tsv'}")


def cmd_trim(args: argparse.Namespace) -> int:
    progress = None if args.no_progress else BarcodeProgress(
        verb_ing="Trimming", verb_ed="Trimmed"
    )
    results = stats_step.run(
        args.input, args.output,
        processes=args.processes,
        min_length=args.min_length,
        max_length=args.max_length,
        min_quality=args.min_quality,
        hist_bin=args.hist_bin,
        compress=_cli_compress(args),
        progress=progress,
    )
    _print_stats_summary(results, args.output)
    return 0


def _print_predict_summary(results, output: Path) -> None:
    print(f"\nPredicted plasmid sizes for {len(results)} barcode(s) -> {output}")
    print(f"{'barcode':<14}{'pred_size':>12}{'peak_reads':>12}{'multimer':>10}{'source':>14}")
    print("-" * 62)
    for r in results:
        size = "n/a" if r.predicted_size is None else f"{r.predicted_size:,}"
        src = getattr(r, "source", "reads")
        print(f"{r.barcode:<14}{size:>12}{r.peak_count:>12}{'yes' if r.multimer else '':>10}{src:>14}")
    print("-" * 62)
    fallback = [r.barcode for r in results if getattr(r, "source", "reads") == "approx_size"]
    if fallback:
        print(f"{len(fallback)} barcode(s) used operator approx_size fallback: {', '.join(fallback)}")
    print(f"\npredicted_sizes.tsv -> {output / 'predicted_sizes.tsv'}")


def cmd_predict(args: argparse.Namespace) -> int:
    approx = (
        samplesheet_mod.read_approx_sizes(
            args.sample_sheet, [bc for bc, _ in find_barcode_files(args.input)])
        if args.sample_sheet else None
    )
    results = predict_step.run(
        args.input, args.output,
        min_size=args.min_size,
        approx_sizes=approx,
    )
    _print_predict_summary(results, args.output)
    return 0


def _print_subsample_summary(results, output: Path) -> None:
    print(f"\nSubsampled {len(results)} barcode(s) -> {output}")
    print(f"{'barcode':<14}{'reads_in':>10}{'avail_cov':>11}{'subs':>6}{'reads/sub':>11}{'status':>14}")
    print("-" * 66)
    for r in results:
        per_sub = r.reads_per_subsample[0] if r.reads_per_subsample else 0
        print(
            f"{r.barcode:<14}{r.reads_in:>10}{r.available_coverage:>10.0f}x{r.n_subsamples:>6}"
            f"{per_sub:>11}{r.status:>14}"
        )
    print("-" * 66)
    ok = sum(1 for r in results if r.sufficient)
    too_small = [r.barcode for r in results if r.status == "too_small"]
    low_cov = [r.barcode for r in results if r.status == "low_coverage"]
    windowed = sum(1 for r in results if getattr(r, "windowed", False))
    print(f"{ok} assembled, {len(too_small)} too small, {len(low_cov)} low coverage")
    if windowed:
        print(f"  length window applied to {windowed} barcode(s) (rest used all reads)")
    if too_small:
        print(f"  too small:     {', '.join(too_small)}")
    if low_cov:
        print(f"  low coverage:  {', '.join(low_cov)}")
    print(f"subsample_summary.tsv -> {output / 'subsample_summary.tsv'}")


def cmd_subsample(args: argparse.Namespace) -> int:
    progress = None if args.no_progress else BarcodeProgress(
        verb_ing="Subsampling", verb_ed="Subsampled"
    )
    results = subsample_step.run(
        args.input, args.sizes, args.output,
        processes=args.processes,
        min_plasmid_size=args.min_plasmid_size,
        target_coverage=args.target_coverage,
        min_coverage_frac=args.min_coverage_frac,
        subsamples=args.subsamples,
        seed=args.seed,
        window_low=args.read_window_low,
        window_high=args.read_window_high,
        length_bias=args.length_bias,
        auto_length_bias=args.auto_length_bias,
        max_read_multiple=args.max_read_multiple,
        compress=_cli_compress(args),
        progress=progress,
    )
    _print_subsample_summary(results, args.output)
    return 0


def _print_assemble_summary(results, output: Path) -> None:
    print(f"\nAssembled {len(results)} barcode(s) -> {output}")
    print(f"{'barcode':<14}{'contigs':>9}{'length':>12}{'circular':>10}")
    print("-" * 45)
    for r in results:
        length = "n/a" if r.length is None else f"{r.length:,}"
        print(f"{r.barcode:<14}{r.n_contigs:>9}{length:>12}{'yes' if r.circular else '':>10}")
    print("-" * 45)
    collapsed = sum(r.reads_deconcatenated for r in results)
    if collapsed:
        n = sum(1 for r in results if r.reads_deconcatenated)
        print(f"read-deconcat: collapsed {collapsed} tandem read(s) across {n} subsample(s)")
    print(f"\nassembly_summary.tsv -> {output / 'assembly_summary.tsv'}")


def cmd_assemble(args: argparse.Namespace) -> int:
    progress = None if args.no_progress else BarcodeProgress(
        verb_ing="Assembling", verb_ed="Assembled"
    )
    sizes = (
        predict_step.read_predicted_sizes(args.predicted_sizes)
        if args.predicted_sizes else None
    )
    results = assemble_step.run(
        args.input, args.output,
        processes=args.processes,
        threads=args.threads,
        sizes=sizes,
        deconcat_reads=not args.no_deconcat_reads,
        deconcat_copy_tol=args.deconcat_read_copy_tol,
        timeout=args.flye_timeout,
        flye_max_gb=args.flye_max_gb,
        progress=progress,
    )
    _print_assemble_summary(results, args.output)
    return 0


def _print_readdeconcat_summary(results, output: Path) -> None:
    total_in = sum(r.reads_in for r in results)
    total_collapsed = sum(r.reads_collapsed for r in results)
    print(f"\nRead-deconcatenated {len(results)} file(s) -> {output}")
    print(f"{'barcode':<18}{'reads_in':>10}{'collapsed':>10}{'bp_removed':>12}")
    print("-" * 50)
    for r in results:
        if r.reads_collapsed:
            print(f"{r.barcode:<18}{r.reads_in:>10}{r.reads_collapsed:>10}{r.bp_removed:>12}")
    print("-" * 50)
    print(f"{total_collapsed} tandem read(s) collapsed across {total_in} read(s)")
    print(f"readdeconcat_summary.tsv -> {output / 'readdeconcat_summary.tsv'}")


def cmd_deconcat_reads(args: argparse.Namespace) -> int:
    progress = None if args.no_progress else BarcodeProgress(
        verb_ing="De-concatenating reads", verb_ed="De-concatenated reads"
    )
    results = readdeconcat_step.run(
        args.input, args.output, args.predicted_sizes,
        processes=args.processes,
        copy_tol=args.copy_tol,
        progress=progress,
    )
    _print_readdeconcat_summary(results, args.output)
    return 0


def _print_deconcat_summary(results, output: Path) -> None:
    print(f"\nDe-concatenated {len(results)} subassembly(ies) -> {output}")
    print(f"{'subassembly':<18}{'before':>10}{'after':>10}{'copies':>8}{'status':>12}")
    print("-" * 58)
    for r in results:
        before = "-" if r.length_before is None else f"{r.length_before:,}"
        after = "-" if r.length_after is None else f"{r.length_after:,}"
        print(f"{r.subname:<18}{before:>10}{after:>10}{r.copies:>8}{r.status:>12}")
    print("-" * 58)
    collapsed = sum(1 for r in results if r.status == "collapsed")
    trimmed = sum(1 for r in results if r.status == "trimmed")
    unchanged = sum(1 for r in results if r.status == "unchanged")
    print(f"{collapsed} collapsed; {trimmed} trimmed; {unchanged} unchanged")
    print(f"deconcat_summary.tsv -> {output / 'deconcat_summary.tsv'}")


def cmd_deconcat(args: argparse.Namespace) -> int:
    progress = None if args.no_progress else BarcodeProgress(
        verb_ing="De-concatenating", verb_ed="De-concatenated"
    )
    results = deconcat_step.run(
        args.input, args.sizes, args.output,
        processes=args.processes,
        size_tol=args.deconcat_tolerance,
        progress=progress,
    )
    _print_deconcat_summary(results, args.output)
    return 0


def _print_reconcile_summary(results, output: Path) -> None:
    print(f"\nReconciled {len(results)} barcode(s) -> {output}")
    print(f"{'barcode':<14}{'subsample_lengths':>22}{'consensus':>11}{'agree':>8}{'circular':>10}")
    print("-" * 65)
    for r in results:
        lengths = ",".join(str(x) if x else "-" for x in r.subsample_lengths)
        cons = "n/a" if r.consensus_length is None else f"{r.consensus_length:,}"
        print(f"{r.barcode:<14}{lengths:>22}{cons:>11}{r.agreement:>8}{'yes' if r.circular else '':>10}")
    print("-" * 65)
    failed = [r.barcode for r in results if r.status != "ok"]
    if failed:
        print(f"{len(failed)} barcode(s) with no assembly: {', '.join(failed)}")
    print(f"reconcile_summary.tsv -> {output / 'reconcile_summary.tsv'}")


def cmd_reconcile(args: argparse.Namespace) -> int:
    results = reconcile_step.run(
        args.input, args.output,
        tolerance=args.reconcile_tolerance,
    )
    _print_reconcile_summary(results, args.output)
    return 0


def _print_polish_summary(results, output: Path) -> None:
    print(f"\nPolished {len(results)} barcode(s) -> {output}")
    print(f"{'barcode':<14}{'polished_length':>16}{'trimmed':>10}{'status':>12}")
    print("-" * 52)
    for r in results:
        length = "n/a" if r.polished_length is None else f"{r.polished_length:,}"
        trimmed = f"{r.trimmed_overlap}" if r.trimmed_overlap else "-"
        print(f"{r.barcode:<14}{length:>16}{trimmed:>10}{r.status:>12}")
    print("-" * 52)
    trimmed_any = [r.barcode for r in results if r.trimmed_overlap]
    if trimmed_any:
        print(f"{len(trimmed_any)} barcode(s) had terminal self-overlap trimmed: "
              f"{', '.join(trimmed_any)}")
    failed = [r.barcode for r in results if r.status != "ok"]
    if failed:
        print(f"{len(failed)} barcode(s) not polished: {', '.join(failed)}")
    for r in results:
        if r.status in ("polish_failed", "failed") or HYBRID_PASS_FAILED in (r.note or ""):
            print(f"  {r.barcode}: {r.note}")
    print(f"polish_summary.tsv -> {output / 'polish_summary.tsv'}")


def _polish_config(args: argparse.Namespace) -> PipelineConfig:
    """The polish settings of the standalone polish step, as auto reads them (the sentinel
    --medaka-model, --basecaller-model, --offline), checked."""
    from dataclasses import replace
    c = PipelineConfig()
    c = replace(c, medaka_model=args.medaka_model if args.medaka_model is not None
                else c.medaka_model,
                medaka_model_explicit=args.medaka_model is not None,
                medaka_bacteria=not getattr(args, "no_bacteria", False),
                basecaller_model=getattr(args, "basecaller_model", None) or "",
                offline=bool(getattr(args, "offline", False)) or _env_offline())
    _check_basecaller(c)
    return c


def _env_offline() -> bool:
    from .config import _env_on
    return _env_on("PLASVALIDATE_OFFLINE")


def _check_basecaller(config: PipelineConfig) -> None:
    """An unknown --basecaller-model is an error at start, naming the closest known ones; and
    say when --medaka-model takes over from the bacterial model."""
    if config.medaka_model_explicit:
        print(f"--medaka-model {config.medaka_model} given: it polishes every barcode, in place "
              "of Medaka's bacterial methylation model")
    if not config.basecaller_model:
        return
    from . import medaka_models
    cat = medaka_models.catalogue(config.medaka_cmd)
    if cat is None:
        raise ValueError("--basecaller-model needs Medaka installed, to look the name up")
    why = medaka_models.unknown_basecaller(cat, config.basecaller_model)
    if why:
        raise ValueError(why)


def _offline_preflight(args: argparse.Namespace, config: PipelineConfig,
                       barcodes: list) -> None:
    """With --offline, stop before -o is made when a Medaka model the reads need isn't
    installed, naming it and the barcodes that need it. *barcodes* are ``(barcode, reads)``:
    the raw folders when starting at concat, else each subtree's 03_trim reads."""
    from . import medaka_models
    if not config.offline:
        return
    cat = medaka_models.catalogue(config.medaka_cmd)
    if cat is None:
        raise ValueError("--offline: Medaka's models can't be listed (is Medaka installed?)")
    model_arg = config.medaka_model if (config.medaka_model_explicit
                                        or not config.polish_bacteria()) else None
    if model_arg and ("/" in model_arg or model_arg.endswith(medaka_models.MODEL_SUFFIX)) \
            and not Path(model_arg).is_file():
        raise ValueError(f"--medaka-model {model_arg}: no such model file")
    samples = {bc: Path(src) for bc, src in barcodes}
    needs = medaka_models.models_for_reads(
        samples, bacteria=config.polish_bacteria(), model_arg=model_arg,
        basecaller=config.basecaller_model,
        hac_hybrid=config.polish_hac_hybrid and not config.medaka_model_explicit, cat=cat)
    gone = medaka_models.missing(needs, cat)
    if not gone:
        return
    lines = []
    for name, bcs in sorted(gone.items()):
        listed = bcs[0] if len(bcs) == 1 else (
            f"{bcs[0]} and {bcs[1]}" if len(bcs) == 2 else
            f"{bcs[0]}, {bcs[1]} and {len(bcs) - 2} more")
        lines.append(f"  {name}  ({listed})")
    n = len(gone)
    raise ValueError(
        f"--offline: {n} Medaka model{'s' if n != 1 else ''} the reads need "
        f"{'are' if n != 1 else 'is'}n't installed, and an offline run can't download "
        f"{'them' if n != 1 else 'it'}:\n" + "\n".join(lines) + "\n"
        f"Install {'them' if n != 1 else 'it'} where there is a network with "
        "'validation-engine models fetch --model NAME', or copy "
        f"{'them' if n != 1 else 'it'} with 'validation-engine models fetch --from DIR'.")


def cmd_models(args: argparse.Namespace) -> int:
    """validation-engine models fetch|check."""
    from . import medaka_models
    cat = medaka_models.catalogue()
    if cat is None:
        print("error: Medaka is not installed here, so its models can't be listed",
              file=sys.stderr)
        return 1
    names = list(dict.fromkeys(medaka_models.model_set(cat, args.model_set) + args.model))
    if args.models_command == "check":
        gone = 0
        for name in names:
            where = medaka_models.installed(cat, name)
            if where is None:
                gone += 1
                print(f"missing    {name}")
            else:
                print(f"installed  {name}  {where}")
        print(f"{len(names) - gone} of {len(names)} installed")
        return 1 if gone else 0
    results = medaka_models.fetch(names, cat, source_dir=getattr(args, "source_dir", None))
    for r in results:
        print(f"{r.outcome:<10} {r.name}  {r.detail}")
    failed = [r for r in results if r.outcome == "failed"]
    print(f"{len(results) - len(failed)} of {len(results)} installed")
    return 1 if failed else 0


def cmd_polish(args: argparse.Namespace) -> int:
    progress = None if args.no_progress else BarcodeProgress(
        verb_ing="Polishing", verb_ed="Polished"
    )
    config = _polish_config(args)
    if config.offline:
        _offline_preflight(args, config, [(barcode_name(r), r) for r in
                                          sorted(Path(args.reads).glob("*")) if is_reads(r)])
    results = polish_step.run(
        args.input, args.reads, args.output,
        processes=args.processes,
        model=config.medaka_model,
        threads=args.threads,
        medaka_cmd=args.medaka_cmd,
        max_overlap=args.polish_max_overlap,
        bacteria=config.polish_bacteria(),
        timeout=args.medaka_timeout,
        max_depth=args.medaka_max_depth,
        progress=progress,
        **({"basecaller": config.basecaller_model}
           if config.basecaller_model and not config.medaka_model_explicit else {}),
        **({"offline": True} if config.offline else {}),
    )
    _print_polish_summary(results, args.output)
    # a failed polish, or a lost pass of the hac strand hybrid, is a failed run (as in auto)
    if any(r.status in ("polish_failed", "failed") or HYBRID_PASS_FAILED in (r.note or "")
           for r in results):
        return 2
    return 0


def _print_reorient_summary(results, output: Path) -> None:
    print(f"\nReoriented {len(results)} barcode(s) -> {output}")
    print(f"{'barcode':<14}{'length':>10}{'ref_cov':>10}{'status':>16}")
    print("-" * 50)
    for r in results:
        length = "n/a" if r.length is None else f"{r.length:,}"
        print(f"{r.barcode:<14}{length:>10}{r.coverage:>9.0%}{r.status:>16}")
    print("-" * 50)
    reoriented = sum(1 for r in results if r.status in ("ok", "canonical"))
    print(f"{reoriented} reoriented; others passed through unchanged")
    print(f"reorient_summary.tsv -> {output / 'reorient_summary.tsv'}")


def cmd_reorient(args: argparse.Namespace) -> int:
    progress = None if args.no_progress else BarcodeProgress(
        verb_ing="Reorienting", verb_ed="Reoriented"
    )
    if args.references is None and not getattr(args, "no_canonical_rotation", False):
        # No reference -> rotate to the origin of replication (reference-free path).
        results = reorient_step.run_canonical(
            args.input, args.output, threads=args.processes, progress=progress,
        )
    else:
        results = reorient_step.run(
            args.input, args.output, args.references,
            processes=args.processes,
            min_coverage=args.reorient_min_coverage,
            match=args.reference_match, inserts=tuple(args.insert_reference or ()),
            progress=progress,
        )
    _print_reorient_summary(results, args.output)
    return 0


def _print_annotate_summary(results, output: Path) -> None:
    print(f"\nAnnotated {len(results)} barcode(s) -> {output}")
    print(f"{'barcode':<14}{'features':>10}{'status':>10}")
    print("-" * 34)
    for r in results:
        print(f"{r.barcode:<14}{'-' if r.n_features is None else r.n_features:>10}{r.status:>10}")
    print("-" * 34)
    failed = [r.barcode for r in results if r.status != "ok"]
    if failed:
        print(f"{len(failed)} barcode(s) not annotated: {', '.join(failed)}")
    print(f"annotation_summary.tsv -> {output / 'annotation_summary.tsv'}")


def cmd_annotate(args: argparse.Namespace) -> int:
    progress = None if args.no_progress else BarcodeProgress(
        verb_ing="Annotating", verb_ed="Annotated"
    )
    run_started = time.time()
    results = annotate_step.run(
        args.input, args.output,
        processes=args.processes,
        progress=progress,
        cache=annotate_cache.make(not args.no_annotate_cache, args.annotate_cache_dir,
                                  args.annotate_cache_max_gb,
                                  max_age_days=args.annotate_cache_max_days),
        run_started=run_started,
    )
    _print_annotate_summary(results, args.output)
    return 0


def _print_variant_summary(results, output: Path) -> None:
    print(f"\nCalled variants for {len(results)} barcode(s) -> {output}")
    print(f"{'barcode':<14}{'SNP':>6}{'INS':>6}{'DEL':>6}{'identity':>10}{'status':>14}")
    print("-" * 56)
    for r in results:
        ident = f"{r.identity * 100:.2f}%" if r.ref_len else "n/a"
        print(f"{r.barcode:<14}{r.n_snp:>6}{r.n_ins:>6}{r.n_del:>6}{ident:>10}{r.status:>14}")
    print("-" * 56)
    clean = [r.barcode for r in results if r.status == "identical"]
    skipped = [r.barcode for r in results if r.status == "no_reference"]
    if clean:
        print(f"{len(clean)} barcode(s) identical to reference (no variants)")
    if skipped:
        print(f"{len(skipped)} barcode(s) skipped (no reference)")
    print(f"variant_summary.tsv -> {output / 'variant_summary.tsv'}")


def cmd_variants(args: argparse.Namespace) -> int:
    if args.references is None:
        print("variants: no --references given; nothing to call against.")
        return 0
    progress = None if args.no_progress else BarcodeProgress(
        verb_ing="Calling variants", verb_ed="Called variants"
    )
    results = variants_step.run(
        args.input, args.output, args.references,
        processes=args.processes,
        min_coverage=args.reorient_min_coverage,
        # a run folder's annotation sits beside its final sequences
        annotate_dir=Path(args.input).parent / "11_annotate",
        match=args.reference_match, inserts=tuple(args.insert_reference or ()),
        progress=progress,
    )
    _print_variant_summary(results, args.output)
    return 0


def cmd_benchmark(args: argparse.Namespace) -> int:
    rows = benchmark_mod.run(args.run, args.epi2me, args.sample_sheet)
    out_path = args.output or (Path(args.run) / "benchmark.tsv")
    benchmark_mod.write_tsv(out_path, rows)

    total = len(rows)
    order = {"IDENTICAL": 0, "CLEANER": 1, "SAME_LESS_CLEAN": 2, "DIFFERS": 3, "MISSING": 4}
    print(f"\nBenchmark vs EPI2ME — {total} plasmid(s) EPI2ME assembled")
    # 'ident'/'snp'/'indel' are over the ALIGNED block only; 'unaln' = query bases that
    # didn't align at all (a large value = a real structural difference the aligned-only
    # identity hides — e.g. a same-length but mostly-different mis-assembly).
    print(f"{'barcode':<11}{'alias':<26}{'our_bp':>8}{'epi_bp':>8}{'ident':>8}"
          f"{'snp':>5}{'indel':>7}{'unaln':>7}{'redund':>8}  verdict")
    print("-" * 103)
    for r in sorted(rows, key=lambda r: (order.get(r.verdict, 9), r.barcode)):
        our_bp = r.our_len if r.our_len is not None else "-"
        alias = (r.alias[:24] + "..") if len(r.alias) > 25 else r.alias
        print(f"{r.barcode:<11}{alias:<26}{str(our_bp):>8}{str(r.epi_len):>8}"
              f"{r.identity * 100:>7.2f}%{r.snps:>5}{r.indel_bp:>7}{r.unaligned_bp:>7}{r.redundancy_bp:>8}  {r.verdict}")
    print("-" * 103)

    counts = {v: sum(1 for r in rows if r.verdict == v) for v in order}
    cleaner_or_same = sum(1 for r in rows if r.claim_ok)
    produced = sum(1 for r in rows if r.our_produced)
    print(f"produced {produced}/{total} plasmids EPI2ME assembled")
    print(f"  IDENTICAL={counts['IDENTICAL']}  CLEANER={counts['CLEANER']}  "
          f"SAME_LESS_CLEAN={counts['SAME_LESS_CLEAN']}  DIFFERS={counts['DIFFERS']}  "
          f"MISSING={counts['MISSING']}")
    if cleaner_or_same == total:
        print(f"==> ALL {total} plasmids recovered CLEANER OR THE SAME as EPI2ME (0 real differences).")
    else:
        flagged = [r.barcode for r in rows if not r.claim_ok]
        print(f"==> {cleaner_or_same}/{total} cleaner-or-same; review: {', '.join(flagged)}")
    print(f"\nbenchmark.tsv -> {out_path}")
    return 0


def _run_barcode_names(run: Path) -> list[str]:
    """The barcodes a finished run holds (its subtrees, or for a flat run-barcode output the
    barcodes its stage summaries name). A path that holds no pipeline output is an error:
    `qc` on a mistyped path used to fail with a misleading message, and `export` exited 0
    after creating an empty folder."""
    run = Path(run)
    if not run.is_dir():
        raise FileNotFoundError(f"{run} does not exist")
    bdir = run / "barcodes"
    if bdir.is_dir():
        names = sorted(p.name for p in bdir.iterdir() if p.is_dir())
    else:
        found: set[str] = set()
        for rel in ("03_trim/stats.tsv", "05_subsample/subsample_summary.tsv",
                    "09_polish/polish_summary.tsv"):
            p = run / rel
            if p.is_file():
                _header, rows = read_tsv(p)
                found |= {r[0] for r in rows if r and r[0]}
        names = sorted(found)
    if not names:
        raise FileNotFoundError(
            f"no pipeline output under {run} (expected the -o folder of an 'auto' or "
            f"'run-barcode' run)")
    return names


def cmd_qc(args: argparse.Namespace) -> int:
    run = Path(args.run)
    sheet = _sheet_for_run(args.sample_sheet, _run_barcode_names(run), run)
    records = qc_mod.run(run, sheet)
    out_path = args.output or (run / "qc_summary.tsv")
    qc_mod.write_tsv(out_path, records)

    order = {"PASS": 0, "WARN": 1, "FAIL": 2}
    name_w = max((len(r.alias or r.barcode) for r in records), default=10)
    print(f"\nQC verdict — {len(records)} sample(s)")
    print(f"{'sample':<{name_w}}  {'verdict':<7}{'len':>8}{'circ':>6}{'cov':>7}{'ident':>9}  reasons")
    print("-" * (name_w + 48))
    for r in sorted(records, key=lambda r: (order.get(r.verdict, 9), r.barcode)):
        name = r.alias or r.barcode
        length = f"{r.length:,}" if r.length is not None else "-"
        cov = f"{r.coverage:.0f}x" if r.coverage is not None else "-"
        ident = f"{r.ref_identity:.2f}%" if r.ref_identity is not None else "-"
        circ = "yes" if r.circular else "no"
        reasons = "; ".join(r.reasons) if r.reasons else "all checks passed"
        # 1.3.5: the comparison with the design, apart from the QC verdict
        if r.validation_reason:
            reasons += f" | validation {r.validation_reason}"
        print(f"{name:<{name_w}}  {r.verdict:<7}{length:>8}{circ:>6}{cov:>7}{ident:>9}  {reasons}")
    print("-" * (name_w + 48))
    counts = {v: sum(1 for r in records if r.verdict == v) for v in order}
    print(f"PASS={counts['PASS']}  WARN={counts['WARN']}  FAIL={counts['FAIL']}")
    if _validation_tally(records):
        print("validation: " + _validation_tally(records))
    print(f"qc_summary.tsv -> {out_path}")
    return 0


def _validation_tally(records) -> str:
    """The QC records' Validations counted ("MATCH=3  DIFFERS=1"), "" when none had a design."""
    from .reference_validation import VALIDATION_LABELS, VALIDATION_ORDER
    checked = [r.validation for r in records if r.validation]
    return "  ".join(f"{VALIDATION_LABELS[s]}={checked.count(s)}"
                     for s in sorted(set(checked), key=VALIDATION_ORDER.get))


def cmd_validate(args: argparse.Namespace) -> int:
    """One barcode's validation report, from a finished run (validation_report)."""
    import csv as _csv
    import datetime as _dt
    from . import __version__
    from .reference_match import REFERENCE_SUFFIX, all_records, read_match
    from .steps.reorient import _longest_seq
    from .validation_report import candidates, differences_csv, run_inputs, validate

    run, bc = Path(args.run), args.barcode
    inp = run_inputs(run, bc)
    if not inp["seq"]:
        print(f"error: no delivered sequence for {bc} in {run}", file=sys.stderr)
        return 1
    if args.references is not None:
        records = all_records(args.references)
        if args.reference:
            records = [(n, q) for n, q in records if n.lower() == args.reference.lower()]
            if not records:
                print(f"error: {args.references.name} holds no design named {args.reference!r}",
                      file=sys.stderr)
                return 1
        designs = {n: (q, False) for n, q in records}
        set_name = args.references.stem
        # a GenBank design brings its own features (lifted onto the clone)
        from .design_features import genbank_features
        design_feats = {}
        files = ([args.references] if args.references.is_file()
                 else sorted(p for p in args.references.iterdir() if p.is_file()))
        for f in files:
            if f.suffix.lower() in (".gb", ".gbk", ".genbank", ".gbff"):
                design_feats.update(genbank_features(f))
        # a FASTA design gets pLannotate's, when the report uses it (cached as the samples')
        import tempfile as _tempfile
        from .design_features import DesignAnnotator, LazyFeatures
        ann_dir = _tempfile.TemporaryDirectory(prefix="pv-design-")
        lazy = LazyFeatures(DesignAnnotator(cache=annotate_cache.make(
            True, PipelineConfig.annotate_cache_dir, PipelineConfig.annotate_cache_max_gb),
            out_dir=Path(ann_dir.name)), {n: q for n, (q, _) in designs.items()})
        lazy.update(design_feats)
        design_feats = lazy
    else:
        design = next((f / "10a_reference" / f"{bc}.{REFERENCE_SUFFIX}"
                       for f in (run, run / "barcodes" / bc)
                       if (f / "10a_reference" / f"{bc}.{REFERENCE_SUFFIX}").is_file()), None)
        if design is None:
            print(f"error: {bc} was not checked against a design in {run}; give --references",
                  file=sys.stderr)
            return 1
        match = read_match(design.parent, bc) or {}
        designs = {match.get("chosen") or bc: (_longest_seq(design) or "",
                                               bool(match.get("insert")))}
        set_name = None
        # the design's own features, as the run's check used them
        from .design_features import load_used
        design_feats = {next(iter(designs)): load_used(run, bc)}
    res = validate(inp["seq"], designs, features=inp["features"], rows=inp["rows"],
                   runs=inp["runs"], design_features=design_feats)
    check, best = res["check"], res["best"]
    qc, qc_rows = {}, []
    if (run / "qc_summary.tsv").is_file():
        with open(run / "qc_summary.tsv", encoding="utf-8") as fh:
            qc_rows = list(_csv.DictReader(fh, delimiter="\t"))
        qc = next((r for r in qc_rows if r.get("barcode") == bc), {})
    steps = _qc_steps_of(run, bc, args.sample_sheet, qc_rows, qc.get("verdict") or "")
    # a sample named for another design of the set than its closest (a swapped tube)
    from .reference_match import intended_name
    meant = (intended_name(qc.get("alias"), list(designs), bc) if len(designs) > 1 else None)
    meant = meant if meant and meant != best else None
    out = args.output or (run / "validation")
    out.mkdir(parents=True, exist_ok=True)
    csv_name = f"{bc}.differences.csv"
    (out / csv_name).write_text(differences_csv(check.differences), encoding="utf-8")
    ctx = {
        "sample_alias": qc.get("alias") or bc, "sample_barcode": bc, "run_name": run.name,
        "version": __version__, "set_name": set_name, "reference_name": best,
        "reference_len": len(designs[best][0]), "insert_reference": designs[best][1],
        "mode": "closest" if len(designs) > 1 else "only", "verdict": check.verdict,
        "assembly_len": len(inp["seq"]),
        "created_at": _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
        "check": check.to_dict(), "msa": res["full_detail"].get("msa"), "intended": meant,
        "candidates": candidates(res["ranked"]), "runner": res["runner"],
        "iupac": res["iupac"], "insert": None,
        "sample_result": {"verdict": qc.get("verdict"), "reasons": qc.get("reasons", ""),
                          "length_range": None, "crosscheck": None, "qc_steps": steps},
        "downloads": [("Differences (CSV)", csv_name)],
    }
    written = [csv_name]
    try:
        from plasvalidate import refreport          # the report's HTML (same package)
        (out / f"{bc}.validation.html").write_text(refreport.build_ref_report(ctx),
                                                   encoding="utf-8")
        written.insert(0, f"{bc}.validation.html")
    except ImportError:
        print("note: the HTML report needs the plasvalidate package; wrote the table only",
              file=sys.stderr)
    print(validate_text(bc=bc, alias=qc.get("alias") or "", run_name=run.name,
                        qc_verdict=qc.get("verdict") or "", qc_reasons=qc.get("reasons") or "",
                        steps=steps, check=check.to_dict(), intended=meant,
                        name=best, n_designs=len(designs), ref_len=len(designs[best][0]),
                        insert=designs[best][1], plasmid_len=len(inp["seq"]),
                        written=[out / w for w in written]))
    return 0


def _qc_steps_of(run: Path, bc: str, sheet: Path | None = None,
                 rows: list[dict] | None = None, verdict: str = "") -> list[dict] | None:
    """*bc*'s QC by step (qc.qc_steps), from the run's QC evaluated again with its sample
    sheet (*sheet*, else the run's sample_sheet.used.csv, else the expected sizes and aliases
    of qc_summary.tsv's *rows*), so the checks that need an expected size run as they did.
    None when it can't be evaluated (a run made by hand, or one missing its step files), for
    a blank well, or when it doesn't come to the run's own *verdict*: the steps would then
    contradict it, and the reasons are given as they are instead."""
    import tempfile
    if sheet is None and (run / "sample_sheet.used.csv").is_file():
        sheet = run / "sample_sheet.used.csv"
    with tempfile.TemporaryDirectory(prefix="pv-sheet-") as tmp:
        if sheet is None and rows:
            sheet = Path(tmp) / "sheet.csv"
            samplesheet_mod.write_sample_sheet(sheet, [samplesheet_mod.SampleEntry(
                barcode=r["barcode"], alias=r.get("alias") or r["barcode"],
                approx_size=int(r["expected_size"]) if (r.get("expected_size") or "").isdigit()
                else None) for r in rows if r.get("barcode")])
        try:
            rec = next((r for r in qc_mod.run(run, sheet) if r.barcode == bc), None)
        except (OSError, ValueError, KeyError, StopIteration):
            return None
    if not rec or not rec.verdict or rec.control or (verdict and rec.verdict != verdict):
        return None
    return qc_mod.qc_steps(rec.failures, rec.warnings)


def validate_text(*, bc: str, alias: str, run_name: str, qc_verdict: str,
                  steps: list[dict] | None, check: dict, name: str, n_designs: int,
                  qc_reasons: str = "", intended: str | None = None,
                  ref_len: int, insert: bool, plasmid_len: int, written: list[Path]) -> str:
    """The validate command's report (1.3.5): the sample's QC, step by step, then its
    Validation against the design with its statistics and each difference."""
    from .reference_support import table_row
    from .reference_validation import check_validation

    from .reference_validation import _pct

    def pct(x):
        return _pct(x) if x is not None else "-"

    lines = [f"{bc}" + (f" ({alias})" if alias and alias != bc else "") + f", run {run_name}", ""]
    if qc_verdict:
        lines.append(f"QC: {qc_verdict}  (the sample itself, apart from the design)")
        width = max((len(st["label"]) for st in steps or []), default=0)
        for st in steps or []:
            why = "; ".join(st["reasons"])
            lines.append(f"  {st['label']:<{width}}  {st['state'].upper():<4}"
                         + (f"  {why}" if why else ""))
        if not steps and qc_reasons:
            lines += [f"  {r}" for r in qc_reasons.split("; ")]
            lines.append("  (the run's step files aren't here to sort these by step)")
    else:
        lines.append("QC: not found (no qc_summary.tsv in the run)")
    lines.append("")

    v = check_validation(check, name, intended)
    against = (f"the closest of {n_designs} designs" if n_designs > 1 else "the design")
    lines.append(f"Validation: {v['label']}{' (insert)' if v['insert'] else ''} against {name} "
                 f"({against})")
    if v["reason"]:
        lines.append(f"  {v['reason']}")
    diffs = check.get("differences") or []
    real = sum(1 for d in diffs if not table_row(d)["doubt"])
    runs = sum(1 for d in diffs if table_row(d)["doubt"] == "run")
    errors = len(diffs) - real - runs
    ident = check.get("identity")
    rc, pc = check.get("ref_covered"), check.get("plasmid_covered")
    what = "insert" if insert else "design"
    stats = [
        # not "100.00%" while a base differs
        ("Identity", (f"{min(ident, 99.99) if diffs else ident:.2f}%" if ident is not None
                      else "no alignment")),
        ("Coverage", (f"the plasmid covers {pct(rc)} of the {what}"
                      + (f" ({round(rc * ref_len):,} of {ref_len:,} bp)" if rc is not None else "")
                      + f"; the {what} covers {pct(pc)} of the plasmid")),
        ("Length", f"the plasmid {plasmid_len:,} bp; the {what} {ref_len:,} bp"),
        ("Differences", (f"{len(diffs)}: {real} counted, {errors} possible read "
                         f"error{'s' if errors != 1 else ''}, {runs} run "
                         f"length{'s' if runs != 1 else ''} unresolved") if diffs else "none"),
    ]
    width = max(len(k) for k, _ in stats)
    lines += [f"  {k:<{width}}  {val}" for k, val in stats]
    if diffs:
        rows = [table_row(d) for d in diffs]
        cols = [("Base", [f"{r['pos']:,}" if r["pos"] else "-" for r in rows]),
                ("Change", [r["change"] for r in rows]),
                ("Where", [r["where"] or "-" for r in rows]),
                ("Reads", [r["reads"] or "-" for r in rows])]
        w = [max(len(h), *(len(x) for x in vals)) for h, vals in cols]
        lines.append("    " + "  ".join(h.ljust(wi) for (h, _), wi in zip(cols, w)).rstrip())
        for i, r in enumerate(rows):
            cells = "  ".join(vals[i].ljust(wi) for (_, vals), wi in zip(cols, w)).rstrip()
            doubt = {"run": "run length unresolved", "read_error": "possible read error"}
            lines.append("    " + cells + (f"  ({doubt[r['doubt']]})" if r["doubt"] else ""))
    lines.append("")
    lines += [f"Wrote {p}" for p in written]
    return "\n".join(lines)


def cmd_export(args: argparse.Namespace) -> int:
    run = Path(args.run)
    sheet = _sheet_for_run(args.sample_sheet, _run_barcode_names(run), run)
    out_dir = args.output or (run / "export")
    results = export_mod.run(run, sheet, out_dir)
    exported = [r for r in results if r.status == "ok"]
    n_files = sum(len(r.files) for r in exported)
    print(f"\nExported {len(exported)} sample(s), {n_files} file(s) -> {out_dir}")
    for r in sorted(exported, key=lambda r: r.alias or r.barcode):
        print(f"  {r.alias or r.barcode:<28} {len(r.files)} files")
    skipped = [r.barcode for r in results if r.status != "ok"]
    if skipped:
        print(f"{len(skipped)} sample(s) had no assembly to export: {', '.join(skipped)}")
    return 0


def _print_hostfilter_summary(results, output: Path) -> None:
    reads_in = sum(r.reads_in for r in results)
    reads_kept = sum(r.reads_kept for r in results)

    print(f"\nHost-filtered {len(results)} barcode(s) -> {output}")
    print(f"{'barcode':<14}{'reads_in':>10}{'kept':>10}{'removed':>10}{'%removed':>10}")
    print("-" * 54)
    for r in results:
        print(
            f"{r.barcode:<14}{r.reads_in:>10}{r.reads_kept:>10}"
            f"{r.reads_removed:>10}{r.frac_removed * 100:>9.1f}%"
        )
    print("-" * 54)
    removed = reads_in - reads_kept
    pct = (removed / reads_in * 100) if reads_in else 0.0
    print(f"{'TOTAL':<14}{reads_in:>10}{reads_kept:>10}{removed:>10}{pct:>9.1f}%")


def cmd_filter(args: argparse.Namespace) -> int:
    progress = None if args.no_progress else BarcodeProgress(
        verb_ing="Host-filtering", verb_ed="Host-filtered"
    )
    results = hostfilter_step.run(
        args.input, args.output, args.host_reference,
        processes=args.processes,
        min_coverage=args.host_min_coverage,
        compress=_cli_compress(args),
        progress=progress,
    )
    _print_hostfilter_summary(results, args.output)
    return 0


RUN_INSERTS = "inserts.tsv"


def _check_primers(args: argparse.Namespace) -> None:
    """Read --primers before anything runs, so a bad file fails at once with its line."""
    primers = getattr(args, "primers", None)
    if primers is not None:
        from .inserts import read_primers
        read_primers(primers)               # PrimerFileError is a ValueError: main prints it


def _write_run_inserts(out: Path, primers: Path | None) -> Path | None:
    """<out>/inserts.tsv: every sample's insert rows (12b_inserts/insert_summary.tsv). One left
    by an earlier run with --primers goes when this run has none."""
    import shutil
    dest = out / RUN_INSERTS
    src = out / pipeline_mod._DIRS["inserts"] / "insert_summary.tsv"
    if primers is None or not src.is_file():
        dest.unlink(missing_ok=True)
        return None
    shutil.copyfile(src, dest)
    return dest


def cmd_run_barcode(args: argparse.Namespace) -> int:
    """Run the whole pipeline for one barcode into a flat -o (the per-barcode API).

    The output tree is written directly under -o (not -o/barcodes/<bc>), so a live
    report or QC can read it as it fills — this is what the console launches per
    sample, isolated in its own -o.
    """
    out = args.output
    config = PipelineConfig.from_args(args)

    # Resolve the barcode's raw directory from the input (concat only), and check the
    # sample sheet, before creating -o.
    raw_dir = out  # unused when concat is skipped (--start past concat)
    if args.start == "concat":
        if args.input is None:
            raise ValueError("a --input is required when starting at 'concat'")
        resolved = concat_step.resolve_input_dir(args.input)
        cand = resolved / args.barcode
        if not cand.is_dir():
            raise FileNotFoundError(
                f"barcode directory '{args.barcode}' not found under {resolved}"
            )
        raw_dir = cand
    elif not out.is_dir():
        raise FileNotFoundError(f"cannot start at '{args.start}': {out} does not exist")
    _check_primers(args)
    sheet = _sheet_for_run(args.sample_sheet, [args.barcode], out, single=True)
    designs = _sheet_designs(sheet, [args.barcode], args)
    hosts = _sheet_hosts(sheet, [args.barcode], args)
    cuts = _sheet_cut_sites(sheet, [args.barcode], config)
    _check_basecaller(config)
    _offline_preflight(args, config, [(args.barcode, raw_dir if args.start == "concat"
                                       else out / "03_trim")])

    out.mkdir(parents=True, exist_ok=True)
    # Start marker so a live report can time the stages.
    run_started = time.time()
    (out / "_start.json").write_text(json.dumps({"t": run_started}), encoding="utf-8")
    approx = samplesheet_mod.read_approx_sizes(sheet) if sheet else {}

    design = designs.get(args.barcode)
    res = pipeline_mod.run_barcode(
        args.barcode, raw_dir, out,
        _cut_site_config(_design_config(config, design), cuts.get(args.barcode)),
        host_reference=hosts.get(args.barcode, args.host_reference),
        references=design.path if design else args.references,
        approx_size=approx.get(args.barcode), start=args.start,
        alias=_sheet_aliases(sheet).get(args.barcode),
        reference_name=_sheet_references(sheet).get(args.barcode),
        role=(samplesheet_mod.read_roles(sheet) if sheet else {}).get(args.barcode, ""),
        primers=getattr(args, "primers", None), run_started=run_started,
    )
    _write_run_inserts(out, getattr(args, "primers", None))
    if res.status == "error":
        print(f"error: {res.error}", file=sys.stderr)
        return 1

    length = f"{res.length:,} bp" if res.length else "no assembly"
    circ = "circular" if res.circular else "non-circular"
    agree = f" [{res.agreement}]" if res.agreement else ""
    print(f"{args.barcode}: {length} {circ}{agree}  "
          f"({_format_duration(res.seconds)}) -> {out}")

    qc_records = qc_mod.run(out, sheet)
    if qc_records:
        qc_mod.write_tsv(out / "qc_summary.tsv", qc_records)
        r0 = qc_records[0]
        print(f"QC: {r0.verdict}" + (f"  Validation: {r0.validation}" if r0.validation else "")
              + f"  -> {out / 'qc_summary.tsv'}")
    _print_linearisation([out / pipeline_mod._DIRS["support"]])
    return 0


def _auto_barcodes(args: argparse.Namespace, out: Path):
    """Resolve the (barcode, raw_dir) list for this auto run.

    Starting at concat, barcodes come from the raw run folder; when resuming past
    concat, they come from the per-barcode subtrees already on disk.
    """
    if args.start == "concat":
        if args.run is None:
            raise ValueError("a run folder is required when starting at 'concat'")
        resolved = concat_step.resolve_input_dir(args.run)
        barcode_dirs = concat_step.find_barcode_dirs(
            resolved, include_unclassified=args.include_unclassified
        )
        if not barcode_dirs:
            raise FileNotFoundError(
                f"No barcode directories found under {resolved} "
                "(expected 'barcode*' subfolders, e.g. a fastq_pass directory)."
            )
        return [(d.name, d) for d in barcode_dirs]

    # Resume: discover from existing subtrees.
    barcodes_root = out / "barcodes"
    if not barcodes_root.is_dir():
        raise FileNotFoundError(
            f"cannot start at '{args.start}': {barcodes_root} not found "
            "(run from 'concat' first)"
        )
    subs = sorted(p for p in barcodes_root.iterdir() if p.is_dir())
    return [(p.name, p) for p in subs]  # raw_dir unused when concat is skipped


def _preview(names, limit: int = 6) -> str:
    names = list(names)
    more = f", ... ({len(names) - limit} more)" if len(names) > limit else ""
    return ", ".join(names[:limit]) + more


def _sheet_for_run(sheet: Path | None, barcode_names: list[str], out: Path, *,
                   single: bool = False) -> Path | None:
    """Check a sample sheet against the barcodes actually being processed, and return the
    sheet the run should use.

    Sheet barcodes are matched to folder names ignoring case and zero-padding; when that
    changed any name, a normalised copy is written to ``<out>/sample_sheet.used.csv`` and
    returned, because QC and the report look barcodes up by exact name. A sheet matching no
    barcode at all is an error: it used to give 0 QC records and no qc_summary.tsv, silently.
    """
    if sheet is None:
        return None
    entries = samplesheet_mod.load_sample_sheet(sheet, barcodes=barcode_names)
    listed = [e.barcode for e in entries]
    names = set(barcode_names)
    if not any(b in names for b in listed):
        raise ValueError(
            f"none of the {len(listed)} barcode(s) in sample sheet {sheet} "
            f"({_preview(listed) or 'no rows'}) matches a barcode being run "
            f"({_preview(sorted(names))})")
    if not single:
        unmatched = [b for b in listed if b not in names]
        if unmatched:
            print(f"warning: the sample sheet lists {len(unmatched)} barcode(s) with no "
                  f"folder: {_preview(unmatched)}")
        left_out = sorted(names - set(listed))
        if left_out:
            print(f"warning: {len(left_out)} barcode folder(s) are not in the sample sheet "
                  f"and are left out of QC: {_preview(left_out)}")
    as_written = [e.barcode for e in samplesheet_mod.load_sample_sheet(sheet)]
    if as_written == listed:
        return sheet
    out.mkdir(parents=True, exist_ok=True)
    used = out / "sample_sheet.used.csv"
    samplesheet_mod.write_sample_sheet(used, entries)
    renamed = [f"{a} -> {b}" for a, b in zip(as_written, listed) if a != b]
    print(f"sample sheet barcodes matched to folder names: {_preview(renamed)} "
          f"(normalised copy: {used})")
    return used


def _input_bytes(directory: Path) -> int:
    """Total size of the read files (FASTQ or BAM) in *directory* (0 if it is missing): the
    scheduling estimate of how long a barcode will take."""
    try:
        return sum(p.stat().st_size for p in Path(directory).iterdir()
                   if p.is_file() and is_reads(p))
    except OSError:
        return 0


# Read lengths peeked at per barcode to order the pool, and the bin their most common length
# is taken in (see _expected_work).
ORDER_PEEK_READS = 200
ORDER_LENGTH_BIN = 200
ORDER_MIN_READ = 1000


def _plasmid_length_hint(directory: Path) -> int:
    """The most common length (to ORDER_LENGTH_BIN bp) of the first ORDER_PEEK_READS reads of
    ORDER_MIN_READ bp or more in *directory*: about the plasmid's length, as whole-plasmid reads
    are the commonest. 0 when there are none, or they can't be read (BAM)."""
    from collections import Counter
    bins = Counter(n // ORDER_LENGTH_BIN for n in peek_lengths(directory, ORDER_PEEK_READS)
                   if n >= ORDER_MIN_READ)
    if not bins:
        return 0
    return bins.most_common(1)[0][0] * ORDER_LENGTH_BIN + ORDER_LENGTH_BIN // 2


def _expected_work(directory: Path) -> tuple[int, int]:
    """The pool's sort key for a barcode, larger first: its plasmid's length, then its input
    size. Every stage after the draw works to a depth of the plasmid (support 2,000x, refine,
    Medaka, the read checks), so the plasmid's length sets a barcode's time far more than how
    many reads came in: on FBC24981 a 7 kb plasmid took 40-50 s and a 2-3 kb one 20-25 s
    whatever its input. Ordered by input size alone, barcode17 (a 7 kb mixture, 94th of 96 by
    size, 85 s) started at 300 s and the run ended 46 s after the rest; by length first the
    same replay ends within 1 s of the best order."""
    return _plasmid_length_hint(directory), _input_bytes(directory)


def _sheet_designs(sheet: Path | None, barcodes: list[str],
                   args: argparse.Namespace) -> dict:
    """{barcode: samplesheet.SheetDesign} from the sheet's full_reference and insert_reference
    columns (none with --ignore-sheet-references), after saying which columns aren't used.
    Raises ValueError, before -o is made, listing every path that can't be found."""
    if sheet is None:
        return {}
    for col, n in samplesheet_mod.unused_columns(args.sample_sheet or sheet).items():
        print(f"warning: the sample sheet's {col} column is not used by PlasValidate "
              f"({n} rows)")
    designs, problems = samplesheet_mod.sheet_designs(
        sheet, barcodes, ignore=bool(getattr(args, "ignore_sheet_references", False)))
    if problems:
        raise ValueError("".join(f"{p}.\n" for p in problems)
                         + f"Fix the path{'s' if len(problems) > 1 else ''}, or give "
                         "--ignore-sheet-references to run without the sheet's designs.")
    both = sorted(bc for bc, d in designs.items() if d.insert_ignored)
    if both:
        print(f"warning: {_preview(both)}: insert_reference is not checked, because "
              f"{'its' if len(both) == 1 else 'their'} full_reference is (PlasValidate checks "
              f"one design per sample)")
    if designs and getattr(args, "references", None) is not None:
        named = sorted(designs)
        print(f"{len(named)} barcode(s) are checked against the design file their sample "
              f"sheet names, not --references: {', '.join(named)}")
    return designs


def _sheet_hosts(sheet: Path | None, barcodes: list[str], args: argparse.Namespace) -> dict:
    """{barcode: host genome file} from the sheet's host_reference column (none with
    --ignore-sheet-references): that barcode's reads are filtered against it, in place of
    --host-reference. Raises ValueError, before -o is made, listing every path that can't be
    found."""
    if sheet is None:
        return {}
    hosts, problems = samplesheet_mod.sheet_hosts(
        sheet, barcodes, ignore=bool(getattr(args, "ignore_sheet_references", False)))
    if problems:
        raise ValueError("".join(f"{p}.\n" for p in problems)
                         + f"Fix the path{'s' if len(problems) > 1 else ''}, or give "
                         "--ignore-sheet-references to run without the sheet's files.")
    if hosts and getattr(args, "host_reference", None) is not None:
        print(f"{len(hosts)} barcode(s) are filtered against the host genome their sample "
              f"sheet names, not --host-reference: {_preview(sorted(hosts))}")
    return hosts


def _sheet_cut_sites(sheet: Path | None, barcodes: list[str], config: PipelineConfig) -> dict:
    """{barcode: cut site} from the sheet's cut_site column: that barcode's linearisation is
    measured there, in place of --cut-site. Raises ValueError, before -o is made, naming every
    cell that is neither an enzyme the engine knows nor 5 to 30 bases."""
    if sheet is None:
        return {}
    cuts, problems = samplesheet_mod.sheet_cut_sites(sheet, barcodes)
    if problems:
        raise ValueError("".join(f"{p}.\n" for p in problems)
                         + f"Fix the cell{'s' if len(problems) > 1 else ''} (an enzyme's name, "
                         "such as BsaI, or the site's bases), or clear "
                         f"{'them' if len(problems) > 1 else 'it'}.")
    differ = sorted(bc for bc, cut in cuts.items() if config.cut_site and cut != config.cut_site)
    if differ:
        print(f"{len(differ)} barcode(s) are measured at the cut site their sample sheet names, "
              f"not --cut-site: {_preview(differ)}")
    return cuts


def _cut_site_config(config: PipelineConfig, cut_site: str | None) -> PipelineConfig:
    """The barcode's config with its sample sheet's cut site, which wins over --cut-site.
    Unchanged (the same object) without one."""
    if not cut_site or cut_site == config.cut_site:
        return config
    import dataclasses
    return dataclasses.replace(config, cut_site=cut_site)


def _print_linearisation(support_dirs: list[Path]) -> None:
    """Each measured barcode's linearised share (information only), after QC; nothing for a
    run without a cut site."""
    from . import linearisation as lin
    rows = [r for d in support_dirs for p in sorted(Path(d).glob(f"*.{lin.SUFFIX}"))
            if (r := lin.record(lin.read(p)))]
    if not rows:
        return
    print("\n== linearisation (information only) ==")
    for r in rows:
        site = f"{r['enzyme']}, {r['site']}" if r["enzyme"] else r["site"]
        if r["linearised"] is not None:
            said = (f"{lin.percent(r)} linearised, from {r['read_ends_at_site']:,} read ends "
                    f"at the site and {r['reads_through']:,} reads through it")
        else:
            said = lin.status_note(r)
        where = lin.where(r)
        print(f"  {r['barcode']:<14} {site}{' ' + where if where else ''}: {said}")


def _design_config(config: PipelineConfig, design) -> PipelineConfig:
    """The barcode's config for the design its sheet row names: an insert_reference's records
    checked as inserts, and a file of several records matched to the closest. Unchanged (the
    same object) without one."""
    if design is None:
        return config
    import dataclasses
    changes = {}
    if design.insert:
        changes["reference_inserts"] = tuple(config.reference_inserts) + tuple(
            r for r in design.records if r not in config.reference_inserts)
    if len(design.records) > 1:
        changes["reference_match"] = "closest"
    return dataclasses.replace(config, **changes) if changes else config


def _sheet_references(sheet: Path | None) -> dict[str, str]:
    """{barcode: reference cell} from a (checked) sample sheet: the design each is checked
    against, or "none"."""
    if sheet is None:
        return {}
    return {e.barcode: e.reference for e in samplesheet_mod.load_sample_sheet(sheet)
            if e.reference}


def _sheet_aliases(sheet: Path | None) -> dict[str, str]:
    """{barcode: alias} from a (checked) sample sheet: how an alias-named reference is found."""
    if sheet is None:
        return {}
    return {e.barcode: e.alias for e in samplesheet_mod.load_sample_sheet(sheet) if e.alias}


_REFERENCE_PROBLEMS = {"reference_not_found": "no reference file matched",
                       "reference_unusable": "the reference file could not be used"}


def _report_reference_problems(out: Path) -> None:
    """Name each barcode that asked for a reference check but did not get one."""
    problems: dict[str, str] = {}
    for rel in ("10_reorient/reorient_summary.tsv", "12_variants/variant_summary.tsv"):
        p = out / rel
        if not p.is_file():
            continue
        header, rows = read_tsv(p)
        if "status" not in header:
            continue
        si = header.index("status")
        for row in rows:
            if len(row) > si and row[si] in _REFERENCE_PROBLEMS:
                problems.setdefault(row[0], _REFERENCE_PROBLEMS[row[si]])
    for bc, why in sorted(problems.items()):
        print(f"warning: {bc}: {why}; it was NOT checked against a reference")
    # with --reference-match closest, which design each barcode was checked against
    from . import reference_match
    for folder in sorted((out / "barcodes").glob("*/10a_reference")) or [out / "10a_reference"]:
        if not folder.is_dir():
            continue
        for p in sorted(folder.glob(f"*.{reference_match.MATCH_SUFFIX}")):
            bc = p.name[:-len(reference_match.MATCH_SUFFIX) - 1]
            rec = reference_match.read_match(folder, bc)
            if rec and rec.get("mode") == "closest":
                print(f"{bc}: checked against {rec['chosen']} "
                      f"(closest of {rec['n_references']})")


def _crosscheck(out: Path, *, enabled: bool, threads: int = 1) -> None:
    """The run-level source check (crosscheck.py), before QC reads its table, on *threads*
    threads: every barcode is done by then, so it has the run's cores to itself."""
    if not enabled:
        (out / crosscheck_mod.TABLE).unlink(missing_ok=True)
        return
    print("\n== crosscheck ==")
    results = crosscheck_mod.run(out, threads=threads)
    named = sorted(bc for bc, r in results.items()
                   if not r.control and any(s.level == "mix" for s in r.sources))
    print(f"checked {len(results)} barcode(s) against the run's plasmids; "
          + (f"second plasmid from this run in: {_preview(named)}" if named
             else "no sample carries another sample's plasmid (2% or more)"))


def _lineups(out: Path, *, inserts: bool, plasmids: bool) -> None:
    """The run's line-ups (validation_engine.lineup), after QC: the inserts with --primers,
    the plasmids without a design with --line-up-plasmids. Nothing runs without either."""
    if not (inserts or plasmids):
        return
    from . import lineup as lineup_mod
    print("\n== line-ups ==")
    try:
        written = lineup_mod.run(out, inserts=inserts, plasmids=plasmids)
    except Exception as exc:                 # a label: never fail the finished run on it
        print(f"warning: the line-ups were not made: {exc}")
        return
    print(lineup_mod.say(written, out))


def cmd_auto(args: argparse.Namespace) -> int:
    start = time.perf_counter()
    run_started = time.time()         # an annotation cached since then was made in this run
    out = args.output

    config = PipelineConfig.from_args(args)
    # Find the barcodes and check the sample sheet against them BEFORE creating -o, so a
    # mistyped run folder or a sheet that matches nothing fails without leaving a folder.
    barcodes = _auto_barcodes(args, out)
    _check_primers(args)
    sheet = _sheet_for_run(args.sample_sheet, [bc for bc, _ in barcodes], out)
    designs = _sheet_designs(sheet, [bc for bc, _ in barcodes], args)
    hosts = _sheet_hosts(sheet, [bc for bc, _ in barcodes], args)
    cuts = _sheet_cut_sites(sheet, [bc for bc, _ in barcodes], config)
    any_references = args.references is not None or bool(designs)
    _check_basecaller(config)
    _offline_preflight(args, config, [(bc, raw if args.start == "concat"
                                       else out / "barcodes" / bc / "03_trim")
                                      for bc, raw in barcodes])
    out.mkdir(parents=True, exist_ok=True)
    approx = samplesheet_mod.read_approx_sizes(sheet) if sheet else {}
    aliases = _sheet_aliases(sheet)
    sheet_refs = _sheet_references(sheet)
    roles = samplesheet_mod.read_roles(sheet) if sheet else {}
    n = len(barcodes)
    workers = max(1, args.processes)

    print(f"== auto: {n} barcode(s), {workers} concurrent, "
          f"{config.threads} tool-thread(s) each, start='{args.start}' ==")

    # One task per barcode:
    # (barcode, raw_dir, subtree, config, host, refs, approx, start, alias, sheet reference,
    #  sheet role, the primers file (--primers) and when the run began)
    primers = getattr(args, "primers", None)
    tasks = [
        (
            bc, raw, out / "barcodes" / bc,
            _cut_site_config(_design_config(config, designs.get(bc)), cuts.get(bc)),
            hosts.get(bc, args.host_reference),
            designs[bc].path if bc in designs else args.references,
            approx.get(bc), args.start,
            aliases.get(bc), sheet_refs.get(bc), roles.get(bc, ""), primers, run_started,
        )
        for bc, raw in barcodes
    ]
    # Longest expected first (longest-processing-time first): the pool hands tasks out in
    # order, so a long barcode submitted last finished last while the other workers sat idle.
    # Each barcode's outputs are its own, so the order changes when it runs, not what it gives.
    work = {t[0]: _expected_work(t[1] if args.start == "concat" else t[2] / "03_trim")
            for t in tasks}
    tasks.sort(key=lambda t: work[t[0]], reverse=True)

    results: list = []

    def _report(res) -> None:
        done = len(results) + 1
        if res.status == "error":
            line = f"error ({res.error})"
        elif res.control:
            line = "negative control (reads matched at the end)"
        elif res.produced:
            circ = "circular" if res.circular else "non-circular"
            agree = f" [{res.agreement}]" if res.agreement else ""
            line = f"{res.length:,} bp {circ}{agree}"
        else:
            line = "no assembly"
        print(f"  [{done:>3}/{n}] {res.barcode:<14} {line:<32} "
              f"{_format_duration(res.seconds)}")

    if workers == 1:
        for task in tasks:
            res = pipeline_mod._run_barcode_task(task)
            _report(res)
            results.append(res)
    else:
        def _collect(res) -> None:
            _report(res)
            results.append(res)
        _run_barcodes(tasks, workers, pipeline_mod._run_barcode_task, _collect)
        results.sort(key=lambda r: r.barcode)

    # Collect the isolated subtrees into the canonical top-level layout.
    print("\n== publish ==")
    pipeline_mod.publish(out)
    if _write_run_inserts(out, primers) is not None:
        print(f"inserts -> {out / RUN_INSERTS}")
    if any_references:
        _report_reference_problems(out)
    _crosscheck(out, enabled=config.het_enabled and not args.no_crosscheck,
                threads=workers * config.threads)

    errored = [r.barcode for r in results if r.status == "error"]
    produced = sum(1 for r in results if r.produced)
    print(f"assembled {produced}/{n};"
          + (f" {len(errored)} errored: {', '.join(errored)}" if errored else " 0 errored"))

    # --- QC verdict (aggregates the published summaries; always runs) -----
    print("\n== qc ==")
    qc_records = qc_mod.run(out, sheet)
    if qc_records:
        qc_mod.write_tsv(out / "qc_summary.tsv", qc_records)
        counts = {v: sum(1 for r in qc_records if r.verdict == v) for v in ("PASS", "WARN", "FAIL")}
        print(f"QC: PASS={counts['PASS']}  WARN={counts['WARN']}  FAIL={counts['FAIL']}  "
              f"-> {out / 'qc_summary.tsv'}")
        if _validation_tally(qc_records):
            print("Validation: " + _validation_tally(qc_records))
    # the run's check against its designs, one row per barcode (the portal's summary CSV)
    if any_references:
        from .reference_validation import write_summary
        if write_summary(out, out / "reference_summary.tsv", [bc for bc, _ in barcodes], aliases):
            print(f"reference summary -> {out / 'reference_summary.tsv'}")
    _lineups(out, inserts=primers is not None,
             plasmids=bool(getattr(args, "line_up_plasmids", False)))
    _print_linearisation(sorted((out / "barcodes").glob(f"*/{pipeline_mod._DIRS['support']}")))

    print(f"\nDone. Outputs in {out}/  (total runtime {_format_duration(time.perf_counter() - start)})")
    # a sample delivered un-polished, or missing a polish pass, is a failed run too, said at
    # the end where it is seen; before any errored barcodes, which ended the run without it
    polish_failed = _report_polish_failures(out)
    if errored:
        # A script or a benchmark harness reads the exit status: a barcode that errored is a
        # failed run, not a success with a footnote.
        reasons = {r.barcode: r.error for r in results if r.status == "error"}
        for bc in errored:
            print(f"  {bc}: {reasons.get(bc)}", file=sys.stderr)
        print(f"error: {len(errored)} of {n} barcode(s) failed: {', '.join(errored)}",
              file=sys.stderr)
        return 1
    if polish_failed:
        return 2
    return 0


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )

    try:
        return args.func(args)
    except (FileNotFoundError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
