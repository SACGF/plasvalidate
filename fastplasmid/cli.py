"""Command-line interface for fastplasmid.

Usage::

    python -m fastplasmid [-p N] concat -i <fastq_pass> -o <outdir>
    python -m fastplasmid [-p N] stats  -i <concat_dir> -o <outdir>
    python -m fastplasmid [-p N] auto   <run_dir>       -o <outdir>

``-p/--processes`` is a pipeline-wide option and precedes the subcommand.
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from . import __version__
from .progress import BarcodeProgress
from .steps import concat as concat_step
from .steps import stats as stats_step


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="fastplasmid",
        description="Pure-Python ONT plasmid validation pipeline.",
    )
    parser.add_argument("--version", action="version", version=f"fastplasmid {__version__}")
    parser.add_argument("-v", "--verbose", action="store_true", help="show info-level logs")
    # Pipeline-wide option, placed before the subcommand:
    #   python -m fastplasmid -p 6 concat -i ... -o ...
    parser.add_argument(
        "-p", "--processes", type=int, default=1, metavar="N",
        help="number of barcodes to process in parallel (default: 1)",
    )

    # -- shared option groups ---------------------------------------------
    prog_opt = argparse.ArgumentParser(add_help=False)
    prog_opt.add_argument(
        "--no-progress", action="store_true",
        help="disable inline per-barcode progress output",
    )

    comp_opt = argparse.ArgumentParser(add_help=False)
    comp_opt.add_argument(
        "--uncompressed", action="store_true",
        help="write plain .fastq instead of .fastq.gz",
    )

    filt_opt = argparse.ArgumentParser(add_help=False)
    filt_opt.add_argument(
        "--min-length", type=int, default=0, metavar="BP",
        help="drop reads shorter than this (default: 0 = off)",
    )
    filt_opt.add_argument(
        "--max-length", type=int, default=0, metavar="BP",
        help="drop reads longer than this (default: 0 = off)",
    )
    filt_opt.add_argument(
        "--min-quality", type=float, default=9.0, metavar="Q",
        help="drop reads with mean quality below this (default: 9)",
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

    # --- Step 1.2: stats + filter ----------------------------------------
    stats = subparsers.add_parser(
        "stats", parents=[prog_opt, comp_opt, filt_opt],
        help="Step 1.2: per-read stats + length/quality filtering",
        description="Compute per-read length/quality and filter reads per barcode.",
    )
    stats.add_argument(
        "-i", "--input", required=True, type=Path,
        help="directory of per-barcode FASTQ files (concat output)",
    )
    stats.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for filtered FASTQ + stats.tsv",
    )
    stats.set_defaults(func=cmd_stats)

    # --- auto: whole pipeline --------------------------------------------
    auto = subparsers.add_parser(
        "auto", parents=[prog_opt, comp_opt, filt_opt],
        help="run the whole pipeline on a run folder",
        description="Run all steps end-to-end: concat -> stats/filter -> ...",
    )
    auto.add_argument(
        "run", type=Path,
        help="MinKNOW run folder (or a fastq_pass directory)",
    )
    auto.add_argument(
        "-o", "--output", required=True, type=Path,
        help="output directory for the run",
    )
    auto.add_argument(
        "--include-unclassified", action="store_true",
        help="also process the 'unclassified' barcode",
    )
    auto.set_defaults(func=cmd_auto)

    return parser


# --------------------------------------------------------------------------
# Command handlers
# --------------------------------------------------------------------------

def cmd_concat(args: argparse.Namespace) -> int:
    progress = None if args.no_progress else BarcodeProgress()
    results = concat_step.run(
        args.input, args.output,
        processes=args.processes,
        include_unclassified=args.include_unclassified,
        compress=not args.uncompressed,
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


def cmd_stats(args: argparse.Namespace) -> int:
    progress = None if args.no_progress else BarcodeProgress(
        verb_ing="Filtering", verb_ed="Filtered"
    )
    results = stats_step.run(
        args.input, args.output,
        processes=args.processes,
        min_length=args.min_length,
        max_length=args.max_length,
        min_quality=args.min_quality,
        compress=not args.uncompressed,
        progress=progress,
    )
    _print_stats_summary(results, args.output)
    return 0


def cmd_auto(args: argparse.Namespace) -> int:
    out = args.output
    concat_out = out / "01_concat"
    filtered_out = out / "02_filtered"
    compress = not args.uncompressed

    print("== Step 1: concatenate ==")
    prog1 = None if args.no_progress else BarcodeProgress()
    concat_step.run(
        args.run, concat_out,
        processes=args.processes,
        include_unclassified=args.include_unclassified,
        compress=compress,
        progress=prog1,
    )

    print("\n== Step 1.2: stats + filter ==")
    prog2 = None if args.no_progress else BarcodeProgress(
        verb_ing="Filtering", verb_ed="Filtered"
    )
    results = stats_step.run(
        concat_out, filtered_out,
        processes=args.processes,
        min_length=args.min_length,
        max_length=args.max_length,
        min_quality=args.min_quality,
        compress=compress,
        progress=prog2,
    )
    _print_stats_summary(results, filtered_out)

    print(f"\nDone. Outputs in {out}/")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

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
