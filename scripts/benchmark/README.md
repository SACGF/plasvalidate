# Benchmark scripts

These produce the accuracy and runtime numbers quoted in the README,
[docs/accuracy.md](../../docs/accuracy.md) and the CHANGELOG. The paper's numbers, worked out
from these runs' outputs and checked against the manuscript, and the provenance manifest behind
them, are in [paper/](paper/README.md).

## Data

Oxford Nanopore's public `plasmid_2025.04` dataset: the same 96 clones on four flow cells
(FBC24981, FBC27737, FBC27807 and FBC27848), 384 samples, basecalled with the `sup` and `hac`
models, with EPI2ME `wf-clone-validation` outputs and the design sequence of every clone.
<https://epi2me.nanoporetech.com/plasmid_2025.04/>

The scripts expect the dataset's own layout under one root:

    <root>/basecalls/<sup or hac>/<flow cell>/barcodeNN/*.fastq[.gz]
    <root>/analysis/inputs/sample_sheet.csv
    <root>/analysis/inputs/references/full_reference/<alias>.full_reference.fasta
    <root>/analysis/outputs/outputs/<sup or hac>/<flow cell>/          (EPI2ME's outputs)

## Environment

Use `environment.lock.yml` (the exact toolchain the published numbers ran with), then
`pip install -e ".[web]"` from the repository root.

## Running it

    python scripts/benchmark/run_benchmark.py --data <root> --out <out dir> \
        [--basecalls sup|hac] [--flow-cell FBC24981 ...] \
        [--preset default] [--preset thorough_legacy] [--preset fast_legacy] \
        [--assembler NAME] [--fallback-assembler NAME] [--workers 12] [--threads 1] \
        [--flye-max-gb 16] [--keep-intermediates] [--dry-run] [-- extra auto flags]

By default it runs all four flow cells of `sup` reads with the `default` preset. For each
flow cell and preset it runs

    python -m validation_engine -p 12 auto <root>/basecalls/sup/<flow cell> -o <run> \
        --threads 1 --no-progress --flye-max-gb 16

with the engine's defaults for `default`, the one configuration PlasValidate ships.
`thorough_legacy` adds `--min-coverage-frac 0.8`, the default as published up to 1.0, and
`fast_legacy` adds `--subsamples 3 --max-subsamples 3 --min-coverage-frac 0.8`, the old fast
setting. The two floors (24x now, 48x before) give identical results at full depth; below 48x
of plasmid-length reads only the default assembles, and QC FAILs those samples on depth. It
then compares the run with EPI2ME (`python -m validation_engine benchmark`) and scores both
against the designs.

The published runtimes are wall-clock for `-p 12 --threads 1` (12 CPU threads) on one
16-thread (8-core) workstation with nothing else running. Medaka polished on the
workstation's GPU when it was free, and each sample's annotation came from the annotation
cache, filled by earlier runs of the same sequences (a fresh annotation adds about 6-9 s per
sample). The engine's defaults are used for everything else, and `--assembler` records which
primary assembler a set of numbers came from. Read copies and Medaka's alignment files are
deleted after scoring (about 0.5 GB per flow cell remains); `--keep-intermediates` keeps them.
`--dry-run` prints the commands instead.

Results go to `<out dir>`:

| File | What it holds |
|---|---|
| `out_<flow cell>_<preset>/` | the `auto` run |
| `log_<flow cell>_<preset>.log` | its full log |
| `benchmark_<flow cell>_<preset>.tsv` | PlasValidate against EPI2ME, per sample |
| `design_<flow cell>_<preset>.txt` | PlasValidate and EPI2ME against the design, per sample |
| `summary.tsv` | exact-to-the-design totals per preset |
| `run.log` | each step with its wall time and CPU time |

## Scoring

"Exact" means the assembly **is** the design sequence: same length, no substitutions, no
insertions or deletions, nothing missing or extra, compared circularly so the start position
and strand don't matter (`validation_engine.benchmark.exact_match`). EPI2ME's outputs are
scored the same way. The scripts score every sample with a design, 96 per flow cell. The
published comparison is on 376 samples: it leaves out barcodes 02 and 19 on all four flow
cells, whose reads and published designs differ at one base, so neither tool matches them.
An IUPAC code in a design (N, R, Y ...) matches any base it stands for, as it does when a
clone is checked against a user's design; none of the `plasmid_2025.04` designs holds one, so
this changes no benchmark number.

To score an existing run on its own:

    python scripts/benchmark/score_design.py <run dir> <root>/analysis/outputs/outputs/sup/<flow cell> \
        <root>/analysis/inputs/sample_sheet.csv <root>/analysis/inputs/references/full_reference

Both scripts use the `validation_engine` in this checkout, not whatever else is installed.

## Inserts against EPI2ME's

`compare_epi2me_inserts.py` checks `--primers` against EPI2ME's own `<alias>.insert.fasta`:
(a) the primer search run on EPI2ME's final sequences, so only the extraction differs, and
(b) the inserts of a finished PlasValidate run, with each one that differs compared with the
insert reference, which says whose assembly is off.

    python scripts/benchmark/compare_epi2me_inserts.py --data <root> --pv-run <run dir> \
        --primers <root>/analysis/inputs/m13_primers.tsv [--flow-cell FBC24981] [--out table.tsv]
