# Benchmark scripts

These produce the accuracy and runtime numbers quoted in the README and CHANGELOG.

## Data

The public ONT `plasmid_2025.04` dataset: 4 sup flow cells (FBC24981, FBC27737, FBC27807,
FBC27848) of 96 barcodes each, 384 clones, with EPI2ME `wf-clone-validation` outputs and the
design sequence of every clone. <https://epi2me.nanoporetech.com/plasmid_2025.04/>

The scripts expect the dataset's own layout under one root:

    <root>/basecalls/sup/<flow cell>/barcodeNN/*.fastq[.gz]
    <root>/analysis/inputs/sample_sheet.csv
    <root>/analysis/inputs/references/full_reference/<alias>.full_reference.fasta
    <root>/analysis/outputs/outputs/sup/<flow cell>/          (EPI2ME's outputs)

## Environment

Use `environment.lock.yml` (the exact toolchain the published numbers ran with), then
`pip install -e ".[web]"` from the repo root.

## Running it

    python scripts/benchmark/run_benchmark.py --data <root> --out <out dir> \
        [--assembler flye|miniasm|canu] [--preset fast] [--preset thorough] \
        [--preset thorough_legacy] [--preset fast_legacy]

For each flow cell and preset it runs

    python -m validation_engine -p 12 auto <root>/basecalls/sup/<flow cell> -o <run> \
        --threads 1 --no-progress --flye-max-gb 16

with the engine's defaults for `fast` and `thorough_legacy` (the settings published as
thorough up to 1.0), `--min-coverage-frac 0.4` added for `thorough`, and `--subsamples 3
--max-subsamples 3` added for `fast_legacy` (the old fast). `thorough` also assembles barcodes
with 24x to 48x of plasmid-length reads, which `fast` declines as too few; QC still holds
every consensus to the 60x target, so those samples FAIL on depth. It then compares the run
with EPI2ME (`python -m validation_engine benchmark`) and scores both against the designs.
`-p 12 --threads 1` was used on a 16-thread (8-core) machine with nothing else running; the
runtimes quoted are wall-clock for that setup. The engine's defaults are used for everything
else, and `--assembler` records which primary assembler a set of numbers came from. Read
copies and Medaka's alignment files are deleted after scoring (about 0.5 GB per flow cell
remains); `--keep-intermediates` keeps them. `--dry-run` prints the commands instead.

Results go to `<out dir>`: `design_<flow cell>_<preset>.txt` (per sample), `summary.tsv`
(totals per preset) and `run.log` (each step with its wall time).

## Scoring

"Correct" means the assembly **is** the design sequence: same length, no substitutions, no
insertions or deletions, nothing missing or extra, judged circularly so the start position
and strand don't matter (`validation_engine.benchmark.exact_match`). EPI2ME's outputs are
scored the same way. A clone whose physical sequence differs from its published design counts
against both tools.

To score an existing run on its own:

    python scripts/benchmark/score_design.py <run dir> <root>/analysis/outputs/outputs/sup/<flow cell> \
        <root>/analysis/inputs/sample_sheet.csv <root>/analysis/inputs/references/full_reference

Both scripts use the `validation_engine` in this checkout, not whatever else is installed.
