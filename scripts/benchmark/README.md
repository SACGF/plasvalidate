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
        [--preset default] [--preset fast] [--preset thorough_legacy] [--preset fast_legacy] \
        [--assembler NAME] [--fallback-assembler NAME] [--workers 12] [--threads 1] \
        [--flye-max-gb 16] [--keep-intermediates] [--dry-run] [-- extra auto flags]

By default it runs all four flow cells of `sup` reads with the `default` preset. For each
flow cell and preset it runs

    python -m validation_engine -p 12 auto <root>/basecalls/sup/<flow cell> -o <run> \
        --threads 1 --no-progress --flye-max-gb 16

with the engine's defaults for `default`. `fast` adds `--preset fast`, the engine's Fast
preset (1.3.1): fewer reads behind the consensus and the read checks, three
subsamples first, pLannotate's fast mode, and no minority-clone test or second-plasmid assembly.
`thorough_legacy` adds `--min-coverage-frac 0.8`, the default as published up to 1.0, and
`fast_legacy` adds `--subsamples 3 --max-subsamples 3 --min-coverage-frac 0.8`, the old fast
setting. The two floors (24x now, 48x before) give identical results at full depth; below 48x
of plasmid-length reads only the default assembles, and QC FAILs those samples on depth. It
then compares the run with EPI2ME (`python -m validation_engine benchmark`) and scores both
against the designs.

The published runtimes are wall-clock for `-p 12 --threads 1` (12 CPU threads) on one
16-thread (8-core) workstation with nothing else running. Medaka polished on the workstation's
GPU (one run also without it, `CUDA_VISIBLE_DEVICES=`). From 1.3.4 they are taken with
`--annotate-cache-root DIR`, which gives every flow cell its own empty annotation cache, so
every sample is annotated afresh (with one cache for the run, the three later flow cells
reused the first's annotations), and `--reports 12`, which builds the portal's per-sample
deliverables and HTML reports after each flow cell (`report_phase.py`) and counts them in its
wall time, as EPI2ME's run includes its report. The engine's defaults are used for everything
else, and `--assembler` records which primary assembler a set of numbers came from. Read
copies and Medaka's alignment files are deleted after scoring (about 0.5 GB per flow cell
remains); `--keep-intermediates` keeps them. `--dry-run` prints the commands instead.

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
published comparison is on all 384 samples. Barcodes 02 and 19 count as non-matches on all four
flow cells: their reads and published designs differ at one base, so no tool matches them.
An IUPAC code in a design (N, R, Y ...) matches any base it stands for, as it does when a
clone is checked against a user's design; none of the `plasmid_2025.04` designs holds one, so
this changes no benchmark number.

To score an existing run on its own:

    python scripts/benchmark/score_design.py <run dir> <root>/analysis/outputs/outputs/sup/<flow cell> \
        <root>/analysis/inputs/sample_sheet.csv <root>/analysis/inputs/references/full_reference

Both scripts use the `validation_engine` in this checkout, not whatever else is installed.
`run_benchmark.py` runs the engine from the repo root, whatever folder it is started in
(`python -m` reads the working folder's code first), writes the engine folder and commit it
loaded at the top of `run.log` ("+changes" when files differ from the commit), and stops if
that engine isn't this checkout's.

## Inserts against EPI2ME's

`compare_epi2me_inserts.py` checks `--primers` against EPI2ME's own `<alias>.insert.fasta`:
(a) the primer search run on EPI2ME's final sequences, so only the extraction differs, and
(b) the inserts of a finished PlasValidate run, with each one that differs compared with the
insert reference, which says whose assembly is off.

    python scripts/benchmark/compare_epi2me_inserts.py --data <root> --pv-run <run dir> \
        --primers <root>/analysis/inputs/m13_primers.tsv [--flow-cell FBC24981] [--out table.tsv]

## Low depth

The depth tiers behind "below 60x every sample FAILs" are remade from the full reads, the same
way every time, by `thin_reads.py`: each read's place in the draw is the first 8 bytes of
`sha256("<seed>:<flow cell>:<barcode>:<read id>")`, reads up to 4x the barcode's size count
towards the depth in that order, and every read up to the cut-off is kept, in file order. The
tiers nest, and don't depend on `-j` or on how the reads are split into files. Default seed
20261104. The tiers made before 1.3.1 (random reads, uncapped, seed lost) stay the archived
record; they are not remade bit for bit.

    python scripts/benchmark/thin_reads.py --data $DATA --out $T --tiers 100,60,50,40,30,24,15 -j 8
    python scripts/benchmark/thin_reads.py --data $DATA --out $T --check     # rebuild and compare
    python scripts/benchmark/run_benchmark.py --data $DATA --out $R/full/nodesign
    for x in 100 60 50 40 30 24 15; do
      python scripts/benchmark/run_benchmark.py --data $T/x$x --out $R/x$x/nodesign
      python scripts/benchmark/run_benchmark.py --data $T/x$x --out $R/x$x/design \
          -- --references $T/designs_by_barcode
    done

The designs are named by barcode (`designs_by_barcode/<barcode>.fasta`), not matched with
`--reference-match closest`: the near-identical designs of one family would let a wrong
sequence match a sibling. No sample sheet is given, so sizes come from the reads, as in the
archived tiers.

`score_tiers.py` scores the runs: per tier, arm and flow cell, the exact sequences (of 384,
and of 376), the wrong ones by verdict, and the check that caught each (reference, second
plasmid, second version or most reads disagree, mixed or minority clone, homopolymer,
structural, size or assembly, depth only). `--rule` predicts the verdicts offline under a
proposed LOW DEPTH rule: `R0` turns any FAIL whose only reasons are about depth into a WARN;
`R1` does so only when the supplied design matches exactly, on the default floor, and from
`--min-frac` of the floor up.

**The split and the gate, fixed before the test flow cells are scored.** Tune on FBC24981 and
FBC27737, test on FBC27807 and FBC27848:

    python scripts/benchmark/score_tiers.py --runs $R --data $DATA \
        --split tune=FBC24981,FBC27737 test=FBC27807,FBC27848 --sets tune \
        --rule R1 --tune 0.25,0.4,0.5,0.67
    python scripts/benchmark/score_tiers.py --runs $R --data $DATA \
        --split tune=FBC24981,FBC27737 test=FBC27807,FBC27848 --rule R1 --min-frac <chosen>

1. **Tune** on the tuning flow cells only: of the fractions 0.25, 0.4, 0.5 and 0.67 of the floor
   (15, 24, 30 and 40x), take the one that recovers the most exact sub-60x samples with no wrong
   sequence turned amber and no sample whose full-depth verdict is a FAIL turned amber; on a
   tie, the larger fraction.
2. **Test** once, on the test flow cells. The rule passes only if, at every tier: no wrong
   sequence turns amber, no full-depth FAIL turns amber, the four sequences of 1.2.0 that were
   one base off (FBC27737 barcode90, FBC27848 barcode22, FBC24981 barcode51) are not turned
   amber in either arm, and at least half of the exact sub-60x FAILs are recovered. The
   rule-of-three bound (3/n of the wrong sequences scored) goes with the result. All four
   flow cells hold the same 96 clones, so the result is also given for the designs whose md5
   is odd, inside the test flow cells.

A rule that passes still needs the director's approval before it goes into `qc.py`.
