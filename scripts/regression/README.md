# Regression panel

CI fakes every bioinformatics tool, so a change to the sequences PlasValidate delivers was
caught only by the 384-sample benchmark. This panel runs about 16 chosen samples through the
real pipeline and compares each one's delivered sequence (its sha256), verdict, length and QC
reasons with `golden.tsv`. Each sample in `panel.tsv` is there to catch something: clean passes,
the 7,221 bp design family, clones that differ from their designs, mixtures, second versions,
long homopolymers, hac reads and ELP repeat arrays.

    python scripts/regression/run_regression.py --out /tmp/pv_regression \
        --data <plasmid_2025.04 root> --elp <ELP folder of barcodeNN> [--threads 8]

- `--data` is the root of Oxford Nanopore's `plasmid_2025.04` dataset, laid out as for the
  benchmark (`<root>/basecalls/<sup or hac>/<flow cell>/barcodeNN/`); `--elp` is the held-out
  ELP set (NCBI PRJNA1372713) as a folder of `barcodeNN` folders. Neither is in the repository.
  Groups whose reads aren't given are skipped and listed; the `example` group (the bundled
  read set) always runs, and is what the scheduled CI job checks.
- It exits 0 when every sample matches, 1 with a `CHANGED` line per sample that differs, and 2
  when a run fails or nothing could run.
- The `m13_FBC24981` group runs `sup_FBC24981`'s reads again with `--primers m13_primers.tsv`
  (ONT's M13 pair) and is held to `sup_FBC24981`'s golden rows: finding the inserts must change
  no delivered sequence, verdict or reason. It has no rows of its own and `--record` skips it.
- Golden values are kept per Medaka backend (`cpu` or `gpu`), which can differ by a base.
  `--cpu` hides the GPU.

## When to run it

- Before tagging a release, on the lab workstation.
- Before a redeploy: `scripts/redeploy.sh` runs it when `PLASVALIDATE_REGRESSION_DATA` (and
  optionally `PLASVALIDATE_REGRESSION_ELP`) name the data, and stops on a change.

## Updating golden.tsv

`--record` writes this run's results into `golden.tsv` instead of comparing. Record only in a
commit that says why the delivered sequences or verdicts changed, so every change to what
PlasValidate delivers is a deliberate, explained one.
