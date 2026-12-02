# Running your own copy

Most people should just use [plasvalidate.com](https://plasvalidate.com). If you want your
own copy, it needs Linux or WSL, because `mappy` (minimap2's Python binding) does not build
on Windows Python.

## Install

```bash
mamba env create -f environment.yml     # or: conda env create -f environment.yml
conda activate plasvalidate
pip install -e ".[web]"
plannotate setupdb                      # download pLannotate's databases (once)

plasvalidate initdb                     # create the database
plasvalidate createuser --email you@lab.org --superuser    # prompts for the password
plasvalidate serve                      # web tier plus pipeline workers
```

That serves the portal on `http://127.0.0.1:8000` (`--host` and `--port` change it). Sign in
with the account you just created, then choose **+ New run → Generate example run** to try
the whole workflow on bundled Oxford Nanopore data without uploading anything.

`environment.lock.yml` pins the exact tool versions behind the published numbers; use it
instead of `environment.yml` to reproduce them. `pip install -e .` without `[web]` installs
the pipeline alone, for the command line.

Without a conda environment, [container.md](container.md) builds a container image with the
tools and pLannotate's databases, and has a Bioconda recipe.

## Redis

Redis is required for the job queue. `plasvalidate serve` starts a private one if none is
running, but that keeps nothing across a restart. For anything beyond a trial run, install a
system Redis (`apt install redis-server`) and point `REDIS_URL` at it. For a public server
(NGINX in front, systemd, HTTPS, the settings that matter), see [deploy.md](deploy.md).

## Storage and retention

Raw reads are kept after a run finishes, so a sample can be requeued without re-uploading:
7 days with an account, 24 hours for a no-login run. Results are kept for 30 days with an
account and 7 days without one. A per-run upload cap and a per-user quota apply, and uploads
pause when the server runs low on disk. All of these are set by environment variables; see
[Configuration](configuration.md).

## Command line

The portal is the main way in, but the pipeline also runs on its own, for headless or
scripted runs. Two console scripts are installed:

| Command | Purpose | Subcommands |
|---|---|---|
| `plasvalidate` | the web portal | `serve`, `plan`, `worker`, `dev`, `initdb`, `createuser`, `delete-user`, `usage`, `unblock-login`, `drain`, `resume`, `uploads` |
| `validation-engine` | the pipeline | `auto`, `run-barcode`, `qc`, `export`, `validate`, `benchmark`, plus each stage on its own |

`python -m plasvalidate` and `python -m validation_engine` do the same. Pipeline-wide flags
(`-p` for the number of barcodes run at once, `-v` for more logging) belong to the top-level
command and must come **before** the subcommand:

```bash
validation-engine -p 6 auto <fastq_pass folder> -o <output folder>
validation-engine auto plasvalidate/example_data/fastq_pass -o example_out   # the bundled example
```

The input is a run's `fastq_pass` folder (or the MinKNOW run folder above it), with one
sub-folder per barcode of plain or gzipped FASTQ. BAM (`bam_pass`, or Dorado's default
output) is read through `samtools fastq`, keeping the read tags that name the basecaller model.
A BAM aligned to a reference is read through its primary and unmapped records (secondary and
supplementary records are left out, reverse-strand reads turned back), and refused when any
primary record is hard-clipped, since those reads have lost bases. Its reads come in coordinate
order, which the subsample draw and Medaka's depth sample follow, so a borderline clone can come
out a base different from the same reads as FASTQ; the verdicts are expected to match. One
aligned with only the mapped reads kept lacks the host reads, so the non-plasmid shares fall.
`--sample-sheet` takes an EPI2ME-style CSV
(`barcode,alias,approx_size`) to name the samples and give expected sizes; without one, each
size is predicted from the reads. Its `type` column (EPI2ME's) marks a blank well:
`negative_control` or `no_template_control`. A blank is not assembled; its reads of 1 kb or more
are matched against the run's plasmids at the end, and it FAILs when one of them makes up at least
25 of its reads and 5% of a typical sample's plasmid-length reads (the `control` column of
`qc_summary.tsv` says what was found). `--references` takes a design FASTA, or a folder of
`<barcode>.fasta` files, to compare each plasmid with its design (GenBank designs need the
`genbank` extra: `pip install -e ".[genbank]"`). With several designs, each barcode takes the
one named after it or its alias; `--reference-match closest` takes the one its plasmid differs
from least instead, so a set of designs (4 plasmids for 48 clones, a parent and its mutants)
needs no naming, and the run says which design each barcode was checked against. When a
barcode's alias names another design than the closest (a clone called `pA-3` closest to pB),
its Validation is NO MATCH, "named for pA, but closest to pB" (with `--references` too). A sample sheet's `reference` column, as
the portal reads it, names the design each barcode is checked against (or `none` for no check), and
the run writes `reference_summary.tsv`, one row per barcode (its `validation` column; the old
`reference_check` PASS/WARN/FAIL column is kept for 1.3.5 and deprecated). `validation-engine validate --run OUT
--barcode BC` then writes that barcode's validation report (`BC.validation.html`, what each
difference does, against the runner-up design too) and `BC.differences.csv`, against the design
the run used, or `--references SET` (the closest; `--reference NAME` for one). It prints a short
report: the sample's QC verdict and each QC step with why, then its Validation against the design
(MATCH, DIFFERS, PARTIAL, NO MATCH or NOT COMPARED) with the identity, how much of the design and
of the plasmid each covers, the lengths, and each difference with the share of reads carrying it,
possible read errors and unresolved run lengths marked. An export with
differences adds `<alias>.consequences.tsv`: each difference's codon, amino acid and HGVS.
`--insert-reference NAME` checks the design NAME as an insert, a region of the plasmid (unless it is within
5% of the plasmid's own length, when it is the whole design). `-s` resumes a run at a
stage, reusing the stages before it. `run-barcode` runs one barcode into a flat folder.

An EPI2ME sample sheet's `full_reference` and `insert_reference` columns (1.3.1) name a design
file for that row's barcode. A path is looked up as written, then beside the sheet (a relative
one also in the current folder), then as the longest trailing part of it that exists beside the
sheet: EPI2ME's own sheets hold paths inside its container, so
`/wf-clone-validation/references/full_reference/sample_01.full_reference.fasta` is found as
`references/full_reference/sample_01.full_reference.fasta` beside the sheet. A path that can't be
found is an error before the run starts, naming every one; `--ignore-sheet-references` runs
without the sheet's designs, as before 1.3.1. Per barcode, the most specific wins:

| Sheet row | Checked against |
|---|---|
| `reference` is `none`, `no` or `-`, and a path is set | an error before the run (a contradiction) |
| `reference` is `none`, no path | no check |
| `full_reference` set | that file, in place of `--references`. A `reference` cell names a record in it; a file of several records is matched to the closest |
| `insert_reference` only | that file, its records checked as inserts |
| both | `full_reference`, with a warning that `insert_reference` is not checked (one design per sample) |
| neither | `--references` and the `reference` cell |

With `--references` too, the run says which barcodes take their sheet's design instead.

The sheet's `host_reference` column (1.3.2) names a host genome for that row's barcode, found
the same way: its reads are filtered against that genome, and `--host-reference` is the genome
for every barcode whose row names none (the run says which barcodes take their sheet's). A path
that can't be found stops the run before it starts, and `--ignore-sheet-references` leaves the
column out too. The portal doesn't read it. The `cut_site` column (1.3.4) gives the site that
row's sample was cut at, an enzyme's name or 5 to 30 bases: its linearisation is measured there
(information only; see [Pipeline settings](pipeline-settings.md#linearisation)), winning over
`--cut-site`. A cell that is neither stops the run before it starts. The `regions_bedfile`
column is not read, and the run says so when it is filled.

Every pipeline setting and its flag is in [Pipeline settings](pipeline-settings.md);
`validation-engine auto --help` gives the same with each flag's default.

### Outputs

An `auto` run writes, in its output folder:

| Path | What it holds |
|---|---|
| `qc_summary.tsv` | one row per barcode: the verdict, its reasons, the length, circularity, depth and read make-up |
| `barcodes/<barcode>/` | each barcode's own stage folders (`01_concat` to `16_second`), `provenance.json` (versions of PlasValidate and its tools) and `_timings.json` |
| `03_trim/` to `16_second/` | each stage's summary table for all barcodes, and the final files: the sequence in `10_reorient/<barcode>.fasta` (`10b_polish/` with `--repolish`), the annotation in `11_annotate/<barcode>_pLann.gbk` and its map in `_pLann.html`; with `--references`, the design each barcode was checked against in `10a_reference/<barcode>.reference.fasta` (every candidate's score in `.match.json`) and each difference from it in `12_variants/<barcode>.differences.tsv` |
| `run_crosscheck.tsv`, `run_same_plasmid.tsv`, `run_second_plasmid.tsv` | the run-level matches between samples (MIX and SAME, and the delivered plasmid each assembled second plasmid matches; see [How it works](architecture.md)) |

`auto` exits with a non-zero status when any barcode failed to run; that barcode's folder
holds `_error.json` with the step and the error, and QC FAILs it with that reason.

To collect the deliverables under each sample's name, and to build a sample's HTML report
(the same report the portal shows):

```bash
validation-engine export --run <output folder> --sample-sheet <sheet.csv>
python -m plasvalidate.report.generate_report --run <output folder> --barcode barcode01 -o barcode01.html
```

`export` writes `<alias>.final.fasta`, `<alias>.annotations.gbk`, `<alias>.annotations.csv`
and `<alias>.plasmid_map.html` to `<output folder>/export/`, with `<alias>.final.fastq` (the same
bases with their read-support quality, from PlasValidate's own pileup: see
[architecture](architecture.md); not Medaka's quality), `<alias>.dotplot.svg` (the report's
dot plot of the sequence against itself, for a report or a lab notebook; from 1.3.2) and
`<alias>.provenance.json` (what produced it: versions and settings), and with `--references` the design
each sample was checked against (`<alias>.design.fasta`) and each difference from it
(`<alias>.differences.tsv`). Each row of that table gives a primer pair either side of the
difference (`forward_primer`, `reverse_primer`, 5' to 3', their Tm and `product_bp`) and in
`digest` the enzymes whose site the difference makes or breaks, with both versions' fragments;
`primers` says the pair in words, or why there is none.

## Offline and on-site

A site with no network needs, copied from an install that has one:

- Medaka's models: `validation-engine models fetch --set default` where there is a network
  (the 14 models a run can need, about 28 MB, into Medaka's `data/` folder), then on the
  offline machine `validation-engine models fetch --from <that data folder>`, which copies
  them and checks each opens. `--set all` takes every consensus model Medaka knows, and
  `--model NAME` adds one. `validation-engine models check` lists them as installed or
  missing.
- pLannotate's `data/` folder, with the sha256 of its database archive to check the copy.

Then run with `--offline` (or `PLASVALIDATE_OFFLINE=1`): before anything is made, the run
reads the first reads of each barcode and stops when a model they need isn't installed,
naming it and the barcodes that need it. Without it, Medaka downloads a missing model the first
time it is needed, and that download has no timeout, so behind a firewall that drops packets a
run can wait for a long time. Every plasmid map carries its plotting library inside it, so
opening one contacts no other site.

## A small machine

On a machine with 4 cores and 8 GB of memory, memory sets the limit, not cores. Each barcode
the pipeline runs at once needs about 2.3 GB at its peak (Medaka with its model loaded, and Flye
on the harder plasmids), and the system wants about 2 GB besides, so on 8 GB run two or three
barcodes at a time, not one per core:

```bash
validation-engine -p 2 auto -i fastq_pass -o results     # -p 3 if your measurement shows 3 fit
```

`-p` counts barcodes run at once, and each runs its tools on one thread unless a configuration
says otherwise. Keep scratch on disk rather than in `/dev/shm` when memory is short. The portal
works this out itself: `plasvalidate plan` prints how `serve` would split the machine (on 4
cores and 8 GB: 1 web worker and 2 pipeline workers) and why. [deploy.md](deploy.md#a-smaller-machine)
has the service settings for 4 cores and 8 GB, and how to measure a machine.

A run takes longer on fewer cores, but its results don't change: the same reads give the same
sequences and verdicts whatever `-p` is.

## Tests

The tests are plain `unittest`. Run them from the repository root, so every portal module
goes through its own throwaway test database:

```bash
python scripts/run_tests.py                        # both suites in parallel, 16 processes
python scripts/run_tests.py -j 4 tests             # one suite, 4 processes
python scripts/run_tests.py -k crosscheck          # only modules whose name contains this
python -m unittest discover -s tests               # the engine suite, one module at a time
python -m unittest discover -s tests_web -t .      # the portal suite (needs the web extra)
```

The engine suite needs no bioinformatics tools or network. `git config core.hooksPath
.githooks` turns on a pre-commit hook that runs the tests before each commit.
