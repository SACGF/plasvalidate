# Reproducing the paper's benchmark numbers

This folder works out the benchmark numbers in the Results of the PlasValidate paper from the
files the benchmark runs left behind, checks each one against the documents that quote it, and
records what went in and what came out (issue #17). Nothing is typed in by hand: every count is
scored again from the tools' final FASTA files with the published rule, and every time is read
from the run's own logs and timing files.

| File | What it holds |
|---|---|
| `paper_numbers.py` | works the numbers out; `--check` compares them with `expected.tsv` |
| `expected.tsv` | each number as the manuscript (v5, 28 Oct 2026) or the benchmark notes quote it |
| `provenance.py` | builds and verifies the provenance manifest |
| `provenance/manifest.json` | the dataset, the commits, tool versions and command lines |
| `provenance/files.tsv` | size and sha256 of 10,771 files: the 776 read files, the sample sheet and designs, every output a number comes from, and the three tables below |
| `tables/numbers.tsv` | the 261 numbers worked out, each with its exact value, what it is and which run it comes from |
| `tables/check.txt` | each quoted number beside the worked-out one |
| `tables/per_sample.tsv` | every scored sample of every run: length, a digest of the sequence, exact or not, verdict |
| `.zenodo.json` | the Zenodo record's metadata, held until the journal approves (see Zenodo below) |

## What it reads

The data is Oxford Nanopore's public `plasmid_2025.04` dataset, laid out as for the benchmark
(see [../README.md](../README.md)): the reads, `analysis/inputs/sample_sheet.csv`, the designs in
`analysis/inputs/references/full_reference/`, and EPI2ME's published outputs in
`analysis/outputs/outputs/<sup or hac>/<flow cell>/`.

The runs are given as named folders ("roots"). Each PlasValidate run inside them is a
`run_benchmark.py` output folder (`out_<flow cell>_default/` and the logs beside it).

| Root | What it holds | Engine |
|---|---|---|
| `ms` | the manuscript benchmark of 26 Sep to 15 Oct 2026: `cold_r1` to `cold_r3` (three timed sup runs, each from an empty annotation cache, 12 workers) and their `.console.log` files; `queue.log` and `queue_14oct.log`; `epi2me/published/<flow cell>/` (EPI2ME v1.8.4 rerun in Oxford Nanopore's published configuration: Canu, each clone's size, M13 primers, 12 CPUs) and `epi2me/default_flye/<flow cell>/` (three flow cells); `autocycler/` (Autocycler 0.6.3); `plascat/` and `plascat_u051/` (the PlasCAT pipeline on Unicycler 0.4.8 and 0.5.1); the console logs of the 79cec33 runs | PlasValidate 1.0.2, commit e2b233d (the tree of tag v1.0.2) |
| `final2` | the release-engine runs of 2 to 3 Oct 2026: `sup_r1` to `sup_r3`, `hac`, `sup_sizes`, `hac_sizes`, `tier_x100`, `tier_x50`, `tier_x30`, `p12_4threads`, `queue.log` | PlasValidate 1.0.0, commit 995edd2 (bf85aba in the public history) |
| `rel` | the release-candidate runs: `sup_flye_first` and `sup_default_r4` | 12fe868 |
| `epi2me_p12` | EPI2ME's run on the ELP plasmid p12 on 4 CPUs (`out/`, `done_first_run.txt`, `done.txt`) | |
| `elp_designs` | `p12.fasta`, p12's design (BioProject PRJNA1372713) | |

`provenance/manifest.json` gives the command line behind each run. On the lab workstation `ms`
is kept as it is, and `final2` and `rel` are in the benchmark archive, to be unpacked first.

## Running it

Use the `plasvalidate` environment (`environment.lock.yml`), which has mappy, from the
repository root:

    python scripts/benchmark/paper/paper_numbers.py --data <plasmid_2025.04 root> \
        --root ms=<dir> --root final2=<dir> --root rel=<dir> \
        --root epi2me_p12=<dir> --root elp_designs=<dir> \
        --out /tmp/paper_numbers --check scripts/benchmark/paper/expected.tsv

It takes about 20 seconds. It scores with the `validation_engine` in this checkout, so it also
shows that today's scorer still gives the published counts. A section whose root isn't given is
skipped and says so. It exits 1 when a quoted number differs from the files, which it does
today: the six differences are listed below.

The parts of the paper and where each number comes from:

- **Exact matches** per tool and flow cell, on the 376 scored samples (barcodes 02 and 19 left
  out): PlasValidate from `ms/cold_r1`, EPI2ME rerun, EPI2ME's published outputs, EPI2ME default
  Flye, Autocycler and both PlasCAT runs. PlasCAT's rule also needs Unicycler to call the contig
  circular, as its own scorer did.
- **Sign tests**: per clone, the flow cells on which each tool matched, and a two-sided exact
  binomial test over the clones where the counts differ.
- **hac**, **sizes given**, **Table 2**, the flagged samples, the hold-out, the **low-depth
  runs**, the stage table and the per-sample times: the release engine (`final2`), as in the
  manuscript.
- **Wall time and CPU-hours**: PlasValidate's three cold runs from `queue_14oct.log` and their
  console logs (CPU time of the engine's processes; GPU time is not counted); EPI2ME's wall from
  `queue.log` and CPU from its Nextflow trace (real time times %CPU); Autocycler from each
  sample's `/usr/bin/time -v` report, the flow cell's wall being the two-at-a-time order replayed
  with the times of the nine samples rerun under the stall rules (the same replay with the first
  times gives the measured walls to within 1 s); PlasCAT's wall from `queue_14oct.log` and CPU
  from its `summary.tsv`.
- **Determinism**: the delivered sequences compared byte for byte across the three timed runs,
  and across the four flow cells.
- **p12**: PlasValidate (`final2/p12_4threads`), EPI2ME, Autocycler and PlasCAT.

## What it found (4 Nov 2026)

Of 193 quoted numbers, 175 match the files, 6 differ and 12 cannot be worked out from the files
that were kept. `tables/check.txt` has the full list.

Every headline number matches: PlasValidate 372 of 376 (98.9%) against 348 (92.6%) for the EPI2ME
rerun, 24 more samples from 10 clones, P = 0.002; EPI2ME's published outputs 345; Autocycler 348,
P = 0.002; PlasCAT 224 (59.6%) on Unicycler 0.5.1 and none on 0.4.8; hac 353 (93.9%) against 332
(88.3%), 27 and 6, 16 clones against 4, P = 0.012; Table 2; 34 of 372 exact sup samples flagged
(16 for a mixture or minority variant, 18 for a homopolymer), 53 of 353 on hac; the mixtures and
read make-up; 21.6 min and 3.6 CPU-hours against 5.6 h and 16.7 for EPI2ME (15.5 and 4.6 times),
Autocycler 16.3 h and 64.1, PlasCAT 2.7 h and 12.7; byte-identical sequences over the three timed
runs (384 of 384) and across flow cells (96 of 96 sup, 85 of 96 hac); sizes given byte-identical;
Flye first 371, the one change (FBC27737 barcode17) a FAIL; low depth 369, 365 and 361 with no
differing sample passing; the hold-out 193 of 200; p12 exact in 93 min, EPI2ME 8.1 h and 21,954 bp
(302 bp short), and no assembly from Autocycler or PlasCAT.

The six that differ come from five causes. Each is left in `expected.tsv` as quoted:

1. EPI2ME's wall time in `MANUSCRIPT_NUMBERS.md` (bench_ms): "84+83+83+83 min = 5.5 h". The four
   runs took 5,058, 4,983, 4,988 and 5,020 s. FBC27848's 5,020 s is 83.7 min, which the note cut
   down to 83 rather than rounding to 84, and the total, 20,049 s, is 5.57 h, so 5.6 h, as the
   manuscript and `RESULTS_TABLE_14oct.md` give it. This is two lines in `check.txt`.
2. EPI2ME's CPU-hours for FBC27737 in `RESULTS_TABLE_14oct.md`: 4.2. Its trace gives 4.146, so
   4.1. The total, 16.7, is right.
3. EPI2ME's default Flye run on FBC27807 in `MANUSCRIPT_NUMBERS.md`: 112 min. It took 6,765 s,
   112.75 min, so 113 rounded; the note cut it down.
4. The manuscript says barcode 11's second plasmid matched barcode 21 in 32 to 33% of its
   plasmid-length reads. On FBC27848 the run cross-check measured 31.497% (the report shows
   31.5%), so the range is 31 to 33%.
5. The manuscript says EPI2ME's p12 sequence was 302 bp shorter than the design "with 20 further
   differences". The published comparison finds the 302 missing bases as one 284 bp deletion and
   8 small deletions of 18 bp in all, plus 4 substitutions: 12 differences besides the 284 bp
   deletion, and the small deletions are part of the 302 bp. No count of 20 comes out of it, and
   where the 20 came from is not on file.

The 12 that cannot be worked out:

- EPI2ME's default Flye configuration on all four flow cells, 292 (77.7%): FBC24981's run of 24 Sep
  (68 of 96) was deleted with its folder. The three flow cells kept give 74, 78 and 72, as quoted.
- From the 79cec33 runs, whose outputs were not kept: the hac per-sample comparison with EPI2ME
  (322, 21 and 10), the hac run polished with the bacterial model only (339), and the low-depth
  verdicts (12 WARN and 4 FAIL at 100x; 20 and 22 FAIL at 50x and 30x). Their totals do match
  their logs (hac 343, low depth 368, 364 and 362). The manuscript uses the release engine's runs
  for these instead (353; 369, 365 and 361), and those reproduce.
- The hac polishing rule on the two halves of the designs (+6/−0 of 180, +3/−0 of 204): this
  needs the runs polished with one model only, which are not among these roots.
- The limits of detection (Table 3, 4,410 runs): their scorer is
  `scripts/benchmark/lod/score_lod.py`, which reproduces the table cell for cell from the
  runs archived beside it (`lod/archive/995edd2.jsonl.gz`, checked against
  `lod/expected_995edd2.tsv`; see `scripts/benchmark/lod/README.md`), not this script.
- The ELP plasmids (5 of 8, Supplementary Table S2): their scorer is kept with those runs
  and is not in the repository yet.

Not checked at all: the Autocycler stall-stop counts in `RESULTS_TABLE_14oct.md` (they are in
its `watchdog.log`), and the Medaka CPU and GPU spot check in the Methods.

Not on file, so not in the manifest either: EPI2ME's 12-CPU Nextflow configuration
(`local12.config`, deleted; its use is recorded in the driver scripts), the script that thinned
the reads for the low-depth runs, and the 79cec33 runs' outputs. Autocycler's and the PlasCAT
pipeline's tool versions, apart from Unicycler's, are not in their logs; the manifest gives them
from the conda environments the runs used, and says so.

## The provenance manifest

    python scripts/benchmark/paper/provenance.py build  --data <root> --root ms=<dir> ... --reads
    python scripts/benchmark/paper/provenance.py verify --data <root> --root ms=<dir> ... [--reads]

`build` does `paper_numbers.py`'s work, writes its tables to `tables/` (or `--out`), and hashes
every file the numbers came from, with `--reads` the 776 read files too (46 GB; 4 files at a time
by default, `-j` to change it). It writes `provenance/files.tsv` and `provenance/manifest.json`:

- the dataset: name and address, the four flow cells with their sequencing run IDs and kit (from
  the read file names) and the basecalling models (from the reads' `RG` tags), and the ELP
  BioProject and p12's run accession;
- each PlasValidate run's engine commit and the tool versions its `provenance.json` records;
  each EPI2ME run's Nextflow version, workflow revision and containers; Unicycler's version from
  each PlasCAT run's log; the versions no log records, with where they were read;
- the command line behind each kind of run, and what each commit is in the public history;
- the files table's own sha256.

`verify` does the same work again and compares. It prints a line for each file that changed, is
missing, or was read now but isn't listed, and a tally, and exits 1 if there are any. Files under
a root that isn't given are skipped, and so are the tables unless every root is given (with fewer
roots it works out fewer numbers). Rebuild the manifest only when a run is redone, and commit it
with a message that says why.

## Zenodo

A decision in force holds `CITATION.cff` and the Zenodo record until Nucleic Acids Research
approves the paper. No deposit has been made, and nothing here contacts Zenodo or any other
service. `.zenodo.json` in this folder holds the record's metadata: title, description, authors and
affiliations, licence (CC BY-NC 4.0), keywords and links to the repository and both datasets.
When the paper is approved: add its DOI to `related_identifiers`, move `.zenodo.json` to the
repository root (Zenodo's GitHub integration reads it from there), and tag the release.

What the record holds: the tagged release of this repository, which includes this folder (the
scripts, `expected.tsv`, the manifest and the tables). The reads stay with Oxford Nanopore and
NCBI; `files.tsv` identifies them by sha256. The run outputs the numbers come from are small
(9,126 files, about 50 MB) and could go in as a second file if the journal asks for them;
`files.tsv` lists them.
