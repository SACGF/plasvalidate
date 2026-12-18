# Reproducing the paper's benchmark numbers

This folder works out the benchmark numbers in the Results of the PlasValidate paper from the
files the benchmark runs left behind, checks each one against the documents that quote it, and
records what went in and what came out (issue #17). Nothing is typed in by hand: every count is
scored again from the tools' final FASTA files with the published rule, and every time is read
from the run's own logs and timing files.

| File | What it holds |
|---|---|
| `paper_numbers.py` | works the numbers out; `--check` compares them with `expected.tsv` |
| `expected.tsv` | each number as the manuscript quotes it (v12 of 17 Dec 2026, with Autocycler's rerun of 18 Dec) |
| `provenance.py` | builds and verifies the provenance manifest |
| `provenance/manifest.json` | the dataset, the commits, tool versions and command lines |
| `provenance/files.tsv` | size and sha256 of 10,862 files: the 776 read files, the sample sheet and designs, every output a number comes from, and the three tables below |
| `tables/numbers.tsv` | the 274 numbers worked out, each with its exact value, what it is and which run it comes from |
| `tables/check.txt` | each quoted number beside the worked-out one |
| `tables/per_sample.tsv` | every scored sample of every run: length, a digest of the sequence, exact or not, verdict |

## What it reads

The data is Oxford Nanopore's public `plasmid_2025.04` dataset, laid out as for the benchmark
(see [../README.md](../README.md)): the reads, `analysis/inputs/sample_sheet.csv`, the designs in
`analysis/inputs/references/full_reference/`, and EPI2ME's published outputs in
`analysis/outputs/outputs/<sup or hac>/<flow cell>/`.

The runs are given as named folders ("roots"). Each PlasValidate run inside them is a
`run_benchmark.py` output folder (`out_<flow cell>_default/` and the logs beside it).

| Root | What it holds |
|---|---|
| `ms` | PlasValidate's three timed sup runs, each from an empty annotation cache, 12 workers (`cold_r1` to `cold_r3`) and their `.console.log` files; `queue.log` and `queue_14oct.log`, the drivers' logs; `epi2me/published/` and `epi2me/default_flye/`, EPI2ME v1.8.4 rerun per flow cell; `autocycler/` and `autocycler_par/`; `plascat/` (Unicycler 0.4.8) and `plascat_u051/` (0.5.1), with the p12 runs of Autocycler and the PlasCAT pipeline |
| `final2` | PlasValidate's other runs: `sup_r1` to `sup_r3`, `hac`, `sup_sizes`, `tier_x100`, `tier_x50`, `tier_x30`, `p12_4threads`, `queue.log` |
| `rel` | `sup_flye_first` and `sup_default_r4` |
| `epi2me_p12` | EPI2ME's run on the ELP plasmid p12 on 4 CPUs (`out/`, `done_first_run.txt`, `done.txt`) |
| `elp_designs` | `p12.fasta`, p12's design (BioProject PRJNA1372713) |

Every PlasValidate run is release 1.3.5 (engine 7ef043b, 9 to 15 December 2026). `ms/autocycler/` is
Autocycler's rerun of 18 December, three samples at a time on four threads each: in the run of 9 December
each sample had two threads, at which Canu, one of its four assemblers, does not start. The root and
folder names are those of the October 2026 benchmark, kept so that each number keeps its id: for
the 1.3.5 round each folder holds that round's run of the same kind (`final2/sup_r1` to `sup_r3`
are the three timed runs again), and the comparator tools were rerun in the same round.

`provenance/manifest.json` gives the command line behind each run.

## Running it

Use the `plasvalidate` environment (`environment.lock.yml`), which has mappy, from the
repository root:

    python scripts/benchmark/paper/paper_numbers.py --data <plasmid_2025.04 root> \
        --root ms=<dir> --root final2=<dir> --root rel=<dir> \
        --root epi2me_p12=<dir> --root elp_designs=<dir> \
        --out /tmp/paper_numbers --check scripts/benchmark/paper/expected.tsv

It takes about 20 seconds. It scores with the `validation_engine` in this checkout, so it also
shows that today's scorer still gives the published counts. A section whose root isn't given is
skipped and says so. It exits 1 when a quoted number differs from the files.

The parts of the paper and where each number comes from:

- **Exact matches** per tool and flow cell. The paper counts all 384 samples, barcodes 02 and 19
  as non-matches (`*.exact.pct_all`, `*.differs_all.*`); the ids without `_all` are on the 376
  samples without them, the basis of the October manuscript, and the counts of exact matches are
  the same on both, since no tool matches those 8: PlasValidate from `ms/cold_r1`, EPI2ME rerun, EPI2ME's published outputs, EPI2ME default
  Flye, Autocycler and both PlasCAT runs. PlasCAT's rule also needs Unicycler to call the contig
  circular, as its own scorer did.
- **Sign tests**: per clone, the flow cells on which each tool matched, and a two-sided exact
  binomial test over the clones where the counts differ.
- **hac**, **sizes given**, **Table 2**, the flagged samples, the hold-out, the **low-depth
  runs**, the stage table and the per-sample times: `final2`.
- **Wall time and CPU-hours**: PlasValidate's three cold runs from `queue_14oct.log` and their
  console logs (CPU time of the engine's processes; GPU time is not counted); EPI2ME's wall from
  `queue.log` and CPU from its Nextflow trace (real time times %CPU); Autocycler from each
  sample's `/usr/bin/time -v` report and the driver's log (`speed.autocycler.measured`: three
  samples at a time on four threads each, as the paper reports; the `replay` ids replay that order
  from the per-sample times, as a check on it); PlasCAT's wall from `queue_14oct.log` and CPU
  from its `summary.tsv`.
- **Determinism**: the delivered sequences compared byte for byte across the three timed runs,
  and across the four flow cells.
- **p12**: PlasValidate (`final2/p12_4threads`), EPI2ME, Autocycler and PlasCAT.

## What it found (18 Dec 2026)

All 69 numbers quoted from the manuscript match the files. `tables/check.txt` has the list, and
`tables/numbers.tsv` all 274 numbers worked out.

The headline numbers: PlasValidate 372 of 384 (96.9%) against 346 (90.1%) for the EPI2ME rerun,
26 more samples from 11 clones, P = 0.001; EPI2ME's published outputs 345; Autocycler 349, 9
clones against none, P = 0.004; EPI2ME's default Flye configuration 270; the PlasCAT pipeline
224 (58.3%) on Unicycler 0.5.1 and none on 0.4.8; hac 353 (91.9%) against 332 (86.5%), 16 clones
against 4, P = 0.012; 341, 355 and 372 exact after the draft, the read-anchored consensus and
Medaka; design agreement against the verdict (Supplementary Table S8: 346/18/8 and 7/5/0 on sup,
310/36/7 and 4/26/1 on hac); 26 of 372 exact sup samples flagged (16 for a mixture or minority
variant, 10 for a homopolymer), 43 of 353 on hac; 17.6 min and 3.3 CPU-hours against 5.3 h and
16.3 for EPI2ME (18.1 and 4.9 times), Autocycler 11.3 h and 55.8, the PlasCAT pipeline 2.7 h and
12.6; byte-identical sequences over the three timed runs (384 of 384) and across flow cells (96
of 96 sup, 85 of 96 hac); sizes given byte-identical; Flye first 371, the one change (FBC27737
barcode89) a FAIL; low depth 360, 367 and 365 with no differing sample passing; the hold-out 193
of 200; p12 exact in 55 min, EPI2ME 6.4 h and 20,332 bp (1,924 bp short), and no assembly from
Autocycler or the PlasCAT pipeline.

Results of the paper that this script does not work out, and where they are:

- The limits of detection (Supplementary Tables S3 and S6, 5,130 runs): scored by
  `scripts/benchmark/lod/score_lod.py` from the runs archived beside it
  (`lod/archive/7ef043b.jsonl.gz`, checked against `lod/expected_7ef043b.tsv`; see
  `scripts/benchmark/lod/README.md`).
- The hac polishing rule against each Medaka model alone (353, 346 and 339; Supplementary Table
  S4d): this needs the runs polished with one model only, which are not among these roots.
- The ELP plasmids other than p12 (Supplementary Table S2), the PICARD-seq plasmids
  (Supplementary Table S9) and the in-house plasmids: their runs and scorers are kept with those
  data and are not in the repository.

The October 2026 check of the first manuscript (193 quoted numbers on the 1.0 engines: 175
matched, 6 differed and 12 could not be worked out) is in this folder's history.

Not on file, so not in the manifest either: the script that thinned the reads for the low-depth
runs. Autocycler's and the PlasCAT pipeline's tool versions, apart from Unicycler's, are not in
their logs; the manifest gives them from the conda environments the runs used, and says so.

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

The release the paper describes is archived as https://doi.org/10.5281/zenodo.25378418, from the tag
`v1.3.5-paper`. Nothing here contacts Zenodo or any other service. `.zenodo.json` at the repository
root holds the record's metadata, which Zenodo's GitHub integration also reads when a release is made: title, description, the eight authors and their
affiliations, licence (CC BY-NC 4.0), keywords and links to the repository and the datasets.
`CITATION.cff` carries the DOI, the paper's title and the same authors. When the paper is published, add its DOI to
`related_identifiers`.

What the record holds: the tagged release of this repository, which includes this folder (the
scripts, `expected.tsv`, the manifest and the tables). The reads stay with Oxford Nanopore and
NCBI; `files.tsv` identifies them by sha256. The run outputs the numbers come from are small
(9,217 files, about 52 MB) and could go in as a second file if the journal asks for them;
`files.tsv` lists them.
