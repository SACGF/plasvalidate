# PlasValidate

Plasmid reconstruction and quality control from Oxford Nanopore reads, in your browser.
Upload a basecalled run and get a sequence, a plasmid map and a PASS, WARN or FAIL verdict
for every sample, with the reason. No command line, design or expected size needed.

### Use it at **[plasvalidate.com](https://plasvalidate.com)** · [see an example report](https://plasvalidate.com/demo)

Free for research use, and no account needed. You only need this repository to run your own
copy or to see how it works.

![PlasValidate in one picture. A run's FASTQ reads, one run with many barcodes, go through five steps: size, assemble, consensus, annotate and checks, with no design, expected size or command line needed. Out comes a report per sample: the sequence, a PASS, WARN or FAIL verdict and the reason. On the benchmark, 372 of 384 samples were exact (EPI2ME 346), and 384 samples took 18 minutes (EPI2ME 5.3 hours).](docs/images/graphical_abstract.png)

## What it does

Every barcode is assembled from its own reads, polished, started at its origin of
replication, annotated and checked against its reads. Each sample gets its own report as soon
as its analysis ends: the verdict and the reason for it, a plasmid map, the reads behind every
base, and FASTA and GenBank files.

- **No design or expected size needed.** The plasmid is reconstructed from the reads alone,
  so an unexpected size or a mixed prep shows in the report instead of being fitted to a
  design. Without a design, a PASS means the reads support the sequence, not that it is the
  plasmid you designed. Add your designs (FASTA or GenBank, one or many) to check the match:
  each sample is checked against the closest one (or the one you choose), comes out the
  design's way round, and the comparison is the sample's Validation, apart from its QC verdict:
  MATCH, DIFFERS (each difference the reads back, listed with the reads behind it and the
  feature it falls in), PARTIAL, NO MATCH or NOT COMPARED. A variant made on purpose reads QC PASS
  and DIFFERS, not FAIL (from 1.3.5). The run page tallies the Validation.
- **The whole sample is checked, not just the consensus.** A second plasmid in more than 10%
  of the plasmid-length reads FAILs the sample, and so does a mixed clone (differences at
  three or more positions that travel together on the same reads). A second version at one or
  two positions, in 20% or more of the reads, WARNs. So does a deletion or insertion carried
  by part of the molecules; from 20% of the reads it FAILs. The other version of a mixed
  clone, and a second plasmid, each come as a sequence of their own.
- **Every check explains itself.** Each QC check shows the value it measured beside its
  threshold.
- **Inserts, line-ups and a dot plot, as labels.** Give a primers file (EPI2ME's format) and
  each sample's insert between them comes as its own FASTA with a table of where it sits.
  Inserts with no insert reference, and plasmids with no design, that are within 2% of each
  other are lined up, listing only where they differ. Each report has a dot plot of the
  sequence against itself, which opens by itself when it holds a repeat array or an inverted
  repeat. Give a cut site (or an enzyme) and the report says how much of the sample was
  linearised there. None of them changes a verdict.

![A PlasValidate report: barcode01, a 6,361 bp circular plasmid, PASS on 15 of 15 QC checks](docs/images/report.png)

![The plasmid map: p15A ori, AmpR and its promoter, lacZα and attB1 on a 6,361 bp circle](docs/images/plasmid-map.png)

![The base-support view: read support for each base, Sanger-style, over the p15A origin](docs/images/base-support.png)

## How well it works

Scored on Oxford Nanopore's public `plasmid_2025.04` benchmark: the same 96 clones on four
flow cells, 384 samples, all scored. Barcodes 02 and 19 (8 samples) count as non-matches for
every tool: their reads support a sequence that differs from the published design at one base.

| | Exact to the design, SUP | Exact, HAC | Wall time, all 384 SUP samples |
|---|---|---|---|
| PlasValidate, from the reads alone | **372 of 384** | **353 of 384** | **17.6 min** |
| EPI2ME wf-clone-validation, given each expected size | 346 of 384 | 332 of 384 | 5.3 hours |

Times are wall-clock on one workstation, each tool on 12 CPU threads; PlasValidate also
polished on the workstation's GPU, and its time includes every sample's report, with each flow
cell annotated from scratch (without the GPU: 17.8 min). EPI2ME's SUP result is its published
configuration rerun on the same machine; its HAC result is Oxford Nanopore's published
outputs. Of the 12 SUP samples that differed from the design, 8 are barcodes 02 and 19 (7 PASS
and 1 WARN: the reads support the delivered sequence) and 4 are barcode51 on each flow cell, a
mixed prep in which the design is the minority version; all 4 WARN, and the second version
delivered with each is exactly the design. No other assembly that differed from its design
received a PASS.

**Known limitations, in brief.** It is tested on R10.4.1 reads of plasmids grown in E. coli.
Tested on plasmids up to 22 kb (22,256 bp); a larger sample WARNs. A minority under about 5-30% of
the reads, depending on the problem and the depth (50% in one setting), can pass. Below 60x consensus depth every sample
FAILs, and below about 120x of reads every sample WARNs for low read diversity, so aim for 120x. Without a design, a sample whose reads all agree passes even if it differs from its
design. Mixtures are failed, and both plasmids (or both versions) are delivered. The full results
and every limit are in [docs/accuracy.md](docs/accuracy.md#known-limits), with the evidence
for each in the [CHANGELOG](CHANGELOG.md).

## Quick start

**On the web.** Go to [plasvalidate.com/demo](https://plasvalidate.com/demo). Open the example
report, choose **Run sample data** to watch a real run, or upload your own run's `fastq_pass`
folder (one sub-folder per barcode, plain or gzipped FASTQ). No account is needed. Signing in
keeps your runs in one list, keeps them for longer, and lets you set expected sizes and
pipeline settings.

**Your own copy** (Linux or WSL):

```bash
mamba env create -f environment.yml && conda activate plasvalidate
pip install -e ".[web]" && plannotate setupdb
plasvalidate initdb
plasvalidate createuser --email you@lab.org --superuser
plasvalidate serve                     # http://127.0.0.1:8000
```

Sign in, then choose **+ New run → Generate example run** to try the whole workflow on bundled
data. To run the pipeline without the portal:

```bash
validation-engine -p 6 auto <fastq_pass folder> -o <output folder>
```

[docs/running-locally.md](docs/running-locally.md) covers Redis, storage, the command line
and its outputs; [docs/deploy.md](docs/deploy.md) covers a public server, and
[docs/container.md](docs/container.md) a container image and a Bioconda recipe (not yet
published).

## Requirements

- Linux, or Windows through WSL. `mappy` (minimap2's Python binding) does not build on
  Windows Python.
- conda or mamba. `environment.yml` installs Python 3.10 and the tools from conda-forge and
  bioconda: miniasm, minipolish, Flye, Medaka, pLannotate, minimap2 and Redis.
  `environment.lock.yml` pins the exact versions behind the published numbers.
- A GPU is optional: Medaka uses one when it can, and runs on the CPU otherwise.
- For a server, the [deploy guide](docs/deploy.md) gives memory and core counts, down to 8
  cores and 16 GB.

## Tests

The tests are plain `unittest`. From the repository root, with the environment active:

```bash
python scripts/run_tests.py            # both suites, 16 processes at a time
python scripts/run_tests.py -j 4       # fewer processes
```

The engine suite needs no bioinformatics tools or network; the portal suite needs the `web`
extra. More options are in [docs/running-locally.md](docs/running-locally.md#tests).

## Documentation

| Page | What's in it |
|---|---|
| [How it works](docs/architecture.md) | the two packages and each pipeline stage |
| [Running your own copy](docs/running-locally.md) | install, Redis, the command line, its outputs and the tests |
| [Configuration](docs/configuration.md) | the portal's environment variables |
| [Pipeline settings](docs/pipeline-settings.md) | every setting, its command-line flag and its range |
| [Accuracy](docs/accuracy.md) | the benchmark, known limits and related tools |
| [Deploying](docs/deploy.md) | NGINX, systemd, HTTPS and the settings that matter |
| [Container and Bioconda](docs/container.md) | the container image and the Bioconda recipe: build, run, licences |
| [Benchmark scripts](scripts/benchmark/README.md) | reproduce the published numbers |
| [The portal package](plasvalidate/README.md) | module map, access model and sharing |
| [CHANGELOG](CHANGELOG.md) | every change, with the evidence for it |

## How to cite

A paper describing PlasValidate is in preparation for the *Nucleic Acids Research* Web Server
issue. Until it is published, please cite:

> Pooley AJ, Webb S, Zerella JR, Toubia J, Teng W, Hahn CN, Scott HS, Kok CH. PlasValidate: a
> web server for reference-free plasmid reconstruction and whole-sample quality control from
> long-read sequencing. Manuscript in preparation.
> Software: https://github.com/SACGF/plasvalidate, version 1.3.5, https://doi.org/10.5281/zenodo.25378418.

Please also cite the tools PlasValidate runs: miniasm and minipolish, Flye, Medaka,
pLannotate, minimap2 and abPOA (see [THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md)).

## Licence

Licensed under the **Creative Commons Attribution-NonCommercial 4.0 International Licence
(CC BY-NC 4.0)**. See [LICENSE](LICENSE). For research use only.

Academic, research and educational use is free. Commercial use needs a separate licence from
the copyright holder, SACGF; ask at contact@plasvalidate.com.

The external tools and libraries PlasValidate uses keep their own licences, listed in
[THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md).

## Security

Please do not report a security problem in a public issue. [SECURITY.md](SECURITY.md) says
how to report one privately: through GitHub's private vulnerability reporting, or by email to
contact@plasvalidate.com with "Security" in the subject.

## Reporting a bug

Open a [bug report](https://github.com/SACGF/plasvalidate/issues/new?template=bug_report.md) on
GitHub, or email contact@plasvalidate.com with "Bug" in the subject (there, a report's share link
helps us look at the run). Say where you ran it (plasvalidate.com, or your own copy and its
version, shown in a report's methods section), what you did and any settings you changed, what
happened (the verdict and its reason, or the error), what you expected, and the basecaller model
(sup or hac). Issues are public: leave out sample and run names, share links, and sequences or
reports from unpublished work. A security problem goes through [SECURITY.md](SECURITY.md), not an
issue.

## Support

Questions, bugs and suggestions: open an issue on
[GitHub](https://github.com/SACGF/plasvalidate/issues), or email contact@plasvalidate.com.
Please do not send unpublished or patient-derived sequencing data.
