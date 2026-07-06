# placementproj — ONT Plasmid Validation Service

A portable, user-friendly service for validating plasmids from Oxford Nanopore
(ONT) long-read sequencing data. Lab biologists upload multiplexed, basecalled
FASTQ data through a web portal; the system runs a de novo plasmid validation
pipeline with live per-sample progress, and produces **per-client** validation
reports for handoff — so each client receives only their own plasmid results.

## Why this exists

Oxford Nanopore's EPI2ME `wf-clone-validation` already validates plasmids well,
but it is built for a single researcher looking at one run: it emits **one
run-wide report** covering every barcode. In a sequencing-service setting, many
clients' plasmids are multiplexed into a single run for cost, and each client
must receive **only their own results**. This project re-implements the
validation pipeline as a Python service and adds the client-centric delivery
layer that a service actually needs.

## What it does

- **Ingest** — accept a MinKNOW run (basecalled `fastq_pass/` + a client mapping)
- **Validate** — de novo assembly, polishing, circular reconstruction,
  contamination assessment, annotation, and variant detection per barcode
- **Split** — partition results per client (never cross-client)
- **Report** — polished, standalone per-client validation reports + interactive
  plasmid maps and summary metrics
- **Monitor** — live per-sample progress and failures for the lab operator

## Approach

- The validation pipeline is **built from scratch in Python** as an
  orchestration layer that calls established bioinformatics tools as
  subprocesses (`flye`, `medaka`, `minimap2`, `seqkit`, `rasusa`, `fastcat`,
  `pLannotate`, `bcftools`). Algorithms are not reimplemented.
- EPI2ME `wf-clone-validation` serves as both the **reference specification**
  (the step sequence to replicate) and the **benchmark oracle** (output to match).
- Design principle: **report-first, portal-ready; local-first, cloud-portable** —
  clean seams between the analysis engine, per-client splitting, and the
  reporting/presentation layer, so a hosted portal and cloud deployment are
  additions rather than rewrites.
- One targeted algorithmic improvement: **read-length-aware subsampling** that
  selects full-length plasmid reads via a rough pre-alignment, instead of random
  downsampling.

## Input

Basecalled ONT FASTQ from a MinKNOW run (`fastq_pass/barcode*/`), plus a
client/sample mapping supplied at upload. Raw signal (POD5/FAST5) and
basecalling are **out of scope** — reads arrive already basecalled from the
sequencer.

## Status

Early development — project scoping complete, scaffold stage.
See [docs/project-goal.md](docs/project-goal.md) for the full goal and 5-month plan.

## Repository layout (planned)

```
placementproj/
├── ingest/      # upload → client mapping → pipeline sample sheet
├── engine/      # Python orchestration of the validation pipeline
├── subsample/   # read-length-aware subsampling (optimisation)
├── split/       # per-client result splitting / packaging
├── report/      # per-client report generation
├── portal/      # web app (later phase)
├── docs/        # project goal, architecture, SOP
└── data/        # gitignored — local runs, never committed
```
