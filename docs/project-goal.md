# Project Scope

> Original scope statement; see [README.md](../README.md) for current status.

## Project goal

Develop a **portable, user-friendly web-based service for Oxford Nanopore plasmid
validation** that turns an established analysis workflow into a per-sample
deliverable system. Lab biologists upload multiplexed, basecalled ONT FASTQ data
to a web portal, which runs a de novo plasmid validation pipeline with live
per-sample progress monitoring, and automatically generates **per-sample**
validation reports — replacing EPI2ME's single run-wide summary so that each
plasmid is delivered as its own polished, standalone result.

The validation pipeline is **built from scratch in Python** as an orchestration
layer over established bioinformatics tools (called as subprocesses). EPI2ME
`wf-clone-validation` is used as the reference specification and as the benchmark
oracle. Original work focuses on the **service layer** (per-sample result
splitting, improved interactive reporting, portable local-to-cloud deployment)
plus one targeted algorithmic improvement: **read-length-aware subsampling**.

The system will be benchmarked against reference plasmids and Sanger-confirmed
constructs to confirm report accuracy is preserved, and evaluated on usability,
per-user isolation, and scalability for routine high-throughput use.

## Scope: reuse vs. build vs. optimise

| Category | Component | Effort |
| --- | --- | --- |
| REUSE (as spec/oracle) | EPI2ME `wf-clone-validation` — step sequence to replicate + output to benchmark against | Study, benchmark |
| REUSE (as subprocess tools) | `flye`, `medaka`, `minimap2`, `seqkit`, `rasusa`, `fastcat`, `pLannotate`, `bcftools` | Install, call |
| BUILD | Python orchestration of the whole pipeline + failure handling | Core original work |
| BUILD | Ingest: upload → client mapping → pipeline sample sheet | Original |
| BUILD | Per-sample result splitting (never cross-user) | Core differentiator |
| BUILD | Improved per-sample reports (interactive maps, metrics, pass/fail) | Core deliverable |
| BUILD | Database (runs, clients, samples, results, status) | Original |
| BUILD | Web portal (upload, live monitoring, delivery) | Original |
| BUILD | Portable deployment (containerised, local-first, cloud-ready) | Original |
| OPTIMISE | Read-length-aware subsampling vs. random | The algorithm |

## Out of scope

- Basecalling (done upstream on the sequencer; input is basecalled FASTQ).
- Raw signal handling (POD5/FAST5).
- Improving assembly/consensus accuracy beyond the reference tool (plasmids are
  simple; the established workflow is already sufficient).

## Two actors

- **Biologist / operator** — uses the web app: uploads, watches live per-barcode
  progress and failures. The operational view.
- **Sample submitter** — receives only their own plasmid's polished validation
  report. The outward deliverable.

## Input contract

- Basecalled `fastq_pass/barcode*/` from a MinKNOW run.
- A client/sample mapping (barcode → client → approx_size) supplied at upload —
  NOT present in the raw MinKNOW output, so it must be captured separately.
- `fastq_fail/` and `unclassified/` are excluded from analysis.
