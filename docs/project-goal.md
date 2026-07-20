# Project Goal & 5-Month Plan

> **Kickoff artifact, kept as the original scope and plan of record.** Written during
> goal-forming, before the system was built. The "Open questions / flags" at the end
> have since been answered by the delivered system (the subsample-and-reconcile path,
> the reporting spec and the portal are all shipped). For current status and the live
> roadmap, see [pipeline_review_and_roadmap.md](pipeline_review_and_roadmap.md); for the
> system as built, see the root [README.md](../README.md).

## Project goal

Develop a **portable, user-friendly web-based service for Oxford Nanopore plasmid
validation** that turns an established analysis workflow into a client-ready
deliverable system. Lab biologists upload multiplexed, basecalled ONT FASTQ data
to a web portal, which runs a de novo plasmid validation pipeline with live
per-sample progress monitoring, and automatically generates **per-client**
validation reports — replacing EPI2ME's single run-wide summary so that each
client receives only their own plasmid results in a polished, standalone form.

The validation pipeline is **built from scratch in Python** as an orchestration
layer over established bioinformatics tools (called as subprocesses). EPI2ME
`wf-clone-validation` is used as the reference specification and as the benchmark
oracle. Original work focuses on the **service layer** (client-centric result
splitting, improved interactive reporting, portable local-to-cloud deployment)
plus one targeted algorithmic improvement: **read-length-aware subsampling**.

The system will be benchmarked against reference plasmids and Sanger-confirmed
constructs to confirm report accuracy is preserved, and evaluated on usability,
per-client isolation, and scalability for routine high-throughput use.

## Scope: reuse vs. build vs. optimise

| Category | Component | Effort |
| --- | --- | --- |
| REUSE (as spec/oracle) | EPI2ME `wf-clone-validation` — step sequence to replicate + output to benchmark against | Study, benchmark |
| REUSE (as subprocess tools) | `flye`, `medaka`, `minimap2`, `seqkit`, `rasusa`, `fastcat`, `pLannotate`, `bcftools` | Install, call |
| BUILD | Python orchestration of the whole pipeline + failure handling | Core original work |
| BUILD | Ingest: upload → client mapping → pipeline sample sheet | Original |
| BUILD | Per-client result splitting (never cross-client) | Core differentiator |
| BUILD | Improved per-client reports (interactive maps, metrics, pass/fail) | Core deliverable |
| BUILD | Database (runs, clients, samples, results, status) | Original |
| BUILD | Web portal (upload, live monitoring, delivery) | Original |
| BUILD | Portable deployment (containerised, local-first, cloud-ready) | Original |
| OPTIMISE | Read-length-aware subsampling vs. random | Your algorithm |

## Out of scope

- Basecalling (done upstream on the sequencer; input is basecalled FASTQ).
- Raw signal handling (POD5/FAST5).
- Improving assembly/consensus accuracy beyond the reference tool (plasmids are
  simple; the established workflow is already sufficient).

## Two actors

- **Biologist / operator** — uses the web app: uploads, watches live per-barcode
  progress and failures. The operational view.
- **Client** — receives only their own plasmid's polished validation report. The
  outward deliverable.

## Input contract

- Basecalled `fastq_pass/barcode*/` from a MinKNOW run.
- A client/sample mapping (barcode → client → approx_size) supplied at upload —
  NOT present in the raw MinKNOW output, so it must be captured separately.
- `fastq_fail/` and `unclassified/` are excluded from analysis.

## 5-month plan (mapped to milestones)

**Month 1 — Framework & architecture.** Reproduce EPI2ME on the pilot data as the
benchmark oracle; install the tool environment (conda); define system
architecture (ingest / engine / split / report seams) and benchmarking criteria
(accuracy vs. Sanger truth, per-client isolation correctness, runtime, usability).

**Month 2 — Engine + optimisation.** Build the Python orchestration of the core
pipeline (assembly → polish → circularise), calling tools as subprocesses;
implement and benchmark read-length-aware subsampling vs. random.

**Month 3 — Service layer.** Per-client splitting, the database, and the improved
per-client report generator (interactive plasmid map, metrics, failures). The
heaviest original-code month.

**Month 4 — Portal + benchmarking.** Build the web app (upload, live monitoring,
report delivery); full benchmark vs. reference/Sanger constructs for accuracy,
per-client correctness, runtime, scalability.

**Month 5 — Deployment & docs.** Containerise for portable local deploy
(cloud-ready seams verified); finalise automated reporting; write SOP
documentation and validation deliverables.

## Open questions / flags

1. **Basecalling scope mismatch** — the original brief lists "automated
   basecalling integration"; reality starts at FASTQ. Confirm the narrowing with
   supervisor.
2. **Structural variant detection** — the brief emphasises SVs; for simple
   plasmids this is light. Confirm whether genuine SV work is expected or the
   reference tool's variant calling suffices.
3. **Reporting spec** — the biggest open item. Define exactly what a per-client
   report must show that EPI2ME's does not. Drives Month 3.
4. **Upload size** — a full 96-plex run is hundreds of MB–GB, not <50 MB.
   Decide whether biologists upload per-client subsets or full runs.
5. **3-assembly reconcile (Trycycler step)** — decide whether v1 replicates the
   3× subsample + reconcile faithfully or starts with single-assembly and adds
   reconciliation later.
