# Third-party notices

PlasValidate is licensed under CC BY-NC 4.0 (see [LICENSE](LICENSE)). The components below
are **not** covered by that licence and keep their own terms. Apart from the example data and
the reference genome listed at the end, none of them is copied into this repository or its
packages: each is installed separately (by pip, or by conda from `environment.yml`) and remains
subject to its own licence. Versions are `environment.lock.yml`'s: the ones the 1.0 benchmark
was run with, and for the portal's web packages the ones 1.2.1 raised them to; licences are as
declared by each package's own metadata or licence file.

## Python libraries imported by PlasValidate

Installed as dependencies (`pip install plasvalidate`, or `pip install "plasvalidate[web]"`
for the portal) and imported unmodified.

| Library | Version | Licence | Used for |
|---|---|---|---|
| mappy (minimap2's Python binding) | 2.31 | MIT | read alignment: host filter, refine, polish, support, reconcile, scorer |
| numpy | 2.2.6 | BSD-3-Clause | per-base pileup counting in refine and support; read mean quality |
| pyabpoa (abPOA's Python binding) | 1.5.6 | MIT | read-guided consensus |
| edlib | 1.3.9 (not pinned in `environment.lock.yml`) | MIT | aligning the reference ends minimap2 clips; the `hac` strand hybrid |
| python-isal (Python binding to Intel's ISA-L) | 1.8.0 (added after the 1.0 benchmark) | PSF-2.0; the ISA-L library under it is BSD-3-Clause | faster gzip reading and writing of read files |
| Biopython (optional, the `genbank` extra) | 1.86 (not pinned in `environment.lock.yml`) | Biopython License Agreement; some files also under BSD-3-Clause | reading designs and references supplied as GenBank |
| FastAPI | 0.162.0 | MIT | portal web framework |
| Starlette | 1.7.0 | BSD-3-Clause | portal web framework (under FastAPI) |
| AnyIO | 4.15.1 | MIT | portal upload writes, off the event loop |
| Uvicorn | 0.54.0 | BSD-3-Clause | portal ASGI server |
| Gunicorn | 26.2.0 | MIT | portal web tier (`plasvalidate serve`) |
| Jinja2 | 3.1.6 | BSD-3-Clause | portal templates |
| python-multipart | 0.0.32 | Apache-2.0 | portal upload parsing |
| itsdangerous | 2.2.0 | BSD-3-Clause | signed session cookies |
| SQLAlchemy | 2.0.55 | MIT | portal database |
| psycopg2-binary | 2.9.13 | LGPL-3.0 with exceptions | PostgreSQL driver (optional backend) |
| redis (client) | 8.1.0 | MIT | job queue client |
| RQ | 2.12.0 | BSD-2-Clause | job queue |
| bcrypt | 5.0.0 | Apache-2.0 | password hashing |
| Authlib | 1.9.1 | BSD-3-Clause | GitHub sign-in |
| HTTPX | 0.28.1 | BSD-3-Clause | HTTP client used by Authlib |
| zipstream-ng | 1.9.3 | LGPL-3.0-only | streamed download archives |

The two LGPL libraries (psycopg2-binary, zipstream-ng) are used as unmodified, separately
installed packages through Python's import system.

## Tools run as separate processes

The pipeline starts these as subprocesses. They are not linked into, distributed with, or
derived from PlasValidate.

| Tool | Version | Licence | Role |
|---|---|---|---|
| miniasm | 0.3 | MIT | overlap-layout assembler (the default) |
| minipolish | 0.2.1 | GPL-3.0-or-later | polishes the miniasm graph |
| Racon | 1.5.0 | MIT | base polisher run by minipolish |
| minimap2 | 2.31 | MIT | all-vs-all overlaps for miniasm; read alignment for Medaka |
| Flye | 2.9.6 | BSD-3-Clause | fallback assembler |
| Canu (optional) | 2.3 | GPL-2.0-or-later and others (bioconda) | alternative assembler, only if installed and chosen |
| Medaka | 2.2.1 | Oxford Nanopore Technologies PLC. Public License Version 1.0 | consensus polishing |
| samtools | 1.23.1 | MIT | BAM handling (by Medaka) |
| htslib (bgzip, tabix) | 1.23.1 | MIT | compression and indexing (by Medaka) |
| pLannotate | 2.0.0 | GPL-3.0 | feature annotation; the origin of replication each plasmid is rotated to |
| BLAST+ | 2.16.0 | Public domain (NCBI) | run by pLannotate |
| DIAMOND | 2.1.10 | GPL-3.0-or-later | run by pLannotate |
| Infernal (cmscan) | 1.1.5 | BSD-3-Clause | run by pLannotate |
| Redis server | 8.8.0 | SSPL-1.0 or RSALv2 (as packaged by conda-forge) | portal job-queue broker, a separate server process |

Medaka's conda package also installs bcftools 1.24 (MIT/Expat or GPL at the user's choice;
GPL when built with the GNU Scientific Library, as the bioconda build is) and, through it,
GSL 2.7 (GPL-3.0-or-later); `environment.yml` names both so the two stay compatible.
PlasValidate does not call bcftools itself.

pLannotate's reference databases (downloaded by `plannotate setupdb`, not shipped here) carry
their own terms; see pLannotate's documentation. pLannotate draws its interactive plasmid maps
with Bokeh (3.9.1, BSD-3-Clause). PlasValidate asks it to embed BokehJS in each map, so every
`.plasmid_map.html` it writes holds a copy of BokehJS 3.9.1 with its copyright and licence
notice.

Because these run as separate processes rather than linked libraries, their licences do not
propagate to PlasValidate's own source. That changes if the project is ever redistributed as
a bundled environment or container image, so review each tool's licence before doing so.

The repository's `Dockerfile` builds such an image (see `docs/container.md`, which lists what
needs deciding before one is published). The image holds copies of the tools above and, unless
it is built with `PLANNOTATE_DB=none`, pLannotate's databases. It carries this file and
`LICENSE` in `/opt/conda/share/plasvalidate/`, each conda package's own licence files in
`/opt/conda/share/plasvalidate/third-party-licences/`, and the list of packages with their
download URLs in `/opt/conda/share/plasvalidate/conda-explicit.txt`.

## Bundled example data

`plasvalidate/example_data/` holds data from `barcode01` (`sup` basecalls) of Oxford Nanopore
Technologies' public `plasmid_2025.04` dataset, published at
<https://epi2me.nanoporetech.com/plasmid_2025.04/>:

- two subsets of its reads (`fastq_pass/barcode01/` and `sample/`);
- its published design (`sample/barcode01.design.fasta`: the same bases, with a descriptive header).

The same folder holds files PlasValidate generated from those reads: the example report
(`demo_report.html`) and its deliverables (`demo/`). The feature annotations in them come from
pLannotate and its databases (above), and the interactive map
(`demo/barcode01.plasmid_map.html`) holds a copy of BokehJS 3.9.1 with its copyright and licence
notice. The screenshots in `docs/images/` and `plasvalidate/static/landing/` show
reports made from the same reads.

Terms: Oxford Nanopore's open-data index says its datasets "are provided without restriction on
availability or use" (https://epi2me.nanoporetech.com/dataindex/, checked 13 October 2026). It names no
formal licence. The dataset is distributed through the Registry of Open Data on AWS.

## Bundled reference genome

`validation_engine/data/ecoli_k12_mg1655.fasta.gz` is the complete genome of *Escherichia coli*
str. K-12 substr. MG1655, NCBI RefSeq NC_000913.3 (4,641,652 bp), downloaded from NCBI
unchanged except for line wrapping and gzip. It is used to say how much of a sample's
non-plasmid DNA is E. coli. NCBI places no restriction on the use or distribution of sequence
records in its databases (<https://www.ncbi.nlm.nih.gov/home/about/policies/>).
