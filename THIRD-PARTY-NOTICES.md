# Third-party notices

PlasValidate is licensed under CC BY-NC 4.0 (see [LICENSE](LICENSE)). The components below
are **not** covered by that licence and keep their own terms. None of them is copied into
this repository or its packages: each is installed separately (by pip, or by conda from
`environment.yml`) and remains subject to its own licence. Versions are the ones the 1.0
benchmark was run with; licences are as declared by each package's own metadata.

## Python libraries imported by PlasValidate

Installed as dependencies (`pip install plasvalidate`, or `pip install "plasvalidate[web]"`
for the portal) and imported unmodified.

| Library | Version | Licence | Used for |
|---|---|---|---|
| mappy (minimap2's Python binding) | 2.31 | MIT | read alignment: host filter, refine, polish, support, reconcile, scorer |
| numpy | 2.2.6 | BSD-3-Clause | per-base pileup counting in refine and support |
| pyabpoa (abPOA's Python binding) | 1.5.6 | MIT | read-guided consensus |
| FastAPI | 0.139.2 | MIT | portal web framework |
| Starlette | 1.3.1 | BSD-3-Clause | portal web framework (under FastAPI) |
| AnyIO | 4.14.2 | MIT | portal upload writes, off the event loop |
| Uvicorn | 0.51.0 | BSD-3-Clause | portal ASGI server |
| Gunicorn | 26.0.0 | MIT | portal web tier (`plasvalidate serve`) |
| Jinja2 | 3.1.6 | BSD-3-Clause | portal templates |
| python-multipart | 0.0.32 | Apache-2.0 | portal upload parsing |
| itsdangerous | 2.2.0 | BSD-3-Clause | signed session cookies |
| SQLAlchemy | 2.0.51 | MIT | portal database |
| psycopg2-binary | 2.9.12 | LGPL-3.0 with exceptions | PostgreSQL driver (optional backend) |
| redis (client) | 8.0.1 | MIT | job queue client |
| RQ | 2.10.0 | BSD-2-Clause | job queue |
| bcrypt | 5.0.0 | Apache-2.0 | password hashing |
| Authlib | 1.7.2 | BSD-3-Clause | GitHub sign-in |
| HTTPX | 0.28.1 | BSD-3-Clause | HTTP client used by Authlib |
| zipstream-ng | 1.9.2 | LGPL-3.0-only | streamed download archives |

The two LGPL libraries (psycopg2-binary, zipstream-ng) are used as unmodified, separately
installed packages through Python's import system.

## Tools run as separate processes

The pipeline starts these as subprocesses. They are not linked into, distributed with, or
derived from PlasValidate.

| Tool | Version | Licence | Role |
|---|---|---|---|
| miniasm | 0.3 | MIT | overlap-layout assembler |
| minipolish | 0.2.1 | GPL-3.0-or-later | polishes the miniasm graph |
| Racon | 1.5.0 | MIT | base polisher run by minipolish |
| minimap2 | 2.31 | MIT | all-vs-all overlaps for miniasm; read alignment for Medaka |
| Flye | 2.9.6 | BSD-3-Clause | assembler |
| Canu (optional) | 2.3 | GPL-2.0-or-later and others (bioconda) | alternative assembler, only if installed and chosen |
| Medaka | 2.2.1 | Oxford Nanopore Technologies PLC. Public License Version 1.0 | consensus polishing |
| samtools | 1.23.1 | MIT | BAM handling (by Medaka, and by the optional Clair3 backend) |
| htslib (bgzip, tabix) | 1.23.1 | MIT | compression and indexing (by Medaka) |
| dnaapler | 1.4.0 | MIT | reference-free rotation |
| MMseqs2 | 18.8cc5c | MIT | dnaapler's search backend |
| pLannotate | 2.0.0 | GPL-3.0 | feature annotation |
| BLAST+ | 2.16.0 | Public domain (NCBI) | run by pLannotate |
| DIAMOND | 2.1.10 | GPL-3.0-or-later | run by pLannotate |
| Infernal (cmscan) | 1.1.5 | BSD-3-Clause | run by pLannotate |
| Pyrodigal | 3.7.1 | GPL-3.0-or-later | run by pLannotate |
| Clair3 (optional) | 2.0.2 | BSD-3-Clause | read-level variant backend, only if installed and chosen |
| Redis server | 8.8.0 | SSPL-1.0 or RSALv2 (as packaged by conda-forge) | portal job-queue broker, a separate server process |

`environment.yml` also installs bcftools 1.24 (MIT/Expat or GPL at the user's choice; GPL
when built with the GNU Scientific Library, as the bioconda build is) and GSL 2.7
(GPL-3.0-or-later). PlasValidate does not call bcftools itself.

pLannotate's reference databases (downloaded by `plannotate setupdb`, not shipped here) carry
their own terms; see pLannotate's documentation. The plasmid maps pLannotate draws load the
BokehJS library (BSD-3-Clause) from `cdn.bokeh.org` in the viewer's browser.

Because these run as separate processes rather than linked libraries, their licences do not
propagate to PlasValidate's own source. That changes if the project is ever redistributed as
a bundled environment or container image, so review each tool's licence before doing so.

## Bundled example data

`plasvalidate/example_data/` contains reads and a generated report for `barcode01` of the
public ONT `plasmid_2025.04` dataset, published by Oxford Nanopore Technologies at
<https://epi2me.nanoporetech.com/plasmid_2025.04/>.
