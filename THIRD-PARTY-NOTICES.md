# Third-party notices

PlasValidate is licensed under CC BY-NC 4.0 (see [LICENSE](LICENSE)). The
components below are **not** covered by that licence and retain their own terms.

## Redistributed source

**`benchmarks/plascat/denovo_plasmid_assembly.py`**

Included verbatim as a benchmark comparator.

- Copyright 2019 Mark F. Rogers (rogers@genofab.com)
- Licensed under the Apache License, Version 2.0
- Full licence text: [`benchmarks/plascat/LICENSE`](benchmarks/plascat/LICENSE)

The file is unmodified, so Apache-2.0 §4(b) (the modification-notice
requirement) does not apply. §4(a) is satisfied by shipping the full licence
text at the path above.

## Invoked tools

The pipeline drives the following as **separate subprocesses**. They are not
linked into, distributed with, or derived from this work. Each is installed
independently via conda and remains subject to its own licence:

| Tool | Role |
|---|---|
| Flye | de novo assembly |
| Medaka | consensus polishing |
| pLannotate | feature annotation |
| minimap2 (via `mappy`) | alignment |
| dnaapler | reference-free rotation |
| abPOA (via `pyabpoa`) | read-guided consensus |
| samtools / bcftools | alignment and variant utilities |

Because these run as subprocesses rather than linked libraries, their licences
do not propagate to PlasValidate's own source. That changes if the project is
ever redistributed as a bundled environment or container image, so review each
tool's licence before doing so.

## Bundled example data

`plasvalidate/example_data/` contains reads and a generated report for
`barcode01` of the public ONT `plasmid_2025.04` dataset, published by Oxford
Nanopore Technologies at <https://epi2me.nanoporetech.com/plasmid_2025.04/>.
