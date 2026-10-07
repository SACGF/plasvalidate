# PlasValidate

Plasmid validation from Oxford Nanopore reads, in your browser. Upload a basecalled run and
get a PASS, WARN or FAIL report for every sample. No command line, reference or expected
size needed.

### Use it at **[plasvalidate.com](https://plasvalidate.com)** · [see an example report](https://plasvalidate.com/demo)

Free for research use, and no account needed to try it. You only need this repository to run
your own copy or to see how it works.

![A PlasValidate report: barcode01, a 6,361 bp circular plasmid, PASS on 15 of 15 QC checks](docs/images/report.png)

## What it does

Every barcode is assembled from scratch, polished, started at its origin of replication,
annotated and checked against its own reads. Each sample gets its own report: the verdict and
the reason for it, a plasmid map, the reads behind every base, and FASTA and GenBank files.

- **No reference needed.** The verdict comes from the reads alone, so an unexpected size or a
  mixed prep shows in the report instead of being fitted to a design. Without a design, a
  PASS means the reads support the sequence, not that it is your design: add the design to
  compare against it.
- **Mixed preps fail.** A prep holding two versions of a plasmid fails, found by testing
  whether the minority differences sit on the same reads, and so does one holding a second,
  different plasmid. A second version at one or two positions is flagged.
- **Every check explains itself.** Each QC check shows the value it measured and its threshold.

![The plasmid map: p15A ori, AmpR and its promoter, lacZα and attB1 on a 6,361 bp circle](docs/images/plasmid-map.png)

![The base-support view: read support for each base, Sanger-style, over the p15A origin](docs/images/base-support.png)

## How well it works

On Oxford Nanopore's public plasmid benchmark (96 designs, each on four flow cells):

| | Exact to the design | All four flow cells, 12 CPUs |
|---|---|---|
| PlasValidate, from the reads alone | **372 of 376** | **20.8 min** |
| EPI2ME wf-clone-validation, given each expected size | 348 of 376 | 5.6 hours |

In brief, the known limits: it is tested on R10.4.1 reads of plasmids grown in E. coli; a
minority under about 15-30% of the molecules can pass; below 60x every sample fails; and a
mixture is failed, not separated. The full results, the clones it misses and why, `hac`
reads and every limit are in [docs/accuracy.md](docs/accuracy.md).

## Run your own copy

Linux or WSL:

```bash
mamba env create -f environment.yml && conda activate plasvalidate
pip install -e ".[web]" && plannotate setupdb
plasvalidate initdb
plasvalidate createuser --email you@lab.org --superuser
plasvalidate serve                     # http://127.0.0.1:8000
```

Redis, storage and the command-line pipeline are in
[docs/running-locally.md](docs/running-locally.md); a public server is in
[docs/deploy.md](docs/deploy.md).

## Documentation

| Page | What's in it |
|---|---|
| [How it works](docs/architecture.md) | the two packages and each pipeline stage |
| [Running your own copy](docs/running-locally.md) | install, Redis, the command line and the tests |
| [Configuration](docs/configuration.md) | the portal's environment variables |
| [Pipeline settings](docs/pipeline-settings.md) | every setting, its command-line flag and its range |
| [Accuracy](docs/accuracy.md) | the benchmark, known limits and related tools |
| [Deploying](docs/deploy.md) | NGINX, systemd, HTTPS and the settings that matter |
| [CHANGELOG](CHANGELOG.md) | every change, with the evidence for it |

## License

Licensed under the **Creative Commons Attribution-NonCommercial 4.0 International Licence
(CC BY-NC 4.0)**. See [LICENSE](LICENSE). For research use only.

Academic, research and educational use is free. Commercial use requires a separate licence;
contact the copyright holder.

Third-party components, meaning the external tools the pipeline invokes as subprocesses, are
listed in [THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md).
