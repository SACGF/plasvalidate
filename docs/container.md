# Container image and Bioconda package

Two ways to install PlasValidate without building a conda environment from
`environment.yml`: a container image with the tools and pLannotate's databases, and a
Bioconda recipe. Neither is published yet.

> **Status.** The image has not been built yet: the Dockerfile is ready, but `docker build`
> has not been run, so treat the `docker` commands below as untested until it has. Its steps
> were run outside Docker with the same micromamba (2.3.3): the lock file installed into an
> empty prefix with the CPU build of PyTorch, the package installed against the lock file's
> pip versions, then the bundled example run through the image's entry script (PASS, 6,361 bp,
> 5 features) and the portal started and answering. The two download steps were not: Medaka's
> models and pLannotate's databases were copied from an existing install instead. The
> Bioconda recipe was built and its tests run locally with conda-build, and passes
> `bioconda-utils lint`; it has not been submitted.

## The container image

### What is in it

- Both command lines: `validation-engine` (the pipeline) and `plasvalidate` (the portal).
- The tools at the versions in `environment.lock.yml`, the ones the tests and the benchmark
  ran with: miniasm, minipolish, Racon, Flye, Medaka, pLannotate (with BLAST+, DIAMOND and
  Infernal), minimap2, samtools, bcftools and Redis, and the lock file's pip versions of the
  Python libraries.
- Medaka on the CPU. PyTorch isn't pinned in the lock file (Medaka brings it in); the image
  pins it to 2.9.1, the version the tests ran with, and takes its CPU build, which is several
  GB smaller than the CUDA one. A GPU build is a build argument away (see
  [A GPU](#a-gpu)).
- Medaka's default model set, the 14 models `validation-engine models fetch --set default`
  installs: the bacterial methylation model, PlasValidate's `--no-bacteria` model, Medaka's
  default and every hac basecaller's own model. `validation-engine models check` lists them.
  Reads from a basecaller model outside the set fetch theirs the first time, which needs the
  network; an `--offline` run stops instead, naming the model.
- pLannotate's databases, unless the image is built without them (see below).
- `LICENSE`, `THIRD-PARTY-NOTICES.md`, `CHANGELOG.md` and the lock file in
  `/opt/conda/share/plasvalidate/`, every conda package's own licence files in
  `/opt/conda/share/plasvalidate/third-party-licences/`, and the list of installed packages
  with their URLs and checksums in `/opt/conda/share/plasvalidate/conda-explicit.txt`.

It runs as the base image's non-root user, `mambauser` (uid 57439). The base image is
`mambaorg/micromamba` (Debian 12, slim).

### Build

From the repository root:

```bash
docker build -t plasvalidate:1.3.0 .
```

The build downloads from Docker Hub (the base image), `conda.anaconda.org` (the tools),
`pypi.org` and `files.pythonhosted.org` (the pip packages), GitHub's release downloads
(pLannotate's databases, about 1.2 GB unpacked) and `raw.githubusercontent.com` (Medaka's
models). Only the files the Dockerfile copies are sent to the build (`.dockerignore`).

| Build argument | Default | What it does |
|---|---|---|
| `TORCH_VARIANT` | `cpu` | `cuda` for a GPU build of PyTorch. |
| `TORCH_VERSION` | `2.9.1` | The PyTorch version, the one the tests ran with. |
| `CUDA_VERSION` | `12.9` | With `cuda`: the CUDA version the solver may assume the host's driver supports. |
| `PLANNOTATE_DB` | `bake` | `none` leaves pLannotate's databases out of the image. |
| `PLANNOTATE_DATABASE_SHA256` | unset | The sha256 the database archive must have. |
| `MEDAKA_SET` | `default` | The Medaka models put in the image: `default` (the 14 above), `all` (every consensus model Medaka knows) or `none`. |
| `MEDAKA_MODELS` | empty | More Medaka models to add to the set, space-separated. |
| `MICROMAMBA_IMAGE` | `mambaorg/micromamba:2.3.3` | The base image. A release pins it by digest, from `packaging/docker/base-image.txt`. |
| `ASSETS` | `download` | `local` installs Medaka's models and pLannotate's databases from the `plv_vendor` build context instead of downloading them (see below). |
| `VERSION` | empty | The release, recorded as the image's `org.opencontainers.image.version` label; the self-test checks `validation-engine --version` against it. |

For example, `docker build --build-arg PLANNOTATE_DB=none -t plasvalidate:1.3.0-nodb .`

**Building without the GitHub hosts (`local` mode).** A release image takes Medaka's models and
pLannotate's databases from a folder instead of downloading them. Fill the folder from an
environment that has them; every file is checked against `packaging/docker/assets.sha256`
(and the databases against pLannotate's own manifest), and the build checks them again before
installing anything, in a step with no network:

```bash
python packaging/docker/vendor_assets.py --env <conda env prefix> --out <vendor folder>
docker build --build-arg ASSETS=local --build-arg VERSION=1.3.1 \
    --build-arg MICROMAMBA_IMAGE="$(cat packaging/docker/base-image.txt)" \
    --build-context plv_vendor=<vendor folder> -t plasvalidate:1.3.1 .
```

The Dockerfile has no `# syntax=` line, which would fetch a frontend image from Docker Hub:
Docker's own frontend (Docker 29.6 here) takes `RUN --mount`, `RUN --network` and
`COPY --chmod`. Not yet confirmed by a build.

### pLannotate's databases: in the image, or in a volume

pLannotate keeps its databases inside its own package folder, not in a path it can be told,
so they either go into the image or into a volume mounted over that folder.

**In the image (the default).** The image works offline the moment it is pulled, every
container has the same databases, and the annotation cache's key (which fingerprints the
databases) stays the same from one container to the next. The cost is about 1.2 GB more image
to build, push and pull, and a new image to update the databases.

**In a volume** (`--build-arg PLANNOTATE_DB=none`). The image is smaller and the databases are
downloaded once per host, into a named volume:

```bash
docker volume create plannotate-db
docker run --rm -v plannotate-db:/opt/conda/lib/python3.10/site-packages/plannotate/data \
    plasvalidate:1.3.0-nodb plannotate setupdb
```

On its first mount an empty named volume is filled with what the image has at that path
(pLannotate's templates and its sample files); `setupdb` adds the databases. Mount the same
volume, at the same path, in every container from then on. A bind mount of a host folder
won't work: it hides the files the image has there instead of copying them.

### Run the pipeline on a reads folder

Mount the run's `fastq_pass` folder (one sub-folder per barcode, as for the
[command line](running-locally.md#command-line)) and a folder for the output:

```bash
mkdir -p results
docker run --rm --init \
    --user "$(id -u):$(id -g)" -e HOME=/tmp \
    -v /data/runs/run42/fastq_pass:/reads:ro \
    -v "$PWD/results":/out \
    plasvalidate:1.3.0 validation-engine -p 4 auto /reads -o /out/run42
```

- `--user` makes the output yours rather than uid 57439's; `HOME=/tmp` gives that user a
  writable home. Without `--user`, the output folder must be writable by uid 57439.
- `-p 4` runs 4 barcodes at a time. The container sees all of the host's cores unless
  `--cpuset-cpus` limits them.
- Sample sheets and designs go in through a mount too:
  `-v "$PWD/sheet.csv":/in/sheet.csv:ro ... --sample-sheet /in/sheet.csv`.
- pLannotate's cache is kept in `~/.cache/plasvalidate/plannotate`, which goes with the
  container. To keep it from run to run, mount a folder and name it:
  `-v "$PWD/annotation-cache":/cache ... auto /reads -o /out/run42 --annotate-cache-dir /cache`.

The bundled example runs without any mount but the output:

```bash
docker run --rm --init --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD/results":/out \
    plasvalidate:1.3.0 validation-engine auto \
    /opt/conda/lib/python3.10/site-packages/plasvalidate/example_data/fastq_pass -o /out/example
```

Every other command runs the same way: `docker run --rm plasvalidate:1.3.0 validation-engine
auto --help`, `... plannotate --version`, or `docker run --rm -it plasvalidate:1.3.0 bash` for
a shell.

### Run the portal

The image's default command, `portal`, runs `plasvalidate serve` on port 8000 of the
container. Its data (uploads, results, the database, the session key and the annotation
cache) is kept in `/data`; put a named volume there so it survives the container:

```bash
docker volume create plasvalidate-data
docker run -d --name plasvalidate --init \
    -p 127.0.0.1:8000:8000 \
    -v plasvalidate-data:/data \
    plasvalidate:1.3.0
docker exec -it plasvalidate plasvalidate createuser --email you@lab.org --superuser
```

Then open `http://127.0.0.1:8000`, sign in and choose **+ New run → Generate example run**.
`docker logs -f plasvalidate` follows the portal's log; `docker stop plasvalidate` stops it
and its pipeline workers. Options after `portal` go to `plasvalidate serve`
(`... plasvalidate:1.3.0 portal --pipeline-workers 4`), and the
[configuration](configuration.md) variables are set with `-e`.

- **Cores.** The portal plans its workers from the cores it may use, which `--cpus` doesn't
  change: limit them with `--cpuset-cpus 0-7` or set `-e PLASVALIDATE_CORES=8`.
- **Memory.** The [deploy guide](deploy.md) gives the memory a server needs; give the container
  at least that (`--memory 16g` for 8 cores).
- **Scratch in RAM.** The pipeline's working files go to `/data/scratch`, because Docker's
  `/dev/shm` is only 64 MB. With memory to spare, `--shm-size 8g -e
  PLASVALIDATE_SCRATCH_DIR=/dev/shm/plasvalidate` keeps them in RAM, as on a server.
- **Redis.** Without `REDIS_URL`, `serve` starts a private Redis inside the container that
  keeps nothing on disk, so a restart empties the queue. Beyond a trial, run Redis with
  persistence in its own container and point the portal at it:

  ```bash
  docker network create plasvalidate
  docker run -d --name plasvalidate-redis --network plasvalidate \
      -v plasvalidate-redis:/data redis:8 redis-server --appendonly yes
  docker run -d --name plasvalidate --init --network plasvalidate \
      -p 127.0.0.1:8000:8000 -v plasvalidate-data:/data \
      -e REDIS_URL=redis://plasvalidate-redis:6379/0 plasvalidate:1.3.0
  ```

- **A public server.** Put NGINX in front, as [deploy.md](deploy.md) describes, and set
  `-e PLASVALIDATE_HTTPS_ONLY=1`. gunicorn trusts `X-Forwarded-For` only from the addresses in
  `FORWARDED_ALLOW_IPS` (`127.0.0.1` by default); a proxy outside the container reaches it
  from the Docker network's gateway, so set that address there.
- A bind-mounted `/data` must be writable by uid 57439.

### A GPU

```bash
docker build --build-arg TORCH_VARIANT=cuda --build-arg CUDA_VERSION=12.9 -t plasvalidate:1.3.0-cuda .
docker run --gpus all ... plasvalidate:1.3.0-cuda
```

This needs the NVIDIA Container Toolkit on the host and a driver that supports
`CUDA_VERSION`. It is untested, and makes the image several GB larger.

### Size

About 4.5 GB unpacked with pLannotate's databases and 3.3 GB without: the environment is
about 3.2 GB (PyTorch's CPU build with MKL is most of it), the databases about 1.2 GB, and the
base image, Medaka's models and the licence files about 0.1 GB. A registry shows the
compressed size, roughly half. These are measured from the environment the Dockerfile
installs, built outside Docker.

### Licences in the image

PlasValidate is CC BY-NC 4.0, and the image carries its `LICENSE` and
`THIRD-PARTY-NOTICES.md`. The image is the kind of bundle `THIRD-PARTY-NOTICES.md` warns about:
it contains copies of the tools, not just instructions to install them. Before an image is
published, these need a decision (none is made here):

- **GPL tools.** minipolish, pLannotate, DIAMOND and GSL are GPL-3.0-or-later, and bcftools is
  GPL as bioconda builds it. Whoever publishes the image distributes their binaries, and the GPL
  asks the distributor to make the corresponding source available. Their licence files are in
  the image, and each package's recipe names its source, but no written offer or source archive
  is included.
- **Medaka** is under the Oxford Nanopore Technologies Public License 1.0, for research
  purposes only.
- **Redis server** is SSPL-1.0 or RSALv2 (as conda-forge packages it); both allow it to be
  passed on unchanged inside the image.
- **pLannotate's databases**, when baked in, are redistributed with the image. They carry
  their sources' own terms (Swiss-Prot, Rfam, FPbase and SnapGene's feature set; see
  pLannotate's documentation). pLannotate publishes the bundle itself, but its terms for passing
  it on have not been checked. The `PLANNOTATE_DB=none` build ships none of them.

## Publishing an image

The release checklist for the image, on the lab workstation, after the release is tagged.
`packaging/docker/release_image.sh VERSION` prints these steps; with `--run` it runs them.
None of it may run until the licence questions above are settled and the network is approved:
the base image comes from Docker Hub (`registry-1.docker.io`, `auth.docker.io`,
`production.cloudflare.docker.com`, once), the tools from `conda.anaconda.org`, `pypi.org` and
`files.pythonhosted.org`, and the push goes to `ghcr.io` with a token that has
`write:packages`.

1. **Pin the base image.** After the approved pull, record its digest in
   `packaging/docker/base-image.txt` (`docker inspect --format '{{index .RepoDigests 0}}'
   mambaorg/micromamba:2.3.3`). The release script refuses to build while it says
   `UNRECORDED`.
2. **Vendor the assets** (`vendor_assets.py`, above). It exits 1 on any file that doesn't
   match `assets.sha256`, and while any model there is still `# pending`: 8 of the 14 were
   never fetched on the machine the hashes were taken on (only 6 were installed). Fetch them
   once, with the network approved (`validation-engine models fetch --set default`), record
   their hashes (`vendor_assets.py --env <env> --out <dir> --record`) and commit
   `assets.sha256`. The image then builds from `validation-engine models fetch --set default
   --from /vendor/medaka` and checks the set with `validation-engine models check`.
3. **Build** `plasvalidate:VERSION` (CPU) and `plasvalidate:VERSION-cuda12.9` (GPU, with
   `--build-arg TORCH_VARIANT=cuda --build-arg CUDA_VERSION=12.9`), both in `local` mode.
4. **Self-test** each with no network: `scripts/onsite_smoke.sh plasvalidate:VERSION`
   ([on-site.md](on-site.md#4-the-self-test)). Required: a failure stops the release.
5. **The regression panel**, conda on the CPU first, then the same in the image with
   `--network none`, expecting no `CHANGED` line; the GPU image against the `gpu` rows.
6. **FBC24981 on the default preset**, conda on the CPU and in the image: the 96 delivered
   sequences' sha256 equal, `qc_summary.tsv` identical, and `score_design.py` on both.
7. **The SIF:** `singularity build plasvalidate_VERSION.sif docker-daemon://plasvalidate:VERSION`,
   its sha256, and the self-test under `singularity run --containall`.
8. **Look inside:** the licence files are there, `docker history`, the size, and no
   `repo.anaconda.com` in `conda-explicit.txt` (the build checks this too).
9. **Push** both images to `ghcr.io/sacgf/plasvalidate` and the SIF to
   `oras://ghcr.io/sacgf/plasvalidate-sif:VERSION`. Check each push by the digest it reports,
   not by pulling.
10. **Record** the digests and the SIF's sha256 here and in the CHANGELOG. The CI job
    `.github/workflows/container-smoke.yml` then runs the self-test on the pushed digest (it is
    switched off until the first image exists: set the repository variable `CONTAINER_SMOKE`
    to `on`).

| Release | CPU image | GPU image | SIF sha256 |
|---|---|---|---|
| none yet | | | |

## The Bioconda recipe

[`packaging/bioconda/meta.yaml`](../packaging/bioconda/meta.yaml) builds a `noarch: python`
package from GitHub's archive of the release tag. It installs both command lines and depends on
the tools and libraries `environment.yml` and `pyproject.toml` name (the portal's included), so
after

```bash
conda install -c conda-forge -c bioconda plasvalidate
plannotate setupdb
```

both command lines work. Its tests import both packages and run each command line's `--help`
and `--version`. It passes `bioconda-utils lint`. It has no `pip check`: Medaka's own package
fails it (it declares pip names conda doesn't use).

To build and test it locally (conda-build in a throwaway environment, with strict channel
priority, as Bioconda builds):

```bash
conda create -p /tmp/cb -c conda-forge --override-channels conda-build
CONDA_CHANNEL_PRIORITY=strict /tmp/cb/bin/conda-build --override-channels \
    -c conda-forge -c bioconda packaging/bioconda
```

The recipe pins the archive's sha256; a new release needs the version and the hash changed
(`curl -sL <url> | sha256sum`).

Before it can go to bioconda-recipes:

- **The repository must be public.** The source URL answers 404 while it is private. The hash
  in the recipe was taken from the same archive fetched with a token (it matches `git archive`
  of the tag byte for byte), and the local test built from that file.
- **The licence.** Bioconda requires a licence that allows the package to be redistributed.
  CC BY-NC 4.0 allows that for non-commercial purposes only, while the package would be served
  from anaconda.org and copied by mirrors, some of them commercial. Bioconda already carries
  research-only software (Medaka, under the Oxford Nanopore Technologies Public License), but
  whether it takes a CC BY-NC package is for its reviewers. Creative Commons itself advises
  against its licences for software. This is not decided here.
- `recipe-maintainers` names AshtonPooley; anyone else who will look after the recipe should
  be added.
