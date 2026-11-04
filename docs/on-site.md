# Running PlasValidate on site

How a site installs PlasValidate from the published image, proves the install works, and runs
it with the network off: from the download to the first verdict.

> **Status.** No image has been published yet: building and pushing one waits on the licence
> questions in [container.md](container.md#licences-in-the-image) and on network approval.
> The self-test below has been run on a host with the conda environment (all checks pass,
> the portal included); inside an image it has not run yet. The digests on this page are
> placeholders until the first release image is pushed.

## 1. What "supported" means

- **A tagged image that passes the self-test**, on the site's own machine, after every install
  or update (step 4). An image that fails it is not a supported install.
- **The data it was measured on:** Oxford Nanopore R10.4.1 reads of plasmids grown in E. coli.
  The limits, including the smallest share of a second plasmid or a second version that is
  detected, are in [accuracy.md](accuracy.md#known-limits). Other chemistries and hosts are
  untested.

## 2. What the site needs

- Linux on x86_64, with Docker (or Singularity or Apptainer, for the SIF).
- For the portal, 8 cores and 16 GB of memory, as the [deploy guide](deploy.md) sizes a
  server; a command-line run of a few barcodes needs less.
- Disk: about 4.5 GB for the image, and about 1 GB per flow cell of reads, with room for its
  results.

## 3. Getting the image

Pull it by its digest, which names one exact image, rather than by its tag:

```bash
docker pull ghcr.io/sacgf/plasvalidate@sha256:<digest from the release notes>
```

The GPU build is the same with the `-cuda12.9` image's digest.

**With no network on the machine itself**, fetch it elsewhere and carry it across:

```bash
# on a machine with the network
docker pull ghcr.io/sacgf/plasvalidate@sha256:<digest>
docker save ghcr.io/sacgf/plasvalidate@sha256:<digest> | zstd > plasvalidate.tar.zst
# on the site's machine
zstd -dc plasvalidate.tar.zst | docker load
```

**Or the Singularity image:** copy `plasvalidate_<version>.sif` (from
`oras://ghcr.io/sacgf/plasvalidate-sif:<version>`) and check it against the sha256 in the
release notes:

```bash
sha256sum plasvalidate_1.3.1.sif
```

## 4. The self-test

```bash
scripts/onsite_smoke.sh ghcr.io/sacgf/plasvalidate@sha256:<digest>
scripts/onsite_smoke.sh --sif plasvalidate_1.3.1.sif
```

or, without the checkout, `docker run --rm --network none <image> selftest --portal`. It runs
the bundled sample through the pipeline with no network and checks, one line each:

- the verdict is PASS, the sequence 6,361 bp, and its sha256 the known one (the same on CPU
  and GPU);
- at least one feature was annotated, so pLannotate's databases are in the image and work;
- no Medaka model was downloaded;
- `validation-engine --version` is the image's own version;
- the portal starts, with its own Redis, and `/health/ready` answers.

It takes 1 to 2 minutes. It exits 0 when every check passes, 1 when one fails and 2 when it
could not run; keep its output with the install record. Singularity can't take the network
away without root, so only the Docker run shows the image working offline.

## 5. Running it

**The pipeline on a run's reads**, as in [container.md](container.md#run-the-pipeline-on-a-reads-folder):

```bash
docker run --rm --init --network none \
    --user "$(id -u):$(id -g)" -e HOME=/tmp \
    -v /data/runs/run42/fastq_pass:/reads:ro -v "$PWD/results":/out \
    ghcr.io/sacgf/plasvalidate@sha256:<digest> validation-engine -p 4 auto /reads -o /out/run42
```

**The portal** keeps its data in a volume at `/data`, as in
[container.md](container.md#run-the-portal). For more than a trial, run Redis with persistence
in its own container, put NGINX with TLS in front ([deploy.md](deploy.md)), and set
`PLASVALIDATE_HTTPS_ONLY=1`. Create the first account with
`docker exec -it plasvalidate plasvalidate createuser --email you@lab.org --superuser`.

## 6. With the network off

- **Medaka's models**: the image carries the default set, the 14 models of `validation-engine
  models fetch --set default` (the bacterial methylation model, the `--no-bacteria` model,
  Medaka's default and every hac basecaller's own model); `validation-engine models check`
  lists them. Reads from a basecaller model outside the set need its model: run with
  `--offline` (or `PLASVALIDATE_OFFLINE=1`) and such a run stops at the start, naming the
  model, instead of Medaka trying to download it. To add one, copy its
  `*_model_pt.tar.gz` file in and run `validation-engine models fetch --model NAME --from DIR`.
- **pLannotate's databases** are in the image.
- **The plasmid map** in a report carries its drawing library (BokehJS) inside it, so it
  opens with no network.
- **GitHub sign-in and mail** stay off unless they are set up ([configuration.md](configuration.md));
  neither is needed. Without mail the portal offers a browser notification instead.

## 7. How long things are kept

Counted from when a run's last sample finishes ([configuration.md](configuration.md)):

| What | Default |
|---|---|
| Signed-in results | 30 days (`PLASVALIDATE_RETENTION_DAYS`) |
| Signed-in raw reads, kept for re-runs | 168 hours (`PLASVALIDATE_INPUT_RETENTION_HOURS`) |
| No-login results | 7 days (`PLASVALIDATE_ANON_RETENTION_DAYS`) |
| No-login raw reads | 24 hours (`PLASVALIDATE_ANON_INPUT_RETENTION_HOURS`) |

Set them with `-e` on the portal's container.

## 8. Backups

Everything the portal needs to come back is in `/data`, and the database is the part that
can't be made again. The image has no `sqlite3` command (so `scripts/backup.sh` doesn't run
inside it), but Python's own SQLite backup is safe while the portal runs. Nightly, from the
host:

```bash
docker exec plasvalidate python -c "import sqlite3, time; \
d = sqlite3.connect(time.strftime('/data/backups/plasvalidate-%Y%m%d.db')); \
sqlite3.connect('/data/plasvalidate.db').backup(d); \
print(d.execute('PRAGMA integrity_check').fetchone()[0])"
```

(make `/data/backups` once with `docker exec plasvalidate mkdir -p /data/backups`). It prints
`ok` when the copy is sound. Compress, encrypt and move the copies off the machine from the
host, as `scripts/backup.sh` does on a server ([deploy.md](deploy.md#backups)).

## 9. Updating

1. Back up (step 8).
2. Pull the new release by its digest.
3. Run the self-test on it (step 4). Don't switch over if it fails.
4. Stop the old container and start the new one on the same `/data` volume. The database is
   updated on start-up.
5. Keep the old image until the new one has run for a while: going back is starting the old
   image on the same volume, with the backup from step 1 if the database was changed.
