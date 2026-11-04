#
# PlasValidate in a container: both command lines (validation-engine and plasvalidate), the
# tools at the versions environment.lock.yml pins, a CPU-only Medaka with its models, and
# pLannotate's databases. Build from the repository root (docs/container.md has the rest):
#
#   docker build -t plasvalidate:1.3.1 .
#
# A release is built in `local` mode, with the models and databases from a folder that
# packaging/docker/vendor_assets.py filled and checked, so the build needs no GitHub host:
#
#   docker build --build-arg ASSETS=local --build-arg VERSION=1.3.1 \
#       --build-arg MICROMAMBA_IMAGE="$(cat packaging/docker/base-image.txt)" \
#       --build-context plv_vendor=<vendor folder> -t plasvalidate:1.3.1 .
#
# Build arguments (all optional):
#   ASSETS           download (the default) or local: fetch Medaka's models and pLannotate's
#                    databases while building, or install them from the plv_vendor build
#                    context, checked against packaging/docker/assets.sha256, with no network
#   VERSION          the release, recorded as the image's version label and checked by the
#                    self-test (empty: not recorded)
#   TORCH_VARIANT    cpu (the default) or cuda: the PyTorch build Medaka runs on
#   TORCH_VERSION    the PyTorch version (2.9.1, the one the tests ran with)
#   CUDA_VERSION     with TORCH_VARIANT=cuda, the CUDA version the solver may assume (12.9)
#   PLANNOTATE_DB    bake (the default) or none: put pLannotate's databases in the image, or
#                    leave them to a one-off `plannotate setupdb` into a volume
#   PLANNOTATE_DATABASE_SHA256
#                    if set, the database archive must have this sha256 (download mode)
#   MEDAKA_SET       the Medaka models put in the image: default (the 14 of `validation-engine
#                    models fetch --set default`), all (every consensus model), or none
#   MEDAKA_MODELS    more Medaka models to add to the set (space-separated)
#
# The base image's tag is pinned here; a release pins it by digest as well, from
# packaging/docker/base-image.txt (MICROMAMBA_IMAGE=mambaorg/micromamba:2.3.3@sha256:...).
# No `# syntax=` line: it would pull a Dockerfile frontend image from Docker Hub. Docker's
# built-in frontend takes RUN --mount, RUN --network and COPY --chmod.

ARG MICROMAMBA_IMAGE=mambaorg/micromamba:2.3.3

# Empty unless the build is given `--build-context plv_vendor=<dir>` (ASSETS=local).
FROM scratch AS plv_vendor

FROM ${MICROMAMBA_IMAGE}

ARG ASSETS=download
ARG VERSION=""
ARG TORCH_VARIANT=cpu
ARG TORCH_VERSION=2.9.1
ARG CUDA_VERSION=12.9
ARG PLANNOTATE_DB=bake
ARG PLANNOTATE_DATABASE_SHA256=""
ARG MEDAKA_SET=default
ARG MEDAKA_MODELS=""

LABEL org.opencontainers.image.title="PlasValidate" \
      org.opencontainers.image.description="Plasmid reconstruction and quality control from Oxford Nanopore reads" \
      org.opencontainers.image.source="https://github.com/SACGF/plasvalidate" \
      org.opencontainers.image.url="https://plasvalidate.com" \
      org.opencontainers.image.licenses="CC-BY-NC-4.0" \
      org.opencontainers.image.authors="Ashton Pooley" \
      org.opencontainers.image.version="${VERSION}"

# The base image runs as its non-root user, mambauser (uid 57439), who owns /opt/conda.
# Everything below is installed as that user; only the step that makes /data runs as root.

# 1. The tools, from the lock file: the same conda and pip versions the tests and the benchmark
#    ran with. PyTorch isn't in the lock file (Medaka brings it): it is pinned here to the
#    version the tests ran with, and the variant picks its build.
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.lock.yml /tmp/build/environment.lock.yml
RUN set -eux; \
    case "$TORCH_VARIANT" in \
      cpu)  torch="pytorch=$TORCH_VERSION=cpu*" ;; \
      cuda) torch="pytorch=$TORCH_VERSION=*cuda*"; export CONDA_OVERRIDE_CUDA="$CUDA_VERSION" ;; \
      *)    echo "TORCH_VARIANT must be cpu or cuda, not '$TORCH_VARIANT'" >&2; exit 1 ;; \
    esac; \
    micromamba install -y -n base -f /tmp/build/environment.lock.yml "$torch"; \
    # Each conda package's own licence files, kept before the package cache is cleaned
    # (several of the tools are GPL; their licences travel with the image).
    lic=/opt/conda/share/plasvalidate/third-party-licences; \
    mkdir -p "$lic"; \
    for d in /opt/conda/pkgs/*/info/licenses; do \
      [ -d "$d" ] || continue; \
      name="$(basename "$(dirname "$(dirname "$d")")")"; \
      cp -r "$d" "$lic/$name"; \
    done; \
    # What was installed, with each package's URL and checksum.
    micromamba env export -n base --explicit --md5 > /opt/conda/share/plasvalidate/conda-explicit.txt; \
    # Nothing from Anaconda's own channels: the lock file says nodefaults.
    ! grep -q repo.anaconda.com /opt/conda/share/plasvalidate/conda-explicit.txt; \
    micromamba clean --all --yes

# Every RUN from here runs inside the activated environment.
ARG MAMBA_DOCKERFILE_ACTIVATE=1

# 2. PlasValidate itself, from the build context, against the lock file's pip versions so
#    pip changes nothing the step above installed.
COPY --chown=$MAMBA_USER:$MAMBA_USER pyproject.toml MANIFEST.in README.md LICENSE THIRD-PARTY-NOTICES.md CHANGELOG.md environment.yml /tmp/build/src/
COPY --chown=$MAMBA_USER:$MAMBA_USER scripts/lock_constraints.py /tmp/build/src/scripts/
COPY --chown=$MAMBA_USER:$MAMBA_USER validation_engine /tmp/build/src/validation_engine
COPY --chown=$MAMBA_USER:$MAMBA_USER plasvalidate /tmp/build/src/plasvalidate
RUN set -eux; \
    cd /tmp/build/src; \
    python scripts/lock_constraints.py /tmp/build/environment.lock.yml > /tmp/build/constraints.txt; \
    pip install --no-cache-dir -c /tmp/build/constraints.txt ".[web,genbank]"; \
    # Not `pip check`: Medaka's conda package declares pip names conda doesn't use (ont-mappy,
    # ont-parasail) and a pysam ceiling its conda package does not keep. Import what
    # PlasValidate imports instead.
    python -c "import mappy, numpy, pyabpoa, edlib, isal, Bio, fastapi, gunicorn, uvicorn, sqlalchemy, rq, redis, authlib, zipstream, medaka, plannotate"; \
    # The notices ship with the image (LICENSE points readers to them); pip also puts both
    # in the package's .dist-info/licenses.
    install -m 0644 LICENSE THIRD-PARTY-NOTICES.md CHANGELOG.md /tmp/build/environment.lock.yml \
        /opt/conda/share/plasvalidate/; \
    cd /; rm -rf /tmp/build; \
    validation-engine --version; plasvalidate --version

# 3. Medaka's models, so a polish never needs the network (as deploy.md step 3), and
# 4. pLannotate's databases (about 1.2 GB). pLannotate keeps them in its package folder; with
#    PLANNOTATE_DB=none, docs/container.md gives the one-off step that fills a volume instead.
#    ASSETS=download fetches both here; ASSETS=local installs them in the next step instead.
RUN set -eux; \
    case "$ASSETS" in download|local) ;; \
      *) echo "ASSETS must be download or local, not '$ASSETS'" >&2; exit 1 ;; esac; \
    case "$PLANNOTATE_DB" in bake|none) ;; \
      *) echo "PLANNOTATE_DB must be bake or none, not '$PLANNOTATE_DB'" >&2; exit 1 ;; esac; \
    case "$MEDAKA_SET" in default|all|none) ;; \
      *) echo "MEDAKA_SET must be default, all or none, not '$MEDAKA_SET'" >&2; exit 1 ;; esac; \
    extra=""; for m in $MEDAKA_MODELS; do extra="$extra --model $m"; done; \
    if [ "$ASSETS" = download ]; then \
      if [ "$MEDAKA_SET" != none ]; then \
        validation-engine models fetch --set "$MEDAKA_SET" $extra; \
        validation-engine models check --set "$MEDAKA_SET" $extra; \
      fi; \
      if [ "$PLANNOTATE_DB" = bake ]; then \
        PLANNOTATE_DATABASE_SHA256="$PLANNOTATE_DATABASE_SHA256" plannotate setupdb; \
        plannotate databases > /dev/null; \
      fi; \
    fi

# The same, for a release: from the plv_vendor build context, every file checked against
# assets.sha256 first, and no network at all.
COPY packaging/docker/assets.sha256 /tmp/assets.sha256
RUN --network=none --mount=type=bind,from=plv_vendor,target=/vendor \
    set -eux; \
    if [ "$ASSETS" = local ]; then \
      cd /vendor; \
      sha256sum --strict -c /tmp/assets.sha256; \
      sp="$(python -c 'import importlib.util as u; print(u.find_spec("plannotate").submodule_search_locations[0].rsplit("/", 1)[0])')"; \
      extra=""; for m in $MEDAKA_MODELS; do extra="$extra --model $m"; done; \
      if [ "$MEDAKA_SET" != none ]; then \
        validation-engine models fetch --set "$MEDAKA_SET" $extra --from /vendor/medaka; \
        validation-engine models check --set "$MEDAKA_SET" $extra; \
      fi; \
      if [ "$PLANNOTATE_DB" = bake ]; then \
        for d in BLAST_dbs diamond_dbs infernal_dbs; do \
          install -d "$sp/plannotate/data/$d"; \
          install -m 0644 plannotate/$d/* "$sp/plannotate/data/$d/"; \
        done; \
        install -m 0644 plannotate/database-manifest.json "$sp/plannotate/data/"; \
        python -c "from plannotate import _package_data as p; d = p.get_data_directory(); p._validate_database_tree(d); p._validate_database_manifest(d)"; \
        plannotate databases > /dev/null; \
      fi; \
    fi; \
    rm -f /tmp/assets.sha256

COPY --chmod=0755 packaging/docker/entrypoint.sh /usr/local/bin/plasvalidate-container
# The self-test (docs/on-site.md).
COPY --chmod=0755 packaging/docker/selftest.py /usr/local/bin/plasvalidate-selftest

# The portal's uploads, results, database and annotation cache go in /data (mount a volume
# there). Docker's /dev/shm is 64 MB unless --shm-size raises it, too small for the pipeline's
# scratch files, so they go under /data too; docs/container.md says how to keep them in RAM.
ENV PLASVALIDATE_DATA_DIR=/data \
    PLASVALIDATE_SCRATCH_DIR=/data/scratch \
    PLASVALIDATE_IMAGE_VERSION=${VERSION} \
    PYTHONUNBUFFERED=1
USER root
RUN install -d -o "$MAMBA_USER" -g "$MAMBA_USER" -m 0750 /data
USER $MAMBA_USER
# Not /data: a container run with --user (another uid, for output the host user owns) must
# be able to enter its working directory.
WORKDIR /tmp
EXPOSE 8000

# _entrypoint.sh (the base image's) activates the environment; plasvalidate-container runs the
# portal for `portal` and any other command as given (validation-engine, plasvalidate, bash).
ENTRYPOINT ["/usr/local/bin/_entrypoint.sh", "/usr/local/bin/plasvalidate-container"]
CMD ["portal"]
