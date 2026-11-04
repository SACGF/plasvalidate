# syntax=docker/dockerfile:1
#
# PlasValidate in a container: both command lines (validation-engine and plasvalidate), the
# tools at the versions environment.lock.yml pins, a CPU-only Medaka with its models, and
# pLannotate's databases. Build from the repository root (docs/container.md has the rest):
#
#   docker build -t plasvalidate:1.2.5 .
#
# Build arguments (all optional):
#   TORCH_VARIANT    cpu (the default) or cuda: the PyTorch build Medaka runs on
#   TORCH_VERSION    the PyTorch version (2.9.1, the one the tests ran with)
#   CUDA_VERSION     with TORCH_VARIANT=cuda, the CUDA version the solver may assume (12.9)
#   PLANNOTATE_DB    bake (the default) or none: put pLannotate's databases in the image, or
#                    leave them to a one-off `plannotate setupdb` into a volume
#   PLANNOTATE_DATABASE_SHA256
#                    if set, the database archive must have this sha256
#   MEDAKA_MODELS    the Medaka models put in the image (space-separated; empty for none)
#
# The base image's tag is pinned; pin it by digest too once it has been pulled
# (MICROMAMBA_IMAGE=mambaorg/micromamba:2.3.3@sha256:...).

ARG MICROMAMBA_IMAGE=mambaorg/micromamba:2.3.3
FROM ${MICROMAMBA_IMAGE}

ARG TORCH_VARIANT=cpu
ARG TORCH_VERSION=2.9.1
ARG CUDA_VERSION=12.9
ARG PLANNOTATE_DB=bake
ARG PLANNOTATE_DATABASE_SHA256=""
ARG MEDAKA_MODELS="r1041_e82_400bps_bacterial_methylation r1041_e82_400bps_sup_v5.0.0 r1041_e82_400bps_hac_v5.0.0"

LABEL org.opencontainers.image.title="PlasValidate" \
      org.opencontainers.image.description="Plasmid reconstruction and quality control from Oxford Nanopore reads" \
      org.opencontainers.image.source="https://github.com/SACGF/plasvalidate" \
      org.opencontainers.image.url="https://plasvalidate.com" \
      org.opencontainers.image.licenses="CC-BY-NC-4.0" \
      org.opencontainers.image.authors="Ashton Pooley"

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

# 3. Medaka's models, so a polish never needs the network (as deploy.md step 3).
RUN set -eux; \
    if [ -n "$MEDAKA_MODELS" ]; then \
      medaka tools download_models --models $MEDAKA_MODELS; \
    fi

# 4. pLannotate's databases (about 1.2 GB). pLannotate keeps them in its package folder; with
#    PLANNOTATE_DB=none, docs/container.md gives the one-off step that fills a volume instead.
RUN set -eux; \
    case "$PLANNOTATE_DB" in \
      bake) PLANNOTATE_DATABASE_SHA256="$PLANNOTATE_DATABASE_SHA256" plannotate setupdb; \
            plannotate databases > /dev/null ;; \
      none) ;; \
      *)    echo "PLANNOTATE_DB must be bake or none, not '$PLANNOTATE_DB'" >&2; exit 1 ;; \
    esac

COPY --chmod=0755 packaging/docker/entrypoint.sh /usr/local/bin/plasvalidate-container

# The portal's uploads, results, database and annotation cache go in /data (mount a volume
# there). Docker's /dev/shm is 64 MB unless --shm-size raises it, too small for the pipeline's
# scratch files, so they go under /data too; docs/container.md says how to keep them in RAM.
ENV PLASVALIDATE_DATA_DIR=/data \
    PLASVALIDATE_SCRATCH_DIR=/data/scratch \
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
