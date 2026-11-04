#!/bin/bash
# Build, check and publish a release's images: the CPU and CUDA images and a Singularity SIF,
# in `local` mode (models and databases from a checked vendor folder, so no GitHub host is
# needed). docs/container.md, "Publishing an image", is the checklist this follows.
#
#   packaging/docker/release_image.sh VERSION [--run] [--step STEP]
#
# Without --run it only prints the commands. Steps, in order (default: all):
#   check     the base image is pinned by digest (packaging/docker/base-image.txt) and every
#             model in assets.sha256 has its hash recorded
#   vendor    copy and check Medaka's models and pLannotate's databases (vendor_assets.py)
#   build     the CPU image plasvalidate:VERSION and the GPU image plasvalidate:VERSION-cuda12.9
#   selftest  the self-test in both, with no network (scripts/onsite_smoke.sh)
#   sif       plasvalidate_VERSION.sif from the CPU image, its sha256, and its self-test
#   push      both images to the registry and the SIF through ORAS; prints the digests to
#             record in docs/container.md and the CHANGELOG
#
# The network each step needs: build pulls the base image from Docker Hub (once) and the tools
# from conda.anaconda.org, pypi.org and files.pythonhosted.org; push needs ghcr.io and a token
# with write:packages. Neither may run until the director has approved it and the licence
# questions in docs/container.md are settled.
#
# Environment:
#   PV_ENV       the conda environment the assets are copied from (vendor)
#   PV_VENDOR    the vendor folder (default: $HOME/pv_vendor/VERSION)
#   PV_REGISTRY  where images go (default: ghcr.io/sacgf)
#   CUDA_TAG     the CUDA version of the GPU image (default: 12.9)
set -euo pipefail

usage() { awk 'NR > 1 && /^#/ { sub(/^# ?/, ""); print; next } NR > 1 { exit }' "$0"; exit 2; }
[ $# -ge 1 ] || usage
VERSION=$1; shift
RUN=0; STEP=all
while [ $# -gt 0 ]; do
  case "$1" in
    --run) RUN=1 ;;
    --step) STEP=$2; shift ;;
    -h|--help) usage ;;
    *) echo "release_image.sh: unknown argument $1" >&2; exit 2 ;;
  esac
  shift
done
case "$VERSION" in
  [0-9]*.[0-9]*.[0-9]*) ;;
  *) echo "release_image.sh: VERSION must look like 1.3.1, not '$VERSION'" >&2; exit 2 ;;
esac

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
VENDOR="${PV_VENDOR:-$HOME/pv_vendor/$VERSION}"
REGISTRY="${PV_REGISTRY:-ghcr.io/sacgf}"
CUDA_TAG="${CUDA_TAG:-12.9}"
BASE="$(head -1 "$ROOT/packaging/docker/base-image.txt")"
CPU="plasvalidate:$VERSION"
GPU="plasvalidate:$VERSION-cuda$CUDA_TAG"
SIF="plasvalidate_$VERSION.sif"

do_() {                       # print a command; run it with --run
  printf '+ %s\n' "$*"
  if [ "$RUN" = 1 ]; then "$@"; fi
}
want() { [ "$STEP" = all ] || [ "$STEP" = "$1" ]; }

if want check; then
  case "$BASE" in
    *@sha256:[0-9a-f]*) ;;
    *) echo "release_image.sh: the base image isn't pinned by digest yet ($BASE)." >&2
       echo "  After the approved pull, record it in packaging/docker/base-image.txt:" >&2
       echo "  docker inspect --format '{{index .RepoDigests 0}}' mambaorg/micromamba:2.3.3" >&2
       [ "$RUN" = 1 ] && exit 1 ;;
  esac
  if grep -q '^# pending' "$ROOT/packaging/docker/assets.sha256"; then
    echo "release_image.sh: Medaka models in assets.sha256 are still pending (no hash yet):" >&2
    grep '^# pending' "$ROOT/packaging/docker/assets.sha256" | sed 's/^# pending */  /' >&2
    echo "  fetch them (validation-engine models fetch --set default), then" >&2
    echo "  vendor_assets.py --env <env> --out <dir> --record" >&2
    [ "$RUN" = 1 ] && exit 1
  fi
fi

if want vendor; then
  [ -n "${PV_ENV:-}" ] || { echo "release_image.sh: set PV_ENV to the conda environment" >&2;
                             [ "$RUN" = 1 ] && exit 2; }
  do_ python "$ROOT/packaging/docker/vendor_assets.py" --env "${PV_ENV:-<conda env>}" --out "$VENDOR"
fi

build_args=(--build-arg ASSETS=local --build-arg "VERSION=$VERSION"
            --build-arg "MICROMAMBA_IMAGE=$BASE" --build-context "plv_vendor=$VENDOR")
if want build; then
  do_ docker build "${build_args[@]}" -t "$CPU" "$ROOT"
  do_ docker build "${build_args[@]}" --build-arg TORCH_VARIANT=cuda \
      --build-arg "CUDA_VERSION=$CUDA_TAG" -t "$GPU" "$ROOT"
fi

if want selftest; then
  do_ "$ROOT/scripts/onsite_smoke.sh" "$CPU"
  do_ "$ROOT/scripts/onsite_smoke.sh" "$GPU"
fi

if want sif; then
  do_ singularity build "$SIF" "docker-daemon://$CPU"
  do_ sha256sum "$SIF"
  do_ "$ROOT/scripts/onsite_smoke.sh" --sif "$SIF"
fi

if want push; then
  for img in "$CPU" "$GPU"; do
    do_ docker tag "$img" "$REGISTRY/$img"
    do_ docker push "$REGISTRY/$img"
    do_ docker inspect --format '{{index .RepoDigests 0}}' "$REGISTRY/$img"
  done
  do_ singularity push "$SIF" "oras://$REGISTRY/plasvalidate-sif:$VERSION"
  echo "Record the digests above in docs/container.md and the CHANGELOG."
fi
[ "$RUN" = 1 ] || echo "(printed only: add --run to run them)"
