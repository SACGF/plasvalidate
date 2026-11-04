#!/bin/bash
# The self-test of an installed image, run from the host (docs/on-site.md):
#
#   scripts/onsite_smoke.sh IMAGE [selftest options]        Docker, with no network at all
#   scripts/onsite_smoke.sh --sif FILE [selftest options]   Singularity or Apptainer
#
# IMAGE is a tag or a digest (ghcr.io/sacgf/plasvalidate@sha256:...). The self-test runs the
# bundled sample, checks the known result and starts the portal (--portal is added unless
# --no-portal is given). Exits as the self-test does: 0 passed, 1 a check failed, 2 it could
# not run. Unprivileged Singularity can't take the network away, so only Docker shows that the
# image works offline.
set -euo pipefail

if [ $# -lt 1 ]; then
  sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'
  exit 2
fi
portal=(--portal)
args=()
sif=""
image=""
while [ $# -gt 0 ]; do
  case "$1" in
    --sif) sif=$2; shift ;;
    --no-portal) portal=() ;;
    *) if [ -z "$image" ] && [ -z "$sif" ] && [ "${1#-}" = "$1" ]; then image=$1; else args+=("$1"); fi ;;
  esac
  shift
done

if [ -n "$sif" ]; then
  if command -v singularity >/dev/null; then tool=singularity
  elif command -v apptainer >/dev/null; then tool=apptainer
  else echo "onsite_smoke.sh: neither singularity nor apptainer is installed" >&2; exit 2; fi
  # run: the image's own entry point, which activates the environment
  exec "$tool" run --containall "$sif" selftest "${portal[@]}" "${args[@]}"
fi
[ -n "$image" ] || { echo "onsite_smoke.sh: give an image or --sif FILE" >&2; exit 2; }
exec docker run --rm --network none "$image" selftest "${portal[@]}" "${args[@]}"
