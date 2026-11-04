#!/bin/bash
# The container's command, run inside the activated environment (see the Dockerfile).
#
#   portal [serve options]   the portal and its pipeline workers, listening on every interface
#                            of the container (port 8000), so `docker run -p` can reach it
#   selftest [--portal]      run the bundled sample and check the known result (on-site.md)
#   anything else            run as given: validation-engine ..., plasvalidate ..., bash
set -euo pipefail

if [ "${1:-}" = "portal" ]; then
    shift
    # serve creates the database itself; later options win, so --port or --host may follow.
    exec plasvalidate serve --host 0.0.0.0 --port 8000 "$@"
fi

if [ "${1:-}" = "selftest" ]; then
    shift
    exec plasvalidate-selftest "$@"
fi

if [ "$#" -eq 0 ]; then
    exec validation-engine --help
fi

exec "$@"
