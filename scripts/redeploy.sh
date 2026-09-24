#!/usr/bin/env bash
#
# redeploy.sh: stop every running PlasValidate process, pull the latest code, and
# restart the service cleanly. Fixes the "a stale worker in the wrong environment is
# still draining the queue" class of bug: it guarantees ONE stack, on fresh code.
#
#   ./scripts/redeploy.sh
#
# It does not wait for work in progress: stopping the service kills every barcode that is
# running, and those samples end as errored. Drain the queue first (rq suspend, wait for the
# busy workers, run this, rq resume), and update the environment when a release changes
# pyproject.toml or environment.lock.yml, since this only updates the code. Both are set out
# under "Redeploying" in docs/deploy.md.
#
# Env overrides (all optional):
#   PLASVALIDATE_SERVICE   systemd unit name           (default: plasvalidate)
#   PLASVALIDATE_REPO_DIR  repo checkout               (default: this script's repo)
#   PLASVALIDATE_BRANCH    branch to deploy            (default: current branch)
#
# The whole body runs inside main() so bash parses the entire file up front: a
# git-pull that updates this script mid-run can't corrupt the execution.

set -euo pipefail

SERVICE="${PLASVALIDATE_SERVICE:-plasvalidate}"
REPO_DIR="${PLASVALIDATE_REPO_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
BRANCH="${PLASVALIDATE_BRANCH:-}"

say() { printf '\n\033[1;36m==> %s\033[0m\n' "$*"; }
warn() { printf '\033[1;33m    %s\033[0m\n' "$*"; }

stop_service() {
  say "Stopping systemd service ($SERVICE)"
  if systemctl list-unit-files 2>/dev/null | grep -q "^${SERVICE}.service"; then
    sudo systemctl stop "$SERVICE" || warn "service was not running"
  else
    warn "no systemd unit '$SERVICE' — skipping (manual processes handled below)"
  fi
}

kill_strays() {
  say "Killing any stray PlasValidate processes (manual serve/worker outside systemd)"
  # Specific patterns so this never matches the repo dir or this script itself.
  for pat in 'python.* -m plasvalidate' 'plasvalidate serve' 'plasvalidate worker' \
             'gunicorn.*plasvalidate' 'uvicorn.*plasvalidate'; do
    pkill -f "$pat" 2>/dev/null || true
  done
  sleep 1
  local left
  left="$(pgrep -af 'plasvalidate' | grep -Ev 'redeploy\.sh|pgrep' || true)"
  if [ -n "$left" ]; then
    warn "these plasvalidate processes are still alive (kill them by hand if unexpected):"
    printf '    %s\n' "$left"
  else
    echo "    clean — no plasvalidate processes running."
  fi
}

update_code() {
  say "Updating code in $REPO_DIR"
  cd "$REPO_DIR"
  git fetch --all --prune
  [ -n "$BRANCH" ] && git checkout "$BRANCH"
  if ! git pull --ff-only; then
    warn "git pull --ff-only failed — you have local commits/changes on this checkout."
    warn "Resolve them (git status) and re-run. NOT starting the service on stale code."
    exit 1
  fi
  git --no-pager log -1 --oneline
}

start_service() {
  say "Starting service ($SERVICE)"
  sudo systemctl daemon-reload          # pick up any unit / drop-in / EnvironmentFile edits
  sudo systemctl start "$SERVICE"
  sleep 2
  sudo systemctl --no-pager --full status "$SERVICE" | sed -n '1,12p' || true
  say "Recent logs"
  journalctl -u "$SERVICE" -n 25 --no-pager || true
}

main() {
  stop_service
  kill_strays
  update_code
  start_service
  say "Done."
}

main "$@"
