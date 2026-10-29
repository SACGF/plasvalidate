#!/usr/bin/env bash
#
# redeploy.sh: let the running barcodes finish, stop every PlasValidate process, pull the
# latest code, restart the service cleanly and let the queue start again. Fixes the "a stale
# worker in the wrong environment is still draining the queue" class of bug: it guarantees
# ONE stack, on fresh code.
#
#   ./scripts/redeploy.sh          # drain first: running barcodes finish, queued ones wait
#   ./scripts/redeploy.sh --now    # no drain: running barcodes are killed and end as errored
#
# Draining: `plasvalidate drain` suspends the pipeline workers, so each finishes the barcode it
# is on (under a minute or two on the benchmark) and takes nothing new; the site stays up and
# new runs queue. If one is still running after PLASVALIDATE_DRAIN_TIMEOUT seconds, the
# workers are resumed and nothing is stopped. After the restart, once the site answers, the
# workers resume; if it doesn't answer they stay suspended and the script says how to resume.
#
# Uploads: after the drain, new uploads are refused (the page says the portal is being updated)
# and the script waits, up to PLASVALIDATE_UPLOAD_WAIT seconds, for those in progress to go
# quiet, so the stop doesn't cut a file off part-way. New uploads are allowed again once the
# new code answers, or when the script ends any other way (and on their own after 30 minutes).
# An upload still going when the wait ends isn't lost: its page retries for about 2 minutes,
# then offers Resume. --now skips the wait.
#
# This only updates the code. When a release changes pyproject.toml or environment.lock.yml,
# update the environment too; see "Redeploying" in docs/deploy.md.
#
# Env overrides (all optional):
#   PLASVALIDATE_SERVICE        systemd unit name            (default: plasvalidate)
#   PLASVALIDATE_REPO_DIR       repo checkout                (default: this script's repo)
#   PLASVALIDATE_BRANCH         branch to deploy             (default: current branch)
#   PLASVALIDATE_BIN            plasvalidate command         (default: the unit's ExecStart)
#   REDIS_URL                   the queue's Redis            (default: the unit's REDIS_URL)
#   PLASVALIDATE_DRAIN_TIMEOUT  seconds to wait for running barcodes      (default: 1200)
#   PLASVALIDATE_UPLOAD_WAIT    seconds to wait for uploads in progress   (default: 600)
#   PLASVALIDATE_DATA_DIR       the portal's data directory  (default: the unit's, else
#                               /var/lib/plasvalidate)
#   PLASVALIDATE_HEALTH_URL     page that must answer before resuming
#                               (default: http://127.0.0.1:8000/health/ready)
#   DATABASE_URL                the portal's database        (default: the unit's DATABASE_URL)
#
# Regression panel: before anything is drained or stopped, the code about to be deployed is
# checked out into a temporary worktree and scripts/regression/run_regression.py runs on it:
# the bundled sample always, and the panel's public samples when PLASVALIDATE_REGRESSION_DATA
# (the plasmid_2025.04 root) and PLASVALIDATE_REGRESSION_ELP are set. Any change from
# golden.tsv stops the redeploy with the service untouched. PLASVALIDATE_REGRESSION=0 skips it.
#
# After the pull, the service's user must be able to read the checkout: if it can't, read access
# is given back (chmod -R o+rX, as a clone has), and if it still can't, the service isn't started.
#
# Before the new code starts, a SQLite database is snapshotted beside itself as
# db-pre-<commit>.sqlite (the last 5 are kept): the new release may add columns on its first
# start, and a release that has to be rolled back then has the database it ran on.
#
# The whole body runs inside main() so bash parses the entire file up front: a
# git-pull that updates this script mid-run can't corrupt the execution.

set -euo pipefail

SERVICE="${PLASVALIDATE_SERVICE:-plasvalidate}"
REPO_DIR="${PLASVALIDATE_REPO_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
BRANCH="${PLASVALIDATE_BRANCH:-}"
DRAIN_TIMEOUT="${PLASVALIDATE_DRAIN_TIMEOUT:-1200}"
UPLOAD_WAIT="${PLASVALIDATE_UPLOAD_WAIT:-600}"
UPLOADS_PAUSED=0
HEALTH_URL="${PLASVALIDATE_HEALTH_URL:-http://127.0.0.1:8000/health/ready}"
NOW=0
DRAINED=0
PV=""

say() { printf '\n\033[1;36m==> %s\033[0m\n' "$*"; }
warn() { printf '\033[1;33m    %s\033[0m\n' "$*"; }

usage() { sed -n '3,9p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }

# grep reads the whole list: with -q it stopped at the match, systemctl died of SIGPIPE writing
# the rest, and pipefail made a running service look missing, so it was stopped undrained.
service_known() { systemctl list-unit-files 2>/dev/null | grep "^${SERVICE}.service" >/dev/null; }

# The service's own plasvalidate command: an operator's shell usually has no conda env on PATH.
service_plasvalidate() {
  local exe
  exe="$(systemctl show -p ExecStart --value "$SERVICE" 2>/dev/null \
           | sed -n 's/.*path=\([^ ;]*\).*/\1/p' | head -1)"
  if [ -n "$exe" ] && [ -x "$exe" ]; then printf '%s' "$exe"; return; fi
  command -v plasvalidate || true
}

# A variable as the service sees it: its Environment= lines, then its EnvironmentFile=s, which
# systemd lets override them (read with sudo, since the file holds secrets).
service_env() {
  local name="$1" value="" file line
  value="$(systemctl show -p Environment --value "$SERVICE" 2>/dev/null | tr ' ' '\n' \
             | sed -n "s/^${name}=//p" | tail -1)"
  while read -r file; do
    [ -n "$file" ] || continue
    line="$(sudo sed -n "s/^[[:space:]]*\(export[[:space:]]\{1,\}\)\{0,1\}${name}=//p" "$file" \
              2>/dev/null | tail -1)"
    [ -n "$line" ] && value="$(printf '%s' "$line" | sed "s/^[\"']//; s/[\"']\$//")"
  done < <(systemctl show -p EnvironmentFiles --value "$SERVICE" 2>/dev/null \
             | grep -oE '[^ ]+ \(ignore_errors=[a-z]+\)' | awk '{print $1}')
  printf '%s' "$value"
}

# Before anything is drained or stopped: the checkout must fast-forward, or the old code
# would be left stopped while someone sorts it out.
preflight() {
  say "Checking the checkout in $REPO_DIR can be updated"
  cd "$REPO_DIR"
  git fetch --all --prune
  if [ -n "$(git status --porcelain --untracked-files=no)" ]; then
    warn "the checkout has local changes (git status); resolve them and re-run. Nothing was stopped."
    exit 1
  fi
  if [ -z "$BRANCH" ] && ! git merge-base --is-ancestor HEAD '@{u}' 2>/dev/null; then
    warn "HEAD has commits its upstream doesn't, so the pull can't fast-forward; resolve them"
    warn "and re-run. Nothing was stopped."
    exit 1
  fi
}

drain_queue() {
  if [ "$NOW" = 1 ]; then
    say "Not draining (--now): running barcodes will be killed and end as errored"
    return
  fi
  if ! service_known || ! systemctl is-active --quiet "$SERVICE"; then
    say "Service $SERVICE is not running, so there is nothing to drain"
    return
  fi
  if [ -z "$PV" ]; then
    warn "can't find the plasvalidate command (set PLASVALIDATE_BIN), so the queue can't be"
    warn "drained. Re-run with --now to redeploy without draining. Nothing was stopped."
    exit 1
  fi
  say "Draining: running barcodes finish, nothing new starts (up to ${DRAIN_TIMEOUT} s)"
  local rc=0
  REDIS_URL="$REDIS_URL" "$PV" drain --timeout "$DRAIN_TIMEOUT" || rc=$?
  case "$rc" in
    0) DRAINED=1 ;;
    1) warn "a barcode was still running, so nothing was stopped; re-run later, or use --now."
       exit 1 ;;
    3) warn "no workers found in that Redis; set REDIS_URL, or use --now. Nothing was stopped."
       exit 1 ;;
    *) warn "the drain failed (exit $rc); nothing was stopped."
       exit 1 ;;
  esac
}

# New uploads are refused and the ones in progress given time to finish: the stop would cut a
# file off part-way, and a multi-GB file then starts again from its beginning.
wait_for_uploads() {
  [ "$NOW" = 1 ] && return
  if ! service_known || ! systemctl is-active --quiet "$SERVICE"; then return; fi
  [ -n "$PV" ] || return
  say "Refusing new uploads, and waiting for those in progress (up to ${UPLOAD_WAIT} s)"
  if REDIS_URL="$REDIS_URL" "$PV" uploads pause --minutes 30; then UPLOADS_PAUSED=1; fi
  local data owner
  data="${PLASVALIDATE_DATA_DIR:-$(service_env PLASVALIDATE_DATA_DIR)}"
  data="${data:-/var/lib/plasvalidate}"
  owner="$(stat -c %U "$data" 2>/dev/null || echo root)"
  # as the data's owner: the uploads folder is readable by the service alone
  if ! sudo -u "$owner" "$PV" uploads wait --data-dir "$data" --timeout "$UPLOAD_WAIT"; then
    warn "an upload is still in progress; going ahead. Its page retries for about 2 minutes,"
    warn "then offers Resume, which sends only the files that hadn't arrived."
  fi
}

allow_uploads() {
  [ "$UPLOADS_PAUSED" = 1 ] || return 0
  if REDIS_URL="$REDIS_URL" "$PV" uploads resume >/dev/null; then
    UPLOADS_PAUSED=0
  else
    warn "couldn't allow new uploads again; they will be on their own within 30 minutes, or"
    warn "run: REDIS_URL=$(redis_url_shown) $PV uploads resume"
  fi
}

stop_service() {
  say "Stopping systemd service ($SERVICE)"
  if service_known; then
    sudo systemctl stop "$SERVICE" || warn "service was not running"
  else
    warn "no systemd unit '$SERVICE'; skipping (manual processes handled below)"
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
    echo "    clean: no plasvalidate processes running."
  fi
}

# The database, copied with SQLite's own backup command while the service is stopped, before
# the new code can change its schema. PostgreSQL: use pg_dump yourself (said, not done).
snapshot_db() {
  local url path dir sha out
  url="${DATABASE_URL:-$(service_env DATABASE_URL)}"
  url="${url:-sqlite:////var/lib/plasvalidate/plasvalidate.db}"
  case "$url" in
    sqlite:*) path="${url#sqlite:///}" ;;
    *) warn "the database isn't SQLite, so no snapshot was taken: pg_dump it before"
       warn "redeploying if the release changes the schema."
       return ;;
  esac
  if [ ! -f "$path" ]; then
    warn "no database at $path, so no snapshot was taken"
    return
  fi
  dir="$(dirname "$path")"
  sha="$(git -C "$REPO_DIR" rev-parse --short HEAD 2>/dev/null || true)"
  sha="${sha:-unknown}"
  out="$dir/db-pre-${sha}.sqlite"
  say "Snapshotting the database to $out"
  local owner
  owner="$(stat -c %U "$path")"
  sudo -u "$owner" sqlite3 "$path" ".backup '$out'"
  # keep the last 5 snapshots
  { ls -1t "$dir"/db-pre-*.sqlite 2>/dev/null || true; } | tail -n +6 | while read -r old; do
    sudo rm -f "$old"
  done
}

# The incoming code's results must match the regression panel's golden values.
regression_check() {
  if [ "${PLASVALIDATE_REGRESSION:-1}" = 0 ]; then
    warn "regression panel skipped (PLASVALIDATE_REGRESSION=0)"
    return 0
  fi
  local py upstream tmp rc=0
  py="$(dirname "${PV:-/nonexistent}")/python"
  if [ -z "$PV" ] || [ ! -x "$py" ]; then
    warn "regression panel skipped: no python beside the plasvalidate command ($PV)"
    return 0
  fi
  say "Regression panel on the incoming code"
  cd "$REPO_DIR"
  if [ -n "$BRANCH" ]; then upstream="origin/$BRANCH"; else upstream="@{u}"; fi
  git fetch --quiet
  tmp="$(mktemp -d)"
  git worktree add --quiet --detach "$tmp/code" "$upstream"
  local args=(--out "$tmp/work" --threads 2)
  [ -n "${PLASVALIDATE_REGRESSION_DATA:-}" ] && args+=(--data "$PLASVALIDATE_REGRESSION_DATA")
  [ -n "${PLASVALIDATE_REGRESSION_ELP:-}" ] && args+=(--elp "$PLASVALIDATE_REGRESSION_ELP")
  (cd "$tmp/code" && "$py" scripts/regression/run_regression.py "${args[@]}") || rc=$?
  git worktree remove --force "$tmp/code" || true
  rm -rf "$tmp"
  if [ "$rc" != 0 ]; then
    warn "the incoming code changes the regression panel's results (above), so nothing was"
    warn "redeployed. If the change is intended, record it (scripts/regression/README.md) in"
    warn "a commit that explains it; PLASVALIDATE_REGRESSION=0 skips the check."
    exit 1
  fi
}

update_code() {
  say "Updating code in $REPO_DIR"
  cd "$REPO_DIR"
  [ -n "$BRANCH" ] && git checkout "$BRANCH"
  if ! git pull --ff-only; then
    warn "git pull --ff-only failed: you have local commits/changes on this checkout."
    warn "Resolve them (git status) and re-run. NOT starting the service on stale code."
    exit 1
  fi
  git --no-pager log -1 --oneline
  # redeploy_requested.sh reads this line: past it, the old code is gone (the Deploy card says so)
  echo "    the checkout is now on $(git rev-parse --short HEAD 2>/dev/null || echo '?')"
}

# The user the service runs as: its User=, else the owner of its data directory (as for the
# uploads wait). Empty when neither is known.
service_user() {
  local user data
  user="$(systemctl show -p User --value "$SERVICE" 2>/dev/null || true)"
  if [ -z "$user" ]; then
    data="${PLASVALIDATE_DATA_DIR:-$(service_env PLASVALIDATE_DATA_DIR)}"
    user="$(stat -c %U "${data:-/var/lib/plasvalidate}" 2>/dev/null || true)"
  fi
  printf '%s' "$user"
}

# The first file or folder of the checkout (outside .git) USER can't read, or the checkout
# itself when USER can't look in it at all; empty when every one is readable. From / so find
# doesn't trip over a working directory USER can't enter.
unreadable_by() {
  local out rc=0
  out="$(cd / && sudo -u "$1" find "$REPO_DIR" -path "$REPO_DIR/.git" -prune -o \
           \( ! -readable -o -type d ! -executable \) -print -quit 2>/dev/null)" || rc=$?
  if [ -z "$out" ] && [ "$rc" != 0 ]; then out="$REPO_DIR"; fi
  printf '%s' "$out"
}

# A pull writes the files it changes with the puller's umask. Under a strict one (the redeploy
# unit's UMask=0027, in 1.2.2) the service's user couldn't read the new code and the site
# didn't start (PermissionError importing validation_engine). A clone is readable by everyone,
# so give the checkout that back; if the user still can't read it, don't start the service.
check_readable() {
  local user bad
  user="$(service_user)"
  if [ -z "$user" ] || [ "$user" = root ]; then return 0; fi
  say "Checking $user can read the code"
  bad="$(unreadable_by "$user")"
  if [ -z "$bad" ]; then echo "    yes."; return 0; fi
  warn "$user can't read $bad after the pull; giving the checkout read access for"
  warn "everyone again (chmod -R o+rX $REPO_DIR), as a clone has"
  chmod -R o+rX "$REPO_DIR" 2>/dev/null || sudo chmod -R o+rX "$REPO_DIR" || true
  bad="$(unreadable_by "$user")"
  if [ -n "$bad" ]; then
    warn "$user still can't read $bad, so the service would fail to start on this code."
    warn "NOT starting the service: give $user read access to $REPO_DIR, then re-run."
    exit 1
  fi
  echo "    $user can read it now."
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

# Resume only once the new code answers: a broken release then holds the queue instead of
# failing every barcode in it.
resume_queue() {
  say "Waiting for $HEALTH_URL to answer"
  local ok=0 i
  for i in $(seq 1 30); do
    if curl -fsS -o /dev/null --max-time 5 "$HEALTH_URL" 2>/dev/null; then ok=1; break; fi
    sleep 2
  done
  if [ "$ok" != 1 ]; then
    warn "the site is not answering, so the pipeline workers stay suspended and queued"
    warn "barcodes wait. Fix it, then run: REDIS_URL=$(redis_url_shown) $PV resume"
    exit 1
  fi
  allow_uploads
  if [ -n "$PV" ]; then
    REDIS_URL="$REDIS_URL" "$PV" resume
  else
    warn "can't find the plasvalidate command to resume the queue; run 'plasvalidate resume'."
  fi
  DRAINED=0
}

# REDIS_URL for a message, with any password masked.
redis_url_shown() { printf '%s' "$REDIS_URL" | sed -E 's#(://[^:/@]*:)[^@]*@#\1***@#'; }

on_exit() {
  allow_uploads
  if [ "$DRAINED" = 1 ]; then
    warn "stopped after draining: the pipeline workers are still suspended. Once the site is"
    warn "up, run: REDIS_URL=$(redis_url_shown) $PV resume"
  fi
}

main() {
  while [ $# -gt 0 ]; do
    case "$1" in
      --now) NOW=1 ;;
      -h|--help) usage; exit 0 ;;
      *) warn "unknown option: $1"; usage; exit 2 ;;
    esac
    shift
  done
  PV="${PLASVALIDATE_BIN:-$(service_plasvalidate)}"
  REDIS_URL="${REDIS_URL:-$(service_env REDIS_URL)}"
  REDIS_URL="${REDIS_URL:-redis://127.0.0.1:6379/0}"
  trap on_exit EXIT

  preflight
  regression_check
  drain_queue
  wait_for_uploads
  stop_service
  kill_strays
  snapshot_db
  update_code
  check_readable
  start_service
  resume_queue
  say "Done."
}

main "$@"
