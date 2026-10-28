#!/usr/bin/env bash
#
# redeploy_requested.sh: run scripts/redeploy.sh because an admin pressed Redeploy on the
# Workers page. Started as root by plasvalidate-redeploy.service when plasvalidate-redeploy.path
# sees the request file the portal leaves; see "Redeploy from the admin page" in docs/deploy.md.
#
#   redeploy_requested.sh REQUEST_FILE STATE_DIR
#
# The request file is in the portal's data directory, which the website can write. So this
# script never reads it, never follows it and writes nothing beside it: it only deletes it (rm
# removes a symlink, not what it points to). Its status (status.json) and output (redeploy.log)
# go to STATE_DIR, which systemd creates (StateDirectory=) owned by root and readable by the
# portal's group, for the Workers page to show.
#
# redeploy.sh runs as the checkout's owner, as when an operator runs it over SSH, and uses that
# user's sudo for the steps that need root (so that user needs sudo without a password). Any
# PLASVALIDATE_* variable set on the unit (Environment=) reaches it.
#
# The whole body runs inside main() so bash parses the entire file up front: the git pull in
# redeploy.sh may update this script while it runs.

set -uo pipefail

main() {
  local request="${1:?usage: redeploy_requested.sh REQUEST_FILE STATE_DIR}"
  local state="${2:?usage: redeploy_requested.sh REQUEST_FILE STATE_DIR}"
  local repo owner home before after started finished rc result
  repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
  rm -f -- "$request"
  owner="$(stat -c %U "$repo")"
  home="$(getent passwd "$owner" | cut -d: -f6)"

  commit() { runuser -u "$owner" -- git -C "$repo" rev-parse --short HEAD 2>/dev/null || true; }
  now() { date -u +%Y-%m-%dT%H:%M:%SZ; }
  write_status() {   # state finished exit after
    local tmp="$state/status.json.tmp"
    printf '{"state": "%s", "started": "%s", "finished": "%s", "exit": %s, "before": "%s", "after": "%s"}\n' \
      "$1" "$started" "$2" "$3" "$before" "$4" > "$tmp" && mv -f -- "$tmp" "$state/status.json"
  }

  mkdir -p -- "$state"
  before="$(commit)"
  started="$(now)"
  write_status running "" null ""
  echo "Redeploy asked for from the Workers page; started $started on $before." > "$state/redeploy.log"
  (cd "$repo" && runuser -u "$owner" -- env HOME="$home" bash "$repo/scripts/redeploy.sh") \
    >> "$state/redeploy.log" 2>&1
  rc=$?
  finished="$(now)"
  after="$(commit)"
  result=done
  [ "$rc" -eq 0 ] || result=failed
  echo "redeploy.sh exited $rc at $finished; the checkout is on ${after:-?}." >> "$state/redeploy.log"
  write_status "$result" "$finished" "$rc" "$after"
  return "$rc"
}

main "$@"
