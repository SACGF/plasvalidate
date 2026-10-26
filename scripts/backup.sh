#!/usr/bin/env bash
#
# backup.sh: a nightly, checked copy of the portal's database, kept off the server.
#
#   sudo -u plasvalidate scripts/backup.sh          # from the plasvalidate.backup.timer unit
#
# 1. copies the SQLite database with SQLite's own backup command (safe while the portal runs:
#    WAL mode), 2. checks the copy with PRAGMA integrity_check, 3. compresses it, 4. encrypts it
#    when BACKUP_GPG_RECIPIENT is set, 5. copies it to BACKUP_DEST (rsync, e.g. the lab NAS)
#    when set, and 6. deletes local copies older than BACKUP_KEEP_DAYS. Exits non-zero, so the
#    timer's unit shows failed, when any step fails.
#
# Env (all optional):
#   DATABASE_URL           sqlite:////var/lib/plasvalidate/plasvalidate.db
#   BACKUP_DIR             local folder for the copies   (default: <database dir>/backups)
#   BACKUP_DEST            rsync destination, e.g. nas:/volume1/backups/plasvalidate/
#   BACKUP_GPG_RECIPIENT   encrypt to this gpg key before it leaves the server
#   BACKUP_KEEP_DAYS       days to keep local copies     (default: 30; the privacy page's
#                          results retention: keep copies elsewhere no longer than that)

set -euo pipefail

url="${DATABASE_URL:-sqlite:////var/lib/plasvalidate/plasvalidate.db}"
case "$url" in
  sqlite:*) db="${url#sqlite:///}" ;;
  *) echo "backup.sh: only SQLite is handled here; use pg_dump for PostgreSQL" >&2; exit 2 ;;
esac
dir="${BACKUP_DIR:-$(dirname "$db")/backups}"
keep="${BACKUP_KEEP_DAYS:-30}"
mkdir -p "$dir"
stamp="$(date -u +%Y%m%dT%H%M%SZ)"
copy="$dir/plasvalidate-$stamp.sqlite"

sqlite3 "$db" ".backup '$copy'"
check="$(sqlite3 "$copy" 'PRAGMA integrity_check;')"
if [ "$check" != "ok" ]; then
  echo "backup.sh: the copy failed its integrity check: $check" >&2
  exit 1
fi
gzip -9 "$copy"
out="$copy.gz"
if [ -n "${BACKUP_GPG_RECIPIENT:-}" ]; then
  gpg --batch --yes --encrypt --recipient "$BACKUP_GPG_RECIPIENT" --output "$out.gpg" "$out"
  rm -f "$out"
  out="$out.gpg"
fi
if [ -n "${BACKUP_DEST:-}" ]; then
  rsync -a "$out" "$BACKUP_DEST"
fi
find "$dir" -name 'plasvalidate-*.sqlite.gz*' -mtime +"$keep" -delete
echo "backup.sh: $out ($(du -h "$out" | cut -f1))"
