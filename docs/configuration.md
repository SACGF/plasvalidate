# Configuration

The portal is configured through environment variables. All are optional and have working
defaults.

| Variable | Purpose | Default |
|---|---|---|
| `PLASVALIDATE_DATA_DIR` | persistent storage (uploads, deliverables, database) | `data/plasvalidate` |
| `PLASVALIDATE_SCRATCH_DIR` | transient pipeline scratch | tmpfs (`/dev/shm`) if present |
| `DATABASE_URL` | SQLite or PostgreSQL | SQLite in the data dir |
| `REDIS_URL` | job-queue broker | `redis://127.0.0.1:6379/0` |
| `PLASVALIDATE_SECRET_KEY` | session-cookie signing key | generated and persisted per data dir |
| `PLASVALIDATE_CORES` | total cores to plan against | auto-detected |
| `PLASVALIDATE_WEB_WORKERS` / `_PIPELINE_WORKERS` / `_PIPELINE_THREADS` | resource split | 2 / remainder / 1 |
| `PLASVALIDATE_AUTH_BACKEND` | `local` \| `ldap` \| `oauth` | `local` |
| `PLASVALIDATE_HTTPS_ONLY` | mark the session cookie `Secure` and send Strict-Transport-Security | off |
| `PLASVALIDATE_HSTS_MAX_AGE` | Strict-Transport-Security max-age (seconds), only with `PLASVALIDATE_HTTPS_ONLY` | 86400 |
| `PLASVALIDATE_BASE_URL` | scheme and host for the GitHub sign-in callback, behind a proxy that rewrites them | from the request |
| `PLASVALIDATE_MAX_RUN_GB` | per-run upload cap | 20 |
| `PLASVALIDATE_MAX_ANON_RUN_GB` | no-login upload cap, per client across its open uploads | 5 |
| `PLASVALIDATE_MAX_ANON_BARCODES` | barcodes in one no-login run | 96 |
| `PLASVALIDATE_USER_QUOTA_BYTES` | per-user storage quota | 50 GB |
| `PLASVALIDATE_MAX_DISK_PCT` | pause signed-in uploads above this % full | 90 |
| `PLASVALIDATE_ANON_MAX_DISK_PCT` | pause no-login uploads above this % full (the sample run stays on) | 75 |
| `PLASVALIDATE_RETENTION_DAYS` | retain a signed-in user's results for this many days | 30 |
| `PLASVALIDATE_INPUT_RETENTION_HOURS` | retain a signed-in user's raw reads for this many hours | 168 |
| `PLASVALIDATE_ANON_RETENTION_DAYS` | retain a no-login run's results for this many days | 7 |
| `PLASVALIDATE_ANON_INPUT_RETENTION_HOURS` | retain a no-login run's raw reads for this many hours | 24 |
| `PLASVALIDATE_LOGIN_MAX_ATTEMPTS` / `_LOGIN_WINDOW_SECONDS` | failed-login lockout | 3 / 24h |
| `PLASVALIDATE_REGISTER_MAX_PER_IP` / `_REGISTER_WINDOW_SECONDS` | accounts one client (an IPv4 address, or an IPv6 /64) can create; `0` turns the limit off | 5 / 24h |
| `PLASVALIDATE_ANNOTATE_CACHE` | copy an already-annotated plasmid's annotation from a cache (`0` turns it off) | on |
| `PLASVALIDATE_ANNOTATE_CACHE_DIR` | where the annotation cache lives | `cache/plannotate` in the data dir |
| `PLASVALIDATE_ANNOTATE_CACHE_GB` | annotation cache size cap, least recently used entries first | 2 |
| `PLASVALIDATE_ANNOTATE_CACHE_DAYS` | drop annotation cache entries unused this long | the longer result retention (30) |
| `PLASVALIDATE_ANNOTATE_CACHE_PER_USER` | one annotation cache per user instead of one shared | off |

Additional tuning variables (`PLASVALIDATE_JOB_TIMEOUT`, how long a barcode may run before it is
stopped, default 4 hours; `_STALL_TIMEOUT`, `_LOST_GRACE`,
`_MONITOR_INTERVAL`, `_WEB_TIMEOUT`, `_COMPRESS_UPLOADS`, `_COMPRESS_ABOVE_PCT`,
`_XACCEL_PREFIX`, `_MAX_REF_SET_MB`, `_MAX_UPLOAD_FILES`, `_MAX_ANON_UPLOAD_FILES`,
`_SHARE_MAX_LOOKUPS`, `_SHARE_WINDOW_SECONDS`,
`_LOGIN_IP_MAX_ATTEMPTS`, `_LOGIN_IP_WINDOW_SECONDS`) are read in `plasvalidate/`
(`config.py`, `app.py`, `jobs.py`, `auth.py`, `references.py`, `cli.py`); the engine reads
`PLASVALIDATE_FALLBACK_TIMEOUT`, `_ANNOTATE_TIMEOUT`, `_MEDAKA_WRAPPER`, `_MEDAKA_HELPER`,
`_MEDAKA_HELPER_REQUESTS` and `_MAX_READ_BASES`. Only
`PLASVALIDATE_AUTH_BACKEND=local` is implemented; `ldap` and `oauth` are reserved and
currently raise `NotImplementedError`. "Sign in with GitHub" is separate from that setting:
it is additive, and goes live when `PLASVALIDATE_OAUTH_GITHUB_CLIENT_ID` and
`PLASVALIDATE_OAUTH_GITHUB_CLIENT_SECRET` are set (the `PLASVALIDATE_GITHUB_CLIENT_*`
spellings work too).

The portal's annotation cache is shared by every user by default. The same sequence always
gives the same annotation, so a shared entry tells no one anything about another user's
plasmid, except through timing: an annotation that comes back in a fraction of a second shows
that someone has annotated that exact sequence on this server before. Setting
`PLASVALIDATE_ANNOTATE_CACHE_PER_USER=1` keys the cache by owner as well, which closes that at
the cost of no hits between users. An entry holds the annotated sequence, so deleting a run
does not remove it; it goes once unused for `PLASVALIDATE_ANNOTATE_CACHE_DAYS`. The Guide and
the privacy statement say so.

For a public deployment (NGINX, systemd, HTTPS), see [deploy.md](deploy.md).
