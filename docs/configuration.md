# Configuration

The portal reads its settings from environment variables when it starts. All are optional and
have working defaults. This page lists every one, with its default and units; a public server
sets only a few, in the systemd unit and `/etc/plasvalidate.env` (see [deploy.md](deploy.md),
steps 4 and 5).

- Settings are read once, at start-up, so a change takes effect at the next restart.
- Give whole numbers unless a row says a decimal works. Some settings stop the portal from
  starting on a value that isn't a whole number and others fall back to the default, so check
  the journal after a change.
- On/off settings are turned on with `1` and off with `0`.
- GB and MB mean 1024³ and 1024² bytes.

**Paths and services**

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_DATA_DIR` | `data/plasvalidate`, under the working directory | Uploads, results, the SQLite database, the session key and the annotation cache. Always set it on a server. |
| `PLASVALIDATE_SCRATCH_DIR` | `/dev/shm/plasvalidate`, or `<data dir>/scratch` without a writable `/dev/shm` | Per-barcode working files, removed when the barcode finishes. |
| `DATABASE_URL` | `sqlite:///<data dir>/plasvalidate.db` | SQLite runs in WAL mode and suits a single host; a `postgresql+psycopg2://` URL also works. |
| `REDIS_URL` | `redis://127.0.0.1:6379/0` | The job queue, plus the sign-in, sign-up and share-link throttles and the no-login guards. With a Redis password: `redis://:<password>@127.0.0.1:6379/0`. |
| `PLASVALIDATE_SECRET_KEY` | generated once, kept in `<data dir>/.secret_key` | Session signing key. Set it only to keep it out of the data directory. |
| `PLASVALIDATE_HTTPS_ONLY` | off | 1 behind TLS: marks the session cookie Secure and sends Strict-Transport-Security. The app does not work this out from the proxy's headers. |
| `PLASVALIDATE_HSTS_MAX_AGE` | 86400 (one day) | Strict-Transport-Security max-age, in seconds, sent only with `PLASVALIDATE_HTTPS_ONLY=1` and never with `includeSubDomains` or `preload`. Raise it (31536000, a year) once HTTPS has run without trouble for a while. |
| `PLASVALIDATE_XACCEL_PREFIX` | unset: the app streams downloads itself | `/protected`, to match the NGINX internal location in [deploy.md](deploy.md). |
| `PLASVALIDATE_BASE_URL` | unset: built from each request | Scheme and host for the GitHub callback URL. Set it (`https://plasvalidate.com`) if the proxy rewrites the host, and for mail: its links need it. |
| `PLASVALIDATE_SMTP_URL` | unset: no mail | The SMTP server for "email me when it finishes" and the 3-day expiry reminder: `smtp://user:password@host:587` (STARTTLS) or `smtps://user:password@host:465`. A secret: put it in `/etc/plasvalidate.env`. Mail needs this, `PLASVALIDATE_MAIL_FROM` and `PLASVALIDATE_BASE_URL`; without them the pages offer a browser notification instead. |
| `PLASVALIDATE_MAIL_FROM` | unset | The address mail comes from, e.g. `PlasValidate <noreply@plasvalidate.com>`. Its domain needs SPF and DKIM for the mail to be delivered. |
| `PLASVALIDATE_OAUTH_GITHUB_CLIENT_ID`, `PLASVALIDATE_OAUTH_GITHUB_CLIENT_SECRET` | unset: GitHub sign-in off | Both set turns on "Sign in with GitHub", alongside passwords. The older `PLASVALIDATE_GITHUB_CLIENT_ID` and `PLASVALIDATE_GITHUB_CLIENT_SECRET` are read too. |
| `PLASVALIDATE_AUTH_BACKEND` | `local` | The password backend. Only `local` (email and password) is implemented; `ldap` and `oauth` are reserved names, and with either the sign-in page says password sign-in is not configured. GitHub sign-in is separate from this setting. |
| `FORWARDED_ALLOW_IPS` | `127.0.0.1,::1` | Read by gunicorn, not the portal: the addresses whose `X-Forwarded-For` and `X-Forwarded-Proto` are trusted. Set it to the proxy's address only if NGINX runs on another machine. |

**Workers and jobs**

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_CORES` | the cores this process may use | Cores to plan for. |
| `PLASVALIDATE_WEB_WORKERS` | 2, or 1 under 12 GB of memory | gunicorn workers; at least one core is always left for the pipeline. |
| `PLASVALIDATE_PIPELINE_WORKERS` | one per remaining core, fewer if memory holds fewer | Barcodes that run at once. Given, it is used even when memory holds fewer, with a warning in the log. `plasvalidate plan` prints the split and why. |
| `PLASVALIDATE_MEMORY_GB` | the smaller of MemTotal and the service's `MemoryMax` | The memory the worker count is planned for, in GB. |
| `PLASVALIDATE_WORKER_MEMORY_GB` | 2.3 | What one pipeline worker needs at its peak, with its Medaka helper. Scratch in RAM adds 0.3. |
| `PLASVALIDATE_RESERVED_MEMORY_GB` | 2.0 | Memory kept for the system and the web tier before pipeline workers are counted. |
| `PLASVALIDATE_PIPELINE_THREADS` | 1 | Tool threads per pipeline worker; the worker count drops to keep workers × threads within the remaining cores. |
| `PLASVALIDATE_WEB_TIMEOUT` | 3600 | gunicorn's worker timeout, in seconds. Uploads and large exports take minutes. |
| `PLASVALIDATE_JOB_TIMEOUT` | 14400 | Longest one barcode may run, in seconds (4 hours). |
| `PLASVALIDATE_STALL_TIMEOUT` | 2400 | A running barcode with no file activity for this long, in seconds, is stopped. Keep it above the longest step that can write nothing while it runs: pLannotate's first attempt and its retry (30 minutes together), or an assembly at the 30-minute cap. Lower, and the watchdog can stop a step its own time limit still allows. |
| `PLASVALIDATE_LOST_GRACE` | 90 | Seconds before a running barcode whose worker has gone is marked lost, and before a queued one missing from the queue is queued again. |
| `PLASVALIDATE_MONITOR_INTERVAL` | 60 | How often the watchdog and the retention clean-up run, in seconds. One web worker runs each pass: the one holding a lock in Redis, or, while Redis is down, a lock file in the data directory. |
| `PLASVALIDATE_REDEPLOY_STATE` | `/var/lib/plasvalidate-redeploy` | Where the Workers page reads the status and log of a redeploy run from its Redeploy button ("Redeploy from the admin page" in deploy.md). |
| `PLASVALIDATE_ADMIN_GITHUB_ONLY` | unset | Set to 1 to let administrators (superusers) sign in only with GitHub, not with a password, when GitHub sign-in is set up. |
| `PLASVALIDATE_HEALTH_TOKEN` | unset | Lets a monitor elsewhere read `/health/ready`'s details (pipeline workers, the oldest queued barcode, disk use, the watchdog's last pass, and warnings) by sending it in an `X-Health-Token` header. Requests from the host itself, not through NGINX, always get them. |
| `PLASVALIDATE_PARK_SECONDS` | 5 | How often an idle pipeline worker checks whether a drain has suspended the queue, in seconds. A drain of an idle queue takes about this long. |

`plasvalidate serve --cores`, `--web-workers`, `--pipeline-workers` and `--pipeline-threads`
override the first four.

**Uploads and storage**

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_MAX_RUN_GB` | 20 | Upload cap per run, signed in, in GB. Keep NGINX's `client_max_body_size` at least this large. |
| `PLASVALIDATE_MAX_ANON_RUN_GB` | 5 | No-login cap per client, in GB, across all of that client's unfinished uploads. |
| `PLASVALIDATE_MAX_ANON_BARCODES` | 96 | Barcodes per no-login run. |
| `PLASVALIDATE_MAX_UPLOAD_FILES` | 20000 | Files in one signed-in upload. |
| `PLASVALIDATE_MAX_ANON_UPLOAD_FILES` | 100 × `PLASVALIDATE_MAX_ANON_BARCODES` (9600) | Files in one no-login upload. |
| `PLASVALIDATE_USER_QUOTA_BYTES` | 53687091200 (50 GB) | Everything one signed-in user may keep, in bytes. |
| `PLASVALIDATE_MAX_DISK_PCT` | 90 | Signed-in uploads pause at this disk use (%). |
| `PLASVALIDATE_ANON_MAX_DISK_PCT` | 75 | No-login uploads pause at this disk use (%). The one-click sample run stays on. |
| `PLASVALIDATE_COMPRESS_ABOVE_PCT` | 50 | Plain FASTQ uploads are gzipped on arrival once the disk is this full (%). |
| `PLASVALIDATE_COMPRESS_UPLOADS` | off | 1 gzips every plain FASTQ upload. |
| `PLASVALIDATE_MAX_REF_SET_MB` | 32 | Text per reference set, in MB, and the size of the upload request that carries it. A set also holds at most 100 sequences, as a no-login design does. |
| `PLASVALIDATE_MAX_REF_SETS` | 100 | Reference sets one account may keep. |

**Retention**, counted from when a run's last sample finishes. A superuser can change each of
these on the Settings page (Workers, then Settings: `/admin/settings`) without a restart; these
variables are the defaults until changed there, and "Reset to the default" goes back to them.
Saving a shorter time first says how many runs and raw reads the next clean-up would delete.
The privacy page and the guide quote the values in force.

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_RETENTION_DAYS` | 30 | Signed-in results, in days. |
| `PLASVALIDATE_INPUT_RETENTION_HOURS` | 168 | Signed-in raw reads, kept for re-runs, in hours. |
| `PLASVALIDATE_ANON_RETENTION_DAYS` | 7 | No-login results, in days. |
| `PLASVALIDATE_ANON_INPUT_RETENTION_HOURS` | 24 | No-login raw reads, in hours. |
| `PLASVALIDATE_RETENTION_CHOICES` | `7,30,90` | What an owner may choose for a run's results ("Keep the results" on its page), in days. The results default is always one of them. A choice no longer offered falls to the longest one offered. |
| `PLASVALIDATE_RETENTION_KEEP_UNTIL_DELETED` | off | 1 also offers "Until I delete them". For a server inside your own organisation; leave it off on a public one. The storage quota still applies. |
| `PLASVALIDATE_AUDIT_DAYS` | 365 | How long the deletion records (`/admin/audit`, and each account's Activity page) are kept, in days. They name the run, the accounts by id, and how many samples; no sequences, file names or addresses. |

An owner can also have a run's raw reads deleted as soon as every sample has finished, or
delete them at once (**Delete raw reads now**); a server folder registered in place is never
deleted. A no-login run can't be deleted from its link: it goes when its time is up.

**Sign-in and share links**

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_LOGIN_MAX_ATTEMPTS`, `PLASVALIDATE_LOGIN_WINDOW_SECONDS` | 3, 86400 | Failed sign-ins an account may have in the window; after that a wrong password gets "Too many failed attempts". The right password still signs in, so a stranger can't lock the owner out. |
| `PLASVALIDATE_LOGIN_IP_MAX_ATTEMPTS`, `PLASVALIDATE_LOGIN_IP_WINDOW_SECONDS` | 50, 900 | Failed sign-ins per client (an IPv4 address, or an IPv6 /64) in the window. |
| `PLASVALIDATE_REGISTER_MAX_PER_IP`, `PLASVALIDATE_REGISTER_WINDOW_SECONDS` | 5, 86400 | Accounts one client (an IPv4 address, or an IPv6 /64) may create in the window. 0 = no limit. |
| `PLASVALIDATE_SHARE_MAX_LOOKUPS`, `PLASVALIDATE_SHARE_WINDOW_SECONDS` | 600, 60 | Share-link requests per address in the window. 0 = no limit. |

`plasvalidate unblock-login` lists and clears sign-in lockouts (see [deploy.md](deploy.md),
step 5).

**Annotation cache**

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_ANNOTATE_CACHE` | on | Copy an already-annotated plasmid's annotation from the cache instead of running pLannotate again. 0 turns it off. |
| `PLASVALIDATE_ANNOTATE_CACHE_DIR` | `<data dir>/cache/plannotate` | Where the cache lives. |
| `PLASVALIDATE_ANNOTATE_CACHE_GB` | 2 | Size cap, in GB (a decimal works); the least recently used entries go first. |
| `PLASVALIDATE_ANNOTATE_CACHE_DAYS` | the longer result retention (30) | Entries unused this long, in days (a decimal works), are dropped. |
| `PLASVALIDATE_ANNOTATE_CACHE_PER_USER` | off | 1 keeps one cache per user instead of one shared cache. |

The cache is shared by every user by default. The same sequence always gives the same
annotation, so a shared entry tells no one anything about another user's plasmid, except
through timing: an annotation that comes back in a fraction of a second shows that someone has
annotated that exact sequence on this server before. `PLASVALIDATE_ANNOTATE_CACHE_PER_USER=1`
keys the cache by owner as well, which closes that at the cost of no hits between users. An
entry holds the annotated sequence. Since 1.3.1 each sample records which entry it used, so
deleting a run (or removing or clearing samples) removes its entries too, unless another sample
in the database still uses the same one; entries from older runs, and any others, go once
unused for `PLASVALIDATE_ANNOTATE_CACHE_DAYS`. The guide and the privacy statement say so.

**API** (docs/api.md). Off unless turned on.

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_API` | `off` | `off`: no API, and no tokens on the Account page. `approved`: accounts a superuser turns it on for (the "API" switch in the Workers page's user table). `all`: every account. |
| `PLASVALIDATE_API_RATE_PER_MIN` | 120 | Requests a minute per token; past it, 429 with `Retry-After`. |
| `PLASVALIDATE_API_UPLOAD_RATE_PER_MIN` | 1200 | Upload files a minute per token, counted apart from other requests. |
| `PLASVALIDATE_API_MAX_TOKENS` | 10 | Tokens one account may have. |
| `PLASVALIDATE_API_MAX_OPEN_UPLOADS` | 5 | Uploads an account may have open (started, not submitted) over the API. |
| `PLASVALIDATE_API_TOKEN_MAX_DAYS` | 365 | The longest a token may last; 0 also offers "Never". |
| `PLASVALIDATE_API_BAD_TOKEN_MAX` | 50 | Failed tokens per client (an IPv4 address or an IPv6 /64) in 15 minutes, then 429. |

A cached map is about 1.4 MB, since each map carries BokehJS inside it, so the default 2 GB
cache holds about 1,400 plasmids (it held over 15,000 before 1.3.1).

**Pipeline**, read by the workers

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_AVA_MASK` | on | 0 stops masking long simple repeats (a 1-6 bp unit, 500 bp or more, e.g. an (AG)n basecalling tail) in the copy of the reads miniasm's overlap step uses. The mask saves up to ~80 CPU-s on a sample with such a read and leaves the output unchanged; a repeat in 20% or more of a subsample's reads is taken to be the plasmid's own and never masked. |
| `PLASVALIDATE_ANNOTATE_TIMEOUT` | 300 | pLannotate limit per barcode, in seconds, for the first attempt; a barcode that hits it is tried once more. 0 = no limit and no retry. |
| `PLASVALIDATE_ANNOTATE_RETRY_TIMEOUT` | 1500 | The limit for that one retry, in seconds; a barcode that hits it too is reported unannotated (a WARN). |
| `PLASVALIDATE_FALLBACK_TIMEOUT` | 1800 | Limit, in seconds, for a miniasm or Canu run that has no assembly timeout. Portal jobs always have one (below), so it only applies on the command line with `--flye-timeout 0`. 0 = no limit. |
| `PLASVALIDATE_FLYE_MAX_GB` | 0 (off) | Older assembly memory cap in GB (either assembler), used only when none is configured; portal jobs always have one. |
| `PLASVALIDATE_MEDAKA_WRAPPER` | off | 1 runs Medaka through `medaka_consensus` instead of calling its steps directly. |
| `PLASVALIDATE_MEDAKA_HELPER` | on | 0 starts Medaka's Python afresh for every polish instead of keeping one helper per worker (saves its ~0.9 GB, costs ~2.5 CPU-s per polish). |
| `PLASVALIDATE_MEDAKA_HELPER_REQUESTS` | 50 | Polishes a Medaka helper runs before it is restarted. |
| `PLASVALIDATE_PLANNOTATE_HELPER` | on | 0 starts pLannotate afresh for every origin search and annotation instead of keeping one helper per worker (saves its ~0.1 GB, costs ~1 CPU-s per call, two per sample). |
| `PLASVALIDATE_MAX_READ_BASES` | 1000000 | Longest read the pipeline loads, in bases; a longer one is skipped and counted in the log. A plasmid read, concatemers included, is far shorter. |

Each pipeline worker sets `PLASVALIDATE_MEDAKA_HELPER_SOCKET` for its own jobs, to reach its
Medaka helper; leave it unset. `scripts/redeploy.sh` has its own overrides, listed under
[Redeploying](deploy.md#redeploying).

## Limits built into the code

Every portal job runs within these limits, whatever its configuration asks. A configuration can
tighten them but not lift or remove them, and a 0 (the engine's "no limit") runs at the top of
the range. The assembly caps apply to each assembly, whichever assembler runs it (miniasm as
the primary, Flye as the fallback); their configuration keys still carry the older `flye_`
names. The command line keeps the engine's own defaults. To change the limits, edit
`PORTAL_DEFAULTS` and `PORTAL_LIMITS` in `plasvalidate/configs.py`.

| Limit | Configuration key | Range | Default |
|---|---|---|---|
| Assembly memory cap, per assembly | `flye_max_gb` | 1 to 16 GB | 16 GB |
| Assembly timeout, per assembly | `flye_timeout` | 60 to 1800 s | 600 s |
| Medaka timeout, per pass | `medaka_timeout` | 60 to 600 s | 600 s (10 minutes) |
| Medaka depth limit | `medaka_max_depth` | 50 to 1000× | 400× |
| Consensus reads per strand | `refine_strand_x` | 50 to 1200× | 600× |

No-login use (`/demo`), per client:

- up to 96 barcodes a run (`PLASVALIDATE_MAX_ANON_BARCODES`);
- 5 GB across all of the client's unfinished uploads (`PLASVALIDATE_MAX_ANON_RUN_GB`), and at
  most three unfinished uploads at once; an upload abandoned before it is submitted is removed
  after 6 hours;
- one run at a time: the next is refused until the previous one finishes;
- the runs wait behind signed-in work, on a lower-priority queue.

A client is an IPv4 address, or an IPv6 /64, since IPv6 hosts rotate through their /64. Everyone
behind one NAT address shares one client's limits.
