# Deploying PlasValidate

How the public server at [plasvalidate.com](https://plasvalidate.com) is meant to run: NGINX
terminating TLS in front, the portal behind it as a systemd service, and Redis, running as its
own system service, holding the job queue. The commands are for Debian or Ubuntu, where NGINX
runs as `www-data` and Redis as `redis-server.service`; adjust those names on other systems.

The portal is a normal ASGI app, so none of this is compulsory. It is the set-up the code is
written to expect, in the order a fresh host needs it.

## The pieces

```
browser --HTTPS 443--> NGINX --proxy--> gunicorn (uvicorn workers, 127.0.0.1:8000)
                         |                  |
                         |                  +-- pipeline workers (RQ) --> miniasm / Flye / Medaka / pLannotate
                         +-- serves finished files directly (X-Accel-Redirect)
                                            |
                   Redis (system service: the queue)    /var/lib/plasvalidate (uploads, results, SQLite)
```

`plasvalidate serve` starts the web tier (2 gunicorn workers by default) and one pipeline
worker per remaining core, and supervises them: a pipeline worker that exits is replaced, and if
the web tier exits, `serve` stops with an error so systemd restarts the service. If it can't
reach a local Redis it starts a private one, but that one keeps nothing on disk, and it logs a
warning saying so. On a server, run Redis as its own service (step 4).

## 1. Service user and data directory

```bash
sudo useradd --system --home-dir /var/lib/plasvalidate --shell /usr/sbin/nologin plasvalidate
sudo install -d -o plasvalidate -g plasvalidate -m 0750 /var/lib/plasvalidate
sudo usermod -aG plasvalidate www-data      # NGINX streams finished files from here
```

The data directory holds uploads, results and the SQLite database. It is also the service
user's home, where Medaka keeps any model it can't store in the environment (step 3). The unit
in step 5 runs the portal with `UMask=0027`, so everything it writes is readable by its group
(which is how NGINX reads the deliverables it serves) and by no other user. The session key file, `.secret_key`, is
written 0600. Pipeline scratch goes to `/dev/shm/plasvalidate` (RAM) by default.

For a data directory that already exists, bring it into line once:
`sudo chmod -R g+rX,o-rwx /var/lib/plasvalidate`, then
`sudo chmod 0600 /var/lib/plasvalidate/.secret_key`.

## 2. Install

As your admin user. The service user only needs to read the code and the environment.

```bash
sudo install -d -o "$USER" /opt/plasvalidate
git clone https://github.com/SACGF/plasvalidate.git /opt/plasvalidate
cd /opt/plasvalidate
conda env create -f environment.lock.yml -p /opt/conda/envs/plasvalidate
/opt/conda/envs/plasvalidate/bin/pip install -e ".[web]"
```

`environment.lock.yml` pins the exact toolchain the 1.0 benchmark ran with (`environment.yml`
lists the same tools with minimum versions, for a fresh solve). `-p` puts the environment at the
path the unit uses. GenBank references need Biopython (the `genbank` extra); pLannotate already
brings it into this environment, so there is nothing to add.

Check that the commands run this checkout. An environment reused from an earlier install can
still point at another copy of the code:

```bash
/opt/conda/envs/plasvalidate/bin/plasvalidate --version
#   plasvalidate 1.0.2  (the release you installed)
/opt/conda/envs/plasvalidate/bin/python -c "import plasvalidate; print(plasvalidate.__file__)"
#   /opt/plasvalidate/plasvalidate/__init__.py
```

## 3. Annotation databases and Medaka models

pLannotate needs its databases downloaded once, and Medaka fetches a model the first time it
uses it. Both keep these inside the environment's package folders, so run the downloads as the
owner of the environment:

```bash
/opt/conda/envs/plasvalidate/bin/plannotate setupdb
/opt/conda/envs/plasvalidate/bin/medaka tools download_models --models \
    r1041_e82_400bps_bacterial_methylation r1041_e82_400bps_sup_v5.0.0 \
    r1041_e82_400bps_hac_v5.0.0
```

The bacterial methylation model is the one the portal polishes sup reads with by default; the
sup model is used when a configuration turns methylation-aware polishing off. Reads basecalled
with a hac model are polished with the hac model Medaka picks from their headers:
`r1041_e82_400bps_hac_v5.0.0` for reads from Dorado's hac v5.0.0 model (the benchmark's). Reads
from another hac version get their own model, fetched the first time it's needed. Without this step the first
jobs download the model themselves, which needs outbound internet access, and Medaka stores it
in the service user's home when it can't write to the environment.

Then check that the service user sees both:

```bash
sudo -u plasvalidate /opt/conda/envs/plasvalidate/bin/plannotate databases > /dev/null && echo "pLannotate: ok"
sudo -u plasvalidate /opt/conda/envs/plasvalidate/bin/python -c \
    "import medaka.models as m; print(m.resolve_model('r1041_e82_400bps_bacterial_methylation'))"
#   a path under /opt/conda/envs/plasvalidate/lib/python3.10/site-packages/medaka/data/
```

## 4. Redis

```bash
sudo apt install redis-server
```

Debian's Redis listens on localhost only and snapshots to disk. Turn on its append-only file as
well, so a crash or restart loses at most a second of queue changes: set `appendonly yes` in
`/etc/redis/redis.conf`, then `sudo systemctl restart redis-server`. The unit below points the
portal at it with `REDIS_URL` and starts after it.

This matters because the queue lives in Redis. When a Redis without persistence restarts, every
queued job is gone from it. The portal notices and queues its waiting barcodes again within a
few minutes, but anything running at the time is lost.

Keep Redis to this machine, and give it a password. Check that `/etc/redis/redis.conf` has
`bind 127.0.0.1 -::1` and `protected-mode yes` (Debian's defaults). The queue stores jobs in a form
that runs as the `plasvalidate` user when a worker picks them up, so any local account that can
reach Redis could run code as that user. Set `requirepass` to a long random value in
`/etc/redis/redis.conf`, restart Redis, and put the matching URL in `/etc/plasvalidate.env`
(step 5), which overrides the unit's `REDIS_URL`:

```bash
REDIS_URL=redis://:<the password>@127.0.0.1:6379/0
```

## 5. systemd

Save as `/etc/systemd/system/plasvalidate.service`:

```ini
[Unit]
Description=PlasValidate portal
Wants=redis-server.service
After=network.target redis-server.service

[Service]
Type=simple
User=plasvalidate
Group=plasvalidate
UMask=0027
WorkingDirectory=/opt/plasvalidate
# The pipeline runs its tools (minimap2, miniasm, Flye, Medaka, pLannotate, ...) by name, so
# the environment's bin directory must come first; without it no barcode assembles.
Environment=PATH=/opt/conda/envs/plasvalidate/bin:/usr/local/bin:/usr/bin:/bin
Environment=PLASVALIDATE_DATA_DIR=/var/lib/plasvalidate
Environment=REDIS_URL=redis://127.0.0.1:6379/0
Environment=PLASVALIDATE_XACCEL_PREFIX=/protected
Environment=PLASVALIDATE_HTTPS_ONLY=1
EnvironmentFile=/etc/plasvalidate.env
ExecStart=/opt/conda/envs/plasvalidate/bin/plasvalidate serve
Restart=on-failure
RestartSec=5

# The pipeline is memory-hungry (Flye peaks hard on some barcodes). Keep it in its own
# cgroup so a runaway assembly can't take the machine down with it. Scratch files in
# /dev/shm count towards this limit too.
MemoryHigh=48G
MemoryMax=56G
MemorySwapMax=0

[Install]
WantedBy=multi-user.target
```

`PLASVALIDATE_HTTPS_ONLY=1` is what marks the session cookie Secure; the app does not work it out
from the proxy's headers. It also makes the app send `Strict-Transport-Security: max-age=86400`
(one day), so a browser that has visited goes straight to HTTPS. Once HTTPS has run without
trouble for a while, raise it with `Environment=PLASVALIDATE_HSTS_MAX_AGE=31536000` (a year).

**Sandboxing (recommended).** systemd can confine the service to what it needs. Add these lines to
`[Service]`, then check the score with `systemd-analyze security plasvalidate` and run the sample
data once (step 8) before relying on it:

```ini
NoNewPrivileges=yes
PrivateTmp=yes
ProtectSystem=strict
ReadWritePaths=/var/lib/plasvalidate
ProtectHome=yes
ProtectKernelTunables=yes
ProtectKernelModules=yes
ProtectKernelLogs=yes
ProtectControlGroups=yes
ProtectClock=yes
ProtectHostname=yes
RestrictSUIDSGID=yes
RestrictRealtime=yes
RestrictNamespaces=yes
LockPersonality=yes
RestrictAddressFamilies=AF_UNIX AF_INET AF_INET6
CapabilityBoundingSet=
SystemCallArchitectures=native
```

`/dev/shm` (the default scratch) stays writable. If `PLASVALIDATE_SCRATCH_DIR` or
`PLASVALIDATE_ANNOTATE_CACHE_DIR` points outside `/var/lib/plasvalidate`, add it to
`ReadWritePaths`. Don't add `MemoryDenyWriteExecute`: Medaka's PyTorch needs to write and run code.

Secrets go in `/etc/plasvalidate.env`, not in the unit. Create it even if it stays empty, since
the unit won't start without it; systemd reads it before switching to the service user, so it
can stay readable by root only:

```bash
sudo install -m 0600 /dev/null /etc/plasvalidate.env
sudoedit /etc/plasvalidate.env
```

```
PLASVALIDATE_OAUTH_GITHUB_CLIENT_ID=...
PLASVALIDATE_OAUTH_GITHUB_CLIENT_SECRET=...
```

Both come from a GitHub OAuth app whose authorisation callback URL is
`https://plasvalidate.com/auth/github/callback`. Leave them out and the sign-in page offers
passwords only. (The older names `PLASVALIDATE_GITHUB_CLIENT_ID` and `_SECRET` are still read.)

The session signing key needs no setting: the portal generates one on first start and keeps it
in `/var/lib/plasvalidate/.secret_key`, so sign-ins survive restarts. Set
`PLASVALIDATE_SECRET_KEY` in this file only if you would rather keep it out of the data
directory; `python3 -c 'import secrets; print(secrets.token_hex(32))'` makes one.

Start it:

```bash
sudo systemctl daemon-reload
sudo systemctl enable --now plasvalidate
journalctl -u plasvalidate -n 30        # the core split, "redis: reachable", and no warnings
```

The service creates the database on first start. Make the first admin account as the service
user, with the same `PLASVALIDATE_DATA_DIR` as the unit (and `DATABASE_URL`, if you set one),
or the command works on a different database:

```bash
sudo -u plasvalidate env PLASVALIDATE_DATA_DIR=/var/lib/plasvalidate \
    /opt/conda/envs/plasvalidate/bin/plasvalidate createuser --email you@lab.org --superuser
```

It asks for the password twice. A script can pipe it in with `--password-stdin`; `createuser`
refuses a password on the command line, where other users can read it in `ps`. Everyone else
registers from the sign-in page. `plasvalidate unblock-login --all`, run the same way, clears
sign-in lockouts.

## 6. NGINX and TLS

Get the certificate before adding the block below (NGINX won't start while a certificate file is
missing), for example with certbot while only the plain port 80 block is enabled:
`sudo certbot certonly --nginx -d plasvalidate.com`. certbot's timer renews it.

```nginx
server {
    listen 443 ssl;
    http2 on;
    server_name plasvalidate.com;
    server_tokens off;                     # no NGINX version in headers or error pages

    ssl_certificate     /etc/letsencrypt/live/plasvalidate.com/fullchain.pem;
    ssl_certificate_key /etc/letsencrypt/live/plasvalidate.com/privkey.pem;
    ssl_protocols       TLSv1.2 TLSv1.3;

    # 1. UPLOAD SIZE. NGINX's default (1 MB) rejects every real upload. Files arrive one per
    #    request, and the portal checks each request against the run's cap, the user's quota
    #    and the disk ceilings before it reads the body. This is the outer bound: no request
    #    can be larger than a whole run, so keep it at PLASVALIDATE_MAX_RUN_GB (20 GB).
    client_max_body_size 20g;

    # 2. STREAMING AND TIMEOUTS. Pass request bodies straight through instead of spooling them
    #    to NGINX's temp directory first, where a large body would land on disk before the
    #    portal could refuse it. HTTP/1.1 to the app keeps a body with no declared length
    #    streaming too. A 20 GB upload over a slow line, and a report poll during a long run,
    #    both outlive the 60 s default timeouts.
    proxy_request_buffering off;
    proxy_http_version      1.1;
    proxy_read_timeout      3600s;
    proxy_send_timeout      3600s;

    # 3. COMPRESSION. Reports are one self-contained HTML file whose bulk is the per-base
    #    support arrays: ~250 KB, ~4x smaller gzipped. The JSON the live report polls for
    #    compresses about as well. The app does NOT compress anything itself. (text/html is
    #    always compressed once gzip is on, so it isn't listed.)
    gzip              on;
    gzip_min_length   1000;
    gzip_comp_level   5;
    gzip_types        text/css application/javascript application/json text/tab-separated-values;
    gzip_proxied      any;

    location / {
        proxy_pass http://127.0.0.1:8000;
        proxy_set_header Host              $host;
        proxy_set_header X-Forwarded-For   $remote_addr;   # NGINX is the only proxy
        proxy_set_header X-Forwarded-Proto $scheme;
    }

    # 4. X-ACCEL. Downloads are authorised by the app, then handed to NGINX to stream, so a
    #    multi-GB export never occupies a Python worker. The app only ever redirects to a file
    #    inside the run owner's deliverables folder (user/<id>/deliverables/...), so this
    #    location covers user/ and nothing else: the database and the session key stay out of
    #    its reach. The alias is PLASVALIDATE_DATA_DIR plus user/; trailing slashes required.
    #    NGINX doesn't pass the app's security headers on to a file it serves this way, so they
    #    are set here: a downloaded file can't run as a page on this site.
    location /protected/user/ {
        internal;
        alias /var/lib/plasvalidate/user/;
        add_header X-Content-Type-Options  "nosniff" always;
        add_header Content-Security-Policy "sandbox; default-src 'none'" always;
        add_header Referrer-Policy         "no-referrer" always;
        add_header X-Robots-Tag            "noindex, nofollow" always;
    }
}

server {                                   # requests for any other host name are dropped
    listen 443 ssl default_server;
    http2 on;
    ssl_reject_handshake on;
}
server {
    listen 80 default_server;
    return 444;
}

server {                                   # plain HTTP redirects; NAR requires HTTPS on 443
    listen 80;
    server_name plasvalidate.com;
    return 301 https://$host$request_uri;
}
```

The location goes with `PLASVALIDATE_XACCEL_PREFIX=/protected`, which the unit sets. Leave the
variable unset and the app streams files itself, which works but ties up a worker per download.

The two forwarded headers matter. The app takes each visitor's address from `X-Forwarded-For`
(set to the address NGINX itself sees, so a visitor can't add addresses of its own) and the scheme
from `X-Forwarded-Proto`, trusting them only from 127.0.0.1 (gunicorn's
`FORWARDED_ALLOW_IPS`; set it to the proxy's address if NGINX runs on another machine). Without
the first, every visitor shares NGINX's address, which the per-client limits and the sign-in
throttle are keyed on. Without the second, the app sees plain http: sign-in fails its
same-origin check ("cross-origin login blocked") and the GitHub callback URL is wrong.

Test and reload: `sudo nginx -t && sudo systemctl reload nginx`. The reload also gives NGINX's
workers the `plasvalidate` group from step 1.

## 7. Before going live

- **Firewall.** Only SSH, HTTP and HTTPS need to be reachable; the app (port 8000) and Redis listen
  on localhost only. For example:
  `sudo ufw default deny incoming && sudo ufw allow OpenSSH && sudo ufw allow 80,443/tcp && sudo ufw enable`.
- **Disk.** `df -h /var/lib/plasvalidate` must show under 75% used. No-login uploads pause at
  75% (`PLASVALIDATE_ANON_MAX_DISK_PCT`) and signed-in uploads at 90%
  (`PLASVALIDATE_MAX_DISK_PCT`). While no-login uploads are paused, `/demo` shows a notice in
  place of its upload button, so reviewers can't try their own reads. Free space, or raise the
  threshold deliberately. Plain FASTQ uploads are gzipped on arrival once the disk is half full,
  and the pipeline gzips its scratch files once scratch is half full.
- **Scratch.** `/dev/shm` is RAM (half of it, by default). Budget about 300 MB per barcode
  running at once, or point `PLASVALIDATE_SCRATCH_DIR` at disk on a small-RAM machine.
- **Workers.** One pipeline worker per core left after the 2 web workers, each running one
  barcode at a time. Set `PLASVALIDATE_PIPELINE_WORKERS` for fewer. Each worker keeps a Medaka
  helper with medaka and torch loaded, about 0.6 GB resident when it starts and 0.9 GB once it
  has polished; budget 1 GB per worker for it, or set `PLASVALIDATE_MEDAKA_HELPER=0`.
- **A smaller machine.** The unit above is for a large host. Measured on the benchmark, a
  pipeline worker with its Medaka helper peaks at about 2.3 GB, and a barcode at 0.7-1.0 GB
  (1.7 GB for the 22 kb repeat plasmid). For 8 cores and 16 GB:
  `Environment=PLASVALIDATE_PIPELINE_WORKERS=5` (memory, not cores, is the limit),
  `Environment=PLASVALIDATE_SCRATCH_DIR=/var/lib/plasvalidate/scratch` (scratch on disk, so it
  doesn't take RAM; create it owned by `plasvalidate`, mode 0750), and `MemoryHigh=13G`,
  `MemoryMax=14.5G`. Leave Flye's cap alone: the portal gives Flye 16 GB of address space,
  which is not memory (it reserves 4.6-4.9 GB but uses 0.2-1.1 GB), and a lower cap makes it
  fail.
- **Job time limit.** A barcode may run for 4 hours before it is stopped
  (`PLASVALIDATE_JOB_TIMEOUT`, seconds). The largest repeat plasmid we have took 3 h 14 min on
  one thread; most barcodes take a minute or two.
- **What the privacy page promises.** It says runs are deleted after the retention period, data
  goes to no other service, and internet addresses are held briefly and expire on their own.
  Three things on the host can quietly break that, so settle them before launch:
  - backups stay on machines you run and expire within the results retention (30 days by
    default), as under [Backups](#backups);
  - NGINX's access log records every visitor's address and the share-link URLs they open, so
    rotate it within a week (`daily` and `rotate 7` in `/etc/logrotate.d/nginx`);
  - the portal's own log, the systemd journal, names the client address of each no-login
    sample run, and journald keeps up to 4 GB by default, which can be months: set
    `MaxRetentionSec=7day` in `/etc/systemd/journald.conf`.

  If any of these has to be kept longer, change the privacy page first.

## 8. Checks after deploying

```bash
curl -s -o /dev/null -w '%{http_code} %{redirect_url}\n' http://plasvalidate.com/    # 301 https://plasvalidate.com/
curl -s -o /dev/null -w '%{http_code} %{redirect_url}\n' https://plasvalidate.com/   # 302 https://plasvalidate.com/demo
curl -s https://plasvalidate.com/health                                             # {"status":"ok","version":"1.0.2"}
curl -s -o /dev/null -D - -H 'Accept-Encoding: gzip' https://plasvalidate.com/demo | grep -i '^content-encoding'   # gzip
curl -s https://plasvalidate.com/demo | grep -c 'id="anon-paused"'                   # 0: no-login uploads are open
curl -sI https://plasvalidate.com/demo | grep -i '^strict-transport-security'        # max-age=86400 (or what you set)
curl -sI https://plasvalidate.com/demo | grep -i '^content-security-policy'          # default-src 'self'; ...
curl -sI https://plasvalidate.com/demo | grep -i '^server:'                           # "server: nginx", no version
```

The app answers HEAD like GET, so `curl -I` and uptime monitors that send HEAD work too.

Then, in a browser, with no account:

1. `/` sends you to `/demo`, which offers **Upload & validate** rather than a notice that
   uploads are paused.
2. **Run sample data** starts a run and opens its live report, which becomes the finished report.
3. **Upload & validate** with a small FASTQ folder lands on the run's own page (`/r/run/...`),
   listing every barcode.
4. A finished report opens, and its downloads work. Downloads go through the X-Accel location:
   a 403 there means NGINX can't read the data directory (step 1's group change, then reload
   NGINX); a 404 usually means `PLASVALIDATE_XACCEL_PREFIX` doesn't match the location.

The no-login path is the one NAR reviewers will use, so it is the one to check first. Then sign
in with the admin account: the **Workers** page lists the pipeline workers, and with GitHub
configured the sign-in page shows its button.

## Redeploying

`scripts/redeploy.sh` redeploys without losing work in progress:

1. It checks that the checkout can fast-forward, so a release that can't be pulled never
   stops the site.
2. It drains the queue (`plasvalidate drain`): the pipeline workers finish the barcode they
   are on and take nothing new. A barcode takes a minute or two (45 s median and under 3 min
   on the benchmark); the site stays up and new runs queue. If one is still running after 20
   minutes (`PLASVALIDATE_DRAIN_TIMEOUT`), the workers are resumed and nothing is stopped.
3. It stops the service, kills any stray portal processes, pulls the code and starts the
   service again.
4. Once `http://127.0.0.1:8000/demo` answers (`PLASVALIDATE_HEALTH_URL`), it resumes the
   workers (`plasvalidate resume`) and the queued barcodes run on the new code. If the site
   doesn't answer, the workers stay suspended, so a broken release holds the queue instead of
   failing every barcode in it: fix it, then run `plasvalidate resume`.

```bash
./scripts/redeploy.sh           # the usual way
./scripts/redeploy.sh --now     # emergency: no drain; running barcodes end as errored
```

Run it as a user who can `sudo`. It reads the service's `plasvalidate` command and Redis from
the unit (`ExecStart`, `Environment=` and `EnvironmentFile=`), so the drain talks to the queue
the workers use; `PLASVALIDATE_BIN` and `REDIS_URL` override them. If the drain finds no workers
in that Redis it stops rather than assume the queue is empty. The suspension is kept in Redis,
so the restarted workers wait until they are resumed.

- `redeploy.sh` only updates the code. Before you start, see whether the release changes the
  dependencies:
  `git -C /opt/plasvalidate fetch && git -C /opt/plasvalidate diff --stat HEAD @{u} -- pyproject.toml environment.lock.yml`.
  If it does, do the same steps by hand so the environment changes while nothing runs:
  `plasvalidate drain`, `sudo systemctl stop plasvalidate`, `git pull --ff-only`, then for a
  Python dependency `pip install -e ".[web]"`, or for a tool change rebuild the environment
  (steps 2 and 3); then `sudo systemctl start plasvalidate`, the checks above, and
  `plasvalidate resume`.

## Backups

Back up daily:

- **The database.** SQLite runs in WAL mode, so copy it with SQLite's own backup command, not
  `cp`. Run it as the service user so the database files keep their owner (it needs the
  `sqlite3` package):

  ```bash
  sudo -u plasvalidate sqlite3 /var/lib/plasvalidate/plasvalidate.db \
      ".backup /var/lib/plasvalidate/plasvalidate.db.bak"
  ```

  Then back up `plasvalidate.db.bak`, not the live `plasvalidate.db*` files. With PostgreSQL,
  use `pg_dump`.
- **The keys.** `/var/lib/plasvalidate/.secret_key` (unless `PLASVALIDATE_SECRET_KEY` is set)
  and `/etc/plasvalidate.env`. Losing the session key only signs everyone out.
- **Results.** `/var/lib/plasvalidate/user/` holds each user's results, reference sets and
  sample sheets. The `uploads` folders inside it hold raw reads, which are large and kept only
  for re-runs; leave them out if space is short, at the cost of re-uploading to re-run a
  restored sample.

Redis needs no backup: the portal queues its waiting barcodes again when it finds them missing
from the queue. To restore, stop the service, put the files back owned by
`plasvalidate:plasvalidate` (the database from its `.bak` copy, renamed to `plasvalidate.db`),
and start it.

The privacy page tells users that runs are deleted after the retention period and that their
data is not sent to any other service. Keep backups on machines you run and expire them within
the results retention (30 days by default), or change what that page says.

## Logs

- The portal and its pipeline workers log to standard output, which systemd keeps in the
  journal: `journalctl -u plasvalidate`. The journal rotates itself; its size cap is
  `SystemMaxUse=` in `/etc/systemd/journald.conf` (by default 10% of the filesystem, at most
  4 GB).
- NGINX's access and error logs are rotated by `/etc/logrotate.d/nginx`. The access log records
  each visitor's address and the full share-link URLs they open, while the privacy page says
  addresses are kept only briefly, so keep that rotation short.
- Redis logs to `/var/log/redis/`, rotated by its package.

## Settings

Every variable the portal reads, with its default. The unit in step 5 sets the ones a public
server needs.

**Paths and services**

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_DATA_DIR` | `data/plasvalidate`, under the working directory | Uploads, results, the SQLite database and the session key. Always set it. |
| `PLASVALIDATE_SCRATCH_DIR` | `/dev/shm/plasvalidate`, or `<data dir>/scratch` without a writable `/dev/shm` | Per-barcode working files, removed when the barcode finishes. |
| `DATABASE_URL` | `sqlite:///<data dir>/plasvalidate.db` | SQLite runs in WAL mode and suits a single host; a `postgresql+psycopg2://` URL also works. |
| `REDIS_URL` | `redis://127.0.0.1:6379/0` | The job queue, plus the sign-in throttle and the no-login guards. |
| `PLASVALIDATE_SECRET_KEY` | generated once, kept in `<data dir>/.secret_key` | Session signing key. Set it only to keep it out of the data directory. |
| `PLASVALIDATE_HTTPS_ONLY` | off | 1 behind TLS: marks the session cookie Secure and sends Strict-Transport-Security. |
| `PLASVALIDATE_HSTS_MAX_AGE` | `86400` (one day) | Strict-Transport-Security max-age in seconds, sent only with `PLASVALIDATE_HTTPS_ONLY=1`. Raise it (`31536000`) once HTTPS has run without trouble for a while. |
| `PLASVALIDATE_XACCEL_PREFIX` | unset: the app streams downloads itself | `/protected`, to match the NGINX internal location. |
| `PLASVALIDATE_BASE_URL` | unset: built from each request | The GitHub callback URL's scheme and host. Set it (`https://plasvalidate.com`) only if the proxy rewrites the host. |
| `PLASVALIDATE_OAUTH_GITHUB_CLIENT_ID`, `PLASVALIDATE_OAUTH_GITHUB_CLIENT_SECRET` | unset: GitHub sign-in off | Both set turns on "Sign in with GitHub". The `PLASVALIDATE_GITHUB_CLIENT_*` names are read too. |
| `PLASVALIDATE_AUTH_BACKEND` | `local` | Only `local` (email and password) is implemented. |

**Workers and jobs**

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_CORES` | detected | Cores to plan for. |
| `PLASVALIDATE_WEB_WORKERS` | 2 | gunicorn workers. |
| `PLASVALIDATE_PIPELINE_WORKERS` | one per remaining core | Barcodes that run at once. |
| `PLASVALIDATE_PIPELINE_THREADS` | 1 | Tool threads per pipeline worker; the worker count drops to keep workers × threads within the remaining cores. |
| `PLASVALIDATE_WEB_TIMEOUT` | 3600 | gunicorn's worker timeout, in seconds. Uploads and large exports take minutes. |
| `PLASVALIDATE_JOB_TIMEOUT` | 14400 | Longest one barcode may run, in seconds (4 hours). |
| `PLASVALIDATE_STALL_TIMEOUT` | 2400 | A running barcode with no file activity for this long is stopped. Keep it above the Medaka limit (600 s), or the watchdog can stop a Medaka pass still within its time. |
| `PLASVALIDATE_LOST_GRACE` | 90 | Seconds before a running barcode whose worker has gone is marked lost, and before a queued one missing from the queue is queued again. |
| `PLASVALIDATE_MONITOR_INTERVAL` | 60 | How often the watchdog and the retention clean-up run, in seconds. |

**Uploads and storage**

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_MAX_RUN_GB` | 20 | Upload cap per run, signed in. Keep NGINX's `client_max_body_size` at least this large. |
| `PLASVALIDATE_MAX_ANON_RUN_GB` | 5 | No-login cap per client, across all of that client's unfinished uploads. |
| `PLASVALIDATE_MAX_ANON_BARCODES` | 96 | Barcodes per no-login run. |
| `PLASVALIDATE_MAX_UPLOAD_FILES` | 20000 | Files in one signed-in upload. |
| `PLASVALIDATE_MAX_ANON_UPLOAD_FILES` | 100 × the no-login barcode limit (9600) | Files in one no-login upload. |
| `PLASVALIDATE_USER_QUOTA_BYTES` | 53687091200 (50 GB) | Everything one signed-in user may keep, in bytes. |
| `PLASVALIDATE_MAX_DISK_PCT` | 90 | Signed-in uploads pause at this disk use (%). |
| `PLASVALIDATE_ANON_MAX_DISK_PCT` | 75 | No-login uploads pause at this disk use (%). The one-click sample run stays on. |
| `PLASVALIDATE_COMPRESS_ABOVE_PCT` | 50 | Plain FASTQ uploads are gzipped on arrival once the disk is this full (%). |
| `PLASVALIDATE_COMPRESS_UPLOADS` | off | 1 gzips every plain FASTQ upload. |
| `PLASVALIDATE_MAX_REF_SET_MB` | 32 | Text per reference set, and the size of the upload request that carries it. A set also holds at most 100 sequences, as a no-login design does. |

**Retention**, counted from when a run's last sample finishes. The privacy page and the guide
quote these same settings.

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_RETENTION_DAYS` | 30 | Signed-in results. |
| `PLASVALIDATE_INPUT_RETENTION_HOURS` | 168 | Signed-in raw reads, kept for re-runs. |
| `PLASVALIDATE_ANON_RETENTION_DAYS` | 7 | No-login results. |
| `PLASVALIDATE_ANON_INPUT_RETENTION_HOURS` | 24 | No-login raw reads. |

**Sign-in and share links**

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_LOGIN_MAX_ATTEMPTS`, `PLASVALIDATE_LOGIN_WINDOW_SECONDS` | 3, 86400 | Failed sign-ins an account may have in the window; after that a wrong password gets "Too many failed attempts". The right password still signs in, so a stranger can't lock the owner out. |
| `PLASVALIDATE_LOGIN_IP_MAX_ATTEMPTS`, `PLASVALIDATE_LOGIN_IP_WINDOW_SECONDS` | 50, 900 | Failed sign-ins per client (an IPv4 address, or an IPv6 /64) in the window. |
| `PLASVALIDATE_REGISTER_MAX_PER_IP`, `PLASVALIDATE_REGISTER_WINDOW_SECONDS` | 5, 86400 | Accounts one client (an IPv4 address, or an IPv6 /64) may create in the window. 0 = no limit. |
| `PLASVALIDATE_SHARE_MAX_LOOKUPS`, `PLASVALIDATE_SHARE_WINDOW_SECONDS` | 600, 60 | Share-link requests per address in the window. |

**Pipeline**, read by the workers

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_ANNOTATE_TIMEOUT` | 300 | pLannotate limit per barcode, in seconds, for the first attempt; a barcode that hits it is tried once more. 0 = no limit and no retry. |
| `PLASVALIDATE_ANNOTATE_RETRY_TIMEOUT` | 1500 | The limit for that one retry; a barcode that hits it too is reported unannotated (a WARN). |
| `PLASVALIDATE_FALLBACK_TIMEOUT` | 1800 | Limit for a miniasm or Canu run that has no assembly timeout. Portal jobs always have one (below), so it only applies on the command line with `--flye-timeout 0`. |
| `PLASVALIDATE_FLYE_MAX_GB` | 0 (off) | Older assembly memory cap (either assembler), used only when none is configured; portal jobs always have one. |
| `PLASVALIDATE_MEDAKA_WRAPPER` | off | 1 runs Medaka through `medaka_consensus` instead of calling its steps directly. |
| `PLASVALIDATE_MEDAKA_HELPER` | on | 0 starts Medaka's Python afresh for every polish instead of keeping one helper per worker (saves its ~0.9 GB, costs ~2.5 CPU-s per polish). |
| `PLASVALIDATE_MEDAKA_HELPER_REQUESTS` | 50 | Polishes a Medaka helper runs before it is restarted. |
| `PLASVALIDATE_MAX_READ_BASES` | 1000000 | Longest read the pipeline loads; a longer one is skipped and counted in the log. A plasmid read, concatemers included, is far shorter. |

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

No-login use (`/demo`), per client:

- up to 96 barcodes a run (`PLASVALIDATE_MAX_ANON_BARCODES`);
- 5 GB across all of the client's unfinished uploads (`PLASVALIDATE_MAX_ANON_RUN_GB`), and at
  most three unfinished uploads at once; an upload abandoned before it is submitted is removed
  after 6 hours;
- one run at a time: the next is refused until the previous one finishes;
- the runs wait behind signed-in work, on a lower-priority queue.

A client is an IPv4 address, or an IPv6 /64, since IPv6 hosts rotate through their /64. Everyone
behind one NAT address shares one client's limits.
