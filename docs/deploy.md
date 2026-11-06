# Deploying PlasValidate

How the public server at [plasvalidate.com](https://plasvalidate.com) is meant to run: NGINX
terminating TLS in front, the portal behind it as a systemd service, and Redis, running as its
own system service, holding the job queue. To run your own, replace `plasvalidate.com` with
your host name throughout.

The portal is a normal ASGI app, so none of this is compulsory. It is the set-up the code is
written to expect, in the order a fresh host needs it. Every portal setting it mentions is
described in [configuration.md](configuration.md).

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

## Before you start

- **A Debian or Ubuntu server** with a DNS name that points at it. The commands use Debian's
  packages, where NGINX runs as `www-data` and Redis as `redis-server.service`; adjust those
  names on other systems.
- **NGINX 1.25.1 or newer** (`nginx -v`), for the `http2 on;` lines in step 6. Debian 13 and
  Ubuntu 24.10 or later ship one; on older releases, use nginx.org's packages (which run NGINX
  as `nginx`, not `www-data`, and read `/etc/nginx/conf.d/`), or write `listen 443 ssl http2;`
  and leave out `http2 on;`.
- **conda** (Miniforge, for example) for your admin user.
- **Memory.** The unit in step 5 is sized for a large host; for 8 cores and 16 GB, see "A
  smaller machine" in step 7.

Install the system packages:

```bash
sudo apt install git nginx redis-server certbot python3-certbot-nginx sqlite3 curl
```

## 1. Service user and data directory

```bash
sudo useradd --system --home-dir /var/lib/plasvalidate --shell /usr/sbin/nologin plasvalidate
sudo install -d -o plasvalidate -g plasvalidate -m 0750 /var/lib/plasvalidate
sudo usermod -aG plasvalidate www-data      # NGINX streams finished files from here (nginx.org: nginx)
```

The data directory holds uploads, results and the SQLite database. It is also the service
user's home, where Medaka keeps any model it can't store in the environment (step 3). The unit
in step 5 runs the portal with `UMask=0027`, so everything it writes is readable by its group
(which is how NGINX reads the deliverables it serves) and by no other user. The session key
file, `.secret_key`, is written 0600. Pipeline scratch goes to `/dev/shm/plasvalidate` (RAM) by
default.

For a data directory that already exists, bring it into line once:
`sudo chmod -R g+rX,o-rwx /var/lib/plasvalidate`, then
`sudo chmod 0600 /var/lib/plasvalidate/.secret_key`.

## 2. Install

As your admin user. The service user only needs to read the code and the environment.

```bash
sudo install -d -o "$USER" /opt/plasvalidate /opt/conda/envs
git clone https://github.com/SACGF/plasvalidate.git /opt/plasvalidate
cd /opt/plasvalidate
conda env create -f environment.lock.yml -p /opt/conda/envs/plasvalidate
/opt/conda/envs/plasvalidate/bin/pip install -e ".[web]"
```

`environment.lock.yml` pins the exact toolchain the 1.0 benchmark ran with (`environment.yml`
lists the same tools with minimum versions, for a fresh solve). `-p` puts the environment at the
path the unit uses, whichever conda creates it. GenBank references need Biopython (the
`genbank` extra); pLannotate already brings it into this environment, so there is nothing to
add.

Check that the commands run this checkout. An environment reused from an earlier install can
still point at another copy of the code:

```bash
/opt/conda/envs/plasvalidate/bin/plasvalidate --version
#   plasvalidate 1.3.2  (the release you installed)
/opt/conda/envs/plasvalidate/bin/python -c "import plasvalidate; print(plasvalidate.__file__)"
#   /opt/plasvalidate/plasvalidate/__init__.py
```

## 3. Annotation databases and Medaka models

pLannotate needs its databases downloaded once, and Medaka fetches a model the first time it
uses it. Both keep these inside the environment's package folders, so run the downloads as the
owner of the environment:

```bash
/opt/conda/envs/plasvalidate/bin/plannotate setupdb
/opt/conda/envs/plasvalidate/bin/validation-engine models fetch --set default
```

`models fetch --set default` installs the 14 models a run can need (about 28 MB): the
bacterial methylation model the portal polishes sup reads with by default, the sup model used
when a configuration turns methylation-aware polishing off, Medaka's default for reads whose
headers name no model, and the hac model of every hac basecaller Medaka knows (hac reads are
polished with their own model, picked from their headers). It prints one line per model and
exits 1 if any failed; `validation-engine models check` lists what is installed. Without this
step the first jobs download a model themselves, which needs outbound internet access (Medaka's
download has no timeout), and Medaka stores it in the service user's home when it can't write to
the environment. On a server with no network, copy the models from another install with
`models fetch --from <its medaka/data folder>` and set `PLASVALIDATE_OFFLINE=1`: a sample whose
reads need a model that isn't installed then errors, naming it, instead of waiting on the
network, and the worker logs any default model that is missing as it starts.

Then check that the service user sees both:

```bash
sudo -u plasvalidate /opt/conda/envs/plasvalidate/bin/plannotate databases > /dev/null && echo "pLannotate: ok"
sudo -u plasvalidate /opt/conda/envs/plasvalidate/bin/python -c \
    "import medaka.models as m; print(m.resolve_model('r1041_e82_400bps_bacterial_methylation'))"
#   a path under /opt/conda/envs/plasvalidate/lib/python3.10/site-packages/medaka/data/
```

## 4. Redis

The queue lives in Redis, so set it up to survive a restart and to stay private. In
`/etc/redis/redis.conf`:

- **`appendonly yes`.** Debian's Redis snapshots to disk; the append-only file as well means a
  crash or restart loses at most a second of queue changes. When a Redis without persistence
  restarts, every queued job is gone from it. The portal notices and queues its waiting
  barcodes again within a few minutes, but anything running at the time is lost.
- **`bind 127.0.0.1 -::1` and `protected-mode yes`** (Debian's defaults), so Redis listens on
  this machine only.
- **`requirepass`** set to a long random value, for example from `openssl rand -hex 32` (hex
  needs no escaping in the URL below). The queue stores jobs in a form that runs as the
  `plasvalidate` user when a worker picks them up, so any local account that can reach Redis
  could run code as that user.

Restart Redis and check that it now asks for the password:

```bash
sudo systemctl restart redis-server
redis-cli ping                     # (error) NOAUTH Authentication required.
```

The portal finds Redis through `REDIS_URL`, which carries the password, so it goes in
`/etc/plasvalidate.env`, the file for the service's secrets, not in the unit. systemd reads that
file before switching to the service user, so it can stay readable by root only:

```bash
sudo install -m 0600 /dev/null /etc/plasvalidate.env
sudoedit /etc/plasvalidate.env
```

```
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
Environment=PLASVALIDATE_XACCEL_PREFIX=/protected
Environment=PLASVALIDATE_HTTPS_ONLY=1
# REDIS_URL and the other secrets (step 4). The unit won't start without this file, and its
# values override the Environment= lines above.
EnvironmentFile=/etc/plasvalidate.env
ExecStart=/opt/conda/envs/plasvalidate/bin/plasvalidate serve
Restart=on-failure
RestartSec=5

# The pipeline is memory-hungry (Flye peaks hard on some barcodes). Keep it in its own
# cgroup so a runaway assembly can't take the machine down with it. Scratch files in
# /dev/shm count towards this limit too. These suit a large host; see step 7 for 16 GB.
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

**Sandboxing (recommended).** systemd can confine the service to what it needs. Add these lines
to `[Service]`, then check the score with `systemd-analyze security plasvalidate` and run the
sample data once (step 8) before relying on it:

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
`ReadWritePaths`. Don't add `MemoryDenyWriteExecute`: Medaka's PyTorch needs to write and run
code.

**GitHub sign-in (optional).** Add both keys to `/etc/plasvalidate.env`
(`sudoedit /etc/plasvalidate.env`):

```
PLASVALIDATE_OAUTH_GITHUB_CLIENT_ID=...
PLASVALIDATE_OAUTH_GITHUB_CLIENT_SECRET=...
```

Both come from a GitHub OAuth app whose authorisation callback URL is
`https://plasvalidate.com/auth/github/callback`. Leave them out and the sign-in page offers
passwords only.

The session signing key needs no setting: the portal generates one on first start and keeps it
in `/var/lib/plasvalidate/.secret_key`, so sign-ins survive restarts. Set
`PLASVALIDATE_SECRET_KEY` in `/etc/plasvalidate.env` only if you would rather keep it out of the
data directory; `python3 -c 'import secrets; print(secrets.token_hex(32))'` makes one.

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
registers from the sign-in page.

Sign-in lockouts are kept in Redis, so clearing them needs the service's `REDIS_URL`. Run
`unblock-login` through systemd, which reads the same file the service does:

```bash
sudo systemd-run --quiet --pipe --wait --collect --uid=plasvalidate --gid=plasvalidate \
    -p EnvironmentFile=/etc/plasvalidate.env -E PLASVALIDATE_DATA_DIR=/var/lib/plasvalidate \
    /opt/conda/envs/plasvalidate/bin/plasvalidate unblock-login --all
```

With no option it lists the lockouts instead; `--ip` or `--account` clears one of them.

## 6. NGINX and TLS

NGINX won't start while a certificate file it names is missing, so this takes two passes.

1. Remove Debian's default site, whose `listen 80 default_server` clashes with the one below:
   `sudo rm /etc/nginx/sites-enabled/default`.
2. Save the configuration below as `/etc/nginx/sites-available/plasvalidate` without its first
   `server` block (the one that names the certificate), and enable it:
   `sudo ln -s /etc/nginx/sites-available/plasvalidate /etc/nginx/sites-enabled/`, then
   `sudo nginx -t && sudo systemctl reload nginx`. (With nginx.org's packages, save it as
   `/etc/nginx/conf.d/plasvalidate.conf` instead.)
3. Get the certificate: `sudo certbot certonly --nginx -d plasvalidate.com`. certbot's timer
   renews it.
4. Add the first `server` block, then test and reload again.

```nginx
# Each request's timing and the connection it came on. When an upload fails, these show how long
# each file took, how much of it arrived, and whether files cut off together shared a connection.
log_format pv '$remote_addr [$time_local] "$request" $status $body_bytes_sent '
              'rt=$request_time rl=$request_length us=$upstream_status '
              'urt=$upstream_response_time conn=$connection reqs=$connection_requests '
              '$server_protocol';

# A floor under the portal's own limits (sign-in throttles, share-link lookups), which live in
# Redis and let everything through when Redis is down: per visitor address, sign-in and
# registration, starting an upload, and share links. Files of an upload already started are
# not limited (a folder sends hundreds).
limit_req_zone $binary_remote_addr zone=pv_auth:10m  rate=10r/m;
limit_req_zone $binary_remote_addr zone=pv_start:10m rate=30r/m;
limit_req_zone $binary_remote_addr zone=pv_share:10m rate=120r/m;
limit_req_status 429;

server {
    listen 443 ssl;
    http2 on;
    server_name plasvalidate.com;
    server_tokens off;                     # no NGINX version in headers or error pages
    access_log /var/log/nginx/plasvalidate.access.log pv;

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

    # 4. UPLOADS. A file whose body stops arriving for 5 minutes is cut off; the default, 60 s,
    #    can pass between packets on a busy Wi-Fi or a phone. (The upload page retries a cut-off
    #    file for about 2 minutes, then pauses with Resume.) This location's errors are logged
    #    at info level, so a cut-off upload says why ("client timed out", "client prematurely
    #    closed connection"). The proxy headers are repeated: a location that sets any of its
    #    own inherits none from the server.
    location ~ ^/(runs|demo)/upload/ {
        client_body_timeout 300s;
        error_log /var/log/nginx/plasvalidate.upload-error.log info;
        proxy_pass http://127.0.0.1:8000;
        proxy_set_header Host              $host;
        proxy_set_header X-Forwarded-For   $remote_addr;
        proxy_set_header X-Forwarded-Proto $scheme;
    }

    # 5. RATE LIMITS (the zones above). Each location repeats the proxy headers.
    location = /login {
        limit_req zone=pv_auth burst=10 nodelay;
        proxy_pass http://127.0.0.1:8000;
        proxy_set_header Host              $host;
        proxy_set_header X-Forwarded-For   $remote_addr;
        proxy_set_header X-Forwarded-Proto $scheme;
    }
    location = /register {
        limit_req zone=pv_auth burst=10 nodelay;
        proxy_pass http://127.0.0.1:8000;
        proxy_set_header Host              $host;
        proxy_set_header X-Forwarded-For   $remote_addr;
        proxy_set_header X-Forwarded-Proto $scheme;
    }
    location ~ ^/(runs|demo)/upload$ {
        limit_req zone=pv_start burst=10 nodelay;
        proxy_pass http://127.0.0.1:8000;
        proxy_set_header Host              $host;
        proxy_set_header X-Forwarded-For   $remote_addr;
        proxy_set_header X-Forwarded-Proto $scheme;
    }
    location ^~ /r/ {
        limit_req zone=pv_share burst=60 nodelay;
        proxy_pass http://127.0.0.1:8000;
        proxy_set_header Host              $host;
        proxy_set_header X-Forwarded-For   $remote_addr;
        proxy_set_header X-Forwarded-Proto $scheme;
    }

    # 6. X-ACCEL. Downloads are authorised by the app, then handed to NGINX to stream, so a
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

server {                                   # plain HTTP redirects to HTTPS
    listen 80;
    server_name plasvalidate.com;
    return 301 https://$host$request_uri;
}
```

If the host name also has an IPv6 address (an AAAA record), give each `listen` a twin for IPv6
with the same options, for example `listen [::]:443 ssl;` beside `listen 443 ssl;`.

The X-Accel location goes with `PLASVALIDATE_XACCEL_PREFIX=/protected`, which the unit sets.
Leave the variable unset and the app streams files itself, which works but ties up a worker per
download.

The forwarded headers matter. The app takes each visitor's address from `X-Forwarded-For` (set
to the address NGINX itself sees, so a visitor can't add addresses of its own) and the scheme
from `X-Forwarded-Proto`, trusting them only from this machine (gunicorn's
`FORWARDED_ALLOW_IPS`; set it to the proxy's address if NGINX runs on another machine). Without
the first, every visitor shares NGINX's address, which the per-client limits and the sign-in
throttle are keyed on. Without the second, or without `Host`, the app sees a different origin
from the browser's: it refuses every form and upload as cross-site (403, "cross-site request
refused"), and the GitHub callback URL is wrong.

Test and reload: `sudo nginx -t && sudo systemctl reload nginx`. The reload also gives NGINX's
workers the `plasvalidate` group from step 1.

## 7. Before going live

- **Firewall.** Only SSH, HTTP and HTTPS need to be reachable; the app (port 8000) and Redis
  listen on localhost only. For example:
  `sudo ufw default deny incoming && sudo ufw allow OpenSSH && sudo ufw allow 80,443/tcp && sudo ufw enable`.
- **Disk.** `df -h /var/lib/plasvalidate` must show under 75% used. No-login uploads pause at
  75% (`PLASVALIDATE_ANON_MAX_DISK_PCT`) and signed-in uploads at 90%
  (`PLASVALIDATE_MAX_DISK_PCT`). While no-login uploads are paused, `/demo` shows a notice in
  place of its upload button, so visitors can't try their own reads. Free space, or raise the
  threshold deliberately. Plain FASTQ uploads are gzipped on arrival once the disk is half full,
  and the pipeline gzips its scratch files once scratch is half full.
- **Scratch.** `/dev/shm` is RAM (half of it, by default). Budget about 300 MB per barcode
  running at once, or point `PLASVALIDATE_SCRATCH_DIR` at disk on a small-RAM machine.
- **Workers.** One pipeline worker per core left after the web workers, each running one
  barcode at a time, unless memory holds fewer (see [A smaller machine](#a-smaller-machine)
  below for how the count is chosen). Set `PLASVALIDATE_PIPELINE_WORKERS` to choose it
  yourself. Each worker keeps a Medaka helper with medaka and torch loaded, about 0.6 GB
  resident when it starts and 0.9 GB once it has polished; it is counted in the 2.3 GB per
  worker, or set `PLASVALIDATE_MEDAKA_HELPER=0`.
- **Job time limit.** A barcode may run for 4 hours before it is stopped
  (`PLASVALIDATE_JOB_TIMEOUT`, seconds). The largest repeat plasmid we have took 3 h 14 min on
  one thread; most barcodes take a minute or two.
- **What the privacy page promises.** It says runs are deleted after the retention period, data
  goes to no other service, and internet addresses are held briefly and expire on their own.
  Three things on the host can quietly break that, so settle them before launch:
  - backups stay on machines you run and expire within the results retention (30 days by
    default), as under [Backups](#backups). The database holds the deletion records (kept
    365 days, `PLASVALIDATE_AUDIT_DAYS`), which name runs and accounts by their ids; a backup
    kept longer keeps them longer too. A run deleted on request is gone from the backups
    only once the last backup holding it expires;
  - NGINX's access log records every visitor's address and the share-link URLs they open, so
    rotate it within a week (`daily` and `rotate 7` in `/etc/logrotate.d/nginx`, which covers
    every `/var/log/nginx/*.log`, the portal's own access and upload logs included);
  - the portal's own log, the systemd journal, names the client address of each no-login
    sample run, and journald keeps up to 10% of the filesystem (at most 4 GB) by default,
    which can be months: set `MaxRetentionSec=7day` in `/etc/systemd/journald.conf`.

  If any of these has to be kept longer, change the privacy page first.
- **The API.** It is off (`PLASVALIDATE_API=off`). To let a LIMS or a script use it, turn it on
  with `approved` first: then a superuser lets each account in with the "API" switch in the
  Workers page's user table, and the account makes its tokens on its Account page. `all` lets
  every account in, which suits a server inside your own organisation; read SECURITY.md's API
  section before using `all` on a public one. Check that NGINX's log format records no
  `Authorization` header (the default `combined` format doesn't). [api.md](api.md) has the
  routes.

### A smaller machine

**How the worker count is chosen.** `plasvalidate serve` works out the split once, at start,
and logs it ("PlasValidate - 8 core(s) -> 2 web worker(s) + 5 pipeline worker(s) ...; memory
15.6 GB (MemTotal) allows 5"). Run `sudo -u plasvalidate plasvalidate plan` to see the same
split and the reasoning without starting anything.

- **Memory** is the smaller of the machine's memory (`MemTotal`) and the service's hard limit
  (`MemoryMax=`, read from the cgroup). `MemoryHigh=` is not a limit for this: it slows the
  service down rather than stopping it. `PLASVALIDATE_MEMORY_GB` overrides what is read.
- **Web workers:** 1 when memory is under 12 GB, else 2.
- **Pipeline workers:** one per core left after the web workers, but no more than
  (memory - 2 GB) / 2.3 GB, rounded down, and at least one. With scratch in RAM (`/dev/shm`,
  the default) each worker counts 2.6 GB, since its scratch files live in memory too. The 2.3
  and 2 GB are `PLASVALIDATE_WORKER_MEMORY_GB` and `PLASVALIDATE_RESERVED_MEMORY_GB`.
- **An explicit count wins.** `PLASVALIDATE_PIPELINE_WORKERS` (or `--pipeline-workers`) is
  used as given, with a warning in the log when memory holds fewer.

A "16 GB" server reports about 15.6 GB, so it runs 5 pipeline workers, not 6: (15.6 - 2) / 2.6
= 5.2 with scratch in RAM, and (15.6 - 2) / 2.3 = 5.9 with scratch on disk. Before 1.3.1 it ran
6 unless the unit set 5. To keep 6, set `PLASVALIDATE_PIPELINE_WORKERS=6`, but only if the
machine holds 6 at peak without running short of memory.

**8 cores, 16 GB.** In the unit: `Environment=PLASVALIDATE_SCRATCH_DIR=/var/lib/plasvalidate/scratch`
(scratch on disk, so it doesn't take RAM; create it owned by `plasvalidate`, mode 0750), and
`MemoryHigh=13G`, `MemoryMax=14.5G`. The planner then runs 2 web and 5 pipeline workers:
(14.5 - 2) / 2.3 = 5.4. Leave Flye's cap alone: the portal gives Flye 16 GB of address space,
which is not memory (it reserves 4.6-4.9 GB but uses 0.2-1.1 GB), and a lower cap makes it
fail.

**4 cores, 8 GB.** In the unit: `Environment=PLASVALIDATE_WEB_WORKERS=1` (the planner chooses
it anyway; setting it makes the unit say so), pipeline workers left to the planner (2),
`Environment=PLASVALIDATE_SCRATCH_DIR=/var/lib/plasvalidate/scratch`, `MemoryHigh=6G` and
`MemoryMax=7G`. Keep the Medaka helper on, leave Flye's cap and the 4-hour job limit as they
are. A machine this size reports about 7.6 GB: (7.6 - 2) / 2.3 = 2.4, so 2 workers; with
scratch in `/dev/shm` (7.6 - 2) / 2.6 = 2.2, still 2. A 96-sample flow cell takes well over the
17 to 20 minutes it takes on the 8-core server: at least 1.1 CPU-hours spread over 2 to 3
cores, more when Medaka polishes on the CPU. Measured for 1.3.1 (FBC24981, 4 CPUs,
`MemoryMax=8G`, no swap, no GPU, 3 workers on the command line): 14.8 minutes, 0.72 CPU-hours,
no process killed for memory, and the same 96 sequences as a 12-worker run.

On the command line the same machine runs `validation-engine -p 2 auto ...` (or `-p 3` if a
measurement shows 3 fit); see [running-locally.md](running-locally.md#a-small-machine).

**Measuring a small machine.** To check a profile before relying on it:

1. Reference: a 12-worker run of FBC24981 on a large host with `CUDA_VISIBLE_DEVICES=` set, so
   Medaka polishes on the CPU as it will on the small machine
   (`scripts/benchmark/run_benchmark.py --flow-cell FBC24981 --workers 12`).
2. The limited run, with a new, empty annotation cache (`--annotate-cache-dir`):
   ```bash
   systemd-run --user --scope --unit=pv-small -p MemoryMax=8G -p MemorySwapMax=0 \
     -p AllowedCPUs=0-3 env CUDA_VISIBLE_DEVICES= /usr/bin/time -v bash -c \
     'nproc; python scripts/benchmark/run_benchmark.py --data D --out small4 \
        --flow-cell FBC24981 --workers 3; g=/sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup); \
      cat $g/memory.peak $g/memory.events'
   ```
   `nproc` must print 4; if the user manager doesn't delegate cpuset, use `taskset -c 0-3`.
3. The portal profile: `plasvalidate serve --port 8800` in the same scope with its own data
   directory and Redis database, and FBC24981 submitted from the browser or with
   `scripts/api_example.py`. Time from the first queued to the last finished sample, and the
   web worker's memory from `ps`.
4. Record the wall time, CPU time, `memory.peak`, the `oom_kill` count, each sample's verdict,
   and the sha256 of every delivered `*.final.fasta` (the sequence only). They must equal the
   reference run's: parallelism doesn't change a sequence.

## 8. Checks after deploying

```bash
curl -s -o /dev/null -w '%{http_code} %{redirect_url}\n' http://plasvalidate.com/    # 301 https://plasvalidate.com/
curl -s -o /dev/null -w '%{http_code}\n' https://plasvalidate.com/                  # 200 (the landing page)
curl -s https://plasvalidate.com/health                                             # {"status":"ok","version":"1.3.2"}
curl -s http://127.0.0.1:8000/health/ready                                          # on the host: "status":"ok", and "warnings":[] in its details
curl -s -o /dev/null -D - -H 'Accept-Encoding: gzip' https://plasvalidate.com/demo | grep -i '^content-encoding'   # gzip
curl -s https://plasvalidate.com/demo | grep -c 'id="anon-paused"'                   # 0: no-login uploads are open
curl -sI https://plasvalidate.com/demo | grep -i '^strict-transport-security'        # max-age=86400 (or what you set)
curl -sI https://plasvalidate.com/demo | grep -i '^content-security-policy'          # default-src 'self'; ...
curl -sI https://plasvalidate.com/demo | grep -i '^server:'                           # "server: nginx", no version
```

The app answers HEAD like GET, so `curl -I` and uptime monitors that send HEAD work too.

Then, in a browser, with no account:

1. `/` shows the landing page, and **Validate your reads** opens `/demo`, which offers
   **Upload & validate** rather than a notice that uploads are paused.
2. **Run sample data** starts a run and opens its live report, which becomes the finished report.
3. **Upload & validate** with a small FASTQ folder lands on the run's own page (`/r/run/...`),
   listing every barcode.
4. A finished report opens, and its downloads work. Downloads go through the X-Accel location:
   a 403 there means NGINX can't read the data directory (step 1's group change, then reload
   NGINX); a 404 usually means `PLASVALIDATE_XACCEL_PREFIX` doesn't match the location.

Most visitors, reviewers included, use the no-login path, so check it first. Then sign in with
the admin account: the **Workers** page lists the pipeline workers, and with GitHub configured
the sign-in page shows its button.

## Redeploying

`scripts/redeploy.sh` redeploys without losing work in progress:

1. It checks that the checkout can fast-forward, so a release that can't be pulled never
   stops the site.
2. It runs the regression panel on the incoming code, checked out into a temporary worktree
   (`scripts/regression/`): the bundled sample always, and the panel's public samples when
   `PLASVALIDATE_REGRESSION_DATA` and `PLASVALIDATE_REGRESSION_ELP` name them. If a delivered
   sequence, verdict or QC reason differs from `golden.tsv`, it stops with the site untouched.
   `PLASVALIDATE_REGRESSION=0` skips it.
3. It drains the queue (`plasvalidate drain`): the pipeline workers finish the barcode they
   are on and take nothing new. A barcode takes a minute or two (45 s median and under 3 min
   on the benchmark); the site stays up and new runs queue. If one is still running after 20
   minutes (`PLASVALIDATE_DRAIN_TIMEOUT`), the workers are resumed and nothing is stopped.
4. It refuses new uploads (`plasvalidate uploads pause`: the page says the portal is being
   updated) and waits up to 10 minutes (`PLASVALIDATE_UPLOAD_WAIT`) for the uploads in progress
   to go quiet, so the stop doesn't cut a file off part-way. An upload still going after that
   isn't lost: its page retries for about 2 minutes, then offers Resume. The refusal ends when
   the new code answers, when the script stops for any other reason, or on its own after 30
   minutes.
5. It stops the service, kills any stray portal processes, snapshots a SQLite database, pulls
   the code and starts the service again (after `systemctl daemon-reload`, so unit edits apply
   too).
6. Once `http://127.0.0.1:8000/health/ready` answers (`PLASVALIDATE_HEALTH_URL`), it allows new
   uploads and resumes the workers (`plasvalidate resume`), and the queued barcodes run on the
   new code. If the site doesn't answer, the workers stay suspended, so a broken release holds
   the queue instead of failing every barcode in it: fix it, then run `plasvalidate resume`
   (the script prints the command).

```bash
./scripts/redeploy.sh           # the usual way
./scripts/redeploy.sh --now     # emergency: no drain or upload wait; running barcodes end as errored
```

Run it as the checkout's owner, who must be able to `sudo`. It reads the service's
`plasvalidate` command and Redis from the unit (`ExecStart`, `Environment=` and
`EnvironmentFile=`), so the drain talks to the queue the workers use. If the drain finds no
workers in that Redis it stops rather than assume the queue is empty. The suspension is kept in
Redis, so the restarted workers wait until they are resumed. These override what it works out:

| Variable | Default | Notes |
|---|---|---|
| `PLASVALIDATE_SERVICE` | `plasvalidate` | The systemd unit. |
| `PLASVALIDATE_REPO_DIR` | the checkout the script is in | The checkout to update. |
| `PLASVALIDATE_BRANCH` | the current branch | A branch to check out and deploy. |
| `PLASVALIDATE_BIN` | the unit's `ExecStart` | The `plasvalidate` command used to drain and resume. |
| `REDIS_URL` | the unit's, else `redis://127.0.0.1:6379/0` | The queue's Redis. |
| `PLASVALIDATE_DRAIN_TIMEOUT` | 1200 | Seconds to wait for running barcodes. |
| `PLASVALIDATE_UPLOAD_WAIT` | 600 | Seconds to wait for uploads in progress. |
| `PLASVALIDATE_DATA_DIR` | the unit's, else `/var/lib/plasvalidate` | Where the upload wait looks (as the folder's owner). |
| `PLASVALIDATE_HEALTH_URL` | `http://127.0.0.1:8000/health/ready` | The page that must answer before the workers resume. |
| `PLASVALIDATE_REGRESSION` | 1 | 0 skips the regression panel. |
| `PLASVALIDATE_REGRESSION_DATA` | none | The `plasmid_2025.04` root, for the panel's public samples. |
| `PLASVALIDATE_REGRESSION_ELP` | none | The ELP set's folder of `barcodeNN` folders. |

`redeploy.sh` only updates the code. Before you start, see whether the release changes the
dependencies:
`git -C /opt/plasvalidate fetch && git -C /opt/plasvalidate diff --stat HEAD @{u} -- pyproject.toml environment.lock.yml`.
If it does, do the same steps by hand, so the environment changes while nothing runs:

```bash
export REDIS_URL="$(sudo sed -n 's/^REDIS_URL=//p' /etc/plasvalidate.env)"
PV=/opt/conda/envs/plasvalidate/bin/plasvalidate
$PV drain                          # go on only if it exits 0; otherwise the workers are resumed
$PV uploads pause                  # new uploads wait for the restart
sudo -u plasvalidate $PV uploads wait
sudo systemctl stop plasvalidate
git -C /opt/plasvalidate pull --ff-only
/opt/conda/envs/plasvalidate/bin/pip install -e "/opt/plasvalidate[web]"
sudo systemctl start plasvalidate
$PV uploads resume
$PV resume                         # after the checks in step 8
```

For a tool change, rebuild the environment in place of the `pip` line:
`conda env remove -p /opt/conda/envs/plasvalidate`, then the `conda env create` and `pip install`
lines of step 2, and step 3.

### Redeploy from the admin page

The Workers page (`/logs`) has a **Redeploy** button that runs the same `redeploy.sh` without
an SSH session, and shows its progress, its result and the end of its log. The website can't
run it itself (the script stops the service the website runs in, and needs root), so the
button only leaves a request file, `/var/lib/plasvalidate/deploy/redeploy.request`. A path unit
sees it and starts a root service, which deletes the request and runs
`scripts/redeploy_requested.sh`: `redeploy.sh` as the checkout's owner, with that user's sudo,
as if they had typed it. The script never reads the request (the website can write that
folder), and writes its status and log to `/var/lib/plasvalidate-redeploy`, owned by root and
readable by the `plasvalidate` group. So the most a forged request can do is deploy the branch
the checkout already tracks.

Set it up once:

```ini
# /etc/systemd/system/plasvalidate-redeploy.path
[Unit]
Description=Redeploy PlasValidate when an admin asks on the Workers page
[Path]
PathExists=/var/lib/plasvalidate/deploy/redeploy.request
Unit=plasvalidate-redeploy.service
[Install]
WantedBy=multi-user.target

# /etc/systemd/system/plasvalidate-redeploy.service
[Unit]
Description=Redeploy PlasValidate (asked for on the Workers page)
[Service]
Type=oneshot
Group=plasvalidate
# 0022: the pull writes the code the portal's user must read; StateDirectoryMode keeps the log private
UMask=0022
StateDirectory=plasvalidate-redeploy
StateDirectoryMode=0750
TimeoutStartSec=2h
# the same settings as for redeploy.sh over SSH, for example:
# Environment=PLASVALIDATE_REGRESSION_DATA=/data/plasmid_2025.04
ExecStart=/opt/plasvalidate/scripts/redeploy_requested.sh /var/lib/plasvalidate/deploy/redeploy.request /var/lib/plasvalidate-redeploy
```

```bash
sudo systemctl daemon-reload
sudo systemctl enable --now plasvalidate-redeploy.path
```

The checkout's owner (`stat -c %U /opt/plasvalidate`) needs sudo without a password, as the
`ubuntu` user on a cloud image has. With another data directory, change the path in both
units; with another state directory, also set `PLASVALIDATE_REDEPLOY_STATE` on the portal's
unit. `systemctl status plasvalidate-redeploy` and `journalctl -u plasvalidate-redeploy` show
a run from the server side. A release that changes the environment still needs the steps above
by hand; the page says so beside the button.

`redeploy_requested.sh` runs `redeploy.sh` under umask 022 whatever the unit says, and after
the pull `redeploy.sh` checks the portal's user can read the checkout: if not, it gives it
read access again (`chmod -R o+rX`, as a clone has), and if that isn't enough it stops
without starting the service and says why. When a redeploy stops, the Deploy card says how
far it got: before the service was stopped (the old code still runs), after stopping it, or
after the pull (the checkout is on the new commit and the site didn't start).

## Backups

Back up daily:

- **The database.** `scripts/backup.sh` copies it with SQLite's own backup command (safe while
  the portal runs; WAL mode), checks the copy with `PRAGMA integrity_check`, compresses it,
  encrypts it when `BACKUP_GPG_RECIPIENT` is set, copies it to `BACKUP_DEST` (rsync, for example
  the lab NAS) and deletes local copies older than 30 days. Run it nightly from a timer, as the
  service user so the files keep their owner:

  ```ini
  # /etc/systemd/system/plasvalidate-backup.service
  [Unit]
  Description=PlasValidate database backup
  [Service]
  Type=oneshot
  User=plasvalidate
  EnvironmentFile=/etc/plasvalidate.env
  Environment=BACKUP_DEST=nas:/volume1/backups/plasvalidate/
  ExecStart=/opt/plasvalidate/scripts/backup.sh

  # /etc/systemd/system/plasvalidate-backup.timer
  [Unit]
  Description=Nightly PlasValidate database backup
  [Timer]
  OnCalendar=*-*-* 03:15
  Persistent=true
  [Install]
  WantedBy=timers.target
  ```

  `sudo systemctl enable --now plasvalidate-backup.timer`; `systemctl list-timers` shows the
  next run, and `systemctl status plasvalidate-backup` a failed one. Once a month, restore the
  latest copy into a scratch folder and open it (`sqlite3 copy.sqlite 'select count(*) from
  run'`): a backup is only as good as its last restore. With PostgreSQL, use `pg_dump`.
  `scripts/redeploy.sh` also snapshots the database beside itself
  (`db-pre-<commit>.sqlite`, the last 5 kept) before each update, and the portal refuses to
  start if a column the release needs could not be added.
- **The keys.** `/var/lib/plasvalidate/.secret_key` (unless `PLASVALIDATE_SECRET_KEY` is set)
  and `/etc/plasvalidate.env`. Losing the session key only signs everyone out.
- **Results.** `/var/lib/plasvalidate/user/` holds each user's results, reference sets and
  sample sheets. The `uploads` folders inside it hold raw reads, which are large and kept only
  for re-runs; leave them out if space is short, at the cost of re-uploading to re-run a
  restored sample.

Keep the backups on machines you run and expire them within the results retention (step 7).
Redis needs no backup: the portal queues its waiting barcodes again when it finds them missing
from the queue. To restore, stop the service, put the files back owned by
`plasvalidate:plasvalidate` (the database from a decompressed backup copy, renamed to
`plasvalidate.db`),
and start it.

## Logs

- The portal and its pipeline workers log to standard output, which systemd keeps in the
  journal: `journalctl -u plasvalidate`. The journal rotates itself; its size cap is
  `SystemMaxUse=` and its age cap `MaxRetentionSec=`, both in `/etc/systemd/journald.conf`.
- Every error the portal and its workers log is also kept in the database for 30 days and
  shown on the admin **Errors** page (`/admin/errors`, linked from the Workers page), with its
  traceback, beside the samples whose pipeline job failed. Passwords in addresses are masked;
  at most 60 errors a minute per process are kept, and at most 10,000 in all.
- NGINX's access and error logs are rotated by `/etc/logrotate.d/nginx`.
- Redis logs to `/var/log/redis/`, rotated by its package.

Step 7 says how long the journal and the access log may keep visitors' addresses.

## Settings

The unit in step 5 sets what a public server needs: `PATH`, `PLASVALIDATE_DATA_DIR`,
`PLASVALIDATE_XACCEL_PREFIX` and `PLASVALIDATE_HTTPS_ONLY`, with `REDIS_URL` and the secrets in
`/etc/plasvalidate.env`. Every other setting, with its default and units, and the limits built
into the code are in [configuration.md](configuration.md). Add a setting to the unit as another
`Environment=` line, or to `/etc/plasvalidate.env` if it is a secret.

Settings are read at start-up. To apply a change without killing running barcodes, run
`./scripts/redeploy.sh`: with no new commits it drains, restarts the service and resumes.
