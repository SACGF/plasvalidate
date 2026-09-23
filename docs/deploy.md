# Deploying PlasValidate

How the public server at [plasvalidate.com](https://plasvalidate.com) is meant to be run:
NGINX terminating TLS in front, the portal behind it as a systemd service, Redis for the
job queue.

The portal is a normal ASGI app, so none of this is compulsory. What follows is the
configuration it is written to expect, and the settings that will bite you if they are
left at their defaults.

## The pieces

```
browser --HTTPS 443--> NGINX --proxy--> gunicorn (uvicorn workers, 127.0.0.1:8000)
                         |                  |
                         |                  +-- pipeline workers (RQ) --> Flye / Medaka / ...
                         +-- serves finished files directly (X-Accel-Redirect)
                                            |
                                      Redis (queue)   data dir (uploads, deliverables, SQLite)
```

`plasvalidate serve` starts the web tier and the pipeline workers together, and starts
Redis if it isn't already running.

## NGINX

Four settings matter. The first one will break uploads if you leave it alone.

```nginx
server {
    listen 443 ssl http2;
    server_name plasvalidate.com;

    ssl_certificate     /etc/letsencrypt/live/plasvalidate.com/fullchain.pem;
    ssl_certificate_key /etc/letsencrypt/live/plasvalidate.com/privkey.pem;

    # 1. UPLOAD SIZE. NGINX's default is 1 MB, which rejects every real run. The portal's
    #    own per-run cap is PLASVALIDATE_MAX_RUN_GB (20 GB); 0 disables NGINX's check and
    #    lets the app enforce it, with the disk-percent guard and the per-user quota.
    client_max_body_size 0;

    # 2. TIMEOUTS. A 20 GB upload over a slow line, and a report poll during a long run,
    #    both outlive the 60 s defaults.
    proxy_read_timeout    3600s;
    proxy_send_timeout    3600s;
    proxy_request_buffering off;          # stream uploads through rather than spooling

    # 3. COMPRESSION. Reports are one self-contained HTML file whose bulk is the per-base
    #    support arrays: ~250 KB, ~4x smaller gzipped. The JSON the live report polls for
    #    compresses about as well. The app does NOT compress anything itself.
    gzip              on;
    gzip_min_length   1000;
    gzip_comp_level   5;
    gzip_types        text/html text/css application/javascript application/json text/tab-separated-values;
    gzip_proxied      any;

    location / {
        proxy_pass http://127.0.0.1:8000;
        proxy_set_header Host              $host;
        proxy_set_header X-Real-IP         $remote_addr;
        proxy_set_header X-Forwarded-For   $proxy_add_x_forwarded_for;
        proxy_set_header X-Forwarded-Proto $scheme;   # the app marks cookies Secure off this
    }

    # 4. X-ACCEL. Deliverable downloads are authorised by the app, then handed to NGINX to
    #    stream, so a multi-GB export never occupies a Python worker. The alias must point at
    #    PLASVALIDATE_DATA_DIR, and the location must match PLASVALIDATE_XACCEL_PREFIX.
    location /protected/ {
        internal;
        alias /var/lib/plasvalidate/;     # = PLASVALIDATE_DATA_DIR, trailing slash required
    }
}

server {                                   # plain HTTP redirects; NAR requires HTTPS on 443
    listen 80;
    server_name plasvalidate.com;
    return 301 https://$host$request_uri;
}
```

With that `location`, set `PLASVALIDATE_XACCEL_PREFIX=/protected`. Leave the variable unset
and the app streams files itself, which works but ties up a worker per download.

## systemd

`scripts/redeploy.sh` expects a unit named `plasvalidate` (override with
`PLASVALIDATE_SERVICE`). It stops the service, kills strays, fast-forwards the checkout and
starts it again.

```ini
[Unit]
Description=PlasValidate portal
After=network.target redis-server.service

[Service]
Type=simple
User=plasvalidate
WorkingDirectory=/opt/plasvalidate
Environment=PLASVALIDATE_DATA_DIR=/var/lib/plasvalidate
Environment=PLASVALIDATE_XACCEL_PREFIX=/protected
Environment=PLASVALIDATE_HTTPS_ONLY=1
EnvironmentFile=-/etc/plasvalidate.env
ExecStart=/opt/conda/envs/plasvalidate/bin/plasvalidate serve
Restart=on-failure
RestartSec=5

# The pipeline is memory-hungry (Flye peaks hard on some barcodes). Keep it in its own
# cgroup so a runaway assembly can't take the machine down with it.
MemoryHigh=48G
MemoryMax=56G
MemorySwapMax=0

[Install]
WantedBy=multi-user.target
```

Put the secrets in `/etc/plasvalidate.env` (mode 0600), not in the unit:

```
PLASVALIDATE_SECRET_KEY=<random 32+ chars; sessions survive restarts only if this is fixed>
PLASVALIDATE_GITHUB_CLIENT_ID=...
PLASVALIDATE_GITHUB_CLIENT_SECRET=...
```

## Settings worth reviewing before going live

| Variable | Default | Why you might change it |
|---|---|---|
| `PLASVALIDATE_HTTPS_ONLY` | off | **Set to 1** behind TLS so session cookies are marked Secure |
| `PLASVALIDATE_SECRET_KEY` | generated per data dir | Fix it, or every restart logs everyone out |
| `PLASVALIDATE_DATA_DIR` | `data/plasvalidate` | Put it on the big volume; it holds uploads, results and the database |
| `PLASVALIDATE_SCRATCH_DIR` | `/dev/shm` | Working files are RAM by default (fast). Budget ~300 MB per concurrent barcode, or point it at disk on a small-RAM box |
| `PLASVALIDATE_PIPELINE_WORKERS` | cores − 4 | How many barcodes run at once; also the RAM multiplier above |
| `PLASVALIDATE_MAX_RUN_GB` / `_MAX_ANON_RUN_GB` | 20 / 5 | Per-run upload caps |
| `PLASVALIDATE_USER_QUOTA_BYTES` | 50 GB | Total per signed-in user |
| `PLASVALIDATE_MAX_DISK_PCT` / `_ANON_MAX_DISK_PCT` | 90 / 75 | No-login uploads pause first, keeping the last of the disk for account holders |
| `PLASVALIDATE_RETENTION_DAYS` / `_INPUT_RETENTION_HOURS` | 30 / 168 | Signed-in results and raw reads |
| `PLASVALIDATE_ANON_RETENTION_DAYS` / `_ANON_INPUT_RETENTION_HOURS` | 7 / 24 | No-login equivalents |
| `DATABASE_URL` | SQLite in the data dir | SQLite runs in WAL mode and is fine for a single host; point at PostgreSQL if you outgrow it |

## Checks after deploying

```bash
curl -sI https://plasvalidate.com/            | head -1   # 200, and HTTPS on 443
curl -s  https://plasvalidate.com/health                  # {"status":"ok",...}
curl -sI https://plasvalidate.com/ -H 'Accept-Encoding: gzip' | grep -i content-encoding
```

Then, in a browser, with no account:

1. `/demo` loads and the sample-data button starts a run.
2. Upload a small FASTQ folder; you land on a run page listing every barcode.
3. A finished report opens, and its download links work (these are the X-Accel paths).

The no-login path is the one NAR reviewers will use, so it is the one to check first.
