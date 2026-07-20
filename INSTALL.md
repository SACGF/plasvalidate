# Installing PlasValidate

A self-hosted install on a fresh Ubuntu host with `sudo`. The goal is a running
`plasvalidate serve` that you own and manage.

**Steps 1-9 are the whole install** (web tier + pipeline workers on
`127.0.0.1:8000`).

The appendices are optional extras for keeping it running unattended (start on
boot, one-command updates). Putting it behind a public domain or reverse proxy is
up to you and out of scope here.

---

## 1. Get the code

Clone the repository however you normally authenticate to GitHub (HTTPS, SSH, or a
deploy key):

```bash
git clone https://github.com/SACGF/plasvalidate.git
cd plasvalidate
```

> **Upgrading an existing deployment?** The repository was renamed from
> `placementproj` to `plasvalidate`. If an older checkout still lives at
> `/home/ubuntu/placementproj`, rename the directory and update its systemd unit
> in lockstep - `WorkingDirectory=` in `/etc/systemd/system/plasvalidate.service`
> (Appendix A) and the `cd ~/plasvalidate` line in your `plasdeploy` helper
> (Appendix B) must both point at the new path, followed by
> `sudo systemctl daemon-reload`.

## 2. Install Miniforge (conda + mamba)

```bash
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"
bash Miniforge3-Linux-x86_64.sh          # accept defaults; then open a new shell or:
source ~/.bashrc

conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict
```

## 3. Create the environment and install the app

```bash
mamba env create -f environment.yml      # solves the bioinformatics stack (Flye, Medaka, ...)
conda activate plasvalidate
pip install -e ".[web]"                   # installs both CLIs + the web deps
```

Confirm the tools resolve inside the env:

```bash
command -v plasvalidate flye medaka samtools minimap2
# all should be under .../miniforge3/envs/plasvalidate/bin
```

## 4. Download the pLannotate database (once)

Annotation needs pLannotate's BLAST databases, which are not bundled:

```bash
plannotate setupdb
```

## 5. Redis (the job-queue broker)

```bash
sudo apt install -y redis-server
sudo systemctl enable --now redis-server
redis-cli -h 127.0.0.1 ping              # -> PONG
```

## 6. Persistent storage

Put the data directory (uploads, deliverables, and the database) on a persistent
volume, not the instance's ephemeral root disk. If you have a fresh attached
volume (for example `/dev/vdb`), partition, format, and mount it. **Do not format
a volume that already holds data.**

```bash
lsblk -f                                                     # find the device
sudo parted /dev/vdb --script mklabel gpt mkpart primary ext4 0% 100%
sudo mkfs.ext4 -L data /dev/vdb1
sudo mkdir -p /data && sudo mount /dev/vdb1 /data
sudo chown "$USER:$USER" /data

# persist across reboots (get the UUID from: sudo blkid /dev/vdb1)
echo 'UUID=<uuid-from-blkid> /data ext4 defaults,nofail 0 2' | sudo tee -a /etc/fstab
sudo mount -a                                                # errors here = fix fstab before rebooting

mkdir -p /data/plasvalidate
```

(No spare volume? Just `mkdir -p /data/plasvalidate` on the root disk to try it out.)

## 7. Configuration

All settings live in one file. `WEB_WORKERS=2 / PIPELINE_WORKERS=1 /
PIPELINE_THREADS=2` is a good split for a 4 vCPU / 8 GB box (one assembly at a
time with 2 threads; RAM-safe).

```bash
sudo tee /etc/plasvalidate.env >/dev/null <<'EOF'
PLASVALIDATE_DATA_DIR=/data/plasvalidate
PLASVALIDATE_SECRET_KEY=REPLACE_ME
REDIS_URL=redis://127.0.0.1:6379/0
PLASVALIDATE_WEB_WORKERS=2
PLASVALIDATE_PIPELINE_WORKERS=1
PLASVALIDATE_PIPELINE_THREADS=2
PLASVALIDATE_AUTH_BACKEND=local
# PLASVALIDATE_HTTPS_ONLY=1        # only if you put your own HTTPS proxy in front
# PLASVALIDATE_MAX_RUN_GB=100      # per-run upload cap (default 20)
EOF

# generate a real session key, then lock the file down (it holds a secret):
sudo sed -i "s|REPLACE_ME|$(openssl rand -hex 32)|" /etc/plasvalidate.env
sudo chown root:root /etc/plasvalidate.env
sudo chmod 600 /etc/plasvalidate.env
```

Load it into your shell (needed for the next two steps):

```bash
set -a; source <(sudo cat /etc/plasvalidate.env); set +a
echo "data=$PLASVALIDATE_DATA_DIR  redis=$REDIS_URL"        # sanity check (not the secret)
```

## 8. Create your admin account

```bash
plasvalidate createuser --email you@org --password 'strong-pw' --superuser
```

## 9. Run it

```bash
plasvalidate serve                       # web tier + pipeline workers, foreground
```

It serves on `127.0.0.1:8000`.

---

# Appendix A. Run as a systemd service

So the app starts on boot and restarts on failure, instead of running in the
foreground. Run the whole process tree **inside the conda env** with `conda run`,
so the pipeline subprocesses (Flye, Medaka, ...) are on `PATH` - running it any
other way under systemd gives a bare `PATH` and the classic "flye not found".

```bash
sudo tee /etc/systemd/system/plasvalidate.service >/dev/null <<'EOF'
[Unit]
Description=PlasValidate portal (web + pipeline workers)
After=network-online.target redis-server.service
Wants=network-online.target redis-server.service

[Service]
Type=simple
User=ubuntu
WorkingDirectory=/home/ubuntu/plasvalidate
EnvironmentFile=/etc/plasvalidate.env
ExecStart=/home/ubuntu/miniforge3/bin/conda run --no-capture-output -n plasvalidate plasvalidate serve --host 127.0.0.1 --port 8000
Restart=always
RestartSec=3
KillMode=mixed
TimeoutStopSec=30

[Install]
WantedBy=multi-user.target
EOF

sudo systemctl daemon-reload
sudo systemctl enable --now plasvalidate
journalctl -u plasvalidate -f            # watch for "Application startup complete"
```

# Appendix B. One-command redeploys

Set up the `plasdeploy` helper so future updates are a single command (stop, kill
strays, pull, daemon-reload, restart the service):

```bash
chmod +x scripts/redeploy.sh
cat >> ~/.bashrc <<'EOF'

# quick redeploy of PlasValidate
plasdeploy() {
  conda activate plasvalidate 2>/dev/null
  cd ~/plasvalidate || return 1
  bash scripts/redeploy.sh
}
EOF
source ~/.bashrc
```

From then on, to ship an update: **`plasdeploy`**.

---

## Troubleshooting

- **"flye not found on PATH"** - the service is not running inside the conda env.
  Confirm the `ExecStart` uses `conda run -n plasvalidate` (Appendix A), then
  `sudo systemctl daemon-reload && plasdeploy`.
- **Redis "Name or service not known"** - use `redis://127.0.0.1:6379/0`, not
  `localhost`; some minimal cloud images do not resolve `localhost`.
- **A stale worker keeps running old code / wrong env** - `plasdeploy` kills stray
  processes and restarts one clean stack. Never leave a manual `plasvalidate serve`
  running alongside the service.
- **Schema changed after an update** - stop the service, remove the SQLite DB and
  the storage subdirs, re-create your superuser, start again. (Fine for a review
  box; use Alembic migrations for real data.)
- **Uploads paused** - the volume is above `PLASVALIDATE_MAX_DISK_PCT` (75%); the
  retention reaper frees space as runs age out, or raise the threshold.
