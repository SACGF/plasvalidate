# Running your own copy

Most people should just use [plasvalidate.com](https://plasvalidate.com). If you want your
own copy, it needs Linux or WSL, because `mappy` (minimap2's Python binding) does not build
on Windows Python.

```bash
mamba env create -f environment.yml     # or: conda env create -f environment.yml
conda activate plasvalidate
pip install -e ".[web]"
plannotate setupdb                      # download pLannotate's databases (once)

plasvalidate initdb                     # create the SQLite schema
plasvalidate createuser --email you@lab.org --superuser    # prompts for the password
plasvalidate serve                      # web tier plus pipeline workers
```

That serves the portal on `http://127.0.0.1:8000`. Sign in with the account you just
created, then choose **+ New run → Generate example run** to exercise the whole workflow on
bundled ONT data without uploading anything.

`environment.lock.yml` pins the exact tool versions behind the published numbers; use it
instead of `environment.yml` to reproduce them.

Redis is required for the job queue. `plasvalidate serve` starts a private one if none is
running, but that keeps nothing across a restart, so for anything beyond a trial run install a
system Redis (`apt install redis-server`) and point `REDIS_URL` at it. For a public server (NGINX in
front, systemd, HTTPS, the settings that matter), see [deploy.md](deploy.md).

**Storage and retention.** Raw reads are kept after a run finishes so a sample can be
requeued without re-uploading: 7 days with an account, 24 hours for a no-login run. Results
are kept for 30 days with an account and 7 days without one (all configurable). A per-run upload cap and a per-user quota apply, and uploads pause
automatically when the server runs low on disk.

## Command line

The portal is the product, but the engine is usable directly for headless or scripted runs.
Two console scripts are installed:

| Command | Purpose | Subcommands |
|---|---|---|
| `plasvalidate` | the web portal | `serve`, `worker`, `dev`, `initdb`, `createuser`, `unblock-login`, `drain`, `resume` |
| `validation-engine` | the pipeline directly | `auto`, `run-barcode`, `benchmark`, `qc`, `export`, plus each individual stage |

Pipeline-wide flags (for example `-p` for parallelism) are parsed by the top-level parser
and must be given **before** the subcommand:

```bash
python -m validation_engine -p 6 auto <fastq_pass_dir> -o <out_dir>
```

Every pipeline setting and its flag is in [Pipeline settings](pipeline-settings.md);
`validation-engine auto --help` gives the same with each flag's default.

The tests are plain `unittest`. Run the portal suite with the repo root as the top-level
directory, so every module goes through its throwaway test database:

```bash
python scripts/run_tests.py                         # both suites in parallel (16 processes, ~20 s)
python -m unittest discover -s tests               # engine, one at a time
python -m unittest discover -s tests_web -t .      # portal (needs the web extra)
```
