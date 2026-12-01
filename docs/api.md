# The PlasValidate API (version 1)

A LIMS or a script can make a run, upload its reads, submit it, follow it and fetch its
results with a personal token, without the browser. The API is at `/api/v1` on the portal.
It arrived in PlasValidate 1.3.1.

## Turning it on

The API is **off** until the server's administrator turns it on, with `PLASVALIDATE_API` in the
service's environment ([configuration.md](configuration.md#api)):

| Value | Who may use it |
|---|---|
| `off` (the default) | No one. `/api/v1` answers 404 and the Account page shows no tokens. |
| `approved` | Accounts a superuser turns it on for: the **API** switch beside each account in the Workers page's user table. Turning it off again revokes the account's tokens. |
| `all` | Every account. |

Start with `approved` (deploy.md, step 7). Restart the service after changing it.

## Tokens

Make a token on your **Account** page, under **API tokens**: give it a name (what will use
it, for example "LIMS on lab-pc-3"), choose its access and when it expires (30 days, 90 days
or a year; the server can allow "Never"), and press **Make a token**. The token is shown
**once**: copy it then. Only a hash of it is kept, so it can't be shown again; make a new one
if it is lost, and revoke the old one.

- **Read results** lets the token read your runs and samples and download their files.
- **Read results and submit runs** also lets it upload reads and start runs.

A token acts as your account: it sees your runs and those of labs you are in, as you do in
the browser, but never with an administrator's rights, even if your account has them. Treat
it like a password. **Revoke** stops it at once. An account has at most 10 tokens.

Send it in a header with every request, never in the URL:

```
Authorization: Bearer pv_...
```

## What every answer looks like

Every JSON body carries `"schema_version": 1`. Version 1 grows only by adding fields; a field
renamed or removed would be version 2 under a new path. Errors are JSON too:
`{"schema_version": 1, "detail": "..."}`, with these codes:

| Code | When |
|---|---|
| 400 | The request isn't as expected, or a choice isn't offered (the detail says which). |
| 401 | No token, or one that is wrong, revoked or expired, or an account the API isn't on for. |
| 403 | The token lacks the access (`this token can't submit`), the account is suspended, or plain HTTP on an HTTPS-only server. |
| 404 | Not found, or not yours: another account's run is 404, not 403. |
| 409 | Already submitted, too many uploads open, or not finished yet. |
| 413 | Past the run's size cap or your storage quota. |
| 429 | Past a rate limit: wait `Retry-After` seconds (also `retry_after` in the body). |
| 503 | The server is being updated, or its queue is down: try again shortly. |

## Limits

| Limit | Default |
|---|---|
| Requests a minute, per token | 120 |
| Upload files a minute, per token (counted apart) | 1,200 |
| Failed tokens from one address, per 15 minutes | 50 |
| Uploads open at once (started, not submitted) | 5 |
| One run | 20 GB and 20,000 files, as in the browser |
| One account's storage | 50 GB, as in the browser |

An upload not touched for 6 hours is removed. `GET /me` says the limits that apply to you.

## Routes

`$PV` is the portal's address and `$TOKEN` your token; `-H "Authorization: Bearer $TOKEN"`
goes with every request.

### Who am I

```bash
curl -H "Authorization: Bearer $TOKEN" $PV/api/v1/me
```

`{"email", "scopes", "token": {"name", "expires_at"}, "limits": {...}}`. Read access.

### Make a run: upload, then submit (submit access)

1. **Start an upload.** `POST /runs` with `{"name": "Plate 7", "lab_id": null}` answers 201
   `{"upload_id", "state": "uploading", "files_url", "idle_expiry_hours": 6}`. The run itself
   exists once the upload is submitted; until then it is an upload, named by `upload_id`.

   ```bash
   curl -H "Authorization: Bearer $TOKEN" -H "Content-Type: application/json" \
        -d '{"name": "Plate 7"}' $PV/api/v1/runs
   ```

2. **Send each reads file** (FASTQ, FASTQ.gz or BAM) as multipart: a `relpath` field, its path
   in the run folder, which names its barcode, and the `file`. One file per request, as the
   browser sends them; files that aren't reads are skipped (`{"skipped": true}`).

   ```bash
   curl -H "Authorization: Bearer $TOKEN" \
        -F relpath=fastq_pass/barcode01/reads_0.fastq.gz \
        -F file=@fastq_pass/barcode01/reads_0.fastq.gz \
        $PV/api/v1/uploads/$UPLOAD/files
   ```

   Answers `{"ok": true, "barcode": "barcode01", "bytes": 12345}`. Send a file again to
   replace it, for example after a dropped connection.

3. **Optionally**, a sample sheet (`POST /uploads/{upload_id}/sample-sheet`, `-F file=@sheet.csv`)
   and design files to check the samples against (`POST /uploads/{upload_id}/references`,
   `-F file=@pMYB.fasta`, one per request).

4. **Submit** (`POST /uploads/{upload_id}/submit`):

   ```bash
   curl -H "Authorization: Bearer $TOKEN" -H "Content-Type: application/json" \
        -d '{"crosscheck": true, "auto_validate": true, "keep_results_days": 30}' \
        $PV/api/v1/uploads/$UPLOAD/submit
   ```

   Every field is optional: `crosscheck` (true), `auto_validate` (true),
   `reference_set_id` (a saved set of yours, instead of designs uploaded with it),
   `keep_results_days` (one of the choices the run page offers; null for the default) and
   `notify` (false; email you when it finishes, where the server sends mail). Answers 202
   `{"run_id", "queued", "run_url", "status_url"}`. A sheet that needs fixing answers 400 with
   `"keep": true`: the upload is kept, so send a corrected sheet and submit again. A second
   submit answers 409.

`GET /uploads/{upload_id}` lists the files an upload holds (to resume one), and
`DELETE /uploads/{upload_id}` cancels it and deletes its files. Runs, and their samples, are not
deleted over the API: do that on the run's page.

### Follow a run (read access)

- `GET /runs?limit=50&before={id}`: your runs and your labs', newest first;
  `{"runs": [{"id", "token", "name", "created_at", "status", "counts"}], "next"}`. Pass `next` as
  `before` for the next page.
- `GET /runs/{id}`: `{"id", "token", "name", "created_at", "status": "queued|running|finished",
  "counts": {"pending", "queued", "running", "done", "error"}, "crosscheck_pending",
  "results_expire_at", "reads_expire_at", "reads_deleted_at", "samples": [{"id", "barcode",
  "alias", "role", "status", "verdict", "qc_verdict", "validation", "reason", "length", "url"}]}`.
  Poll it every 30 seconds or so: a sample takes a minute or two.

From 1.3.5 the QC verdict and the comparison with the design are apart. `qc_verdict` is PASS, WARN or
FAIL and doesn't count the design; `verdict` is the same, kept for 1.3.5 only. `validation` is null
without a design, else `{"state": "MATCH|DIFFERS|PARTIAL|NO_MATCH|NOT_COMPARED", "label", "reason",
"notes": [...], "insert": true|false}`. Before 1.3.5 a difference from the design made `verdict`
FAIL; read `validation.state` for it now.

### Results (read access)

- `GET /samples/{id}`: `{"id", "run_id", "barcode", "alias", "role", "status", "verdict",
  "qc_verdict", "validation", "qc_steps": [{"key", "label", "state", "reasons"}], "reasons": [...], "measured": {"length", "circular", "coverage", "features",
  "plasmid_purity", "non_plasmid_reads", "ecoli_reads", "ref_identity", "ref_variants",
  "length_range", "agreement", "polish": {"subs", "inserted_bp", "deleted_bp"}}, "reference",
  "error", "started_at", "finished_at", "plasvalidate_version", "files": {name: url}}`.
- `GET /samples/{id}/files/{name}`, where `name` is one of those in `files`:

  | Name | File |
  |---|---|
  | `report` | the report, one HTML file |
  | `fasta` | the delivered sequence |
  | `gbk`, `csv` | the annotated plasmid (GenBank) and its features |
  | `vcf`, `differences`, `design` | with a design: the differences from it, and the design itself |
  | `qc` | `qc.json`: the QC record (verdict, reasons, what was measured), `schema_version` 1 |
  | `qc_summary` | the same as one row of `qc_summary.tsv` |
  | `provenance` | `<alias>.provenance.json`: the versions and settings that made it, where the run made one (1.3.1 on) |

### The schema

`GET /api/v1/openapi.json` (with a token) is the OpenAPI description of these routes. The
portal's own `/openapi.json` and `/docs` are not served.

## An example

`scripts/api_example.py` submits the bundled example reads with their design, waits for the
run to finish and saves the sample's VCF:

```bash
PV_TOKEN=pv_... python scripts/api_example.py --url https://plasvalidate.example.org
```

It uses only Python's standard library.
