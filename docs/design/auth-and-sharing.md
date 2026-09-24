# Design: anonymous UUID-shareable runs + optional social login

> **Superseded.** This is the design written before the build, kept for the reasoning behind
> it. What was built differs in places: sharing is one link per report plus a read-only run
> page, not one token per run; no-login runs belong to an internal account and are never
> claimed; GitHub is the only social sign-in, and it never attaches itself to an existing
> account by email; there are no Alembic migrations. For what is implemented, see
> [plasvalidate/README.md](../../plasvalidate/README.md) (access model) and
> [docs/deploy.md](../deploy.md) (running the server, every setting).

Status: draft for review (Chung)
Author: Ashton Pooley
Scope: design only, no application code changes in this document

## 1. Problem and requirement

We want to submit the PlasValidate portal to a journal Web Server issue (e.g. *Nucleic
Acids Research*). The NAR Web Server author guidelines require that a submitted web
application be **usable without forcing the reader to register or log in**. A reviewer, or
anyone reading the paper, has to be able to run the tool and see a result without creating
an account. Our portal today does the opposite: every meaningful route is gated behind
`auth.current_user`, so an anonymous visitor can only reach the landing page, the guide,
and the bundled `/demo` report.

Two goals follow from this, and they pull in slightly different directions:

- **(a) Anonymous shareable access.** A visitor can run a validation and view or download
  the result with no account. The result is reachable by URL so it can be shared (with a
  collaborator, or as a supplementary link in a paper) without either party logging in.
- **(b) Optional accounts.** A user who *does* sign in can keep their runs grouped under a
  "my runs" list so they do not lose them, and can come back to them later. Sign-in must
  never be a precondition for (a).

The common pattern for reconciling the two, and the one a colleague pointed at from the
SACGF `pededit` app, is: put each run behind an **unguessable URL** (a long random token)
so it is private-by-URL and shareable, and layer **optional social login** on top so
signed-in users get grouping and retention. This document works that pattern into the
PlasValidate codebase as it actually stands.

## 2. Current architecture (grounded)

Cited so the proposal stays concrete. File and symbol references are to the tree at the
time of writing.

### Data model (`plasvalidate/models.py`)

- `Run` is keyed by an autoincrement integer PK `Run.id`. It already carries a
  `Run.token` column, defaulted from `models._short_token()`, which is
  `uuid.uuid4().hex[:8]` (8 hex characters, **32 bits**). Today that token is purely
  cosmetic: it makes a run "quotable" in the UI and is baked into archive-copy and
  samplesheet filenames (`services.py` around lines 230 and 347). It is `index=True` but
  **not unique**, and it is **not used as a route lookup key** anywhere. It is not a
  security capability.
- `Run.owner_id` is **already nullable** (`Mapped[Optional[int]]`, `ForeignKey("user.id")`,
  `index=True`). That is a helpful head start: the schema can already represent an
  ownerless run, even though no code path creates one.
- `Sample` is keyed by integer `Sample.id`, belongs to a run via `Sample.run_id`, and has
  no token of its own. The report and download routes are addressed per-sample by that
  integer id.
- `Job` holds `Job.deliverables_path` (a persistent output dir) and `Job.subtree_path`
  (scratch).
- `Configuration` and `ReferenceSet` also have nullable `owner_id`.

### Access control (`plasvalidate/auth.py`)

- Sessions are signed cookies via Starlette `SessionMiddleware` (`app.py` line 55:
  `max_age` 30 days, `same_site="lax"`, `https_only` from settings). `login_session`
  stores only `request.session["user_id"] = user.id`.
- `current_user` resolves the session or raises 401. `optional_user` returns `None` for an
  anonymous visitor and is already used on the public-ish pages (`index`, `guide`,
  `contact`, `demo`, `login`, `register`).
- The authorisation rule is `owns_run(run, user)` = `run is not None and
  (user.is_superuser or run.owner_id == user.id)`. `authorize_run` and `authorize_sample`
  wrap it and raise **404** (not 403) so a user cannot probe which integer ids exist.
- Every report and download route is gated: `report`, `report_html_download`,
  `export_bundle`, `size_candidate_report`, `size_candidate_export`,
  `export_run_bundle`, and `api/samples/{sample_id}/report-data` all take
  `user=Depends(auth.current_user)` and then call `authorize_sample` / `authorize_run`
  (`app.py` ~1897 onward). There is currently **no token-based path** into any of them.
- Precedent worth noting: `/demo` and `/demo/report` already serve a real, self-contained
  report to anonymous visitors with no compute and no state. Anonymous serving is not new
  ground for the app, only anonymous *runs* are.

### Storage layout (`plasvalidate/config.py`)

- Persistent storage is namespaced **per user**: `settings.user_root(uid)` =
  `data_dir/user/<uid>/`, with `user_uploads_dir`, `user_deliverables_dir`,
  `user_samplesheets_dir`, `user_references_dir`, `user_refval_dir` beneath it.
- Deliverables for a sample live at
  `user_deliverables_dir(owner_id)/run{run_id}/{barcode}` (see `app.py` `_deliverables_dir`
  ~1830 and `services._deliverables_src` ~337). **This path is keyed on `owner_id`.** That
  is the single biggest coupling this design has to break: an ownerless run has no `uid`
  to hang its files off.
- `USER_QUOTA_BYTES` (default 5 GB) is a per-user quota measured by `user_usage_bytes(uid)`
  over the per-user tree. Anonymous runs have no user bucket to charge against.
- Retention already exists: `PLASVALIDATE_RETENTION_DAYS` (default 7) auto-deletes finished
  runs and `PLASVALIDATE_INPUT_RETENTION_HOURS` (default 24) drops raw reads, via
  `services.purge_expired_runs` / `purge_expired_inputs` on a background loop.

### Auth backend seam (`plasvalidate/config.py`, `plasvalidate/auth.py`)

- `settings.auth_backend` is read once from `PLASVALIDATE_AUTH_BACKEND` (default `local`).
- `auth.authenticate(db, email, password)` is the single seam for credential backends.
  `local` is implemented; `ldap` raises `NotImplementedError`; the `oauth` branch (lines
  ~211) **deliberately** raises with the note that "OAuth backends authenticate via
  redirect callbacks, not the password form ... those providers add their own
  `/auth/<provider>/callback` routes and call `login_session` directly". The redirect flow
  is designed to bypass `authenticate` entirely and land on `login_session`, which is
  exactly what social login needs.
- The `app.py` CSRF origin check (comment at line 60) already anticipates "allowing the
  OAuth redirect later", so the groundwork was laid for this.

### Migrations (`plasvalidate/db.py`)

- Alembic is a declared dependency (`pyproject.toml` `[web]` extra) but is **not wired up**.
  `init_db()` runs `Base.metadata.create_all`, then a hand-rolled `_ensure_columns()` that
  idempotently `ALTER TABLE ... ADD COLUMN`s a per-table `additive` dict (the `run` entry
  already lists `token`), then `_backfill_run_tokens()` fills nulls. The whole thing is
  written to be idempotent and race-safe across concurrent gunicorn workers. This is the
  de facto migration mechanism today, and its docstring already says "use Alembic
  migrations in production".

### About the `pededit` reference

`pededit` (SACGF) is the cited reference implementation for this pattern. Its public
README documents account setup and standard sign-in but does not spell out the
token-sharing mechanism, so this design follows the *pattern* our colleague described
(unguessable per-resource URL plus optional social auth) rather than transcribing
pededit's exact code. If we want to mirror it closely, someone with repo access should
confirm pededit's token field, entropy, and route shape before we finalise Phase 1.

## 3. Proposed model: an unguessable public token per run

Introduce a dedicated **capability token** on `Run` that is safe to put in a shareable URL.

### The token

- New column: `Run.public_id`, a URL-safe random string, `unique=True`, `index=True`,
  nullable during migration then always populated for new runs.
- Generate with `secrets.token_urlsafe(16)` (**128 bits**, ~22 URL-safe characters). 128
  bits is the floor for an unguessable capability; `token_urlsafe(24)` (192 bits) is a
  cheap upgrade if we want more headroom. Use `secrets`, not `uuid4().hex[:8]`.
- Do **not** reuse the existing `Run.token` for this. Keep `token` as the friendly,
  human-quotable 8-char label it already is (it is non-unique, low entropy, and already
  baked into filenames). `public_id` is the security-bearing value; `token` stays cosmetic.
  This keeps the two concerns from colliding.
- Add a validating regexp mirroring the existing `_TOKEN_RE` (`^[0-9a-f]{16,64}$` for
  upload sessions); for a url-safe token use something like `^[A-Za-z0-9_-]{22,64}$`.

### Where it lives in the URL and how it maps to the PK

Add a token-addressed route family alongside the existing integer-id routes, rather than
rewriting them:

- `GET /r/{public_id}` — the run view (the anonymous equivalent of `/runs/{run_id}` /
  dashboard-scoped view).
- `GET /r/{public_id}/s/{sample_id}/report` — a sample's report within that run.
- `GET /r/{public_id}/s/{sample_id}/report.html`, `.../export`, `.../report-data`,
  `.../size/{size}/report`, `.../size/{size}/export`, and `GET /r/{public_id}/export` for
  the whole-run bundle.

The resolver looks the run up by `public_id` (indexed, unique), then constrains the sample
to that run: `sample.run.public_id == public_id`. The integer `sample_id` stays in the
path for a stable within-run address, but it is only honoured when it belongs to the named
run, so the token, not the guessable integer, is the thing that grants access.

### How authorisation changes

Add token-based authorisers in `auth.py` that mirror the owner-based ones:

- `resolve_run_public(db, public_id) -> Run` — 404 if no row (constant-shape response, no
  hint about which ids exist).
- `authorize_sample_public(sample, public_id) -> Sample` — 404 unless
  `sample.run.public_id == public_id`.

Then generalise the existing report/download handlers so the same body is reachable two
ways:

- **owned path:** `Depends(current_user)` then `authorize_sample` (unchanged behaviour for
  logged-in owners and superusers).
- **token path:** no session required, `authorize_sample_public` on the `public_id` from
  the URL.

A run that is anonymous *and* owned both work: the token grants view/download to anyone
with the link, and the owner additionally sees it in their dashboard and can manage it.
Management actions (submit, requeue, delete, set-config, ban, admin) stay owner-and-session
only; the token grants **read and download**, never mutation.

### Storage decoupling from `owner_id`

The deliverables path is keyed on `owner_id`, which an anonymous run does not have.
Resolve this at the design level by keying storage on the run's `public_id` when there is
no owner:

- Add `settings.anon_root(public_id)` = `data_dir/anon/<public_id>/` with the same
  `uploads` / `deliverables` / `samplesheets` sub-dirs as `user_root`.
- Add a single dispatcher, `settings.run_storage_root(run)`, returning `user_root(owner_id)`
  when owned and `anon_root(run.public_id)` when not. Route the existing
  `user_deliverables_dir`-based lookups through it.
- `Job.deliverables_path` is already an absolute string stored per job, and
  `_deliverables_dir` already **prefers** it over the recomputed path. That means once a
  job has run, serving keeps working from the stored absolute path regardless of ownership;
  only the fallback recomputation and quota accounting need the dispatcher. That is a small,
  contained change.

## 4. Reconciling with the current per-user ownership

### Coexistence

`owner_id` stays nullable. A run is:

- **anonymous** when `owner_id IS NULL` — reachable only by `public_id`, counted against
  anonymous quota/retention, not shown in any dashboard.
- **owned** when `owner_id` is set — shown in the owner's dashboard, reachable by
  `public_id` *and* by the owner's session.

`public_id` is minted for **every** run, owned or not, so any run is shareable by link and
so an anonymous run can later be claimed without changing its URL.

### Claiming a run

When an anonymous visitor later signs in (or registers), offer "claim this run" so it moves
into their account and their "my runs" list:

- Carry the run's `public_id` (or a short-lived signed claim token) through the login
  redirect. After `login_session`, if the named run is still `owner_id IS NULL`, set
  `owner_id = user.id`.
- Storage: two options. (i) Leave files where they are and rely on the stored absolute
  `Job.deliverables_path`, which already serves correctly; simplest, but the files stay
  under `data/anon/...` and do not count against the user's quota. (ii) Move the tree from
  `anon_root(public_id)` into `user_root(uid)` and rewrite `Job.deliverables_path` /
  `Job.subtree_path` and `Run.sample_sheet_path` in the same transaction; cleaner
  bookkeeping, more moving parts. Recommend (i) for Phase 1 and (ii) as a follow-up if
  quota fairness matters.
- Claiming is one-way and owner-guarded: only an unowned run can be claimed, and only the
  claimer's own session sets the owner. Never let a claim reassign an already-owned run.

### Concrete schema changes

New nullable columns, all additive:

- `run.public_id` VARCHAR(32) (or wider for a 192-bit token), later a UNIQUE index.
- Optionally `run.is_anonymous` is **not** needed — `owner_id IS NULL` already expresses it.
- Optionally `run.claimed_at` TIMESTAMP for audit, and `run.expires_at` if we want
  per-run expiry independent of the global retention window (see section 6).

### Migration

Two consistent ways to land this; pick one and be explicit:

- **Follow the existing mechanism** (matches how the repo migrates today): add
  `("public_id", "VARCHAR(32)")` to the `run` entry of `_ensure_columns()`'s `additive`
  dict, and add a `_backfill_run_public_ids()` alongside `_backfill_run_tokens()` that
  fills any NULL/empty `public_id` with `secrets.token_urlsafe(16)`, idempotent and
  race-safe. Add the UNIQUE index in a second additive step once backfill has run (unique
  cannot be applied while nulls exist).
- **Adopt Alembic now** (the dependency is already declared and `init_db` anticipates it):
  first revision creates the `alembic_version` table and adds `run.public_id`; a data
  migration backfills existing rows; a follow-up adds the unique index. This is the
  cleaner long-term answer and this feature is a reasonable trigger to make the switch,
  but it is a larger change than the additive-column path and should be a conscious
  decision, not a side effect.

Recommendation: use the existing additive-column + backfill pattern for Phase 1 to keep the
change small and reversible, and treat "adopt Alembic" as its own tracked decision.

## 5. Optional social auth (Google / GitHub)

Layered on top, never required. It only adds grouping and retention; anonymous runs work
without it.

- Implement it through the existing `PLASVALIDATE_AUTH_BACKEND=oauth` seam. As the code
  comments already state, OAuth is a redirect flow and does **not** go through
  `authenticate`; instead add `GET /auth/{provider}/login` and
  `GET /auth/{provider}/callback` routes. On a verified callback, find-or-create a local
  `models.User` (keyed by verified email, or a new `oauth_sub` column for the provider's
  stable subject id) and call the existing `auth.login_session`. Everything downstream, the
  session cookie, `current_user`, `owns_run`, the dashboard, is unchanged because it only
  ever sees a local `User`.
- Use Authlib (noted as the intended library and consistent with the redirect-callback
  design). Provider client id/secret come from env vars, matching the config style
  (`PLASVALIDATE_OAUTH_GOOGLE_CLIENT_ID`, etc.). No secrets in code.
- Schema: add nullable `user.oauth_provider` and `user.oauth_sub` so a social user need not
  have a `password_hash`; `user.email` stays the unique handle. `local` accounts are
  unaffected.
- UX: signed-in users get the existing dashboard "my runs" list, plus the "claim this run"
  action from section 4 so a run started anonymously can be pulled into the account. The
  run's shareable `public_id` URL never changes when it is claimed.
- Keep it strictly additive to `PLASVALIDATE_AUTH_BACKEND`: `local` remains the default and
  the test backend; a deployment that wants social login sets the backend to `oauth`. The
  two are selected the same way every other backend is.

## 6. Security and privacy

State the model honestly: this is **privacy by unguessable URL, not access control**.
Anyone who has the link can view and download the run. That is the accepted trade for "no
forced login", and it needs to be said plainly in the UI and the paper.

- **Entropy.** 128-bit minimum (`secrets.token_urlsafe(16)`), from `secrets`. 32-bit
  `_short_token` is not acceptable as a capability and must not be reused here.
- **Opaque, uniform lookups.** Token miss returns the same 404 as an unknown integer id
  (the codebase already uses 404-not-403 for exactly this reason). Look the token up as an
  indexed unique column; avoid leaking existence through timing or distinct error bodies.
- **No indexing.** Serve `X-Robots-Tag: noindex, nofollow` on all `/r/{public_id}` responses
  and add a `noindex` meta to the report shell/nav, plus a `/robots.txt` that disallows
  `/r/`. This is the standard defence so shared links do not end up in a search index. A
  `Referrer-Policy: no-referrer` on report pages stops the token leaking via the Referer
  header to anything the report links out to.
- **No directory listing.** Downloads are already explicit `FileResponse` / streamed zip
  handlers, not a mounted directory, so there is no listing to harden; keep it that way for
  the anon storage root (do not `app.mount` a `StaticFiles` over `data/anon`).
- **Rate limiting.** Add a lightweight per-IP throttle on `/r/{public_id}` lookups (reuse
  the Redis counter approach already in `auth.py` for logins) so the token space cannot be
  swept. With 128 bits this is defence in depth, not the primary control.
- **Expiry and revocation.** Anonymous runs should not live forever. Options: lean on the
  existing `PLASVALIDATE_RETENTION_DAYS` purge (already deletes finished runs after 7 days),
  and/or add a per-run `expires_at` and a "revoke link" action that rotates or clears
  `public_id` so a shared URL can be killed without deleting the data. Decide the anonymous
  retention window explicitly (it can differ from the owned-run window).
- **PII.** Anonymous uploads still land real sequence data on our disk under a URL we email
  around. Keep the retention window short for anonymous runs, make expiry visible in the UI
  (the app already computes `_run_expiry_iso`), and state the data-handling in the privacy
  copy. Never put the `public_id` in a query string (it would land in logs and Referer
  headers); keep it in the path.
- **Residual threat, stated honestly.** Link sharing is link leaking: anyone the URL
  reaches (a forwarded email, a pasted Slack message, browser history on a shared machine,
  a proxy log) can see the run. For a public validation tool this is acceptable and is the
  point; for anything sensitive, users should sign in and keep the run owned and unshared.

## 7. Rollout / phasing

**Phase 1 — anonymous shareable runs (no social login yet).**

- Schema: add `run.public_id` (additive column + backfill + unique index), key anonymous
  storage on `public_id` via `settings.anon_root` / `run_storage_root`.
- Routes: add the `/r/{public_id}/...` token-addressed report and download family and the
  token authorisers in `auth.py`; allow an anonymous "run the example / upload and run"
  entry path that creates a run with `owner_id = NULL`.
- Security: `noindex` header + `robots.txt`, `Referrer-Policy`, per-IP throttle, honest
  "anyone with the link" notice, anonymous retention window.
- This is mostly **route + storage-dispatch changes plus one schema migration**. It is
  enough on its own to satisfy the "no forced login" requirement.

**Phase 2 — optional social login and claiming.**

- Wire the `oauth` backend (Authlib, `/auth/{provider}/callback` -> `login_session`),
  add `user.oauth_provider` / `user.oauth_sub`.
- Add "claim this run" (carry `public_id` through login, set `owner_id` on an unowned run),
  and surface claimed runs in the existing dashboard "my runs" list.
- Optional storage migration on claim (move `anon_root` tree into `user_root`, rewrite
  stored paths) if quota fairness matters.
- This is **mostly route + auth-backend work**, plus small additive schema for the OAuth
  identity columns.

**What is a migration vs a route change.** Migrations: `run.public_id` (+ index), the
optional `run.expires_at` / `run.claimed_at`, and the Phase 2 `user.oauth_*` columns.
Everything else, the `/r/...` routes, the token authorisers, the storage dispatcher, the
security headers, the OAuth callback handlers, is application code, no schema change.

### Open questions for Chung

- Publishing venue and its exact "no login" wording. NAR is the assumed target; if it is a
  different venue, confirm the requirement text before we lock scope.
- Do anonymous runs expire, and after how long? Reuse the 7-day retention, a shorter
  anonymous-only window, or an explicit per-run `expires_at`?
- Data retention and PII: are we comfortable holding anonymous uploads (real sequences)
  behind an emailed link for the retention window? Do we need a stated privacy notice and a
  "revoke link" control for launch?
- Sharing granularity: is the shareable unit the **run** (recommended, simplest) or do we
  also need per-sample share links?
- Social providers: Google, GitHub, or both for launch? Any institutional (SSO/LDAP)
  requirement that should come first?
- Migration mechanism: adopt Alembic now (dependency already present), or keep using the
  existing `_ensure_columns` + backfill pattern for this change?
- Do we widen the shareable token to 192 bits, and do we want a user-facing "revoke /
  rotate link" action in Phase 1 or defer it?

## 8. References

- **pededit (SACGF)** — cited reference implementation for the "unguessable per-run URL plus
  optional social login" pattern: https://github.com/SACGF/pededit . The public README
  documents account setup and sign-in but not the token-sharing internals, so confirm its
  exact token field and route shape from the source if we want to mirror it closely.
- **NAR Web Server author requirements** — the *Nucleic Acids Research* Web Server issue
  requires a submitted web application to be openly usable without mandatory registration
  or login (a reviewer or reader must be able to run it and see output without creating an
  account). This design exists to meet that requirement while preserving optional accounts.
- Internal: `plasvalidate/models.py` (`Run.token`, `Run.owner_id`), `plasvalidate/auth.py`
  (`authenticate`, `login_session`, `owns_run`, `authorize_sample`, the `oauth` seam),
  `plasvalidate/config.py` (`auth_backend`, `user_root` / `user_deliverables_dir`,
  `USER_QUOTA_BYTES`, retention), `plasvalidate/db.py` (`_ensure_columns`,
  `_backfill_run_tokens`), `plasvalidate/app.py` (the gated report/download routes,
  `SessionMiddleware`, `/demo` as an anonymous-serving precedent).
