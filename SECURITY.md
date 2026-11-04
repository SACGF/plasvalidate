# Security policy

## Supported versions

Security fixes go into the latest 1.3.x release, which is what https://plasvalidate.com runs.

## Reporting a vulnerability

Please do not open a public issue for a security problem.

- Use GitHub's private reporting: the **Security** tab of this repository, then **Report a vulnerability**; or
- email **contact@plasvalidate.com** with "Security" in the subject.

Tell us what you found, the version or commit, how to reproduce it and what an attacker could do with it.
Please do not include unpublished or patient-derived sequencing data. We aim to acknowledge a report within
five working days, and to tell you when a fix is released.

## Scope

In scope: this repository's code (the web portal in `plasvalidate/` and the analysis engine in
`validation_engine/`) and the public server at https://plasvalidate.com. A problem in one of the
third-party tools PlasValidate runs ([THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md)) belongs with
that tool's maintainers; tell us too if it affects PlasValidate or the public server.

Please test only against your own installation or with your own account and data. Do not run load tests against
the public server, access other people's runs, or upload data you do not have the right to share.

## How access works

The portal's model, which a report against it should be measured by (more in
[plasvalidate/README.md](plasvalidate/README.md#access-model)):

- **Owner checks give 404.** A run, sample, upload or token that isn't yours (as its owner, a
  member of the lab it is saved to, or a superuser) answers 404, the same as one that doesn't
  exist, so ids can't be probed. Changing or deleting a lab's run needs its manager.
- **Share links** are 128-bit random tokens; one gives read-only access to what it names and
  nothing else, and nothing reached through one can change or delete a run.
- **State-changing requests** from another site are refused before any route runs
  (`Sec-Fetch-Site`, `Origin`, `Referer`); the session cookie is `SameSite=Lax`, and `Secure`
  behind HTTPS.
- **Deletes are confirmed by the server.** Deleting a run, its samples or its raw reads takes
  a second request carrying a signed token bound to the account, its session generation, the
  action, the run and the samples, valid 15 minutes; a whole run also needs its name typed
  again. A no-login run can't be deleted from its link at all. Each delete is recorded
  (what, when, whose run, by which account) with no sequence, file name, address or email.

## The API

`/api/v1` (1.3.1, [docs/api.md](docs/api.md)) is off unless the server sets `PLASVALIDATE_API`
to `approved` (accounts a superuser turns it on for) or `all`. Review these before `all` on a
public server:

- **Tokens.** `pv_` and 256 random bits (the prefix lets secret scanners find a leaked one).
  Only a sha256 is stored, looked up and then compared in constant time. A token is shown once,
  never logged (the portal logs token ids only; check NGINX's log format records no
  `Authorization` header) and never accepted in a URL. Revoking deletes it at once (nothing is
  cached); an expired one is refused.
- **Scopes.** `read`, or `read,submit` to upload and start runs, checked per route. A token
  never carries superuser rights: a superuser's token sees only what its account owns or its
  labs hold. Others' runs and samples are 404. There is no delete over the API.
- **Bearer only.** The API reads `Authorization: Bearer` and never the session cookie (the
  cookie is taken out of the request before the API sees it). It sends no CORS headers, so a
  page on another site can't make a browser send the header without a preflight that fails;
  that is why the cross-site check skips `/api/v1/` requests carrying a Bearer header, and
  only those. With `PLASVALIDATE_HTTPS_ONLY=1` a request over plain HTTP is refused.
- **Limits.** Per token, 120 requests and 1,200 upload files a minute (429 with
  `Retry-After`); per client address, 50 failed tokens in 15 minutes; at most 10 tokens and 5
  open uploads an account. Uploads go through the browser's own code: the same 20 GB and
  20,000-file run caps, the 50 GB quota, the same path handling and file checks.
- **The schema** of the API is served at `/api/v1/openapi.json` to a token holder only; the
  portal's own `/openapi.json` and `/docs` stay 404. Errors are JSON, with server paths taken
  out of stored error text.
