# Security policy

## Supported versions

Security fixes go into the latest 1.0.x release, which is what https://plasvalidate.com runs.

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
