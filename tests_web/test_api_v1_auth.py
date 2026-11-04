"""Who the API lets in (1.3.1, P1b): Bearer tokens only, never the cookie, never superuser.

Run (web env, repo root):  python -m unittest tests_web.test_api_v1_auth -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import api_tokens, auth, labs, models
from plasvalidate import app as webapp
from plasvalidate.config import settings

from tests_web.test_api_tokens import ApiCase


class AuthTest(ApiCase):
    def test_no_token_and_a_bad_one(self):
        r = self.api().get("/api/v1/me")
        self.assertEqual(r.status_code, 401)
        self.assertEqual(r.headers.get("www-authenticate"), "Bearer")
        self.assertEqual(r.json()["schema_version"], 1)
        r = self.api("pv_" + "A" * 43).get("/api/v1/me")
        self.assertEqual((r.status_code, r.json()["detail"]), (401, "invalid or expired token"))
        for header in ("Basic abc", "Bearer", "Token pv_x"):
            c = self.api()
            c.headers["Authorization"] = header
            self.assertEqual(c.get("/api/v1/me").status_code, 401, header)

    def test_the_session_cookie_is_never_enough(self):
        # self.c is signed in to the portal; its cookie doesn't open the API
        self.assertEqual(self.c.get("/dashboard").status_code, 200)
        self.assertEqual(self.c.get("/api/v1/me").status_code, 401)
        self.assertEqual(self.c.get("/api/v1/runs").status_code, 401)
        # and using the API from a signed-in browser leaves its sign-in alone
        text = self.token()
        r = self.c.get("/api/v1/me", headers={"Authorization": f"Bearer {text}"})
        self.assertEqual(r.status_code, 200)
        self.assertEqual(r.json()["email"], self.user.email)
        self.assertEqual(self.c.get("/dashboard").status_code, 200)

    def test_a_token_in_the_url_is_refused(self):
        text = self.token()
        r = self.api().get(f"/api/v1/me?token={text}")
        self.assertEqual(r.status_code, 401)
        self.assertIn("never in the URL", r.json()["detail"])

    def test_a_banned_account(self):
        text = self.token()
        self.user.banned = True
        self.db.commit()
        self.assertEqual(self.api(text).get("/api/v1/me").status_code, 403)

    def test_read_cannot_submit(self):
        text = self.token(scopes="read")
        c = self.api(text)
        self.assertEqual(c.get("/api/v1/runs").status_code, 200)
        r = c.post("/api/v1/runs", json={"name": "x"})
        self.assertEqual(r.status_code, 403)
        self.assertIn("can't submit", r.json()["detail"])

    def test_a_superusers_token_sees_only_its_own(self):
        admin = self.make_user("root@t.test", is_superuser=True)
        text = self.token(admin)
        theirs, (s,) = self.make_run(1, job_status=models.JOB_DONE)
        theirs.submitted = True
        self.db.commit()
        c = self.api(text)
        self.assertEqual(c.get(f"/api/v1/runs/{theirs.id}").status_code, 404)
        self.assertEqual(c.get(f"/api/v1/samples/{s.id}").status_code, 404)
        self.assertEqual(c.get(f"/api/v1/samples/{s.id}/files/fasta").status_code, 404)
        self.assertEqual(c.get("/api/v1/runs").json()["runs"], [])
        # while the same superuser in the browser sees it
        self.assertEqual(self.login(admin).get(f"/runs/{theirs.id}").status_code, 200)

    def test_a_lab_member_sees_the_labs_runs(self):
        owner = self.make_user("o@t.test")
        lab = labs.create_lab(self.db, owner, "Lab")
        labs.add_member(self.db, lab, self.user.email)
        run, (s,) = self.make_run(1, job_status=models.JOB_DONE)
        run.owner_id, run.submitted = owner.id, True
        self.db.commit()
        c = self.api(self.token())
        self.assertEqual(c.get(f"/api/v1/runs/{run.id}").status_code, 404)
        run.lab_id = lab.id
        self.db.commit()
        self.assertEqual(c.get(f"/api/v1/runs/{run.id}").status_code, 200)
        self.assertEqual([r["id"] for r in c.get("/api/v1/runs").json()["runs"]], [run.id])
        labs.remove_member(self.db, lab, self.user.id)
        self.assertEqual(c.get(f"/api/v1/runs/{run.id}").status_code, 404)    # at once

    def test_https_is_required_when_the_portal_is_https_only(self):
        text = self.token()
        with mock.patch.object(settings, "session_https_only", True):
            r = self.api(text).get("/api/v1/me")
        self.assertEqual((r.status_code, r.json()["detail"]), (403, "use HTTPS"))

    def test_ids_out_of_range_are_404(self):
        c = self.api(self.token())
        for path in ("/api/v1/runs/0", "/api/v1/runs/99999999999", "/api/v1/samples/-1"):
            self.assertEqual(c.get(path).status_code, 404, path)


class DocsTest(ApiCase):
    def test_the_portals_schema_stays_off_and_the_apis_needs_a_token(self):
        for path in ("/openapi.json", "/docs", "/redoc"):
            self.assertEqual(self.api().get(path).status_code, 404, path)
        self.assertEqual(self.api().get("/api/v1/openapi.json").status_code, 401)
        for path in ("/api/v1/docs", "/api/v1/redoc"):
            self.assertEqual(self.api(self.token()).get(path).status_code, 404, path)
        spec = self.api(self.token()).get("/api/v1/openapi.json").json()
        self.assertIn("/runs/{run_id}", spec["paths"])
        self.assertFalse([p for p in spec["paths"] if "admin" in p or "account" in p])


class BadTokenThrottleTest(ApiCase):
    def test_fifty_bad_tokens_from_one_address_then_429(self):
        c = self.api("pv_" + "B" * 43)
        for _ in range(auth.API_BAD_MAX):
            self.assertEqual(c.get("/api/v1/me").status_code, 401)
        r = c.get("/api/v1/me")
        self.assertEqual(r.status_code, 429)
        self.assertIn("retry-after", r.headers)
        # even a good token from that address waits
        self.assertEqual(self.api(self.token()).get("/api/v1/me").status_code, 429)


class CrossSiteGuardTest(ApiCase):
    def test_the_guard_skips_only_bearer_api_requests(self):
        text = self.token()
        evil = {"origin": "https://evil.example", "sec-fetch-site": "cross-site"}
        r = self.api(text).post("/api/v1/runs", json={"name": "x"}, headers=evil)
        self.assertEqual(r.status_code, 201)
        # without the Bearer header, the guard refuses before the API sees it
        r = self.api().post("/api/v1/runs", json={"name": "x"}, headers=evil)
        self.assertEqual((r.status_code, r.json()), (403, {"detail": "cross-site request refused"}))
        # and a Bearer header doesn't open the portal's own routes cross-site
        r = self.c.post("/logout", headers={**evil, "Authorization": f"Bearer {text}"})
        self.assertEqual(r.status_code, 403)


class RemovedAccountTest(ApiCase):
    def test_an_internal_account_never_gets_in(self):
        from plasvalidate.config import ANON_OWNER_EMAIL
        anon = self.db.query(models.User).filter_by(email=ANON_OWNER_EMAIL).one()
        self.assertFalse(api_tokens.allowed(anon))


if __name__ == "__main__":
    import unittest
    unittest.main()
