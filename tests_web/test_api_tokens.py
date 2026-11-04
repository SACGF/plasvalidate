"""API tokens on the Account page (1.3.1, P1b, api_tokens.py).

The API is off unless the server says otherwise (PLASVALIDATE_API off | approved | all); off,
the Account page shows no tokens. A token is shown once, stored as its sha256 only, never
logged, revocable at once; an account has at most 10, each expiring. In "approved" mode a
superuser turns the API on per account.

Run (web env, repo root):  python -m unittest tests_web.test_api_tokens -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import datetime as dt
import logging
import os
import re
import shutil
from collections import namedtuple
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import api_tokens, auth, models, services
from plasvalidate import app as webapp

from tests_web.harness import PortalTest
from tests_web.test_login_throttle import _FakeRedis

PW = "Token-Pw-123"
_DU = namedtuple("_DU", "total used free")


class ApiCase(PortalTest):
    """A signed-in account (self.user, self.c) with the API on for everyone (``all``)."""

    MODE = "all"

    def setUp(self):
        super().setUp()
        env = mock.patch.dict(os.environ, {"PLASVALIDATE_API": self.MODE})
        env.start()
        self.addCleanup(env.stop)
        self.redis = _FakeRedis()
        p = mock.patch.object(auth, "_login_redis", self.redis)
        p.start()
        self.addCleanup(p.stop)
        from plasvalidate.config import settings
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)    # the last test's uploads
        orig = shutil.disk_usage
        shutil.disk_usage = lambda _p: _DU(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self.addCleanup(setattr, shutil, "disk_usage", orig)
        self.user = self.make_user("api@t.test")
        self.c = self.login(self.user)

    def make_user(self, email, **kw):
        u = models.User(email=email, password_hash=auth.hash_password(PW), **kw)
        self.db.add(u)
        self.db.commit()
        return u

    def login(self, user):
        c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(c.close)
        self.assertEqual(c.post("/login", data={"email": user.email, "password": PW}).status_code,
                         302)
        return c

    def token(self, user=None, scopes="read,submit", expires="90") -> str:
        user = user or self.user
        _row, text = api_tokens.make(self.db, user, name="script", scopes=scopes,
                                     expires=expires)
        return text

    def api(self, token=None):
        c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(c.close)
        if token:
            c.headers["Authorization"] = f"Bearer {token}"
        return c


class AccountPageTest(ApiCase):
    def test_made_once_and_only_its_hash_kept(self):
        with self.assertLogs("plasvalidate", logging.INFO) as logs:
            r = self.c.post("/account/tokens", data={"name": "LIMS on lab-pc-3",
                                                     "scopes": "read,submit", "expires": "30"})
        self.assertEqual(r.status_code, 200)
        text = re.search(r'id="new-token" value="(pv_[^"]+)"', r.text).group(1)
        self.assertEqual(len(text), 46)
        self.assertIn("shown once", r.text)
        row = self.db.query(models.ApiToken).one()
        self.assertEqual(row.token_hash, api_tokens.digest(text))
        self.assertEqual(row.prefix, text[:12])
        self.assertNotIn(text, "".join(logs.output))
        for col in ("name", "prefix", "scopes", "token_hash"):
            self.assertNotEqual(getattr(row, col), text)
        # the next view of the page doesn't show it again
        page = self.c.get("/account").text
        self.assertNotIn(text, page)
        self.assertIn("LIMS on lab-pc-3", page)
        self.assertIn("never", page)                               # not used yet
        # it works over the API, and the page says when it was last used
        self.assertEqual(self.api(text).get("/api/v1/me").status_code, 200)
        self.db.expire_all()
        self.assertIsNotNone(self.db.get(models.ApiToken, row.id).last_used_at)

    def test_revoke_stops_it_at_once(self):
        text = self.token()
        tid = self.db.query(models.ApiToken).one().id
        self.assertEqual(self.api(text).get("/api/v1/me").status_code, 200)
        self.assertEqual(self.c.post(f"/account/tokens/{tid}/revoke").status_code, 303)
        self.assertEqual(self.api(text).get("/api/v1/me").status_code, 401)
        self.db.expire_all()
        self.assertEqual(self.db.query(models.AuditEvent).filter_by(action="token_revoked").count(), 1)

    def test_another_accounts_token_cant_be_revoked(self):
        other = self.make_user("o@t.test")
        self.token(other)
        tid = self.db.query(models.ApiToken).one().id
        self.assertEqual(self.c.post(f"/account/tokens/{tid}/revoke").status_code, 404)

    def test_at_most_ten(self):
        for _ in range(10):
            self.token()
        r = self.c.post("/account/tokens", data={"name": "eleventh", "scopes": "read",
                                                 "expires": "30"})
        self.assertEqual(r.status_code, 400)
        self.assertIn("10 tokens at most", r.text)

    def test_expiry_and_its_choices(self):
        text = self.token(expires="30")
        row = self.db.query(models.ApiToken).one()
        row.expires_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(minutes=1)
        self.db.commit()
        self.assertEqual(self.api(text).get("/api/v1/me").status_code, 401)
        self.assertNotIn(("never", "Never"), api_tokens.expiry_choices())
        with mock.patch.dict(os.environ, {"PLASVALIDATE_API_TOKEN_MAX_DAYS": "0"}):
            self.assertIn(("never", "Never"), api_tokens.expiry_choices())
        with mock.patch.dict(os.environ, {"PLASVALIDATE_API_TOKEN_MAX_DAYS": "90"}):
            self.assertEqual([v for v, _l in api_tokens.expiry_choices()], ["30", "90"])
        with self.assertRaises(ValueError):
            api_tokens.make(self.db, self.user, name="x", scopes="read", expires="never")
        self.assertEqual(api_tokens.prune(self.db), 1)

    def test_the_privacy_page_names_tokens_while_the_api_is_on(self):
        self.assertIn("API tokens, if you make one", self.c.get("/privacy").text)

    def test_a_deleted_account_takes_its_tokens(self):
        self.token()
        services.delete_user(self.db, self.user.id)
        self.assertEqual(self.db.query(models.ApiToken).count(), 0)


class OffTest(ApiCase):
    MODE = "off"

    def test_no_card_and_no_api(self):
        page = self.c.get("/account").text
        self.assertNotIn("API tokens", page)
        self.assertNotIn("API tokens", self.c.get("/privacy").text)
        self.assertEqual(self.c.post("/account/tokens", data={"name": "x"}).status_code, 404)
        with self.assertRaises(ValueError):
            self.token()
        for path in ("/api/v1/me", "/api/v1/runs", "/api/v1/openapi.json"):
            self.assertEqual(self.api("pv_" + "x" * 43).get(path).status_code, 404, path)


class ApprovedTest(ApiCase):
    MODE = "approved"

    def test_only_approved_accounts(self):
        page = self.c.get("/account").text
        self.assertIn("Ask an administrator to\n    turn it on for yours", page)
        with self.assertRaises(ValueError):
            self.token()
        admin = self.make_user("root@t.test", is_superuser=True)
        a = self.login(admin)
        self.assertIn(f'action="/admin/users/{self.user.id}/api"', a.get("/logs").text)
        self.assertEqual(a.post(f"/admin/users/{self.user.id}/api", data={"on": "1"}).status_code,
                         303)
        self.db.expire_all()
        self.assertIn("Make a token", self.c.get("/account").text)
        text = self.token()
        self.assertEqual(self.api(text).get("/api/v1/me").status_code, 200)
        # turned off again: the token stops, and is gone
        a.post(f"/admin/users/{self.user.id}/api", data={"on": ""})
        self.assertEqual(self.api(text).get("/api/v1/me").status_code, 401)
        self.assertEqual(self.db.query(models.ApiToken).count(), 0)

    def test_a_plain_user_cant_approve_themselves(self):
        r = self.c.post(f"/admin/users/{self.user.id}/api", data={"on": "1"})
        self.assertNotEqual(r.status_code, 303)
        self.db.expire_all()
        self.assertFalse(self.db.get(models.User, self.user.id).api_enabled)


if __name__ == "__main__":
    import unittest
    unittest.main()
