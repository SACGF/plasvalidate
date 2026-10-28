"""Security hardening for 1.2: sign out everywhere, administrators by GitHub only, resetting a
run's share links, and CI pinned and audited.

* A session couldn't be ended short of rotating the server's secret key; now each carries the
  account's session number, and "sign out everywhere" (or a ban) bumps it.
* PLASVALIDATE_ADMIN_GITHUB_ONLY makes administrators sign in with GitHub only.
* A run's links, once sent, could never be taken back; Reset links makes new ones.
* CI used movable action tags and the newest packages; the actions are pinned by commit,
  Dependabot is set up, and a job installs and audits environment.lock.yml's versions.

Run (web env, repo root):  python -m unittest tests_web.test_security_1_2 -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import os
import re
import subprocess
import sys
from pathlib import Path
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models
from plasvalidate.config import settings

from tests_web.harness import PortalTest
from tests_web.test_login_throttle import _FakeRedis

REPO = Path(__file__).resolve().parents[1]
PW = "Right-Pw-123"


class _Users(PortalTest):
    def setUp(self):
        super().setUp()
        p = mock.patch.object(auth, "_login_redis", _FakeRedis())
        p.start()
        self.addCleanup(p.stop)
        self.user = models.User(email="sec@t.test", password_hash=auth.hash_password(PW))
        self.db.add(self.user)
        self.db.commit()

    def client(self):
        c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(c.close)
        return c

    def sign_in(self, c, email="sec@t.test"):
        r = c.post("/login", data={"email": email, "password": PW})
        self.assertEqual(r.status_code, 302, r.text[:300])
        return c


class SignOutEverywhereTest(_Users):
    def test_every_session_ends_and_a_new_sign_in_works(self):
        laptop, phone = self.sign_in(self.client()), self.sign_in(self.client())
        self.assertEqual(laptop.get("/dashboard").status_code, 200)
        r = laptop.post("/account/signout-everywhere")
        self.assertEqual(r.headers["location"], "/login?signed_out=everywhere")
        self.assertNotEqual(phone.get("/dashboard").status_code, 200)   # the other device too
        self.assertNotEqual(laptop.get("/dashboard").status_code, 200)
        self.assertIn("signed out everywhere", self.client().get(
            "/login?signed_out=everywhere").text)
        self.assertEqual(self.sign_in(self.client()).get("/dashboard").status_code, 200)

    def test_a_session_from_before_this_release_still_works(self):
        c = self.sign_in(self.client())
        self.assertEqual(c.get("/dashboard").status_code, 200)          # gen 0 == default 0

    def test_a_ban_ends_its_sessions_and_unbanning_doesnt_revive_them(self):
        c = self.sign_in(self.client())
        root = models.User(email="root9@t.test", password_hash="x", is_superuser=True)
        self.db.add(root)
        self.db.commit()
        webapp.app.dependency_overrides[auth.require_superuser] = lambda: root
        self.addCleanup(webapp.app.dependency_overrides.clear)
        admin = self.client()
        admin.post(f"/admin/users/{self.user.id}/ban", data={"ban": "1"})
        admin.post(f"/admin/users/{self.user.id}/ban", data={"ban": ""})
        self.assertNotEqual(c.get("/dashboard").status_code, 200)


class AdminGitHubOnlyTest(_Users):
    def setUp(self):
        super().setUp()
        self.root = models.User(email="admin@t.test", password_hash=auth.hash_password(PW),
                                is_superuser=True)
        self.db.add(self.root)
        self.db.commit()

    def test_refused_only_when_set_and_github_is_on(self):
        with mock.patch.dict(os.environ, {"PLASVALIDATE_ADMIN_GITHUB_ONLY": "1"}), \
                mock.patch.object(type(settings), "github_oauth_enabled", property(lambda s: True)):
            r = self.client().post("/login", data={"email": "admin@t.test", "password": PW})
            self.assertEqual(r.status_code, 403)
            self.assertIn("Administrators sign in with GitHub", r.text)
            self.sign_in(self.client())                                 # others still can
        self.sign_in(self.client(), "admin@t.test")                    # unset: as before
        with mock.patch.dict(os.environ, {"PLASVALIDATE_ADMIN_GITHUB_ONLY": "1"}):
            self.sign_in(self.client(), "admin@t.test")                # no GitHub: as before


class ShareResetTest(_Users):
    def test_new_links_and_the_old_ones_stop(self):
        run, (s,) = self.make_run(1, job_status=models.JOB_DONE)
        run.owner_id, run.submitted = self.user.id, True
        self.db.commit()
        old_run, old_report = run.share_id, s.public_id
        c = self.sign_in(self.client())
        r = c.post(f"/runs/{run.id}/share/reset")
        self.assertEqual(r.status_code, 303)
        self.db.expire_all()
        run = self.db.get(models.Run, run.id)
        self.assertNotEqual(run.share_id, old_run)
        self.assertNotEqual(run.samples[0].public_id, old_report)
        anon = self.client()
        self.assertEqual(anon.get(f"/r/run/{old_run}").status_code, 404)
        self.assertEqual(anon.get(f"/r/run/{run.share_id}").status_code, 200)
        self.assertIn(f'action="/runs/{run.id}/share/reset"', c.get(f"/runs/{run.id}").text)


class CITest(PortalTest):
    def test_actions_are_pinned_by_commit(self):
        ci = (REPO / ".github" / "workflows" / "ci.yml").read_text()
        for wf in sorted((REPO / ".github" / "workflows").glob("*.yml")):   # every workflow
            uses = re.findall(r"uses:\s*(\S+)", wf.read_text())
            self.assertTrue(uses, wf.name)
            for u in uses:
                self.assertRegex(u, r"@[0-9a-f]{40}$", f"{wf.name}: {u}")
        self.assertIn("pip-audit -r constraints.txt", ci)
        self.assertTrue((REPO / ".github" / "dependabot.yml").is_file())

    def test_the_lock_gives_constraints(self):
        out = subprocess.run([sys.executable, str(REPO / "scripts" / "lock_constraints.py"),
                              str(REPO / "environment.lock.yml")],
                             capture_output=True, text=True, check=True).stdout.split()
        self.assertTrue(any(line.startswith("fastapi==") for line in out))
        self.assertTrue(any(line.startswith("uvicorn==") for line in out))   # extras dropped
        self.assertFalse(any("[" in line for line in out))
        self.assertTrue(all("==" in line for line in out))


if __name__ == "__main__":
    import unittest
    unittest.main()
