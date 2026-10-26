"""An account can be deleted with all its data, and a password changed.

The privacy page promised removal on request, but nothing could delete an account: only
suspend it. Now services.delete_user removes every run (with its reports, reads and
validation reports), reference set and configuration, the account's data folder and the
account; the Account page offers it (and a password change, and sign out everywhere), the
admin page has a Delete button, and `plasvalidate delete-user EMAIL` does it from the shell.
Nothing of another account is touched, and the portal's own no-login account can't be deleted.

Run (web env, repo root):  python -m unittest tests_web.test_delete_user -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import json
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, cli, models, references, services
from plasvalidate.config import settings

from tests_web.harness import PortalTest
from tests_web.test_login_throttle import _FakeRedis

PW = "Right-Pw-123"


class _Accounts(PortalTest):
    def setUp(self):
        super().setUp()
        p = mock.patch.object(auth, "_login_redis", _FakeRedis())
        p.start()
        self.addCleanup(p.stop)

    def account(self, email):
        """A user with a run, a validation (and its files), a reference set and a config."""
        run, (s,) = self.make_run(1, job_status=models.JOB_DONE)
        user = models.User(email=email, password_hash=auth.hash_password(PW))
        self.db.add(user)
        self.db.flush()
        run.owner_id = user.id
        rs = references.create_set(self.db, user.id, f"set-{email}", None, ">pA\nACGT\n")
        v = models.RefValidation(sample_id=s.id, set_id=rs.id, reference_id=rs.references[0].id,
                                 status=models.JOB_DONE, details=json.dumps({"downloads": []}))
        self.db.add(v)
        cfg = models.Configuration(name=f"cfg-{email}", owner_id=user.id)
        self.db.add(cfg)
        self.db.commit()
        d = settings.user_refval_dir(user.id)
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{v.id}.html").write_text("x")
        (settings.user_root(user.id) / "deliverables").mkdir(parents=True, exist_ok=True)
        return user, run, rs, v, cfg

    def client(self, user=None):
        c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(c.close)
        if user is not None:
            r = c.post("/login", data={"email": user.email, "password": PW})
            self.assertEqual(r.status_code, 302)
        return c


class DeleteUserTest(_Accounts):
    def test_everything_of_one_account_goes_and_nothing_else(self):
        a, run_a, rs_a, v_a, cfg_a = self.account("a@t.test")
        b, run_b, rs_b, v_b, cfg_b = self.account("b@t.test")
        root_a = settings.user_root(a.id)
        counts = services.delete_user(self.db, a.id)
        self.assertEqual(counts, {"runs": 1, "reference_sets": 1, "configurations": 1})
        self.db.expire_all()
        for model, oid in ((models.User, a.id), (models.Run, run_a.id),
                           (models.ReferenceSet, rs_a.id), (models.RefValidation, v_a.id),
                           (models.Configuration, cfg_a.id)):
            self.assertIsNone(self.db.get(model, oid), model.__name__)
        self.assertFalse(root_a.exists())
        for model, oid in ((models.User, b.id), (models.Run, run_b.id),
                           (models.ReferenceSet, rs_b.id), (models.RefValidation, v_b.id),
                           (models.Configuration, cfg_b.id)):
            self.assertIsNotNone(self.db.get(model, oid), model.__name__)
        self.assertTrue((settings.user_refval_dir(b.id) / f"{v_b.id}.html").exists())

    def test_the_no_login_account_is_never_deleted(self):
        su = webapp._sample_user(self.db)
        with self.assertRaises(ValueError):
            services.delete_user(self.db, su.id)


class AccountPageTest(_Accounts):
    def test_delete_my_account_needs_the_email_and_password(self):
        a, *_ = self.account("me@t.test")
        aid = a.id
        c = self.client(a)
        self.assertIn("Delete my account and all its data", c.get("/account").text)
        self.assertEqual(c.post("/account/delete", data={"email": "x@t.test",
                                                         "password": PW}).status_code, 400)
        self.assertEqual(c.post("/account/delete", data={"email": "me@t.test",
                                                         "password": "nope"}).status_code, 400)
        r = c.post("/account/delete", data={"email": "ME@t.test", "password": PW})
        self.assertEqual(r.status_code, 303)
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.User, aid))
        self.assertNotEqual(c.get("/dashboard").status_code, 200)

    def test_change_the_password(self):
        a, *_ = self.account("pw@t.test")
        here, there = self.client(a), self.client(a)
        r = here.post("/account/password", data={"current": "wrong", "password": "Newpass-123",
                                                 "confirm": "Newpass-123"})
        self.assertEqual(r.status_code, 400)
        r = here.post("/account/password", data={"current": PW, "password": "Newpass-123",
                                                 "confirm": "Other-1234"})
        self.assertIn("don&#39;t match", r.text)
        r = here.post("/account/password", data={"current": PW, "password": "Newpass-123",
                                                 "confirm": "Newpass-123"})
        self.assertIn("Your password is changed", r.text)
        self.assertEqual(here.get("/dashboard").status_code, 200)    # this session stays
        self.assertNotEqual(there.get("/dashboard").status_code, 200)  # the other ends
        fresh = self.client()
        self.assertEqual(fresh.post("/login", data={"email": "pw@t.test", "password": PW})
                         .status_code, 401)
        self.assertEqual(fresh.post("/login", data={"email": "pw@t.test",
                                                    "password": "Newpass-123"}).status_code, 302)

    def test_the_nav_and_the_privacy_page_point_at_it(self):
        a, *_ = self.account("nav@t.test")
        self.assertIn('href="/account"', self.client(a).get("/dashboard").text)
        self.assertIn('<a href="/account">Account</a>', self.client().get("/privacy").text)


class AdminAndCommandTest(_Accounts):
    def test_the_admin_button(self):
        a, *_ = self.account("gone@t.test")
        aid = a.id
        root = models.User(email="root7@t.test", password_hash="x", is_superuser=True)
        self.db.add(root)
        self.db.commit()
        webapp.app.dependency_overrides[auth.require_superuser] = lambda: root
        webapp.app.dependency_overrides[auth.current_user] = lambda: root
        self.addCleanup(webapp.app.dependency_overrides.clear)
        c = self.client()
        self.assertEqual(c.post(f"/admin/users/{root.id}/delete").status_code, 400)  # not self
        self.assertEqual(c.post(f"/admin/users/{aid}/delete").status_code, 303)
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.User, aid))

    def test_the_command(self):
        a, *_ = self.account("cli@t.test")
        aid = a.id
        self.assertEqual(cli.main(["delete-user", "cli@t.test", "--yes"]), 0)
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.User, aid))
        self.assertEqual(cli.main(["delete-user", "cli@t.test", "--yes"]), 1)
        with mock.patch("builtins.input", return_value="no"):
            b, *_ = self.account("keep@t.test")
            bid = b.id
            self.assertEqual(cli.main(["delete-user", "keep@t.test"]), 1)
        self.db.expire_all()
        self.assertIsNotNone(self.db.get(models.User, bid))


if __name__ == "__main__":
    import unittest
    unittest.main()
