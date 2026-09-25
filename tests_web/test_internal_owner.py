"""The internal owner of no-login runs can't be taken over.

Every no-login run is owned by one internal account, found by its email
(sample@plasvalidate.internal). The row was only made by the first no-login request, and
/register accepted that address: on a fresh database whoever registered it first owned every
visitor's run after that (dashboard, run page, sample sheet, report data, export, delete).
Now the row is made when the database is set up, the address can't be registered, created
from the command line or taken by a GitHub sign-in, and a row that somehow has a real
password is never used as the owner.
"""

from __future__ import annotations

import argparse
import io
import unittest.mock

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, db, models
from plasvalidate.config import ANON_OWNER_EMAIL

PW = "attacker-pw-1"


class InternalOwnerTest(PortalTest):
    def _owner(self):
        self.db.expire_all()
        return self.db.query(models.User).filter_by(email=ANON_OWNER_EMAIL).one_or_none()

    def test_the_owner_exists_from_the_start_and_cannot_log_in(self):
        u = self._owner()
        self.assertIsNotNone(u)
        self.assertEqual(u.password_hash, models.OAUTH_NO_PASSWORD_SENTINEL)

    def test_the_address_cannot_be_registered(self):
        # the seeded row is removed so only the address check stands in the way
        self.db.query(models.User).filter_by(email=ANON_OWNER_EMAIL).delete()
        self.db.commit()
        r = TestClient(webapp.app).post(
            "/register", data={"email": ANON_OWNER_EMAIL.upper(), "password": PW, "confirm": PW},
            follow_redirects=False)
        self.assertEqual(r.status_code, 400)
        self.assertIsNone(self._owner())

    def test_nor_any_address_on_the_internal_domain(self):
        r = TestClient(webapp.app).post(
            "/register", data={"email": "admin@plasvalidate.internal", "password": PW,
                               "confirm": PW}, follow_redirects=False)
        self.assertEqual(r.status_code, 400)

    def test_nor_from_the_command_line(self):
        from plasvalidate import cli
        args = argparse.Namespace(email="Admin@plasvalidate.internal", superuser=True)
        with unittest.mock.patch.object(cli, "_new_password", return_value=PW), \
                unittest.mock.patch("sys.stderr", new=io.StringIO()):
            self.assertNotEqual(cli.cmd_createuser(args), 0)
        self.db.expire_all()
        self.assertEqual(
            self.db.query(models.User).filter_by(email="admin@plasvalidate.internal").count(), 0)

    def test_nor_by_a_github_sign_in(self):
        self.db.query(models.User).filter_by(email=ANON_OWNER_EMAIL).delete()
        self.db.commit()
        user, reason = webapp._find_or_create_github_user(self.db, 12345, ANON_OWNER_EMAIL)
        self.assertIsNone(user)
        self.assertIsNone(self._owner())

    def test_a_row_with_a_real_password_is_never_the_owner(self):
        u = self._owner()
        u.password_hash = auth.hash_password(PW)
        self.db.commit()
        with self.assertRaises(Exception):
            webapp._sample_user(self.db)

    def test_seeding_twice_is_harmless(self):
        db.init_db()
        db.init_db()
        self.db.expire_all()
        self.assertEqual(self.db.query(models.User).filter_by(email=ANON_OWNER_EMAIL).count(), 1)
