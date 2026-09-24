"""Signed-in authorisation: one user can never read, change or use another user's things.

Every portal test still passed with any of these checks removed: run ownership, the bulk
routes' scoping of sample ids to the run in the URL, configuration and reference-set
ownership, the password check, and banning. Each test here is aimed at one of those checks
(and was run against its removal)."""

from __future__ import annotations

import shutil

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, configs, jobs, models, references
from plasvalidate.config import settings


class _TwoUsers(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        self.alice_run, [self.alice_sample] = self.make_run(1, job_status=models.JOB_DONE)
        self.bob_run, [self.bob_sample] = self.make_run(1, job_status=models.JOB_DONE)
        self.alice = self.db.get(models.User, self.alice_run.owner_id)
        self.bob = self.db.get(models.User, self.bob_run.owner_id)
        for run in (self.alice_run, self.bob_run):
            run.submitted = True
        self.db.commit()
        self.client = TestClient(webapp.app, follow_redirects=False, raise_server_exceptions=False)
        self.addCleanup(self.client.close)
        self.addCleanup(webapp.app.dependency_overrides.clear)

    def as_user(self, user):
        webapp.app.dependency_overrides[auth.current_user] = lambda: user


class RunOwnershipTest(_TwoUsers):
    def test_another_users_run_and_sample_are_not_found(self):
        self.as_user(self.alice)
        self.assertEqual(self.client.get(f"/runs/{self.bob_run.id}/samplesheet").status_code, 404)
        self.assertEqual(self.client.get(f"/api/samples/{self.bob_sample.id}/report-data").status_code, 404)
        self.assertEqual(self.client.get(f"/runs/{self.alice_run.id}/samplesheet").status_code, 200)

    def test_a_superuser_sees_every_run(self):
        admin = models.User(email="root@t.test", password_hash="x", is_superuser=True)
        self.db.add(admin)
        self.db.commit()
        self.as_user(admin)
        self.assertEqual(self.client.get(f"/runs/{self.bob_run.id}/samplesheet").status_code, 200)

    def test_bulk_routes_ignore_sample_ids_from_another_run(self):
        self.as_user(self.alice)
        r = self.client.post(f"/runs/{self.alice_run.id}/bulk-size",
                             data={"sample_ids": [str(self.bob_sample.id), str(self.alice_sample.id)],
                                   "approx_size": "4321"})
        self.assertIn(r.status_code, (200, 302, 303))
        self.db.expire_all()
        self.assertEqual(self.db.get(models.Sample, self.alice_sample.id).approx_size, 4321)
        self.assertNotEqual(self.db.get(models.Sample, self.bob_sample.id).approx_size, 4321)


class ConfigOwnershipTest(_TwoUsers):
    def test_another_users_configuration_cannot_be_read_changed_or_deleted(self):
        cfg = configs.create_config(self.db, self.bob.id, "bobs", {"subsamples": 5}, None, None)
        self.as_user(self.alice)
        self.assertEqual(self.client.get(f"/configurations/{cfg.id}").status_code, 404)
        self.assertEqual(self.client.post(f"/configurations/{cfg.id}",
                                          data={"name": "mine now"}).status_code, 404)
        self.assertEqual(self.client.post(f"/configurations/{cfg.id}/delete").status_code, 404)
        self.db.expire_all()
        kept = self.db.get(models.Configuration, cfg.id)
        self.assertIsNotNone(kept)
        self.assertEqual(kept.name, "bobs")


class ReferenceSetOwnershipTest(_TwoUsers):
    def setUp(self):
        super().setUp()
        self.bob_set = references.create_set(self.db, self.bob.id, "bob set", None, ">r\nACGTACGT\n")
        self._patch(jobs, "enqueue_reference_validation", lambda vid: "rq-ref")

    def test_another_users_reference_set_cannot_be_deleted(self):
        self.as_user(self.alice)
        self.assertEqual(self.client.post(f"/references/{self.bob_set.id}/delete").status_code, 404)
        self.db.expire_all()
        self.assertIsNotNone(self.db.get(models.ReferenceSet, self.bob_set.id))

    def test_a_sample_cannot_be_validated_against_another_users_reference_set(self):
        self.as_user(self.alice)
        r = self.client.post(f"/samples/{self.alice_sample.id}/validate",
                             data={"set_id": str(self.bob_set.id)})
        self.assertEqual(r.status_code, 400)
        self.assertEqual(self.db.query(models.RefValidation).count(), 0)

    def test_the_owner_can_validate_against_their_own_set(self):
        own = references.create_set(self.db, self.alice.id, "mine", None, ">r\nACGTACGT\n")
        self.as_user(self.alice)
        r = self.client.post(f"/samples/{self.alice_sample.id}/validate", data={"set_id": str(own.id)})
        self.assertEqual(r.status_code, 302)
        self.assertEqual(self.db.query(models.RefValidation).count(), 1)


class PasswordAndBanTest(PortalTest):
    def setUp(self):
        super().setUp()
        from unittest import mock
        for name, fn in (("login_blocked_ip", lambda ip: False),
                         ("login_blocked_account", lambda email: False),
                         ("record_login_failure", lambda ip, email: None),
                         ("reset_login_failures", lambda ip, email: None)):
            p = mock.patch.object(auth, name, new=fn)
            p.start()
            self.addCleanup(p.stop)
        self.user = models.User(email="pw@t.test", password_hash=auth.hash_password("Right-Pw-1"))
        self.db.add(self.user)
        self.db.commit()
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def _signed_in(self) -> bool:
        return self.client.get("/dashboard").status_code == 200

    def test_a_wrong_password_signs_nobody_in(self):
        r = self.client.post("/login", data={"email": "pw@t.test", "password": "Wrong-Pw-1"})
        self.assertEqual(r.status_code, 401)
        self.assertFalse(self._signed_in())
        self.assertIsNone(auth.authenticate(self.db, "pw@t.test", "Wrong-Pw-1"))

    def test_a_github_only_account_never_signs_in_with_a_password(self):
        # bcrypt already refuses the sentinel (it isn't a hash), so this pins the explicit
        # check that keeps a future change to password checking from letting it through.
        from unittest import mock
        self.db.add(models.User(email="gh@t.test", password_hash=models.OAUTH_NO_PASSWORD_SENTINEL,
                                oauth_provider="github", oauth_sub="9"))
        self.db.commit()
        with mock.patch.object(auth, "verify_password", lambda password, password_hash: True):
            self.assertIsNone(auth.authenticate(self.db, "gh@t.test", "anything"))
            self.assertIsNotNone(auth.authenticate(self.db, "pw@t.test", "anything"))

    def test_a_banned_users_existing_session_stops_working(self):
        self.client.post("/login", data={"email": "pw@t.test", "password": "Right-Pw-1"})
        self.assertTrue(self._signed_in())
        self.user.banned = True
        self.db.commit()
        self.assertFalse(self._signed_in())


class AnonRunGuardTest(PortalTest):
    def test_the_fast_path_guard_holds_one_slot_per_client(self):
        class FakeRedis:
            def __init__(self):
                self.store = {}

            def set(self, key, value, nx=False, ex=None):
                if nx and key in self.store:
                    return None
                self.store[key] = value.encode() if isinstance(value, str) else value
                return True

            def get(self, key):
                return self.store.get(key)

        self._patch(jobs, "_redis", FakeRedis())
        self.assertEqual(jobs.sample_run_guard("198.51.100.1"), (True, None))
        self.assertEqual(jobs.sample_run_guard("198.51.100.1"), (False, None))
        jobs.store_sample_run("198.51.100.1", "run/abc")
        self.assertEqual(jobs.sample_run_guard("198.51.100.1"), (False, "run/abc"))
        self.assertEqual(jobs.sample_run_guard("198.51.100.2"), (True, None))
