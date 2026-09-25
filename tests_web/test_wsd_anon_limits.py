"""No-login limits hold per client, however the client goes about it.

- One IP could open any number of no-login upload sessions, each with its own 5 GB budget,
  and hold the data volume at the 75% no-login ceiling (pausing the path reviewers use).
- The one-run-per-IP guard was a Redis key that expired after the job timeout (2 h) or
  vanished with Redis, while a 96-barcode run on the lowest-priority lane can easily outlive
  it; the same IP then got a second concurrent run.
- An IPv6 client rotates through addresses in its /64, so per-address limits don't bind it.
- Two concurrent first no-login requests both created the internal owner; one got a 500."""

from __future__ import annotations

import shutil
from collections import namedtuple

from fastapi.testclient import TestClient
from sqlalchemy import select

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, jobs, models
from plasvalidate.config import settings

CAP = 4000
FILE = b"@r\n" + b"A" * 3000       # one fits under CAP; two don't


class FakeRedis:
    """Just enough of redis-py for the per-IP guards (never the host's real Redis)."""

    def __init__(self):
        self.store: dict = {}

    def set(self, key, value, nx=False, ex=None):
        if nx and key in self.store:
            return None
        self.store[key] = value.encode() if isinstance(value, str) else value
        return True

    def get(self, key):
        return self.store.get(key)

    def delete(self, *keys):
        return sum(self.store.pop(k, None) is not None for k in keys)

    def forget_everything(self):          # TTL ran out, or Redis restarted without persistence
        self.store.clear()


def _fastq(n=3):
    return b"".join(b"@r%d\nACGT\n+\nIIII\n" % i for i in range(n))


class _AnonBase(PortalTest):
    def setUp(self):
        super().setUp()
        self.redis = FakeRedis()
        self._patch(jobs, "_redis", self.redis)
        du = namedtuple("usage", "total used free")(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self._patch(shutil, "disk_usage", lambda _p: du)
        self.addCleanup(self._wipe_sample_user_uploads)

    def _wipe_sample_user_uploads(self):
        su = self.db.scalar(select(models.User).where(
            models.User.email == webapp._SAMPLE_USER_EMAIL))
        if su is not None:
            shutil.rmtree(settings.user_uploads_dir(su.id), ignore_errors=True)

    def _client(self, host="198.51.100.7"):
        c = TestClient(webapp.app, follow_redirects=False, client=(host, 50000))
        self.addCleanup(c.close)
        return c

    def _start(self, client):
        return client.post("/demo/upload")

    def _upload(self, client, token, body=None, relpath="barcode01/r.fastq"):
        body = _fastq() if body is None else body
        return client.post(f"/demo/upload/{token}/file", data={"relpath": relpath},
                           files={"file": ("r.fastq", body, "application/octet-stream")})


class PerIpUploadBudgetTest(_AnonBase):
    def test_parallel_sessions_share_one_no_login_cap(self):
        self._patch(webapp, "MAX_ANON_RUN_BYTES", CAP)
        c = self._client()
        accepted = 0
        for _ in range(4):
            r = self._start(c)
            if r.status_code != 200:
                break                                       # refusing the session is fine too
            up = self._upload(c, r.json()["token"], FILE)
            if up.status_code == 200:
                accepted += up.json()["bytes"]
        self.assertLessEqual(accepted, CAP)

    def test_open_sessions_per_ip_are_bounded(self):
        c = self._client()
        codes = []
        for _ in range(5):
            r = self._start(c)
            codes.append(r.status_code)
            if r.status_code == 200:
                self.assertEqual(self._upload(c, r.json()["token"]).status_code, 200)
        self.assertIn(429, codes)
        self.assertLessEqual(codes.count(200), webapp._MAX_ANON_OPEN_SESSIONS)

    def test_other_clients_are_not_affected(self):
        self._patch(webapp, "MAX_ANON_RUN_BYTES", CAP)
        a, b = self._client("198.51.100.7"), self._client("203.0.113.8")
        ta, tb = self._start(a).json()["token"], self._start(b).json()["token"]
        self.assertEqual(self._upload(a, ta, FILE).status_code, 200)
        self.assertEqual(self._upload(b, tb, FILE).status_code, 200)


class RunGuardLifetimeTest(_AnonBase):
    def _finalize(self, client, token):
        return client.post(f"/demo/upload/{token}/finalize")

    def test_a_second_run_is_refused_while_the_first_is_queued_after_redis_forgets(self):
        c = self._client()
        first = self._start(c).json()["token"]
        self._upload(c, first)
        self.assertEqual(self._finalize(c, first).status_code, 200)
        self.assertEqual(self.db.query(models.Job).one().status, models.JOB_QUEUED)
        self.redis.forget_everything()                      # 2 h later, or Redis restarted
        again = self._start(c)
        self.assertEqual(again.status_code, 409, again.text)
        self.assertNotIn("/r/run/", again.text)          # never names the running run

    def test_a_session_opened_earlier_cannot_finalize_a_second_run(self):
        c = self._client()
        first, second = self._start(c).json()["token"], self._start(c).json()["token"]
        self._upload(c, first)
        self._upload(c, second)
        self.assertEqual(self._finalize(c, first).status_code, 200)
        self.redis.forget_everything()
        self.assertEqual(self._finalize(c, second).status_code, 409)

    def test_the_slot_frees_when_the_run_finishes(self):
        c = self._client()
        tok = self._start(c).json()["token"]
        self._upload(c, tok)
        self._finalize(c, tok)
        job = self.db.query(models.Job).one()
        job.status = models.JOB_DONE
        self.db.commit()
        self.redis.forget_everything()
        self.assertEqual(self._start(c).status_code, 200)


class Ipv6PrefixTest(_AnonBase):
    def test_addresses_in_one_slash64_share_the_run_slot(self):
        a = self._client("2001:db8:12:34::1")
        b = self._client("2001:db8:12:34:ffff::99")
        tok = self._start(a).json()["token"]
        self._upload(a, tok)
        self.assertEqual(a.post(f"/demo/upload/{tok}/finalize").status_code, 200)
        self.assertEqual(self._start(b).status_code, 409)

    def test_different_slash64s_are_separate_clients(self):
        a = self._client("2001:db8:12:34::1")
        b = self._client("2001:db8:12:35::1")
        tok = self._start(a).json()["token"]
        self._upload(a, tok)
        self.assertEqual(a.post(f"/demo/upload/{tok}/finalize").status_code, 200)
        self.assertEqual(self._start(b).status_code, 200)

    def test_client_keys(self):
        self.assertEqual(webapp._anon_client_key("2001:db8:12:34:5:6:7:8"), "2001:db8:12:34::/64")
        self.assertEqual(webapp._anon_client_key("::ffff:198.51.100.7"), "198.51.100.7")
        self.assertEqual(webapp._anon_client_key("198.51.100.7"), "198.51.100.7")
        self.assertEqual(webapp._anon_client_key("testclient"), "testclient")


class SampleUserRaceTest(PortalTest):
    def test_a_concurrent_first_request_reuses_the_owner_it_lost_the_race_to(self):
        from plasvalidate import db as dbmod
        # init_db seeds the owner now; take it out to test the lookup's own fallback
        self.db.query(models.User).filter_by(email=webapp._SAMPLE_USER_EMAIL).delete()
        self.db.commit()
        other = dbmod.SessionLocal()
        other.add(models.User(email=webapp._SAMPLE_USER_EMAIL,
                              password_hash=models.OAUTH_NO_PASSWORD_SENTINEL))
        other.commit()
        other.close()
        real_scalar = self.db.scalar
        calls = {"n": 0}

        def stale_first_lookup(stmt, *a, **kw):             # this request looked just before
            calls["n"] += 1                                  # the other one committed
            return None if calls["n"] == 1 else real_scalar(stmt, *a, **kw)

        self.db.scalar = stale_first_lookup
        u = webapp._sample_user(self.db)
        self.assertEqual(u.email, webapp._SAMPLE_USER_EMAIL)
        self.assertEqual(self.db.query(models.User).filter_by(email=webapp._SAMPLE_USER_EMAIL).count(), 1)
