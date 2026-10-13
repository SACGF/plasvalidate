"""The sign-up throttle: a few accounts per client per window.

Every account costs a bcrypt hash and brings its own storage quota and run limits, so POST
/register caps how many accounts one client (an IPv4 address, or an IPv6 /64, as the no-login
limits and the sign-in throttle count it) can create: ``PLASVALIDATE_REGISTER_MAX_PER_IP`` per
``PLASVALIDATE_REGISTER_WINDOW_SECONDS``, 5 per 24 hours by default. A sign-up that creates no
account doesn't use the allowance, and the throttle fails open when Redis is down, as the
sign-in one does. Runs against the in-memory Redis fake from the sign-in throttle tests, never
a real Redis.
"""

from __future__ import annotations

import os
import subprocess
import sys
import unittest
from pathlib import Path
from unittest import mock

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest
from tests_web.test_login_throttle import _FakeRedis

from plasvalidate import app as webapp, auth, models

PW = "Sign-Up-Pw-1"
REPO = Path(__file__).resolve().parents[1]


class _RecordingRedis(_FakeRedis):
    """The fake, also keeping the TTL each key was given."""

    def __init__(self):
        super().__init__()
        self.ttls: dict[str, int] = {}

    def expire(self, key, ttl):
        self.ttls[key] = ttl
        return True

    def ttl(self, key):
        return self.ttls.get(key, -1)


class _DownRedis:
    def __getattr__(self, name):
        def fail(*_a, **_k):
            raise ConnectionError("redis down (simulated)")
        return fail


class RegisterThrottleTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.fake = _RecordingRedis()
        p = mock.patch.object(auth, "_login_redis", self.fake)
        p.start()
        self.addCleanup(p.stop)
        self._patch(auth, "REGISTER_MAX_PER_IP", 5)
        self._seq = 0
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def _register(self, ip, email=None):
        if email is None:
            self._seq += 1
            email = f"new{self._seq}@t.test"
        self._patch(webapp, "_client_ip", lambda _request: ip)
        self.client.cookies.clear()                 # each sign-up from a fresh browser
        return self.client.post("/register", data={"email": email, "password": PW, "confirm": PW})

    def _accounts(self) -> int:
        self.db.expire_all()
        return self.db.query(models.User).filter(models.User.email.like("%@t.test")).count()

    def test_the_sixth_account_from_one_address_is_refused(self):
        for _ in range(5):
            self.assertEqual(self._register("203.0.113.5").status_code, 302)
        r = self._register("203.0.113.5")
        self.assertEqual(r.status_code, 429)
        self.assertIn("Too many accounts have been created from this network", r.text)
        self.assertEqual(self._accounts(), 5)
        # the refusal didn't count as an account
        self.assertEqual(self.fake.store["pv:register:ip:203.0.113.5"], 5)
        # another address is another client
        self.assertEqual(self._register("203.0.113.6").status_code, 302)

    def test_an_ipv6_client_is_counted_across_its_64(self):
        for i in range(5):
            self.assertEqual(self._register(f"2001:db8:1:2::{i + 1}").status_code, 302)
        self.assertEqual(self._register("2001:db8:1:2:ffff::9").status_code, 429)
        self.assertEqual(self.fake.store["pv:register:ip:2001:db8:1:2::/64"], 5)
        self.assertEqual(self._register("2001:db8:1:3::1").status_code, 302)

    def test_the_counter_lasts_the_window(self):
        self._register("203.0.113.5")
        self.assertEqual(self.fake.ttls["pv:register:ip:203.0.113.5"],
                         auth.REGISTER_WINDOW_SECONDS)

    def test_a_sign_up_that_makes_no_account_uses_no_allowance(self):
        self.assertEqual(self._register("203.0.113.5", "taken@t.test").status_code, 302)
        for _ in range(8):
            r = self._register("203.0.113.5", "taken@t.test")
            self.assertEqual(r.status_code, 400)
            self.assertIn("An account with that email already exists.", r.text)
        # a form error never reaches the counter
        r = self.client.post("/register", data={"email": "x@t.test", "password": "short",
                                                "confirm": "short"})
        self.assertEqual(r.status_code, 400)
        self.assertEqual(self.fake.store["pv:register:ip:203.0.113.5"], 1)
        for _ in range(4):
            self.assertEqual(self._register("203.0.113.5").status_code, 302)
        self.assertEqual(self._register("203.0.113.5").status_code, 429)

    def test_a_failed_insert_hands_the_slot_back(self):
        with mock.patch.object(auth, "hash_password", side_effect=RuntimeError("boom")):
            with self.assertRaises(RuntimeError):
                self._register("203.0.113.5")
        self.assertNotIn("pv:register:ip:203.0.113.5", self.fake.store)

    def test_it_fails_open_when_redis_is_down(self):
        self._patch(auth, "_login_redis", _DownRedis())
        for _ in range(7):
            self.assertEqual(self._register("203.0.113.5").status_code, 302)
        self.assertEqual(self._accounts(), 7)

    def test_a_cap_of_zero_turns_it_off(self):
        self._patch(auth, "REGISTER_MAX_PER_IP", 0)
        for _ in range(7):
            self.assertEqual(self._register("203.0.113.5").status_code, 302)
        self.assertEqual(self.fake.store, {})


class RegisterThrottleSettingsTest(unittest.TestCase):
    def test_the_defaults_are_5_a_day(self):
        self.assertEqual(self._read({}), "5 86400")

    def test_the_cap_and_window_come_from_the_environment(self):
        self.assertEqual(self._read({"PLASVALIDATE_REGISTER_MAX_PER_IP": "2",
                                     "PLASVALIDATE_REGISTER_WINDOW_SECONDS": "3600"}),
                         "2 3600")

    def _read(self, env: dict) -> str:
        # a fresh interpreter, with the tests_web throwaway environment set before plasvalidate
        # is imported
        code = ("import tests_web\n"
                "from plasvalidate import auth\n"
                "print(auth.REGISTER_MAX_PER_IP, auth.REGISTER_WINDOW_SECONDS)\n")
        full = {k: v for k, v in os.environ.items() if not k.startswith("PLASVALIDATE_REGISTER_")}
        full.update(env)
        out = subprocess.run([sys.executable, "-c", code], cwd=REPO, env=full,
                             capture_output=True, text=True, timeout=120)
        self.assertEqual(out.returncode, 0, out.stderr)
        return out.stdout.strip().splitlines()[-1]


if __name__ == "__main__":
    unittest.main()
