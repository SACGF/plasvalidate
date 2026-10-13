"""Portal login-throttle tests: the shared-NAT collateral-lockout guard.

The failed-login throttle has two independent dimensions with DIFFERENT purposes:
  * per ACCOUNT - a tight targeted-guess lockout (few attempts, long window), consulted
    only after a failed password check so it can never day-ban a co-located bystander;
  * per source IP - a PRE-auth CPU/brute-force throttle that must stay a short-window rate
    limit with a generous cap, because on a shared-NAT deployment a whole institution
    egresses from one address. If the IP gate shared the tight account limit, a few fumbled
    passwords from one workstation would lock every co-located user out of the sign-in page.

These exercise ``auth`` directly against an in-memory fake for the tiny slice of redis-py the
throttle uses (get/incr/expire/delete), returning bytes from get() like the real client so the
real ``int(v)`` code path runs. No Redis. ``LoginClientKeyTest`` goes through the sign-in route
(with the throwaway DB) to check the address counter holds an IPv6 client by its /64, as the
no-login limits do, while an IPv4 client stays per address.

Run (web env, repo root):  python -m unittest discover -s tests_web -v
"""

from __future__ import annotations

import unittest
from unittest import mock

# Import the harness for its import-time env setup (settings/DB are built from the environment
# when plasvalidate is first imported), then use the module under test directly.
from fastapi.testclient import TestClient

from tests_web import harness  # noqa: F401
from tests_web.harness import PortalTest
from plasvalidate import app as webapp, auth, models


class _FakeRedis:
    """Minimal in-memory stand-in for the redis-py subset the login throttle calls. get()
    returns bytes (like the real client) so auth's int(v) comparison is exercised for real."""

    def __init__(self):
        self.store: dict[str, int] = {}

    def get(self, key):
        if key not in self.store:
            return None
        return str(self.store[key]).encode()

    def incr(self, key):
        self.store[key] = self.store.get(key, 0) + 1
        return self.store[key]

    def decr(self, key):
        self.store[key] = self.store.get(key, 0) - 1
        return self.store[key]

    def expire(self, key, ttl):  # noqa: ARG002 - TTL not modelled; fixed-window logic only
        return True

    def ttl(self, key):  # noqa: ARG002
        return 100

    def delete(self, *keys):
        n = 0
        for k in keys:
            if k in self.store:
                del self.store[k]
                n += 1
        return n

    def scan_iter(self, match=None, count=None):  # noqa: ARG002
        return list(self.store.keys())


class LoginThrottleTest(unittest.TestCase):
    def setUp(self):
        self.fake = _FakeRedis()
        p = mock.patch.object(auth, "_login_redis", self.fake)
        p.start()
        self.addCleanup(p.stop)

    def test_ip_cap_far_more_lenient_than_account_cap(self):
        # The two dimensions must not share a limit: the IP gate is a rate throttle, the
        # account gate a lockout.
        self.assertGreater(auth.LOGIN_IP_MAX_ATTEMPTS, auth.LOGIN_MAX_ATTEMPTS)

    def test_shared_nat_not_locked_out_after_one_users_account_lockout(self):
        # One co-located user fumbles their OWN password up to the account limit.
        ip = "198.51.100.7"  # the institution's shared NAT egress address
        for _ in range(auth.LOGIN_MAX_ATTEMPTS):
            auth.record_login_failure(ip, "alice@example.org")

        # That one account is locked (targeted-guess protection intact)...
        self.assertTrue(auth.login_blocked_account("alice@example.org"))
        # ...but the shared egress IP is NOT pre-auth blocked, so every OTHER account holder
        # behind the same NAT can still reach the password check. Pre-fix (IP gate keyed on the
        # tight LOGIN_MAX_ATTEMPTS) this assertion fails: the whole org would be 429'd.
        self.assertFalse(auth.login_blocked_ip(ip))

    def test_ip_gate_still_throttles_at_its_own_cap(self):
        # Spread failures across many accounts so no single account counter trips; only the IP
        # counter accumulates. The IP gate must still fire once it hits its own (higher) cap.
        ip = "203.0.113.9"
        for i in range(auth.LOGIN_IP_MAX_ATTEMPTS):
            self.assertFalse(auth.login_blocked_ip(ip))
            auth.record_login_failure(ip, f"user{i}@example.org")
        self.assertTrue(auth.login_blocked_ip(ip))

    def test_success_clears_only_that_accounts_counter(self):
        # A sign-in to one account must not reset the address's counter: an attacker with an
        # account of their own could guess 49 times at a victim, sign in to their own account,
        # and repeat without limit.
        ip = "203.0.113.10"
        for _ in range(3):
            auth.record_login_failure(ip, "attacker@example.org")
        for _ in range(auth.LOGIN_IP_MAX_ATTEMPTS - 3):
            auth.record_login_failure(ip, "victim@example.org")
        auth.reset_login_failures(ip, "attacker@example.org")
        self.assertTrue(auth.login_blocked_ip(ip))
        self.assertIsNone(self.fake.get("pv:login:acct:attacker@example.org"))


class LoginClientKeyTest(PortalTest):
    """The failed sign-in counter, through the sign-in route. An IPv6 client holds a whole /64
    and can take a fresh address for every guess, so the counter holds it by the /64 (the
    helper the no-login limits use); an IPv4 client stays per address."""

    PW = "Right-Pw-123"

    def setUp(self):
        super().setUp()
        self.fake = _FakeRedis()
        p = mock.patch.object(auth, "_login_redis", self.fake)
        p.start()
        self.addCleanup(p.stop)
        self._patch(auth, "LOGIN_IP_MAX_ATTEMPTS", 3)
        self.user = models.User(email="pw@t.test", password_hash=auth.hash_password(self.PW))
        self.db.add(self.user)
        self.db.commit()
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        self._seq = 0

    def _from(self, ip):
        self._patch(webapp, "_client_ip", lambda _request: ip)

    def _guess(self, ip):
        # a different account each time, so only the address counter can reach its cap
        self._seq += 1
        self._from(ip)
        return self.client.post("/login", data={"email": f"nobody{self._seq}@t.test",
                                                "password": "wrong-guess"})

    def _sign_in(self, ip):
        self._from(ip)
        return self.client.post("/login", data={"email": self.user.email, "password": self.PW})

    def test_an_ipv6_client_is_counted_across_its_64(self):
        for host in ("::1", "::2", "::3"):
            self.assertEqual(self._guess(f"2001:db8:1:2{host}").status_code, 401)
        self.assertEqual(self.fake.store, {
            "pv:login:ip:2001:db8:1:2::/64": 3,
            **{f"pv:login:acct:nobody{i}@t.test": 1 for i in (1, 2, 3)}})
        # a fresh address in the same /64 is already held, even with the right password
        r = self._guess("2001:db8:1:2:ffff:ffff:ffff:ffff")
        self.assertEqual(r.status_code, 429)
        self.assertIn("Too many failed attempts from this address", r.text)
        self.assertEqual(self._sign_in("2001:db8:1:2::abcd").status_code, 429)
        # the next /64 is another client
        self.assertEqual(self._guess("2001:db8:1:3::1").status_code, 401)
        self.assertEqual(self._sign_in("2001:db8:1:3::1").status_code, 302)

    def test_an_ipv4_client_stays_per_address(self):
        for _ in range(3):
            self.assertEqual(self._guess("203.0.113.5").status_code, 401)
        self.assertEqual(self._guess("203.0.113.5").status_code, 429)
        self.assertEqual(self._guess("203.0.113.6").status_code, 401)
        self.assertEqual(self.fake.store["pv:login:ip:203.0.113.5"], 3)
        self.assertEqual(self.fake.store["pv:login:ip:203.0.113.6"], 1)

    def test_an_ipv4_mapped_address_counts_as_the_ipv4_address(self):
        for _ in range(3):
            self._guess("::ffff:203.0.113.7")
        self.assertEqual(self._guess("203.0.113.7").status_code, 429)

    def test_the_sign_in_still_records_the_exact_address(self):
        self.assertEqual(self._sign_in("2001:db8:1:2::abcd").status_code, 302)
        self.db.expire_all()
        self.assertEqual(self.db.get(models.User, self.user.id).last_ip, "2001:db8:1:2::abcd")

    def test_the_right_password_still_signs_in_past_the_account_cap(self):
        # unchanged: the account counter is never a gate in front of the right password
        for i in range(auth.LOGIN_MAX_ATTEMPTS):
            self._from(f"198.51.100.{i + 1}")
            self.client.post("/login", data={"email": self.user.email, "password": "nope-nope"})
        self.assertTrue(auth.login_blocked_account(self.user.email))
        self.assertEqual(self._sign_in("198.51.100.200").status_code, 302)

    def test_the_admin_page_marks_the_admins_own_64(self):
        admin = models.User(email="root@t.test", password_hash="x", is_superuser=True)
        self.db.add(admin)
        self.db.commit()
        webapp.app.dependency_overrides[auth.require_superuser] = lambda: admin
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.fake.store["pv:login:ip:2001:db8:1:2::/64"] = 3
        self._from("2001:db8:1:2::7")
        html = self.client.get("/logs").text
        self.assertIn('2001:db8:1:2::/64 <span class="adminbadge">you</span>', html)


if __name__ == "__main__":
    unittest.main()
