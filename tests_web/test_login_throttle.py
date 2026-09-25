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
real ``int(v)`` code path runs. No Redis, no DB.

Run (web env, repo root):  python -m unittest discover -s tests_web -v
"""

from __future__ import annotations

import unittest
from unittest import mock

# Import the harness for its import-time env setup (settings/DB are built from the environment
# when plasvalidate is first imported), then use the module under test directly.
from tests_web import harness  # noqa: F401
from plasvalidate import auth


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


if __name__ == "__main__":
    unittest.main()
