"""URLs shown in messages and logs never carry a password (config.redact_url)."""
import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports

import unittest

from plasvalidate.config import redact_url


class RedactUrlTest(unittest.TestCase):
    def test_password_is_masked(self):
        self.assertEqual(redact_url("redis://:s3cret@127.0.0.1:6379/0"), "redis://:***@127.0.0.1:6379/0")

    def test_user_and_password(self):
        self.assertEqual(redact_url("postgresql+psycopg2://pv:pw@db.local:5432/pv"),
                         "postgresql+psycopg2://pv:***@db.local:5432/pv")

    def test_ipv6_host_keeps_its_brackets(self):
        self.assertEqual(redact_url("redis://:pw@[::1]:6379/0"), "redis://:***@[::1]:6379/0")

    def test_no_password_unchanged(self):
        for url in ("redis://127.0.0.1:6379/0", "sqlite:////var/lib/plasvalidate/plasvalidate.db", ""):
            self.assertEqual(redact_url(url), url)

    def test_none(self):
        self.assertEqual(redact_url(None), "")


if __name__ == "__main__":
    unittest.main()
