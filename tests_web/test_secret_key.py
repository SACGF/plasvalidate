"""Regression: a zero-byte / partially-written ``.secret_key`` must not wedge the portal
onto per-process ephemeral signing keys.

A crash or full disk between creating the key file and writing to it leaves a 0-byte file.
The old code read "" for an empty file, then failed ``O_CREAT|O_EXCL`` (the file exists) on
every subsequent start, so it fell through to a fresh per-process key with ephemeral=True and
never self-healed -- multi-worker deployments could never keep users logged in. The fix treats
an existing-but-empty key file as missing and (re)generates a persisted key atomically.

Run (web env, repo root):  python -m unittest discover -s tests_web -v
"""
from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from tests_web import harness   # noqa: F401  (sets the temp-DB env, imports plasvalidate)

from plasvalidate import config


class SecretKeyWedgeTest(unittest.TestCase):
    def setUp(self):
        self.data_dir = Path(tempfile.mkdtemp(prefix="pv-secret-test-"))
        self.key_file = self.data_dir / ".secret_key"

    def test_empty_key_file_is_healed_not_wedged(self):
        self.key_file.write_text("", encoding="utf-8")   # 0-byte file, as left by a crashed write

        secret, ephemeral = config._load_or_create_secret(self.data_dir)

        self.assertTrue(secret, "a real key should be generated for an empty key file")
        self.assertFalse(ephemeral, "an empty key file must heal to a PERSISTED key, not ephemeral")
        self.assertEqual(self.key_file.read_text(encoding="utf-8").strip(), secret)

    def test_healed_key_is_reused_across_restarts(self):
        self.key_file.write_text("", encoding="utf-8")

        first, first_eph = config._load_or_create_secret(self.data_dir)
        second, second_eph = config._load_or_create_secret(self.data_dir)

        # Both must be persisted, and the second start must reuse the first key (not mint a new
        # per-process one) -- that reuse is exactly what keeps sessions valid across workers.
        self.assertFalse(first_eph)
        self.assertFalse(second_eph)
        self.assertEqual(first, second)

    def test_whitespace_only_key_file_is_treated_as_empty(self):
        self.key_file.write_text("   \n", encoding="utf-8")

        secret, ephemeral = config._load_or_create_secret(self.data_dir)

        self.assertTrue(secret)
        self.assertFalse(ephemeral)
        self.assertEqual(self.key_file.read_text(encoding="utf-8").strip(), secret)

    def test_absent_key_file_creates_persisted_key(self):
        self.assertFalse(self.key_file.exists())         # nothing there yet

        secret, ephemeral = config._load_or_create_secret(self.data_dir)

        self.assertTrue(secret)
        self.assertFalse(ephemeral)
        self.assertEqual(self.key_file.read_text(encoding="utf-8").strip(), secret)

    def test_existing_key_is_reused_verbatim(self):
        self.key_file.write_text("deadbeef" * 8, encoding="utf-8")

        secret, ephemeral = config._load_or_create_secret(self.data_dir)

        self.assertEqual(secret, "deadbeef" * 8)
        self.assertFalse(ephemeral)


if __name__ == "__main__":
    unittest.main()
