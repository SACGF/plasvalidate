"""The per-client lock files don't keep internet addresses.

No-login uploads serialise each client's byte reservations on a lock file named from the
client's address. The name was an unsalted SHA-1 prefix of the address, reversible for any
IPv4 address in minutes, and the files were never deleted, while the privacy page says these
records expire on their own. The name is now keyed with the server's secret, a lock's time is
its last use, and the upload sweep removes locks unused for a day.
"""

from __future__ import annotations

import hashlib
import os
import time

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, services
from plasvalidate.config import settings

IP = "203.0.113.7"


class ClientLockTest(PortalTest):
    def _locks(self, uid=1):
        return sorted(settings.user_uploads_dir(uid).glob(".client-*.lock"))

    def setUp(self):
        super().setUp()
        import shutil
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)

    def test_the_name_cannot_be_worked_back_to_the_address(self):
        key = webapp._anon_client_key(IP)
        with webapp._anon_client_lock(1, key):
            pass
        (lock,) = self._locks()
        plain = hashlib.sha1(key.encode()).hexdigest()[:16]
        self.assertNotIn(plain, lock.name)
        self.assertNotIn(hashlib.sha256(key.encode()).hexdigest()[:16], lock.name)

    def test_a_lock_unused_for_a_day_is_swept(self):
        key = webapp._anon_client_key(IP)
        with webapp._anon_client_lock(1, key):
            pass
        (lock,) = self._locks()
        old = time.time() - 2 * 86400
        os.utime(lock, (old, old))
        services.purge_orphan_uploads()
        self.assertEqual(self._locks(), [])

    def test_using_a_lock_keeps_it(self):
        key = webapp._anon_client_key(IP)
        with webapp._anon_client_lock(1, key):
            pass
        (lock,) = self._locks()
        old = time.time() - 2 * 86400
        os.utime(lock, (old, old))
        with webapp._anon_client_lock(1, key):          # used again: its time is now
            pass
        services.purge_orphan_uploads()
        self.assertEqual(self._locks(), [lock])
