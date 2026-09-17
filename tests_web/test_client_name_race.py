"""Tests for get_or_create_client under a concurrent race on the globally-unique Client.name.

Client.name is UNIQUE across all users, so two requests that both name a brand-new client
both pass the existence check and both INSERT; the loser's flush hits the UNIQUE constraint.
The helper must swallow that IntegrityError, re-select and return the winner's row rather than
letting a 500 abort the whole run registration.
"""

from __future__ import annotations

import unittest

from sqlalchemy import func, select

from tests_web.harness import PortalTest   # sets the temp-DB env, imports plasvalidate

from plasvalidate import models, services


class ClientNameRaceTest(PortalTest):
    def test_get_or_create_client_is_idempotent(self):
        first = services.get_or_create_client(self.db, "Acme Bio")
        self.db.commit()
        again = services.get_or_create_client(self.db, "  Acme Bio  ")   # stripped -> same name
        self.assertEqual(first.id, again.id)
        self.assertEqual(self.db.scalar(select(func.count()).select_from(models.Client)), 1)

    def test_get_or_create_client_survives_unique_race(self):
        # The winner has already created + committed the client (from another request).
        winner = models.Client(name="Acme Bio")
        self.db.add(winner)
        self.db.commit()
        winner_id = winner.id

        # Force the losing side's pre-insert SELECT to miss, reproducing the TOCTOU window:
        # the first lookup returns None (as if the row didn't exist yet), so the helper goes
        # on to INSERT a duplicate and must recover from the resulting IntegrityError.
        real_scalar = self.db.scalar
        calls = {"n": 0}

        def racing_scalar(*a, **k):
            calls["n"] += 1
            if calls["n"] == 1:
                return None
            return real_scalar(*a, **k)

        self.db.scalar = racing_scalar
        try:
            client = services.get_or_create_client(self.db, "Acme Bio")
        finally:
            self.db.scalar = real_scalar

        # Recovered to the winner's row, no duplicate, no exception.
        self.assertIsNotNone(client)
        self.assertEqual(client.id, winner_id)
        self.assertEqual(self.db.scalar(select(func.count()).select_from(models.Client)), 1)

    def test_race_recovery_preserves_outer_transaction(self):
        # A row flushed earlier in the same transaction (as register_run flushes its Run)
        # must survive the savepoint rollback that the race recovery performs.
        user = models.User(email="race@t.test", password_hash="x")
        self.db.add(user)
        self.db.flush()
        run = models.Run(name="r", raw_path="/tmp/pv-race-raw", owner_id=user.id, status="registered")
        self.db.add(run)
        self.db.flush()
        run_id = run.id

        winner = models.Client(name="Globex")
        self.db.add(winner)
        self.db.flush()   # visible within this transaction

        real_scalar = self.db.scalar
        calls = {"n": 0}

        def racing_scalar(*a, **k):
            calls["n"] += 1
            if calls["n"] == 1:
                return None
            return real_scalar(*a, **k)

        self.db.scalar = racing_scalar
        try:
            client = services.get_or_create_client(self.db, "Globex")
        finally:
            self.db.scalar = real_scalar

        self.assertEqual(client.id, winner.id)
        self.db.commit()   # the outer transaction still commits cleanly
        self.assertIsNotNone(self.db.get(models.Run, run_id))


if __name__ == "__main__":
    unittest.main()
