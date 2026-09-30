"""Reference-set upload tests: the POST /references path must stream + cap the uploaded
FASTA/TSV text so an oversized upload is rejected (413) instead of being buffered whole in
RAM (memory-exhaustion DoS on the open-registration portal).

A small, valid set is still accepted and persisted; an upload past the per-set byte cap is
refused with 413 and creates no reference set.

Run (web env, repo root):  python -m unittest discover -s tests_web -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: forces the throwaway test environment before plasvalidate loads)

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models

from tests_web.harness import PortalTest


class ReferenceUploadCapTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        # Authenticate every request as a freshly created owner.
        self.owner = models.User(email="refowner@t.test", password_hash="x")
        self.db.add(self.owner)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        # Pin an empty disk, so these tests measure the per-set cap and quota rather than the
        # test host's real filesystem, which above 90% full pauses every upload with 507.
        import shutil
        Usage = type("Usage", (), {})
        du = Usage(); du.total, du.used, du.free = 10 ** 12, 0, 10 ** 12
        orig_du = shutil.disk_usage
        shutil.disk_usage = lambda _p: du
        self.addCleanup(setattr, shutil, "disk_usage", orig_du)

    def _sets(self):
        self.db.expire_all()
        return self.db.query(models.ReferenceSet).filter_by(owner_id=self.owner.id).all()

    def test_small_reference_set_is_accepted(self):
        r = self.client.post(
            "/references",
            data={"name": "MySet"},
            files=[("full_fasta", ("full.fasta", b">refA\nACGTACGTACGT\n", "text/plain"))],
        )
        self.assertEqual(r.status_code, 302)                     # redirect back to /references
        sets = self._sets()
        self.assertEqual(len(sets), 1)
        self.assertEqual(sets[0].name, "MySet")
        self.assertEqual(len(sets[0].references), 1)

    def test_oversized_upload_rejected_413_and_creates_nothing(self):
        # Shrink the per-set cap so the test stays tiny; the route reads it at request time,
        # so patching it here takes effect.
        from plasvalidate import references
        orig = references.MAX_REF_SET_BYTES
        references.MAX_REF_SET_BYTES = 64
        self.addCleanup(lambda: setattr(references, "MAX_REF_SET_BYTES", orig))

        payload = b">refA\n" + b"ACGT" * 500 + b"\n"            # ~2 KB, well over the 64 B cap
        r = self.client.post(
            "/references",
            data={"name": "TooBig"},
            files=[("full_fasta", ("full.fasta", payload, "text/plain"))],
        )
        self.assertEqual(r.status_code, 413)
        self.assertEqual(self._sets(), [])                       # nothing persisted

    # -- storage guards: the disk ceiling, the user's quota and a cap on sets --------------
    def _post(self, name, payload=b">refA\nACGTACGTACGT\n"):
        return self.client.post("/references", data={"name": name},
                                files=[("full_fasta", ("full.fasta", payload, "text/plain"))])

    def test_refused_while_the_server_is_full(self):
        from unittest import mock
        with mock.patch.object(webapp, "_storage_full", lambda: True):
            r = self._post("WhileFull")
        self.assertEqual(r.status_code, 507)
        self.assertEqual(self._sets(), [])

    def test_refused_past_the_users_quota(self):
        from unittest import mock
        from plasvalidate.config import settings
        with mock.patch.object(type(settings), "user_quota_remaining", lambda self, uid: 10):
            r = self._post("OverQuota", b">refA\n" + b"ACGT" * 50 + b"\n")
        self.assertEqual(r.status_code, 413)
        self.assertEqual(self._sets(), [])

    def test_a_user_can_keep_only_so_many_sets(self):
        from plasvalidate import references
        orig = getattr(references, "MAX_REF_SETS_PER_USER", None)
        references.MAX_REF_SETS_PER_USER = 2
        self.addCleanup(lambda: setattr(references, "MAX_REF_SETS_PER_USER", orig))
        self.assertEqual(self._post("One").status_code, 302)
        self.assertEqual(self._post("Two").status_code, 302)
        r = self._post("Three")
        self.assertEqual(r.status_code, 400)
        self.assertEqual(len(self._sets()), 2)


if __name__ == "__main__":
    import unittest
    unittest.main()
