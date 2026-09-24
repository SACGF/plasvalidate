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


if __name__ == "__main__":
    import unittest
    unittest.main()
