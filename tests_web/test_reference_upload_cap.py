"""Reference-set upload size cap.

``references.create_set`` writes the uploaded FASTA/TSV straight to the user's persistent
references dir, and - unlike the FASTQ path (per-run cap + disk-percent ceiling) - had no
storage guard at all, so a multi-GB "FASTA" could fill the volume for everyone. These tests
pin the ``MAX_REF_SET_BYTES`` cap: an oversized upload is rejected with a ValueError (which
the route renders as a 400) BEFORE anything touches disk, while a normal upload still works.

Run (web env, repo root):  python -m unittest discover -s tests_web -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: forces the throwaway test environment before plasvalidate loads)

from plasvalidate import models, references
from plasvalidate.config import settings

from tests_web.harness import PortalTest


class ReferenceUploadCapTest(PortalTest):
    def _make_owner(self) -> models.User:
        self._seq = getattr(self, "_seq", 0) + 1
        user = models.User(email=f"refop{self._seq}@t.test", password_hash="x")
        self.db.add(user)
        self.db.commit()
        return user

    def test_oversized_upload_is_rejected_before_writing(self):
        owner = self._make_owner()
        # Shrink the cap so the test stays small; create_set reads the module global at call
        # time, so patching the attribute is enough. Use a sentinel so cleanup restores an
        # absent attribute too (keeps the test honest if the constant is ever removed).
        _missing = object()
        self._orig_cap = getattr(references, "MAX_REF_SET_BYTES", _missing)
        references.MAX_REF_SET_BYTES = 100
        self.addCleanup(
            lambda: setattr(references, "MAX_REF_SET_BYTES", self._orig_cap)
            if self._orig_cap is not _missing
            else delattr(references, "MAX_REF_SET_BYTES")
        )

        # Snapshot the references dir up front - the module shares one temp DATA_DIR across
        # tests, so assert this call adds nothing rather than that the dir is empty.
        set_root = settings.user_references_dir(owner.id)
        before = sorted(str(p) for p in set_root.rglob("*")) if set_root.exists() else []

        big = ">r1\n" + ("ACGT" * 500)          # ~2 KB of text, well over the 100 B cap
        with self.assertRaises(ValueError):
            references.create_set(self.db, owner.id, "TooBig", None, big)

        # Nothing persisted: no new ReferenceSet row and no new files on disk.
        self.db.rollback()
        self.assertEqual(self.db.query(models.ReferenceSet).count(), 0)
        after = sorted(str(p) for p in set_root.rglob("*")) if set_root.exists() else []
        self.assertEqual(before, after)

    def test_normal_upload_still_succeeds(self):
        owner = self._make_owner()
        rs = references.create_set(self.db, owner.id, "Fine", None, ">r1\nACGTACGTACGT\n")
        self.assertEqual(len(rs.references), 1)
        from pathlib import Path
        self.assertTrue(Path(rs.references[0].full_path).exists())


class RequestCeilingFollowsTheSettingTest(PortalTest):
    """PLASVALIDATE_MAX_REF_SET_MB is the one reference-set limit. The upload route had its
    own hard-coded 32 MB request ceiling, so a larger setting changed nothing."""

    def test_the_request_ceiling_is_the_set_limit(self):
        from plasvalidate import app as webapp
        orig = references.MAX_REF_SET_BYTES
        self.addCleanup(lambda: setattr(references, "MAX_REF_SET_BYTES", orig))
        references.MAX_REF_SET_BYTES = 40 * 1024**2
        self.assertEqual(webapp._body_limit("/references"),
                         40 * 1024**2 + webapp._BODY_SLACK)
