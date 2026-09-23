"""Portal review batch: sample sheets with a BOM, double-escaped insert names, orphaned
reference-set dirs, and a friendly duplicate-email message from createuser.

Run (web env, repo root):  python -m unittest tests_web.test_portal_review_batch -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports
from tests_web.harness import PortalTest

import io
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path

from plasvalidate import models, references, refreport, services
from plasvalidate.config import settings


class SampleSheetBomTest(PortalTest):
    def _sheet(self, text: str, encoding: str) -> Path:
        p = Path(tempfile.mkdtemp()) / "sheet.csv"
        p.write_text(text, encoding=encoding)
        return p

    def test_bom_prefixed_sheet_is_read(self):
        text = "barcode,alias,approx_size\nbarcode01,clone A,6361\n"
        plain = services._read_sheet(self._sheet(text, "utf-8"))
        bom = services._read_sheet(self._sheet(text, "utf-8-sig"))   # what Excel writes
        self.assertEqual(plain, bom)
        self.assertEqual(bom["barcode01"]["alias"], "clone A")


class InsertNameEscapingTest(unittest.TestCase):
    def test_insert_name_is_escaped_once(self):
        ctx = {
            "sample_alias": "s1", "sample_barcode": "barcode01", "verdict": "PASS",
            "reference_name": "ref", "assembly_len": 100, "created_at": "now",
            "insert_name": "GFP & mCherry",
            "full": {"identity": 1.0, "snps": 0, "indel_bp": 0, "unaligned_bp": 0,
                     "missing_bp": 0, "redundancy_bp": 0, "our_len": 100, "ref_len": 100,
                     "variants": [], "msa": None},
            "insert": {"identity": 1.0, "snps": 0, "indel_bp": 0, "unaligned_bp": 0,
                       "missing_bp": 0, "redundancy_bp": 0, "our_len": 50, "ref_len": 50,
                       "variants": [], "msa": None},
            "candidates": [], "inserts": [],
        }
        html = refreport.build_ref_report(ctx)
        self.assertIn("GFP &amp; mCherry", html)
        self.assertNotIn("&amp;amp;", html)


class ReferenceSetCleanupTest(PortalTest):
    def test_failed_write_leaves_no_orphan_dir(self):
        user = models.User(email="ref@t.test", password_hash="x")
        self.db.add(user)
        self.db.commit()
        settings.ensure_user_dirs(user.id)
        root = settings.user_references_dir(user.id)
        import shutil as _sh
        _sh.rmtree(root, ignore_errors=True); root.mkdir(parents=True)   # ignore earlier runs
        before = set(p.name for p in root.iterdir())
        orig = references._write_set_files
        references._write_set_files = lambda *a, **k: (_ for _ in ()).throw(OSError("disk full"))
        try:
            with self.assertRaises(OSError):
                references.create_set(self.db, user.id, "set1", None, ">a\nACGT\n")
        finally:
            references._write_set_files = orig
        after = set(p.name for p in root.iterdir()) if root.exists() else set()
        self.assertEqual(before, after)

    def test_successful_create_still_writes_the_set(self):
        user = models.User(email="ref2@t.test", password_hash="x")
        self.db.add(user)
        self.db.commit()
        rs = references.create_set(self.db, user.id, "set2", None, ">a\nACGTACGT\n")
        self.assertTrue((settings.user_references_dir(user.id) / str(rs.id)).is_dir())
        self.assertEqual(len(rs.references), 1)


class CreateUserDuplicateTest(PortalTest):
    def test_duplicate_email_is_a_message_not_a_traceback(self):
        from plasvalidate import cli
        import argparse
        args = argparse.Namespace(email="dupe@t.test", password="pw", superuser=False)
        self.assertEqual(cli.cmd_createuser(args), 0)
        err = io.StringIO()
        with redirect_stderr(err):
            rc = cli.cmd_createuser(args)
        self.assertEqual(rc, 1)
        self.assertIn("already exists", err.getvalue())
