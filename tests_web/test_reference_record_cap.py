"""A signed-in reference set holds at most references.MAX_REF_RECORDS sequences, the limit a
no-login design comparison already had, and a set of more is refused before it is parsed.

Only the 32 MB text cap bounded a set: 32 MB of ">\\n" became about 16 million records, each
a file and a database row, built while the web worker held the request (4 MB already used
about 400 MB of RAM to parse). The records are now counted without parsing, and a set of too
many is refused before any file, row or parsed record exists.

Run:  python -m unittest tests_web.test_reference_record_cap -v
"""

from __future__ import annotations

import random
import shutil

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, models, references
from plasvalidate.config import settings


def _fasta(n: int, length: int = 60, seed: int = 1) -> str:
    rnd = random.Random(seed)
    return "".join(f">p{i}\n{''.join(rnd.choice('ACGT') for _ in range(length))}\n" for i in range(n))


class _Owner(PortalTest):
    def setUp(self):
        super().setUp()
        self.user = models.User(email="refcap@t.test", password_hash="x")
        self.db.add(self.user)
        self.db.commit()
        shutil.rmtree(settings.user_root(self.user.id), ignore_errors=True)

    def _nothing_made(self):
        self.db.rollback()
        self.assertEqual(self.db.query(models.ReferenceSet).count(), 0)
        self.assertEqual(self.db.query(models.Reference).count(), 0)
        root = settings.user_references_dir(self.user.id)
        self.assertEqual(list(root.rglob("*")) if root.exists() else [], [])


class RecordCapTest(_Owner):
    def test_the_limit_is_the_no_login_one(self):
        self.assertEqual(references.MAX_REF_RECORDS, 100)
        self.assertEqual(webapp._ANON_DESIGN_MAX_RECORDS, references.MAX_REF_RECORDS)

    def test_one_record_too_many_is_refused_before_it_is_parsed(self):
        def never(*_a, **_k):
            raise AssertionError("parsed a set that should have been refused first")

        self._patch(references, "read_sequences", never)
        for full, insert in ((_fasta(101), None), (_fasta(1), _fasta(101)),
                             (">\n" * 2_000_000, None)):          # 4 MB of empty records
            with self.subTest(n=len(full)), self.assertRaises(ValueError) as ctx:
                references.create_set(self.db, self.user.id, "many", None, full, insert)
            self.assertIn("more than 100 sequences", str(ctx.exception))
        self._nothing_made()

    def test_a_genbank_file_of_too_many_records_is_refused(self):
        gb = "".join("LOCUS       p%d   24 bp    DNA     circular SYN 01-JAN-2026\n"
                     "ORIGIN\n        1 acgtacgtac gtacgtacgt acgt\n//\n" % i for i in range(101))
        with self.assertRaises(ValueError) as ctx:
            references.create_set(self.db, self.user.id, "gb", None, gb)
        self.assertIn("more than 100 sequences", str(ctx.exception))
        self._nothing_made()

    def test_the_limit_itself_is_allowed(self):
        rs = references.create_set(self.db, self.user.id, "plate", None, _fasta(100))
        self.assertEqual(len(rs.references), 100)

    def test_the_count_is_parse_fastas(self):
        """count_records counts exactly the records parse_fasta makes, whatever the line
        breaks (str.splitlines() splits on \\r, \\x0b, \\x1c, \\u2028 and more, not only \\n)."""
        rnd = random.Random(5)
        alphabet = ["A", "C", ">", " ", "\t", "\n", "\r", "\r\n", "\x0b", "\x0c", "\x1c",
                    "\x1d", "\x1e", "\x85", " ", " ", " ", "x"]
        for case in range(2000):
            text = "".join(rnd.choice(alphabet) for _ in range(rnd.randrange(40)))
            with self.subTest(case=case, text=text):
                self.assertEqual(references.count_records(text), len(references.parse_fasta(text)))
        self.assertEqual(references.count_records(">\n" * 1000, stop_after=100), 101)


class RouteTest(_Owner):
    def setUp(self):
        super().setUp()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self._patch(webapp, "_storage_full", lambda: False)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def _post(self, text: str):
        return self.client.post("/references", data={"name": "set"},
                                files={"full_fasta": ("refs.fasta", text.encode(), "text/plain")})

    def test_a_set_of_too_many_records_is_a_400(self):
        r = self._post(_fasta(101))
        self.assertEqual(r.status_code, 400)
        self.assertIn("more than 100 sequences", r.text)
        self._nothing_made()
        self.assertEqual(self._post(_fasta(100)).status_code, 302)
        self.assertEqual(self.db.query(models.Reference).count(), 100)


if __name__ == "__main__":
    import unittest
    unittest.main()
