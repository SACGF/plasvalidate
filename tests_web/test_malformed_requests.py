"""A malformed or oversized request gets a 4xx, not a 500 with a traceback.

- A multipart body the parser can't read (a part header without a colon, or a body that
  doesn't start with the declared boundary) raised the parser's own error out of the upload
  routes: 500.
- A chunked body over a route's limit is refused by the size check as it arrives, but the
  refusal was raised inside the share-link middleware's task group, which wrapped it: 500 and
  a reset connection instead of 413. That middleware is now plain ASGI.
"""

from __future__ import annotations

from collections import namedtuple

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, jobs, models

B = "XyZ"
CT = {"content-type": f"multipart/form-data; boundary={B}"}
END = f"\r\n--{B}--\r\n".encode()


class MalformedMultipartTest(PortalTest):
    def setUp(self):
        super().setUp()
        import shutil
        from plasvalidate.config import settings
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        du = namedtuple("usage", "total used free")(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        orig = shutil.disk_usage
        shutil.disk_usage = lambda _p: du
        self.addCleanup(setattr, shutil, "disk_usage", orig)
        self._patch(jobs, "peek_sample_run", lambda k: None)
        self.client = TestClient(webapp.app, raise_server_exceptions=False)
        self.addCleanup(self.client.close)
        self.token = self.client.post("/demo/upload").json()["token"]

    def _post(self, body):
        return self.client.post(f"/demo/upload/{self.token}/file", content=body, headers=CT)

    def test_a_part_header_without_a_colon(self):
        body = (f"--{B}\r\nContent-Disposition form-data; name=\"file\"; filename=\"a.fastq\""
                "\r\n\r\n@r\nACGT\n+\nIIII\n").encode() + END
        self.assertEqual(self._post(body).status_code, 400)

    def test_a_body_that_does_not_start_with_the_boundary(self):
        body = (b"--OTHER\r\nContent-Disposition: form-data; name=\"file\"; filename=\"a.fastq\""
                b"\r\n\r\n@r\nACGT\n+\nIIII\n\r\n--OTHER--\r\n")
        self.assertEqual(self._post(body).status_code, 400)

    def test_a_well_formed_upload_still_works(self):
        body = (f"--{B}\r\nContent-Disposition: form-data; name=\"file\"; filename=\"a.fastq\""
                "\r\n\r\n@r\nACGT\n+\nIIII\n").encode() + END
        self.assertEqual(self._post(body).status_code, 200)


class ChunkedOverLimitTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.user = models.User(email="u@t.test", password_hash="x")
        self.db.add(self.user)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, raise_server_exceptions=False)
        self.addCleanup(self.client.close)

    def test_a_chunked_form_over_the_limit_is_413(self):
        def chunks():                         # no Content-Length: sent chunked
            yield b"name=x&notes="
            for _ in range(6):
                yield b"a" * 1024**2
        r = self.client.post("/configurations", content=chunks(),
                             headers={"content-type": "application/x-www-form-urlencoded"})
        self.assertEqual(r.status_code, 413)

    def test_share_pages_keep_their_headers(self):
        r = self.client.get("/r/not-a-real-token")
        self.assertEqual(r.headers.get("x-robots-tag"), "noindex, nofollow")
        self.assertEqual(r.headers.get("referrer-policy"), "no-referrer")
        self.assertIsNone(self.client.get("/demo").headers.get("x-robots-tag"))
