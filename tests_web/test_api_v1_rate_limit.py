"""Per-token request limits on the API (1.3.1, P1b): 429 with Retry-After past them.

Each token may make PLASVALIDATE_API_RATE_PER_MIN requests a minute (120) and, separately,
send PLASVALIDATE_API_UPLOAD_RATE_PER_MIN upload files (1200). Like the portal's other limits
they live in Redis and let everything through when Redis is down.

Run (web env, repo root):  python -m unittest tests_web.test_api_v1_rate_limit -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import os
from unittest import mock

from plasvalidate import auth

from tests_web.test_api_tokens import ApiCase


class RateLimitTest(ApiCase):
    def setUp(self):
        super().setUp()
        env = mock.patch.dict(os.environ, {"PLASVALIDATE_API_RATE_PER_MIN": "5",
                                           "PLASVALIDATE_API_UPLOAD_RATE_PER_MIN": "3"})
        env.start()
        self.addCleanup(env.stop)

    def test_past_the_limit_is_429_with_retry_after(self):
        c = self.api(self.token())
        for _ in range(5):
            self.assertEqual(c.get("/api/v1/me").status_code, 200)
        r = c.get("/api/v1/me")
        self.assertEqual(r.status_code, 429)
        self.assertEqual(r.headers["retry-after"], "100")       # the fake Redis's TTL
        self.assertEqual(r.json(), {"schema_version": 1, "retry_after": 100,
                                    "detail": "rate limit: 5 requests a minute for this token"})

    def test_each_token_has_its_own(self):
        a, b = self.api(self.token()), self.api(self.token())
        for _ in range(5):
            a.get("/api/v1/me")
        self.assertEqual(a.get("/api/v1/me").status_code, 429)
        self.assertEqual(b.get("/api/v1/me").status_code, 200)

    def test_upload_files_count_on_their_own(self):
        c = self.api(self.token())
        uid = c.post("/api/v1/runs", json={"name": "x"}).json()["upload_id"]
        for i in range(3):
            r = c.post(f"/api/v1/uploads/{uid}/files", data={"relpath": f"barcode01/r{i}.fastq"},
                       files={"file": (f"r{i}.fastq", b"@r\nACGT\n+\nIIII\n", "text/plain")})
            self.assertEqual(r.status_code, 200, r.text)
        r = c.post(f"/api/v1/uploads/{uid}/files", data={"relpath": "barcode01/r9.fastq"},
                   files={"file": ("r9.fastq", b"@r\nACGT\n+\nIIII\n", "text/plain")})
        self.assertEqual(r.status_code, 429)
        self.assertIn("upload files", r.json()["detail"])
        self.assertEqual(c.get("/api/v1/me").status_code, 200)   # the other counter

    def test_redis_down_lets_requests_through(self):
        class _Down:
            def __getattr__(self, name):
                def fail(*a, **k):
                    raise ConnectionError("redis down")
                return fail
        c = self.api(self.token())
        with mock.patch.object(auth, "_login_redis", _Down()):
            for _ in range(8):
                self.assertEqual(c.get("/api/v1/me").status_code, 200)


if __name__ == "__main__":
    import unittest
    unittest.main()
