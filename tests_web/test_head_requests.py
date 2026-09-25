"""A HEAD request gets what GET would, without the body.

FastAPI registers each route for exactly the methods its decorator names, and every page is
``@app.get``, so HEAD got a 405 everywhere. HTTP requires HEAD wherever GET is supported, and
uptime monitors (UptimeRobot's plain HTTP check, for one) and ``curl -I`` send it, so they
reported a working site as broken. Routes that don't take GET still refuse HEAD.

Run (web env, repo root):  python -m unittest tests_web.test_head_requests -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports

import asyncio
import unittest

from fastapi.testclient import TestClient

from plasvalidate import app as webapp


def _asgi(method: str, path: str) -> list[dict]:
    """Every message the app sends for one request, straight from the ASGI interface."""
    messages: list[dict] = []
    scope = {"type": "http", "asgi": {"version": "3.0"}, "http_version": "1.1",
             "method": method, "scheme": "http", "path": path, "raw_path": path.encode(),
             "query_string": b"", "root_path": "", "headers": [(b"host", b"testserver")],
             "client": ("127.0.0.1", 50000), "server": ("testserver", 80)}

    async def receive():
        return {"type": "http.request", "body": b"", "more_body": False}

    async def send(message):
        messages.append(message)

    asyncio.run(webapp.app(scope, receive, send))
    return messages


class HeadTest(unittest.TestCase):
    def setUp(self):
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)

    def test_head_answers_like_get(self):
        for path in ("/demo", "/privacy", "/", "/r/run/no-such-run"):
            with self.subTest(path=path):
                get = self.client.get(path, follow_redirects=False)
                head = self.client.head(path, follow_redirects=False)
                self.assertEqual(head.status_code, get.status_code)
                self.assertEqual(head.headers.get("content-type"),
                                 get.headers.get("content-type"))

    def test_head_sends_no_body(self):
        messages = _asgi("HEAD", "/demo")
        start = next(m for m in messages if m["type"] == "http.response.start")
        self.assertEqual(start["status"], 200)
        body = b"".join(m.get("body", b"") for m in messages if m["type"] == "http.response.body")
        self.assertEqual(body, b"")
        self.assertIn(b"content-length", dict(start["headers"]))

    def test_a_route_without_get_still_refuses_head(self):
        self.assertEqual(self.client.head("/demo/run").status_code, 405)

    def test_a_streamed_body_stops_after_the_headers(self):
        # a file or a zip export was read, or built, in full for a HEAD, then thrown away
        made = []

        async def streaming_app(scope, receive, send):
            await send({"type": "http.response.start", "status": 200,
                        "headers": [(b"content-length", b"1000000")]})
            for i in range(100):
                made.append(i)
                await send({"type": "http.response.body", "body": b"x" * 10000,
                            "more_body": i < 99})

        sent = []

        async def send(message):
            sent.append(message)

        async def receive():
            return {"type": "http.request", "body": b"", "more_body": False}

        scope = {"type": "http", "method": "HEAD", "path": "/x", "headers": []}
        asyncio.run(webapp._HeadAsGet(streaming_app)(scope, receive, send))
        self.assertLessEqual(len(made), 1)
        self.assertEqual([m["type"] for m in sent], ["http.response.start", "http.response.body"])
        self.assertEqual(sent[1], {"type": "http.response.body", "body": b"", "more_body": False})
        self.assertEqual(dict(sent[0]["headers"])[b"content-length"], b"1000000")

    def test_head_of_a_download_keeps_its_length(self):
        get = self.client.get("/demo/reads")
        head = self.client.head("/demo/reads")
        self.assertEqual(head.status_code, get.status_code)
        self.assertEqual(head.headers.get("content-length"), get.headers.get("content-length"))
        self.assertEqual(head.content, b"")


if __name__ == "__main__":
    unittest.main()
