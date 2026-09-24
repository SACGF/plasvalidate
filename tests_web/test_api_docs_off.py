"""The API schema and its interactive docs are not served.

FastAPI serves /docs (Swagger UI, loaded from a third-party CDN), /redoc and /openapi.json by
default: a map of every route and its parameters, admin ones included, that nothing in the
portal uses. A public server has no reason to publish it.

Run (web env, repo root):  python -m unittest tests_web.test_api_docs_off -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports

import unittest

from fastapi.testclient import TestClient

from plasvalidate import app as webapp


class ApiDocsOffTest(unittest.TestCase):
    def test_no_schema_or_docs_are_served(self):
        client = TestClient(webapp.app)
        self.addCleanup(client.close)
        for path in ("/docs", "/redoc", "/openapi.json", "/docs/oauth2-redirect"):
            with self.subTest(path=path):
                self.assertEqual(client.get(path).status_code, 404)


if __name__ == "__main__":
    unittest.main()
