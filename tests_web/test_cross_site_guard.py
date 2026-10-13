"""The cross-site request check on every state-changing request.

SameSite=Lax keeps the session cookie off a cross-site POST, but not off one from a sibling
subdomain, nor in a browser without SameSite, and the no-login routes need no cookie at all.
So a POST, PUT, PATCH or DELETE is refused (403, before any route runs) when the browser says
another site's page sent it: ``Sec-Fetch-Site: cross-site``, or an Origin that isn't the
request's own scheme and host. A request with neither header (a non-browser client, the test
client) passes, and so does ``Origin: null`` with ``Sec-Fetch-Site: same-origin``, which is
what a browser sends for the design form under /r/ (served with Referrer-Policy: no-referrer).
GETs are never checked: links from other sites must keep working.
"""

from __future__ import annotations

from unittest import mock

from fastapi.testclient import TestClient
from uvicorn.middleware.proxy_headers import ProxyHeadersMiddleware

from tests_web.harness import PortalTest
from tests_web.test_login_throttle import _FakeRedis

from plasvalidate import app as webapp, auth, models

PW = "Guard-Pw-123"
SELF = "http://testserver"           # the test client's own origin


class CrossSiteGuardTest(PortalTest):
    def setUp(self):
        super().setUp()
        p = mock.patch.object(auth, "_login_redis", _FakeRedis())
        p.start()
        self.addCleanup(p.stop)
        self.user = models.User(email="guard@t.test", password_hash=auth.hash_password(PW))
        self.db.add(self.user)
        self.db.commit()
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        r = self.client.post("/login", data={"email": self.user.email, "password": PW})
        self.assertEqual(r.status_code, 302)

    def _signed_in(self) -> bool:
        return self.client.get("/dashboard").status_code == 200

    def _logout(self, **headers):
        return self.client.post("/logout", headers=headers)

    def _refused(self, r):
        self.assertEqual(r.status_code, 403)
        self.assertEqual(r.json(), {"detail": "cross-site request refused"})

    # -- refused -----------------------------------------------------------------------
    def test_a_cross_site_post_is_refused(self):
        self._refused(self._logout(origin="https://evil.example"))
        self._refused(self._logout(**{"sec-fetch-site": "cross-site"}))
        self._refused(self._logout(origin=SELF, **{"sec-fetch-site": "cross-site"}))
        self.assertTrue(self._signed_in())

    def test_a_sibling_subdomain_is_refused(self):
        # same site, so SameSite=Lax sends the cookie; its Origin is still not this host
        self._refused(self._logout(origin="http://other.testserver",
                                   **{"sec-fetch-site": "same-site"}))
        self.assertTrue(self._signed_in())

    def test_another_scheme_or_port_is_another_origin(self):
        self._refused(self._logout(origin="https://testserver"))
        self._refused(self._logout(origin="http://testserver:8080"))
        self.assertTrue(self._signed_in())

    def test_a_foreign_referer_without_an_origin_is_refused(self):
        self._refused(self._logout(referer="https://evil.example/page"))
        self.assertTrue(self._signed_in())

    def test_a_null_origin_is_refused_unless_the_browser_says_same_origin(self):
        self._refused(self._logout(origin="null"))
        self._refused(self._logout(origin="null", **{"sec-fetch-site": "cross-site"}))
        self._refused(self._logout(origin="null", **{"sec-fetch-site": "same-site"}))
        self.assertTrue(self._signed_in())

    def test_every_unsafe_method_is_checked_before_routing(self):
        for method in ("POST", "PUT", "PATCH", "DELETE"):
            self._refused(self.client.request(method, "/runs/1",
                                              headers={"origin": "https://evil.example"}))

    def test_a_no_login_route_is_covered_too(self):
        # needs no cookie, so SameSite never protected it
        self._refused(self.client.post("/demo/run", headers={"sec-fetch-site": "cross-site"}))

    # -- allowed -----------------------------------------------------------------------
    def test_a_same_origin_post_is_allowed(self):
        r = self._logout(origin=SELF, **{"sec-fetch-site": "same-origin"})
        self.assertEqual(r.status_code, 302)
        self.assertFalse(self._signed_in())

    def test_an_origin_alone_that_matches_is_allowed(self):
        # plain HTTP to a non-local host: browsers send Origin but no Sec-Fetch-* headers
        self.assertEqual(self._logout(origin=SELF).status_code, 302)
        self.assertFalse(self._signed_in())

    def test_sec_fetch_site_same_origin_alone_is_allowed(self):
        self.assertEqual(self._logout(**{"sec-fetch-site": "same-origin"}).status_code, 302)
        self.assertFalse(self._signed_in())

    def test_a_request_with_neither_header_is_allowed(self):
        self.assertEqual(self._logout().status_code, 302)
        self.assertFalse(self._signed_in())

    def test_a_null_origin_from_a_same_origin_page_is_allowed(self):
        # a form on a no-referrer page (the design form under /r/) sends Origin: null
        r = self._logout(origin="null", **{"sec-fetch-site": "same-origin"})
        self.assertEqual(r.status_code, 302)
        self.assertFalse(self._signed_in())

    def test_a_user_typed_request_is_allowed(self):
        self.assertEqual(self._logout(**{"sec-fetch-site": "none"}).status_code, 302)

    def test_a_cross_site_get_is_not_checked(self):
        r = self.client.get("/login", headers={"origin": "https://evil.example",
                                                "sec-fetch-site": "cross-site"})
        self.assertNotEqual(r.status_code, 403)
        r = self.client.head("/login", headers={"sec-fetch-site": "cross-site"})
        self.assertNotEqual(r.status_code, 403)

    def test_the_refusal_carries_the_security_headers(self):
        r = self._logout(origin="https://evil.example")
        self.assertEqual(r.headers.get("x-content-type-options"), "nosniff")


class BehindTheProxyTest(PortalTest):
    """Behind nginx, uvicorn's proxy headers make the request's scheme the client's (https),
    and the expected origin is built from it, as the sign-in check builds it."""

    def setUp(self):
        super().setUp()
        self.client = TestClient(ProxyHeadersMiddleware(webapp.app, trusted_hosts="*"),
                                 base_url="http://portal.example.org", follow_redirects=False)
        self.addCleanup(self.client.close)

    def _logout(self, origin):
        return self.client.post("/logout", headers={"origin": origin,
                                                    "x-forwarded-proto": "https",
                                                    "x-forwarded-for": "203.0.113.5"})

    def test_the_https_origin_of_the_public_host_is_allowed(self):
        self.assertEqual(self._logout("https://portal.example.org").status_code, 302)

    def test_the_http_origin_is_refused_once_the_proxy_says_https(self):
        self.assertEqual(self._logout("http://portal.example.org").status_code, 403)

    def test_another_host_is_refused(self):
        self.assertEqual(self._logout("https://evil.example").status_code, 403)
