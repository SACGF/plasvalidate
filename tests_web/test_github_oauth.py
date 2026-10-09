"""Portal "Sign in with GitHub" tests: the OAuth redirect flow that COEXISTS with the
email/password backend.

The provider is fully MOCKED - no network. We patch Authlib's ``authorize_access_token``
(so the real code exchange + CSRF-state validation is bypassed) and the client's ``get``
(the ``/user`` + ``/user/emails`` fetches), then drive the real FastAPI callback over a temp
SQLite DB (via the shared harness) with a ``TestClient``. Covers:
  * a new GitHub user is created and a session is established on callback,
  * a returning GitHub user (matched on the stable oauth_sub) logs in with no new row,
  * an existing LOCAL account is linked by its GitHub-verified primary email,
  * an UNVERIFIED email drives no account matching or creation (and no session),
  * the login/register pages show the GitHub button only when enabled,
  * the /auth/github/* routes 404 when GitHub isn't configured,
  * and email/password login still works unchanged (incl. an OAuth-only account,
    carrying the unverifiable sentinel, being unable to password-login).

Run (web env, repo root):  python -m unittest discover -s tests_web -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: forces the throwaway test environment before plasvalidate loads)

from unittest import mock

from fastapi.testclient import TestClient
from sqlalchemy import func, select

from plasvalidate import app as app_mod, auth, models
from plasvalidate.config import settings

from tests_web.harness import PortalTest


class _FakeResp:
    """Minimal stand-in for the httpx.Response Authlib's ``client.get`` returns - only ``.json``
    is used by the callback."""

    def __init__(self, payload):
        self._payload = payload

    def json(self):
        return self._payload


class GitHubOAuthTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.client = TestClient(app_mod.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        # Keep the login rate-limiter (Redis-backed, shared across runs) out of the way so the
        # password-login assertions are deterministic regardless of any leftover counter state.
        for name, fn in (("login_blocked_ip", lambda ip: False),
                         ("login_blocked_account", lambda email: False),
                         ("record_login_failure", lambda ip, email: None),
                         ("reset_login_failures", lambda ip, email: None)):
            p = mock.patch.object(auth, name, new=fn)
            p.start()
            self.addCleanup(p.stop)
        # GitHub is off by default; enabling it in a test must not leak into the next one.
        self._saved_creds = (settings.github_oauth_client_id, settings.github_oauth_client_secret)
        self.addCleanup(self._restore_creds)

    def _restore_creds(self):
        settings.github_oauth_client_id, settings.github_oauth_client_secret = self._saved_creds

    def _enable_github(self):
        settings.github_oauth_client_id = "test-client-id"
        settings.github_oauth_client_secret = "test-client-secret"

    def _patch_provider(self, *, profile, emails, token=None):
        """Enable GitHub and patch the client so the callback touches no network."""
        self._enable_github()
        client = app_mod._github_client()
        self.assertIsNotNone(client)
        tok = token or {"access_token": "gho_test", "token_type": "bearer"}

        async def fake_token(request, **kwargs):
            return tok

        async def fake_get(url, **kwargs):
            if url == "user":
                return _FakeResp(profile)
            if url == "user/emails":
                return _FakeResp(emails)
            raise AssertionError(f"unexpected GitHub API call: {url!r}")

        for name, fn in (("authorize_access_token", fake_token), ("get", fake_get)):
            p = mock.patch.object(client, name, new=fn)
            p.start()
            self.addCleanup(p.stop)
        return client

    def _user_count(self) -> int:
        self.db.expire_all()
        return self.db.scalar(select(func.count()).select_from(models.User))

    def _session_established(self) -> bool:
        """True if the TestClient now holds a valid session (dashboard is owner-gated)."""
        return self.client.get("/dashboard").status_code == 200

    # -- new user + session on callback --------------------------------------
    def test_callback_creates_new_user_and_sets_session(self):
        self._patch_provider(
            profile={"id": 999001, "login": "octocat"},
            emails=[{"email": "Octo@Example.com", "primary": True, "verified": True}],
        )
        before = self._user_count()
        r = self.client.get("/auth/github/callback?code=abc&state=xyz")
        self.assertEqual(r.status_code, 302)
        self.assertEqual(r.headers["location"], "/")
        self.assertEqual(self._user_count(), before + 1)

        user = self.db.scalar(select(models.User).where(models.User.oauth_sub == "999001"))
        self.assertIsNotNone(user)
        self.assertEqual(user.oauth_provider, "github")
        self.assertEqual(user.email, "octo@example.com")           # normalised, from the verified email
        self.assertEqual(user.password_hash, models.OAUTH_NO_PASSWORD_SENTINEL)
        self.assertFalse(user.is_superuser)
        self.assertTrue(self._session_established())

    # -- returning oauth user: matched on oauth_sub, no new row --------------
    def test_existing_oauth_user_logs_in(self):
        u = models.User(email="returning@example.com",
                        password_hash=models.OAUTH_NO_PASSWORD_SENTINEL,
                        oauth_provider="github", oauth_sub="777042")
        self.db.add(u)
        self.db.commit()
        before = self._user_count()
        # Even if GitHub now reports a DIFFERENT primary email, the stable oauth_sub wins and the
        # existing account is reused (no new row, email unchanged).
        self._patch_provider(
            profile={"id": 777042, "login": "renamed"},
            emails=[{"email": "new-address@example.com", "primary": True, "verified": True}],
        )
        r = self.client.get("/auth/github/callback?code=abc&state=xyz")
        self.assertEqual(r.status_code, 302)
        self.assertEqual(self._user_count(), before)               # nothing created
        self.db.expire_all()
        reloaded = self.db.get(models.User, u.id)
        self.assertEqual(reloaded.email, "returning@example.com")  # identity match, email untouched
        self.assertTrue(self._session_established())

    # -- GitHub never walks into an existing password account ---------------
    # /register doesn't verify email, so the account holding an address may not belong to
    # whoever controls it on GitHub. Linking by email let the real owner's GitHub sign-in
    # land in an account a stranger registered (and still held the password to).
    def test_github_never_enters_an_existing_password_account(self):
        hashed = auth.hash_password("Sup3r-Secret-Pw")
        local = models.User(email="linkme@example.com", password_hash=hashed)
        self.db.add(local)
        self.db.commit()
        before = self._user_count()
        self._patch_provider(
            profile={"id": 555123, "login": "linker"},
            emails=[{"email": "linkme@example.com", "primary": True, "verified": True}],
        )
        r = self.client.get("/auth/github/callback?code=abc&state=xyz")
        self.assertEqual(r.status_code, 302)
        self.assertEqual(r.headers["location"], "/login?oauth_error=exists")
        self.assertEqual(self._user_count(), before)               # nothing created
        self.db.expire_all()
        reloaded = self.db.get(models.User, local.id)
        self.assertIsNone(reloaded.oauth_provider)                 # not linked
        self.assertIsNone(reloaded.oauth_sub)
        self.assertEqual(reloaded.password_hash, hashed)
        self.assertFalse(self._session_established())              # not signed in

    def test_login_page_explains_what_to_do_instead(self):
        html = self.client.get("/login?oauth_error=exists").text
        self.assertIn("already has an account", html)
        self.assertIn("sign in with your password", html)
        self.assertIn("bottom of the page", html)                 # where the offer to link now is

    # -- a signed-in owner links GitHub themselves ---------------------------
    def _password_sign_in(self, email="owner@example.com", password="Owner-Pw-123"):
        u = models.User(email=email, password_hash=auth.hash_password(password))
        self.db.add(u)
        self.db.commit()
        r = self.client.post("/login", data={"email": email, "password": password})
        self.assertEqual(r.status_code, 302)
        return u

    def test_a_signed_in_owner_links_github_to_their_own_account(self):
        u = self._password_sign_in()
        self._patch_provider(
            profile={"id": 868686, "login": "owner"},
            emails=[{"email": "someone-else@example.com", "primary": True, "verified": True}],
        )
        r = self.client.get("/auth/github/link")
        self.assertIn(r.status_code, (302, 307))
        self.assertIn("github.com/login/oauth/authorize", r.headers["location"])
        before = self._user_count()
        r = self.client.get("/auth/github/callback?code=abc&state=xyz")
        self.assertEqual(r.status_code, 302)
        self.assertEqual(r.headers["location"], "/dashboard?github=linked")
        self.assertEqual(self._user_count(), before)               # no new account
        self.db.expire_all()
        reloaded = self.db.get(models.User, u.id)
        self.assertEqual((reloaded.oauth_provider, reloaded.oauth_sub), ("github", "868686"))
        self.assertEqual(reloaded.email, "owner@example.com")      # their own email kept
        self.assertTrue(self._session_established())               # still signed in as them
        # ...and from now on GitHub signs them straight in
        self.client.post("/logout")
        r = self.client.get("/auth/github/callback?code=abc&state=xyz")
        self.assertEqual(r.status_code, 302)
        self.assertTrue(self._session_established())

    def test_a_github_account_already_linked_elsewhere_is_refused(self):
        taken = models.User(email="first@example.com", password_hash=models.OAUTH_NO_PASSWORD_SENTINEL,
                            oauth_provider="github", oauth_sub="121212")
        self.db.add(taken)
        self.db.commit()
        u = self._password_sign_in()
        self._patch_provider(
            profile={"id": 121212, "login": "shared"},
            emails=[{"email": "first@example.com", "primary": True, "verified": True}],
        )
        self.client.get("/auth/github/link")
        r = self.client.get("/auth/github/callback?code=abc&state=xyz")
        self.assertEqual(r.headers["location"], "/dashboard?github=taken")
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.User, u.id).oauth_sub)

    def test_linking_needs_a_signed_in_user(self):
        self._enable_github()
        r = self.client.get("/auth/github/link", headers={"accept": "application/json"})
        self.assertEqual(r.status_code, 401)

    # -- the offer to link: only when one person has both a GitHub and a password account ----
    # GitHub sign-in finds a password account with the same verified email and refuses it; when
    # that person then signs in with the password for THAT email, a bar at the bottom of the page
    # offers to link the two. A password account on its own never sees it.
    _BAR = 'id="github-link-bar"'

    def _make_password_account(self, email="owner@example.com", password="Owner-Pw-123"):
        u = models.User(email=email, password_hash=auth.hash_password(password))
        self.db.add(u)
        self.db.commit()
        return u

    def _github_attempt(self, email):
        """Sign in with GitHub, whose verified email is *email*; an existing password account
        with that email is refused."""
        self._patch_provider(profile={"id": 777001, "login": "both"},
                             emails=[{"email": email, "primary": True, "verified": True}])
        r = self.client.get("/auth/github/callback?code=abc&state=xyz")
        self.assertEqual(r.headers["location"], "/login?oauth_error=exists")

    def _sign_in(self, email="owner@example.com", password="Owner-Pw-123"):
        r = self.client.post("/login", data={"email": email, "password": password})
        self.assertEqual(r.status_code, 302)

    def test_password_account_alone_is_never_offered_linking(self):
        self._enable_github()
        self._password_sign_in()
        for page in ("/dashboard", "/runs/new"):
            html = self.client.get(page).text
            self.assertNotIn(self._BAR, html, page)
            self.assertNotIn("/auth/github/link", html, page)     # and no button by "+ New run"

    def test_matching_github_and_password_accounts_are_offered_linking_until_dismissed(self):
        u = self._make_password_account()
        self._github_attempt("owner@example.com")
        self._sign_in()
        for page in ("/dashboard", "/runs/new"):                   # any signed-in page
            html = self.client.get(page).text
            self.assertIn(self._BAR, html, page)
            self.assertIn("/auth/github/link", html, page)
        r = self.client.post("/auth/github/link/dismiss", data={"next": "/runs/new"})
        self.assertEqual(r.status_code, 303)
        self.assertEqual(r.headers["location"], "/runs/new")
        self.assertNotIn(self._BAR, self.client.get("/dashboard").text)
        self.assertTrue(self._session_established())               # "Not now" doesn't sign out
        # a later password sign-in, with no GitHub attempt, doesn't offer it again
        self.client.post("/logout")
        self._sign_in()
        self.assertNotIn(self._BAR, self.client.get("/dashboard").text)
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.User, u.id).oauth_sub)   # nothing linked by itself

    def test_no_offer_when_the_github_email_is_another_accounts(self):
        self._make_password_account("other@example.com")
        self._make_password_account()
        self._github_attempt("other@example.com")
        self._sign_in()                                            # owner@, not other@
        self.assertNotIn(self._BAR, self.client.get("/dashboard").text)

    def test_the_email_match_ignores_case(self):
        self._make_password_account()
        self._github_attempt("Owner@Example.com")
        self._sign_in()
        self.assertIn(self._BAR, self.client.get("/dashboard").text)

    def test_no_bar_once_linked(self):
        u = self._make_password_account()
        self._github_attempt("owner@example.com")
        self._sign_in()
        u = self.db.get(models.User, u.id)
        u.oauth_provider, u.oauth_sub = "github", "5"
        self.db.commit()
        html = self.client.get("/dashboard").text
        self.assertNotIn(self._BAR, html)
        self.assertNotIn("/auth/github/link", html)

    def test_no_bar_when_github_is_turned_off(self):
        self._make_password_account()
        self._github_attempt("owner@example.com")
        self._sign_in()
        settings.github_oauth_client_id = ""
        html = self.client.get("/dashboard").text
        self.assertNotIn(self._BAR, html)

    def test_dismiss_is_same_origin_only_and_never_redirects_off_site(self):
        self._make_password_account()
        self._github_attempt("owner@example.com")
        self._sign_in()
        r = self.client.post("/auth/github/link/dismiss", data={"next": "/"},
                             headers={"origin": "https://evil.example"})
        self.assertEqual(r.status_code, 403)
        self.assertIn(self._BAR, self.client.get("/dashboard").text)
        r = self.client.post("/auth/github/link/dismiss", data={"next": "https://evil.example/"})
        self.assertEqual(r.status_code, 303)
        self.assertFalse(r.headers["location"].startswith("https://evil"))

    def test_the_offered_link_attaches_github_to_the_account(self):
        u = self._make_password_account()
        self._github_attempt("owner@example.com")
        self._sign_in()
        self.client.get("/auth/github/link")
        r = self.client.get("/auth/github/callback?code=abc&state=xyz")
        self.assertEqual(r.headers["location"], "/dashboard?github=linked")
        self.db.expire_all()
        self.assertEqual(self.db.get(models.User, u.id).oauth_sub, "777001")
        self.assertNotIn(self._BAR, self.client.get("/dashboard").text)

    # -- unverified email: no matching, no creation, no session --------------
    def test_unverified_email_does_nothing(self):
        # A pre-existing LOCAL account with the SAME address must NOT be linked to an unverified
        # GitHub email (that would be account takeover), and no new user may be created.
        local = models.User(email="victim@example.com",
                            password_hash=auth.hash_password("victim-pw"))
        self.db.add(local)
        self.db.commit()
        before = self._user_count()
        self._patch_provider(
            profile={"id": 333777, "login": "attacker"},
            emails=[{"email": "victim@example.com", "primary": True, "verified": False}],
        )
        r = self.client.get("/auth/github/callback?code=abc&state=xyz")
        self.assertEqual(r.status_code, 302)
        self.assertEqual(r.headers["location"], "/login?oauth_error=email")
        self.assertEqual(self._user_count(), before)               # nothing created
        self.db.expire_all()
        reloaded = self.db.get(models.User, local.id)
        self.assertIsNone(reloaded.oauth_provider)                 # not linked
        self.assertIsNone(reloaded.oauth_sub)
        self.assertFalse(self._session_established())              # not signed in

    # -- UI: button shown iff enabled ----------------------------------------
    def test_login_page_shows_github_button_when_enabled(self):
        self._enable_github()
        html = self.client.get("/login").text
        self.assertIn("/auth/github/login", html)
        self.assertIn("Sign in with GitHub", html)
        # register page too
        self.assertIn("/auth/github/login", self.client.get("/register").text)

    def test_login_page_hides_github_button_when_disabled(self):
        # creds left at their default (empty) -> disabled
        self.assertFalse(settings.github_oauth_enabled)
        html = self.client.get("/login").text
        self.assertNotIn("/auth/github/login", html)
        self.assertNotIn("Sign in with GitHub", html)
        self.assertNotIn("/auth/github/login", self.client.get("/register").text)

    # -- routes gated on enablement ------------------------------------------
    def test_github_routes_404_when_disabled(self):
        self.assertFalse(settings.github_oauth_enabled)
        self.assertEqual(self.client.get("/auth/github/login").status_code, 404)
        self.assertEqual(self.client.get("/auth/github/callback").status_code, 404)

    def test_login_route_redirects_to_github_when_enabled(self):
        self._enable_github()
        app_mod._github_client()                                    # ensure registered
        r = self.client.get("/auth/github/login")
        self.assertIn(r.status_code, (302, 307))
        self.assertIn("github.com/login/oauth/authorize", r.headers["location"])

    # -- password login unchanged (coexistence) ------------------------------
    def test_password_login_still_works(self):
        local = models.User(email="pw@example.com",
                            password_hash=auth.hash_password("Correct-Horse-9"))
        self.db.add(local)
        self.db.commit()
        r = self.client.post("/login",
                             data={"email": "pw@example.com", "password": "Correct-Horse-9"})
        self.assertEqual(r.status_code, 302)
        self.assertEqual(r.headers["location"], "/")
        self.assertTrue(self._session_established())

    def test_oauth_only_account_cannot_password_login(self):
        # An OAuth-only account holds the unverifiable sentinel: the password form must reject
        # every attempt (fail closed), never error and never let one through.
        u = models.User(email="ghonly@example.com",
                        password_hash=models.OAUTH_NO_PASSWORD_SENTINEL,
                        oauth_provider="github", oauth_sub="424242")
        self.db.add(u)
        self.db.commit()
        for attempt in (models.OAUTH_NO_PASSWORD_SENTINEL, "guess"):
            r = self.client.post("/login",
                                 data={"email": "ghonly@example.com", "password": attempt})
            self.assertEqual(r.status_code, 401, attempt)          # invalid email or password
        self.assertFalse(self._session_established())              # never signed in
