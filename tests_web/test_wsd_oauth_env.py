"""GitHub sign-in switches on under either spelling of its settings.

The deployment guide told operators to set PLASVALIDATE_GITHUB_CLIENT_ID/_SECRET, while the
code read PLASVALIDATE_OAUTH_GITHUB_CLIENT_ID/_SECRET, so following the guide left GitHub
sign-in silently off."""

from __future__ import annotations

import os
from unittest import mock

from tests_web.harness import PortalTest

from plasvalidate import config


class OAuthEnvNamesTest(PortalTest):
    def _enabled_with(self, env: dict) -> bool:
        clean = {k: v for k, v in os.environ.items() if "GITHUB" not in k}
        with mock.patch.dict(os.environ, {**clean, **env}, clear=True):
            return config.load_settings().github_oauth_enabled

    def test_the_documented_names_work(self):
        self.assertTrue(self._enabled_with({"PLASVALIDATE_GITHUB_CLIENT_ID": "id",
                                            "PLASVALIDATE_GITHUB_CLIENT_SECRET": "secret"}))

    def test_the_code_names_still_work(self):
        self.assertTrue(self._enabled_with({"PLASVALIDATE_OAUTH_GITHUB_CLIENT_ID": "id",
                                            "PLASVALIDATE_OAUTH_GITHUB_CLIENT_SECRET": "secret"}))

    def test_nothing_set_is_off(self):
        self.assertFalse(self._enabled_with({}))
