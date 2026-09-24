"""Near-full server: no-login uploads pause at their own disk ceiling (default 75%) and say
why, while the one-click sample run stays available. Also pins the 50 GB per-user quota.

Run (web env, repo root):  python -m unittest tests_web.test_anon_disk_pause -v
"""
from __future__ import annotations

import shutil
from collections import namedtuple

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, config, jobs

_DU = namedtuple("usage", "total used free")


class AnonDiskPauseTest(PortalTest):
    def setUp(self):
        super().setUp()
        from fastapi.testclient import TestClient
        self.client = TestClient(webapp.app)
        self._patch(jobs, "sample_run_guard", lambda ip: (True, None))
        self._patch(jobs, "store_sample_run", lambda ip, pid: None)
        self._orig_du = shutil.disk_usage
        self.addCleanup(setattr, shutil, "disk_usage", self._orig_du)
        self._patch(webapp, "_ANON_MAX_DISK_PCT", 75)
        self._patch(webapp, "_MAX_DISK_PCT", 90)

    def _disk(self, pct):
        total = 1000 * 1024**3
        used = total * pct // 100
        shutil.disk_usage = lambda _p: _DU(total, used, total - used)

    def test_below_ceiling_upload_allowed(self):
        self._disk(50)
        r = self.client.post("/demo/upload")
        self.assertEqual(r.status_code, 200)
        self.assertIn("token", r.json())
        page = self.client.get("/demo").text
        self.assertIn('id="anon-run-btn"', page)
        self.assertNotIn('id="anon-paused"', page)

    def test_over_ceiling_refused_with_reason_and_sign_in_hint(self):
        self._disk(80)                                   # over anon 75%, under signed-in 90%
        r = self.client.post("/demo/upload")
        self.assertEqual(r.status_code, 507)
        self.assertIn("nearly full", r.json()["detail"])
        self.assertIn("Sign in", r.json()["detail"])

    def test_page_shows_notice_hides_upload_keeps_sample_run(self):
        self._disk(80)
        page = self.client.get("/demo").text
        self.assertIn('id="anon-paused"', page)
        self.assertIn("nearly full", page)
        self.assertNotIn('id="anon-run-btn"', page)
        if webapp._SAMPLE_READS.is_file():
            self.assertIn('action="/demo/run"', page)    # the sample run is exempt

    def test_file_endpoint_also_refuses_when_paused(self):
        self._disk(50)
        token = self.client.post("/demo/upload").json()["token"]
        self._disk(80)                                   # filled up mid-upload
        r = self.client.post(f"/demo/upload/{token}/file", data={"relpath": "reads.fastq"},
                             files={"file": ("reads.fastq", b"@r\nACGT\n+\nIIII\n", "text/plain")})
        self.assertEqual(r.status_code, 507)

    def test_no_sign_in_hint_when_signed_in_uploads_also_full(self):
        self._disk(95)                                   # over both ceilings
        detail = self.client.post("/demo/upload").json()["detail"]
        self.assertIn("try again later", detail)
        self.assertNotIn("Sign in", detail)

    def _ceilings(self, **env_vars):
        """The (signed-in, no-login) ceilings a freshly imported portal uses. The values are
        read once, at import, so this imports the app in a subprocess."""
        import os
        import subprocess
        import sys
        from pathlib import Path

        root = Path(__file__).resolve().parents[1]
        env = {k: v for k, v in os.environ.items()
               if k not in ("PLASVALIDATE_MAX_DISK_PCT", "PLASVALIDATE_ANON_MAX_DISK_PCT")}
        env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(root), env.get("PYTHONPATH")]))
        env.update(env_vars)
        code = ("import tests_web\nfrom plasvalidate import app\n"
                "print('ceilings', app._MAX_DISK_PCT, app._ANON_MAX_DISK_PCT)\n")
        out = subprocess.run([sys.executable, "-c", code], cwd=root, env=env,
                             capture_output=True, text=True, check=True).stdout
        line = [ln for ln in out.splitlines() if ln.startswith("ceilings ")][-1]
        return tuple(int(x) for x in line.split()[1:])

    def test_default_ceilings_anon_75_signed_in_90(self):
        self.assertEqual(self._ceilings(), (90, 75))

    def test_ceilings_follow_the_environment(self):
        self.assertEqual(self._ceilings(PLASVALIDATE_MAX_DISK_PCT="85",
                                        PLASVALIDATE_ANON_MAX_DISK_PCT="60"), (85, 60))

    def test_signed_in_upload_allowed_between_75_and_90(self):
        self._disk(80)
        self.assertFalse(webapp._storage_full())          # signed-in still open at 80%
        self.assertTrue(webapp._anon_uploads_paused())    # no-login paused

    def test_default_user_quota_is_50gb(self):
        self.assertEqual(config.USER_QUOTA_BYTES, 50 * 1024**3)
