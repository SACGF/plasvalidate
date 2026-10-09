"""A barcode may run for 4 hours by default before the portal stops it.

The largest repeat plasmid we have (22 kb, ELP p12) took 3 h 14 min on one thread; under the old
2 h default every portal install stopped it partway. PLASVALIDATE_JOB_TIMEOUT still overrides it.

Run:  python -m unittest tests_web.test_job_timeout -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: forces the throwaway test environment before plasvalidate loads)

import os
import subprocess
import sys
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def _job_timeout(env_value: str | None) -> int:
    """jobs.JOB_TIMEOUT as a fresh interpreter sees it (it is read once, at import)."""
    env = dict(os.environ)
    env.pop("PLASVALIDATE_JOB_TIMEOUT", None)
    if env_value is not None:
        env["PLASVALIDATE_JOB_TIMEOUT"] = env_value
    code = "import tests_web; from plasvalidate import jobs; print(jobs.JOB_TIMEOUT)"
    out = subprocess.run([sys.executable, "-c", code], cwd=REPO, env=env,
                         capture_output=True, text=True, check=True).stdout
    return int(out.strip().splitlines()[-1])


class JobTimeoutTest(unittest.TestCase):
    def test_default_is_four_hours(self):
        self.assertEqual(_job_timeout(None), 4 * 3600)

    def test_the_largest_repeat_plasmid_fits(self):
        self.assertGreater(_job_timeout(None), 3 * 3600 + 14 * 60)    # p12 on one thread

    def test_the_environment_still_overrides_it(self):
        self.assertEqual(_job_timeout("5400"), 5400)


if __name__ == "__main__":
    unittest.main()
