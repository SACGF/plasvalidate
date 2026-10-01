"""The core split between the web tier and the pipeline: 2 web workers by default.

The production server has 8 cores. Four web workers left 4 for the pipeline, while the site's
own traffic needs far less than four processes; two leave 6 barcodes running at once. The
default stays overridable by --web-workers and PLASVALIDATE_WEB_WORKERS."""

from __future__ import annotations

import os
import unittest
from unittest import mock

from plasvalidate import cli, resources

_ENV = ("PLASVALIDATE_CORES", "PLASVALIDATE_WEB_WORKERS", "PLASVALIDATE_PIPELINE_WORKERS",
        "PLASVALIDATE_PIPELINE_THREADS")


class DefaultSplitTest(unittest.TestCase):
    def setUp(self):
        env = mock.patch.dict(os.environ)
        env.start()
        self.addCleanup(env.stop)
        for name in _ENV:
            os.environ.pop(name, None)

    def test_two_web_workers_by_default(self):
        res = resources.plan(cores=8)
        self.assertEqual((res.web_workers, res.pipeline_workers, res.pipeline_threads), (2, 6, 1))
        self.assertEqual(res.warnings, ())

    def test_the_default_can_still_be_changed(self):
        self.assertEqual(resources.plan(cores=8, web_workers=4).web_workers, 4)
        os.environ["PLASVALIDATE_WEB_WORKERS"] = "3"
        res = resources.plan(cores=8)
        self.assertEqual((res.web_workers, res.pipeline_workers), (3, 5))

    def test_a_small_host_keeps_a_core_for_the_pipeline(self):
        res = resources.plan(cores=2)
        self.assertEqual((res.web_workers, res.pipeline_workers), (1, 1))

    def test_the_command_line_help_states_the_default(self):
        serve = cli.build_parser()._subparsers._group_actions[0].choices["serve"]
        flag, = [a for a in serve._actions if "--web-workers" in a.option_strings]
        self.assertIn("default: 2", flag.help)


if __name__ == "__main__":
    unittest.main()
