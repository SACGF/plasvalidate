"""Engine test suite package.

Every temporary file and directory the suite makes goes under one directory, removed when the
test process exits: ``tempfile`` in this process, and ``TMPDIR`` for the tools and child
interpreters the tests start. Many tests call ``tempfile.mkdtemp()`` and never clean up, which
used to leave about 190 directories in /tmp on every run. ``_support.temp_dir(test)`` is still
the way to have a directory removed as soon as its test finishes.

This package is imported before any test runs, however the suite is started:
``python -m unittest tests.test_x`` imports it first, and under ``discover -s tests``
test_temp_cleanup imports it while discovery loads every module, before the first test.
"""

from __future__ import annotations

import atexit
import os
import shutil
import tempfile

SESSION_TMP = tempfile.mkdtemp(prefix="pv-engine-test-")
tempfile.tempdir = SESSION_TMP
for _var in ("TMPDIR", "TEMP", "TMP"):
    os.environ[_var] = SESSION_TMP
atexit.register(shutil.rmtree, SESSION_TMP, True)
# pLannotate as a process per call: the tests fake that process (subprocess.Popen) to stand in
# for pLannotate. tests/test_plannotate_helper.py turns the helper on for its own tests.
os.environ.setdefault("PLASVALIDATE_PLANNOTATE_HELPER", "0")

# Rfam (1.3.2): annotation without Rfam runs pLannotate's own databases.yml less its Rfam block.
# Where pLannotate isn't installed (CI, the 3.11 and 3.12 test environments) that file can't be
# found and annotation falls back to the full search, so the tests take a fixed one: the same
# options and cache keys on every Python. tests/test_annotate.RfamTest patches it for its own.
from pathlib import Path as _Path                                    # noqa: E402
from validation_engine.steps import annotate as _annotate           # noqa: E402

_SOURCES = _Path(SESSION_TMP) / "plannotate_databases.yml"
_SOURCES.write_text("---\nRfam:\n  method: infernal\n  parameters: []\n\n"
                    "snapgene:\n  method: blastn\n", encoding="utf-8")
_annotate._packaged_sources = lambda python: _SOURCES
