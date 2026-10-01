"""Portal test suite package.

Importing any ``tests_web`` module imports this package first, so this is where the portal
is pointed at a throwaway directory: its database engine, data dir, scratch dir and secret
key are all built from the environment when ``plasvalidate`` is first imported, so the
environment has to be right before that happens. The values are forced rather than
defaulted, so a DATABASE_URL in the developer's shell can never be the database a test
drops. Temporary files the tests make, and those of anything they start, go in there too
(``tempfile`` and ``TMPDIR``), instead of piling up in /tmp. The directory is removed when
the test process exits.

Run the suite with the repo root as the top-level directory, so every module is imported
through this package:

    python -m unittest discover -s tests_web -t .

``tests_web.harness`` also refuses to drop the tables of any database it didn't create, so
a module imported some other way errors out instead of wiping real data.
"""

from __future__ import annotations

import atexit
import os
import shutil
import tempfile

TMP = tempfile.mkdtemp(prefix="pv-web-test-")
TEST_ENV = {
    "DATABASE_URL": f"sqlite:///{TMP}/test.db",
    "PLASVALIDATE_DATA_DIR": f"{TMP}/data",
    "PLASVALIDATE_SCRATCH_DIR": f"{TMP}/scratch",
    "PLASVALIDATE_SECRET_KEY": "test-secret-key",
    # not the default, so a page or job that hard-codes the default is caught
    "PLASVALIDATE_ANNOTATE_CACHE_DAYS": "12",
}
os.environ.update(TEST_ENV)
os.environ.setdefault("REDIS_URL", "redis://127.0.0.1:6379/0")   # never actually connected
TEMP_FILES = os.path.join(TMP, "tmp")
os.mkdir(TEMP_FILES)
tempfile.tempdir = TEMP_FILES
for _var in ("TMPDIR", "TEMP", "TMP"):
    os.environ[_var] = TEMP_FILES
atexit.register(shutil.rmtree, TMP, True)
