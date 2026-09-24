"""Shared helpers for both test suites (``tests/`` and ``tests_web/``).

``temp_dir(test)`` gives a test a temporary directory that is removed when the test finishes.
``tempfile.mkdtemp`` on its own never cleans up, and the suites used to leave ~190
directories in /tmp on every run.

``requires(*modules)`` skips a test (or a whole class) when an import it needs is missing.
Most of the engine suite is tool-free, but some tests drive code that really needs the
minimap2 binding (mappy), numpy or abPOA (pyabpoa). In an environment without them those
tests say so and skip, instead of erroring out and hiding the rest of the run. It imports
the module rather than just looking for it, so a module blocked with
``sys.modules[name] = None`` (how CI-without-dependencies is simulated) counts as missing.

Not a test module itself: the name doesn't match ``test*.py``, so discovery skips it.
"""

from __future__ import annotations

import importlib
import shutil
import tempfile
import unittest
from pathlib import Path


def temp_dir(test: unittest.TestCase, prefix: str = "pv-test-") -> Path:
    """A fresh temporary directory, removed (with its contents) when *test* finishes."""
    path = Path(tempfile.mkdtemp(prefix=prefix))
    test.addCleanup(shutil.rmtree, path, True)
    return path


def has_module(name: str) -> bool:
    """True when ``import name`` succeeds in this interpreter."""
    try:
        importlib.import_module(name)
    except ImportError:
        return False
    return True


def requires(*modules: str):
    """Skip decorator: skip unless every module in *modules* imports."""
    missing = [m for m in modules if not has_module(m)]
    return unittest.skipIf(bool(missing), f"needs {', '.join(missing)} (not installed)")


requires_mappy = requires("mappy")
requires_numpy = requires("numpy")
requires_pyabpoa = requires("pyabpoa")
