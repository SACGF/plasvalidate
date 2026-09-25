"""The declared dependency floors install versions the portal can import.

The upload routes import ``python_multipart``, a module name python-multipart has shipped only
since 0.0.13 (0.0.13 and 0.0.14 were yanked). The floor was 0.0.9, so an environment built to
it started fine, FastAPI accepting the old ``multipart`` name, and then answered every FASTQ,
sheet and no-login upload with a 500. 0.0.18 is also the first release without the
multipart boundary denial of service (CVE-2024-53981).
"""

from __future__ import annotations

import re
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent


def _floor(text: str) -> tuple[int, ...]:
    m = re.search(r"python-multipart>=([0-9.]+)", text)
    assert m, "no python-multipart floor"
    return tuple(int(x) for x in m.group(1).split("."))


class MultipartFloorTest(unittest.TestCase):
    def test_pyproject(self):
        self.assertGreaterEqual(_floor((REPO / "pyproject.toml").read_text()), (0, 0, 18))

    def test_conda_environment(self):
        self.assertGreaterEqual(_floor((REPO / "environment.yml").read_text()), (0, 0, 18))
