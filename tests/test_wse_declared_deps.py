"""Every third-party import is a declared dependency.

numpy became a module-level import of steps/refine.py and steps/support.py without being
added to pyproject.toml, so a pip install could not start the engine at all
(``python -m validation_engine --help`` died with "No module named 'numpy'") and the CI job
went red. The conda route hid it because medaka pulls numpy in.

This reads the source (no imports, so it runs anywhere, fast) and checks each third-party
module the engine imports is in [project] dependencies, and each one the portal imports is in
those or the ``web`` extra.

Run:  python -m unittest tests.test_wse_declared_deps -v
"""

from __future__ import annotations

import ast
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOCAL = {"validation_engine", "plasvalidate", "tests", "tests_web"}
# import name -> distribution name, where they differ
DIST = {"zipstream": "zipstream-ng", "multipart": "python-multipart",
        "yaml": "pyyaml", "psycopg2": "psycopg2-binary"}


def _stdlib() -> set[str]:
    names = set(getattr(sys, "stdlib_module_names", ()))
    return names | {"__future__"}


def third_party_imports(package: str) -> dict[str, list[str]]:
    """{import name: ["file:line", ...]} for every non-stdlib, non-local import."""
    std = _stdlib()
    found: dict[str, list[str]] = {}
    for f in sorted((ROOT / package).rglob("*.py")):
        for node in ast.walk(ast.parse(f.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Import):
                names = [a.name.split(".")[0] for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                names = [node.module.split(".")[0]]
            else:
                continue
            for n in names:
                if n not in std and n not in LOCAL:
                    found.setdefault(n, []).append(f"{f.relative_to(ROOT)}:{node.lineno}")
    return found


def _requirement_names(block: str) -> set[str]:
    names = set()
    for item in re.findall(r'"([^"]+)"', re.sub(r"#[^\n]*", "", block)):
        m = re.match(r"\s*([A-Za-z0-9][A-Za-z0-9._-]*)", item)
        if m:
            names.add(m.group(1).lower().replace("_", "-"))
    return names


def declared() -> tuple[set[str], set[str]]:
    """(core dependencies, web extra) distribution names from pyproject.toml."""
    text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    core = re.search(r"^dependencies\s*=\s*\[(.*?)^\]", text, re.S | re.M)
    web = re.search(r"^web\s*=\s*\[(.*?)^\]", text, re.S | re.M)
    return (_requirement_names(core.group(1)) if core else set(),
            _requirement_names(web.group(1)) if web else set())


def _dist(import_name: str) -> str:
    return DIST.get(import_name, import_name).lower().replace("_", "-")


class TestDeclaredDependencies(unittest.TestCase):
    def test_python_version_can_list_the_stdlib(self):
        self.assertTrue(hasattr(sys, "stdlib_module_names"), "needs Python >= 3.10")

    def test_engine_imports_are_core_dependencies(self):
        core, _ = declared()
        missing = {n: where for n, where in third_party_imports("validation_engine").items()
                   if _dist(n) not in core}
        self.assertEqual(missing, {}, "declare these in [project] dependencies")

    def test_portal_imports_are_declared(self):
        core, web = declared()
        missing = {n: where for n, where in third_party_imports("plasvalidate").items()
                   if _dist(n) not in core | web}
        self.assertEqual(missing, {}, "declare these in dependencies or the web extra")

    def test_the_parser_sees_the_known_dependencies(self):
        core, web = declared()
        self.assertIn("mappy", core)
        self.assertIn("fastapi", web)


if __name__ == "__main__":
    unittest.main()
