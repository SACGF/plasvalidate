"""The container image and the Bioconda recipe stay in step with the package (#18).

The Dockerfile copies only what .dockerignore lets into the build context, so a file it copies
that the ignore file leaves out breaks the build; the recipe declares the console scripts and
dependencies pyproject.toml and environment.yml name, under conda's names. Neither is built
here (that needs Docker or conda-build and the network); this checks the files agree.

Run:  python -m unittest tests.test_packaging -v
"""

from __future__ import annotations

import fnmatch
import os
import re
import unittest
from pathlib import Path

try:
    import tomllib
except ImportError:                      # Python 3.10
    try:
        import tomli as tomllib
    except ImportError:
        tomllib = None

ROOT = Path(__file__).resolve().parents[1]
RECIPE = ROOT / "packaging" / "bioconda" / "meta.yaml"
ENTRY = ROOT / "packaging" / "docker" / "entrypoint.sh"

# pip distribution name -> the conda package that provides it, where they differ
CONDA_NAME = {
    "edlib": "python-edlib",
    "isal": "python-isal",
    "uvicorn": "uvicorn-standard",       # pyproject asks for uvicorn[standard]
    "psycopg2-binary": "psycopg2",       # conda-forge's build; -binary is pip's wheel of it
    "redis": "redis-py",
}
# environment.yml entries the recipe leaves to the solver: Medaka's own dependencies (and the
# gsl pin a channel snapshot once needed for them), and the installers
NOT_IN_RECIPE = {"python", "pip", "bcftools", "htslib", "gsl"}


def _requirement(spec: str) -> tuple[str, str | None]:
    """("fastapi", "0.110") for "fastapi>=0.110"; extras dropped, names lower-cased."""
    m = re.match(r"\s*([A-Za-z0-9_.\-]+)(?:\[[^\]]*\])?\s*(?:>=\s*([^\s,;#]+))?", spec)
    return m.group(1).lower(), m.group(2)


def _recipe_section(text: str, name: str) -> list[str]:
    """The "- item" lines of the recipe's *name*: block (run, entry_points, ...)."""
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if line.strip() == f"{name}:":
            indent = len(line) - len(line.lstrip())
            items = []
            for nxt in lines[i + 1:]:
                if not nxt.strip() or nxt.strip().startswith("#"):
                    continue
                if len(nxt) - len(nxt.lstrip()) <= indent:
                    break
                items.append(nxt.strip()[1:].split("#")[0].strip())
            return items
    raise AssertionError(f"no {name}: section in {RECIPE.name}")


def _recipe_run() -> dict[str, str | None]:
    out = {}
    for item in _recipe_section(RECIPE.read_text(encoding="utf-8"), "run"):
        name, *rest = item.split()
        floor = rest[0][2:] if rest and rest[0].startswith(">=") else None
        out[name.lower()] = floor
    return out


def _pyproject_project() -> dict:
    """pyproject.toml's [project] table: with tomllib (or tomli) when there is one, else read
    by hand for the keys checked here (Python 3.10 has no tomllib)."""
    text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    if tomllib is not None:
        return tomllib.loads(text)["project"]
    tables: dict[str, str] = {}
    for m in re.finditer(r"^\[([^\]]+)\]\s*$(.*?)(?=^\[|\Z)", text, re.M | re.S):
        tables[m.group(1)] = "\n".join(l.split("#")[0] for l in m.group(2).splitlines())

    def array(body: str, key: str) -> list[str]:
        m = re.search(rf"^{re.escape(key)}\s*=\s*\[(.*?)\]\s*$", body, re.M | re.S)
        return re.findall(r'"([^"]*)"', m.group(1)) if m else []

    project = tables["project"]
    extras = tables["project.optional-dependencies"]
    return {
        "license": re.search(r'^license\s*=\s*"([^"]*)"', project, re.M).group(1),
        "license-files": array(project, "license-files"),
        "dependencies": array(project, "dependencies"),
        "optional-dependencies": {k: array(extras, k)
                                  for k in re.findall(r"^([\w-]+)\s*=", extras, re.M)},
        "scripts": dict(re.findall(r'^([\w-]+)\s*=\s*"([^"]*)"', tables["project.scripts"], re.M)),
    }


class TestRecipe(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.project = _pyproject_project()

    def test_entry_points_match_the_console_scripts(self):
        recipe = {e.split("=")[0].strip(): e.split("=")[1].strip()
                  for e in _recipe_section(RECIPE.read_text(encoding="utf-8"), "entry_points")}
        self.assertEqual(recipe, self.project["scripts"])

    def test_run_requirements_cover_pyproject_with_its_floors(self):
        run = _recipe_run()
        extras = self.project["optional-dependencies"]
        for spec in [*self.project["dependencies"], *extras["web"], *extras["genbank"]]:
            name, floor = _requirement(spec)
            conda = CONDA_NAME.get(name, name)
            with self.subTest(requirement=spec):
                self.assertIn(conda, run)
                self.assertEqual(run[conda], floor)

    def test_run_requirements_cover_environment_yml_tools(self):
        run = _recipe_run()
        text = (ROOT / "environment.yml").read_text(encoding="utf-8")
        conda_section = text.split("- pip:")[0].split("dependencies:")[1]
        for line in conda_section.splitlines():
            m = re.match(r"\s*-\s*([A-Za-z0-9_.\-]+)\s*(?:>=\s*(\S+))?", line)
            if not m or m.group(1) in NOT_IN_RECIPE:
                continue
            with self.subTest(package=m.group(1)):
                self.assertIn(m.group(1), run)
                if m.group(2):
                    self.assertEqual(run[m.group(1)], m.group(2))

    def test_licence_matches_pyproject(self):
        text = RECIPE.read_text(encoding="utf-8")
        self.assertIn(f"license: {self.project['license']}", text)
        for f in self.project["license-files"]:
            self.assertIn(f"- {f}", text)

    def test_source_is_the_release_tag_with_a_hash(self):
        text = RECIPE.read_text(encoding="utf-8")
        self.assertRegex(text, r"url: https://github\.com/SACGF/plasvalidate/archive/refs/tags/"
                               r"v\{\{ version \}\}\.tar\.gz")
        self.assertRegex(text, r'set sha256 = "[0-9a-f]{64}"')


class TestDockerfile(unittest.TestCase):
    def _allowed(self, path: str, rules: list[str]) -> bool:
        """Whether .dockerignore's rules (last match wins) send *path* to the build."""
        keep = True
        for rule in rules:
            negate = rule.startswith("!")
            pattern = rule[1:] if negate else rule
            pattern = pattern.rstrip("/")
            parts = Path(path).parts
            prefixes = ["/".join(parts[:i]) for i in range(1, len(parts) + 1)]
            if any(fnmatch.fnmatch(p, pattern) for p in prefixes):
                keep = negate
        return keep

    def test_every_copied_file_is_in_the_build_context(self):
        rules = [l.strip() for l in (ROOT / ".dockerignore").read_text(encoding="utf-8").splitlines()
                 if l.strip() and not l.strip().startswith("#")]
        sources = []
        for line in (ROOT / "Dockerfile").read_text(encoding="utf-8").splitlines():
            if line.startswith("COPY "):
                words = [w for w in line.split()[1:] if not w.startswith("--")]
                sources += words[:-1]
        self.assertGreater(len(sources), 5)
        for src in sources:
            with self.subTest(source=src):
                self.assertTrue((ROOT / src).exists(), f"{src} is not in the repository")
                self.assertTrue(self._allowed(src, rules), f".dockerignore leaves out {src}")

    def test_the_package_data_is_in_the_build_context(self):
        rules = [l.strip() for l in (ROOT / ".dockerignore").read_text(encoding="utf-8").splitlines()
                 if l.strip() and not l.strip().startswith("#")]
        for path in ("validation_engine/data/ecoli_k12_mg1655.fasta.gz",
                     "plasvalidate/templates/base.html",
                     "plasvalidate/example_data/fastq_pass"):
            with self.subTest(path=path):
                self.assertTrue(self._allowed(path, rules))

    def test_entry_script_is_executable_and_runs_the_portal(self):
        self.assertTrue(os.stat(ENTRY).st_mode & 0o111)
        text = ENTRY.read_text(encoding="utf-8")
        self.assertTrue(text.startswith("#!/bin/bash\n"))
        self.assertNotIn("\r", text)
        self.assertIn("exec plasvalidate serve --host 0.0.0.0", text)
        self.assertIn("/usr/local/bin/plasvalidate-container", (ROOT / "Dockerfile").read_text())


class TestShippedHtmlIsOffline(unittest.TestCase):
    """1.3.1 (C2a): no HTML the package ships loads anything from Bokeh's CDN; the example's
    plasmid map carries BokehJS inside it."""

    def test_no_shipped_html_names_the_bokeh_cdn(self):
        hits = [str(p.relative_to(ROOT)) for p in sorted((ROOT / "plasvalidate").rglob("*.html"))
                if "cdn.bokeh.org" in p.read_text(encoding="utf-8", errors="replace")]
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
