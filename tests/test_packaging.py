"""The container image and the Bioconda recipe stay in step with the package (#18).

The Dockerfile copies only what .dockerignore lets into the build context, so a file it copies
that the ignore file leaves out breaks the build; the recipe declares the console scripts and
dependencies pyproject.toml and environment.yml name, under conda's names. Neither is built
here (that needs Docker or conda-build and the network); this checks the files agree.

Run:  python -m unittest tests.test_packaging -v
"""

from __future__ import annotations

import contextlib
import fnmatch
import io
import os
import re
import sys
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


class TestReleaseImage(unittest.TestCase):
    """The `local` build mode, the base image pin, the self-test's place in the image and the
    publishing scripts (1.3.1 C1, D2). Nothing is built or pushed here."""

    @classmethod
    def setUpClass(cls):
        cls.dockerfile = (ROOT / "Dockerfile").read_text(encoding="utf-8")
        sys.path.insert(0, str(ROOT / "packaging" / "docker"))
        import vendor_assets
        cls.va = vendor_assets

    def _arg(self, name: str) -> str:
        m = re.search(rf'^ARG {name}=(?:"([^"]*)"|(\S*))$', self.dockerfile, re.M)
        self.assertIsNotNone(m, name)
        return m.group(1) if m.group(1) is not None else m.group(2)

    def test_no_frontend_image_is_pulled(self):
        self.assertNotRegex(self.dockerfile, r"(?m)^# *syntax=")

    def test_the_base_image_pin(self):
        tag = self._arg("MICROMAMBA_IMAGE")
        pin = (ROOT / "packaging" / "docker" / "base-image.txt").read_text().strip()
        self.assertEqual(len(pin.splitlines()), 1)
        self.assertTrue(pin.startswith(tag + "@sha256:"), pin)
        self.assertRegex(pin, r"@sha256:([0-9a-f]{64}|UNRECORDED)$")

    def test_the_vendor_stage_and_its_offline_mount(self):
        self.assertIn("FROM scratch AS plv_vendor", self.dockerfile)
        self.assertEqual(self._arg("ASSETS"), "download")
        self.assertIn("RUN --network=none --mount=type=bind,from=plv_vendor,target=/vendor",
                      self.dockerfile)
        self.assertIn("sha256sum --strict -c /tmp/assets.sha256", self.dockerfile)
        self.assertIn('validation-engine models fetch --set "$MEDAKA_SET" $extra --from '
                      '/vendor/medaka', self.dockerfile)
        self.assertEqual(
            self.dockerfile.count('validation-engine models check --set "$MEDAKA_SET"'), 2)
        self.assertIn("COPY packaging/docker/assets.sha256 /tmp/assets.sha256", self.dockerfile)
        self.assertIn("_validate_database_manifest", self.dockerfile)
        self.assertIn('org.opencontainers.image.version="${VERSION}"', self.dockerfile)
        self.assertIn("PLASVALIDATE_IMAGE_VERSION=${VERSION}", self.dockerfile)
        self.assertIn("! grep -q repo.anaconda.com", self.dockerfile)

    def test_assets_cover_the_models_and_the_databases(self):
        assets = self.va.read_assets()
        for digest in assets.values():
            self.assertRegex(digest, r"^[0-9a-f]{64}$")
        self.assertEqual(self._arg("MEDAKA_SET"), "default")
        self.assertEqual(self._arg("MEDAKA_MODELS"), "")
        named = {k for k in assets if k.startswith("medaka/")} | set(self.va.read_pending())
        self.assertEqual(len(named), 14)
        self.assertTrue(all(n.endswith("_model_pt.tar.gz") for n in named))
        # the set itself, from Medaka's own tables, when Medaka is installed here
        from validation_engine import medaka_models
        cat = medaka_models.catalogue()
        if cat is not None:
            self.assertEqual(named, {f"medaka/{m}_model_pt.tar.gz"
                                     for m in medaka_models.model_set(cat, "default")})
        try:
            from plannotate._package_data import REQUIRED_DATABASE_FILES
        except ImportError:
            REQUIRED_DATABASE_FILES = None
        dbs = {k[len("plannotate/"):] for k in assets if k.startswith("plannotate/")}
        self.assertEqual(len(dbs), 21)
        self.assertIn("database-manifest.json", dbs)
        if REQUIRED_DATABASE_FILES is not None:
            self.assertEqual(dbs, set(REQUIRED_DATABASE_FILES))

    def test_vendor_assets_copies_and_checks(self):
        import hashlib
        import json
        import tempfile
        tmp = Path(tempfile.mkdtemp(prefix="pv-vendor-"))
        self.addCleanup(lambda: __import__("shutil").rmtree(tmp, ignore_errors=True))
        sp = tmp / "env" / "lib" / "python3.10" / "site-packages"
        files = {"medaka/m1_model_pt.tar.gz": b"model one",
                 "plannotate/BLAST_dbs/snapgene.nhr": b"blast"}
        manifest = {"files": {"BLAST_dbs/snapgene.nhr":
                              {"sha256": hashlib.sha256(b"blast").hexdigest()}}}
        files["plannotate/database-manifest.json"] = json.dumps(manifest).encode()
        for rel, data in files.items():
            top, rest = rel.split("/", 1)
            f = sp / top / "data" / rest
            f.parent.mkdir(parents=True, exist_ok=True)
            f.write_bytes(data)
        sums = tmp / "assets.sha256"
        sums.write_text("# test\n" + "".join(f"{hashlib.sha256(d).hexdigest()}  {r}\n"
                                              for r, d in files.items()))
        out = tmp / "vendor"
        args = ["--env", str(tmp / "env"), "--out", str(out), "--assets", str(sums)]
        quiet = (contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()))
        with quiet[0], quiet[1]:
            self.assertEqual(self.va.main(args), 0)
            self.assertEqual((out / "medaka" / "m1_model_pt.tar.gz").read_bytes(), b"model one")
            (out / "plannotate" / "BLAST_dbs" / "snapgene.nhr").write_bytes(b"changed")
            self.assertEqual(self.va.main(["--out", str(out), "--assets", str(sums),
                                           "--check"]), 1)
            (sp / "medaka" / "data" / "m1_model_pt.tar.gz").unlink()
            self.assertEqual(self.va.main(args), 1)
            # a pending model refuses, until --record takes its hash from the environment
            (sp / "medaka" / "data" / "m1_model_pt.tar.gz").write_bytes(b"model one")
            (sp / "medaka" / "data" / "m2_model_pt.tar.gz").write_bytes(b"model two")
            sums.write_text(sums.read_text() + "# pending  medaka/m2_model_pt.tar.gz\n")
            self.assertEqual(self.va.main(args), 1)
            self.assertEqual(self.va.main(args + ["--record"]), 0)
            self.assertIn(f"{hashlib.sha256(b'model two').hexdigest()}  medaka/m2_model_pt.tar.gz",
                          sums.read_text())
            self.assertEqual(self.va.read_pending(sums), [])
            self.assertEqual((out / "medaka" / "m2_model_pt.tar.gz").read_bytes(), b"model two")

    def test_entry_script_runs_the_selftest(self):
        self.assertIn('if [ "${1:-}" = "selftest" ]', ENTRY.read_text(encoding="utf-8"))
        self.assertIn("exec plasvalidate-selftest", ENTRY.read_text(encoding="utf-8"))
        self.assertIn("COPY --chmod=0755 packaging/docker/selftest.py "
                      "/usr/local/bin/plasvalidate-selftest", self.dockerfile)
        for script in ("packaging/docker/selftest.py", "packaging/docker/release_image.sh",
                       "packaging/docker/vendor_assets.py", "scripts/onsite_smoke.sh"):
            with self.subTest(script=script):
                self.assertTrue(os.stat(ROOT / script).st_mode & 0o111)

    def test_the_release_script_refuses_an_unpinned_base(self):
        import subprocess
        pin = (ROOT / "packaging" / "docker" / "base-image.txt").read_text()
        r = subprocess.run(["bash", str(ROOT / "packaging" / "docker" / "release_image.sh"),
                            "1.3.1", "--run", "--step", "check"], capture_output=True, text=True)
        self.assertEqual(r.returncode, 1 if "UNRECORDED" in pin else 0, r.stderr)
        dry = subprocess.run(["bash", str(ROOT / "packaging" / "docker" / "release_image.sh"),
                              "1.3.1"], capture_output=True, text=True,
                             env=dict(os.environ, PV_ENV="/env"))
        self.assertEqual(dry.returncode, 0, dry.stderr)
        self.assertIn("+ docker push ghcr.io/sacgf/plasvalidate:1.3.1", dry.stdout)
        self.assertIn("oras://ghcr.io/sacgf/plasvalidate-sif:1.3.1", dry.stdout)
        self.assertIn("printed only", dry.stdout)

    def test_the_ci_job_waits_for_an_image(self):
        text = (ROOT / ".github" / "workflows" / "container-smoke.yml").read_text()
        self.assertIn("packages: read", text)
        self.assertIn("if: vars.CONTAINER_SMOKE == 'on'", text)
        self.assertNotRegex(text, r"(?m)^  push:")         # no tag trigger until enabled
        self.assertIn("scripts/onsite_smoke.sh", text)


if __name__ == "__main__":
    unittest.main()
