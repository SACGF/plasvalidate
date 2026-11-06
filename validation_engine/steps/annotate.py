"""Annotate each barcode's plasmid with pLannotate.

Runs pLannotate on the final per-barcode assembly to identify common plasmid
features (origins of replication, resistance genes, promoters, tags, etc.) from
its built-in database, producing a GenBank file, an interactive plasmid-map HTML,
and a feature CSV.

pLannotate is a subprocess and must be on PATH: ``conda install -c bioconda
plannotate`` (it downloads its feature database on first use).

With a cache (``validation_engine.annotate_cache``), a sequence pLannotate has already
annotated, with the same pLannotate, databases and options, is copied from the cache instead
of annotated again; the summary's ``source`` column says which.

The map's Bokeh ids are rewritten from its content (``steady_map_ids``), so the same sequence
gives the same map file in every run, as every other delivered file is.

NOTE: annotation reflects whatever sequence it is given. If an assembly is still a
concatemer/dimer (de-concatenation not yet applied), every feature will appear
duplicated — that's a signal of the assembly, not an annotation error.
"""

from __future__ import annotations

import atexit
import hashlib
import logging
import multiprocessing as mp
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from .. import annotate_cache, plannotate_helper
from .assemble import _kill_proc_tree

ANNOTATE_TIMEOUT = 300.0          # first attempt, seconds
ANNOTATE_RETRY_TIMEOUT = 1500.0   # the one retry, seconds


def _env_seconds(name: str, default: float) -> float:
    try:
        return float(os.environ.get(name, default) or 0)
    except ValueError:
        return default

if TYPE_CHECKING:
    from ..progress import BarcodeProgress

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "annotation_summary.tsv"
# Beside the outputs: the annotation-cache key of a cached (or cache-stored) annotation.
CACHE_KEY_SUFFIX = ".cache_key"

# Options that change what pLannotate writes. They are part of the cache key, so a new one here
# can never pick up an entry made without it. --cores only changes the speed (1 and 4 give the
# same files), so it stays out of the key. --htmlfull (1.3.1) embeds BokehJS in the map, so
# opening it contacts no other site (--html loaded it from cdn.bokeh.org); the map is about
# 1.3 MB instead of 74 KB, and the feature CSV is the same.
PLANNOTATE_OPTIONS = ("--htmlfull", "--csv")
# pLannotate's own fast mode (config.annotate_fast, the Fast preset): its SnapGene and FPbase
# feature sets only, no SwissProt or Rfam search, and no doubled query across the origin. It
# changes what pLannotate writes, so it is an option like the others and part of the cache key.
PLANNOTATE_FAST_OPTION = "--fast"


# Rfam (config.annotate_rfam): pLannotate's full search runs its packaged sources, Rfam among
# them; without Rfam it runs the same sources less Rfam (--yaml-file, made once per process
# from pLannotate's own databases.yml). NO_RFAM is the token that says so in the options, and
# so in the cache key: the file's path differs between processes, the sources it names don't.
# Fast mode never searches Rfam, and pLannotate refuses --yaml-file with --fast.
NO_RFAM = "--no-rfam"
_NO_RFAM_YAML: dict[str, str] = {}


def plannotate_options(fast: bool = False, rfam: bool = False) -> tuple[str, ...]:
    """The options annotation runs pLannotate with."""
    if fast:
        return PLANNOTATE_OPTIONS + (PLANNOTATE_FAST_OPTION,)
    return PLANNOTATE_OPTIONS + (() if rfam else (NO_RFAM,))


def _packaged_sources(python: str) -> Path | None:
    """pLannotate's packaged databases.yml for the pLannotate that *python* runs: found in
    place when that is this interpreter (nothing runs), else asked of that interpreter."""
    if os.path.normpath(python) == os.path.normpath(sys.executable):
        import importlib.util
        spec = importlib.util.find_spec("plannotate")
        for root in (spec.submodule_search_locations or []) if spec else []:
            path = Path(root) / "data" / "data" / "databases.yml"
            if path.is_file():
                return path
        return None
    out = subprocess.run(
        [python, "-c", "from plannotate import _package_data as p; print(p.get_yaml_path())"],
        capture_output=True, text=True, timeout=120)
    path = Path(out.stdout.strip()) if out.returncode == 0 and out.stdout.strip() else None
    return path if path is not None and path.is_file() else None


def _sources_without_rfam() -> str | None:
    """A copy of pLannotate's databases.yml without its top-level Rfam block, in a temporary
    file made once per process; None when pLannotate's own can't be found."""
    script = shutil.which("plannotate") or ""
    python = annotate_cache._script_python(script) or sys.executable
    if python not in _NO_RFAM_YAML:
        try:
            src = _packaged_sources(python)
        except Exception as exc:                          # never fails a sample
            log.warning("pLannotate's source list wasn't found (%s)", exc)
            src = None
        if src is None:
            return None
        kept, skip = [], False
        for line in src.read_text(encoding="utf-8").splitlines(True):
            if line.strip() and line[:1] not in (" ", "\t", "#", "-"):     # a top-level key
                skip = line.split(":", 1)[0].strip() == "Rfam"
            if not skip:
                kept.append(line)
        fd, path = tempfile.mkstemp(prefix="pv-plannotate-sources-", suffix=".yml")
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write("".join(kept))
        atexit.register(lambda p=path: Path(p).unlink(missing_ok=True))
        _NO_RFAM_YAML[python] = path
    return _NO_RFAM_YAML[python]


def _cli_options(options) -> list[str]:
    """The options as pLannotate takes them: the NO_RFAM token as --yaml-file."""
    if NO_RFAM not in options:
        return list(options)
    return [o for o in options if o != NO_RFAM] + ["--yaml-file", _sources_without_rfam()]


@dataclass
class AnnotateResult:
    barcode: str
    gbk: Path | None
    html: Path | None
    n_features: int | None      # None when pLannotate did not complete (unknown, not zero)
    status: str = "ok"          # "ok" | "failed"
    seconds: float = 0.0
    # "cache": the cache held this annotation before the run began; "plannotate": pLannotate
    # made it in this run, for this sample or an identical one (whose cache entry this sample
    # then took). Which of two identical samples ran first changes neither (#57).
    source: str = "plannotate"  # "plannotate" | "cache"


def _count_features(gbk_path: Path) -> int:
    """Count GenBank feature keys (a feature key line starts at column 6)."""
    n = 0
    in_features = False
    with open(gbk_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("FEATURES"):
                in_features = True
                continue
            if in_features:
                if line and not line.startswith(" "):
                    break  # left the FEATURES block (e.g. ORIGIN)
                # Feature key lines: 5 spaces then a non-space (qualifiers are indented further).
                if len(line) > 5 and line[:5] == "     " and line[5] != " ":
                    key = line[5:].split()[0] if line[5:].split() else ""
                    if key and key != "source":
                        n += 1
    return n


def _own_output(out_dir: Path, barcode: str, suffix: str) -> Path | None:
    """First ``out_dir/{barcode}...{suffix}`` that actually belongs to *barcode*.

    A bare ``glob(f"{barcode}*{suffix}")`` also matches a longer prefix-sharing barcode
    (``barcode10_pLann.gbk`` for ``barcode1``), mis-assigning its feature counts. Anchor
    the match at a name boundary: the stem must equal ``barcode`` or start with
    ``barcode + "_"`` (pLannotate emits ``{file_name}_pLann.*``). Suffix-agnostic so both
    the ``_pLann`` and ``_plannotate`` naming variants are handled.
    """
    hits = sorted(p for p in out_dir.glob(f"{barcode}*{suffix}")
                  if p.stem == barcode or p.stem.startswith(barcode + "_"))
    return hits[0] if hits else None


# Bokeh names a map's document, its root <div> and the <script> holding its JSON with random
# UUIDs, and its models p1000, p1001, ... from a counter that runs on for the life of the
# process (pLannotate's helper process annotates several sequences). So two runs on the same
# sequence wrote different maps. The ids only tie the page's parts together.
_UUID = re.compile(rb"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}")
# a model's id where the page names one: its own and references to it ("id":"p1009"), the
# root <div>'s data-root-id, and the render items' roots and root_ids (nowhere else, so a
# feature labelled "p1009" keeps its label)
_MODEL_REF = re.compile(rb'("id":"|data-root-id=")(p\d+)(?=")')
_ROOT_LISTS = re.compile(rb'("roots":\{|"root_ids":\[)([^}\]]*)')
_QUOTED_MODEL = re.compile(rb'"(p\d+)"')


def steady_map_ids(html: bytes) -> bytes:
    """pLannotate's map with Bokeh's ids made from its content: the models numbered from p1000
    in the order they first appear, and the UUIDs drawn from a hash of the page without them.
    Only the page's body is touched (the BokehJS library before it is left alone), and the
    map draws the same. The same map always gives the same bytes; a map passed through again
    is unchanged."""
    at = html.find(b"<body")
    if at < 0:
        return html
    head, body = html[:at], html[at:]
    models = list(dict.fromkeys(m.group(2) for m in _MODEL_REF.finditer(body)))
    if models:
        ids = {old: b"p%d" % (1000 + i) for i, old in enumerate(models)}
        body = _MODEL_REF.sub(lambda m: m.group(1) + ids.get(m.group(2), m.group(2)), body)
        body = _ROOT_LISTS.sub(lambda m: m.group(1) + _QUOTED_MODEL.sub(
            lambda q: b'"' + ids.get(q.group(1), q.group(1)) + b'"', m.group(2)), body)
    uuids = list(dict.fromkeys(_UUID.findall(body)))
    if uuids:
        seed = hashlib.sha256(head + _UUID.sub(b"-", body)).digest()
        new = {}
        for i, old in enumerate(uuids):
            h = hashlib.sha256(seed + i.to_bytes(4, "big")).hexdigest()
            h = "abcdef"[int(h[0], 16) % 6] + h[1:]       # starts with a letter: CSS-safe
            new[old] = f"{h[:8]}-{h[8:12]}-{h[12:16]}-{h[16:20]}-{h[20:32]}".encode()
        body = _UUID.sub(lambda m: new[m.group(0)], body)
    return head + body


def _steady_map(html_path: Path | None) -> None:
    """Rewrite a map file with steady ids (steady_map_ids); left as it is on any error."""
    if html_path is None:
        return
    try:
        data = html_path.read_bytes()
        steady = steady_map_ids(data)
        if steady != data:
            tmp = html_path.with_name(html_path.name + ".tmp")
            tmp.write_bytes(steady)
            os.replace(tmp, html_path)
    except (OSError, ValueError) as exc:
        log.warning("%s: couldn't make the map's ids steady (%s); kept as written",
                    html_path.name, exc)


def _error_line(output: str) -> str:
    lines = [ln.strip() for ln in output.splitlines() if ln.strip()]
    errors = [ln for ln in lines if "error" in ln.lower() or "traceback" in ln.lower()]
    if errors:
        return " | ".join(errors[-2:])
    return lines[-1] if lines else "(no output)"


def annotate_barcode(
    barcode: str,
    fasta_path: Path,
    out_dir: Path,
    *,
    threads: int = 1,
    progress: "BarcodeProgress | None" = None,
    cache: "annotate_cache.AnnotateCache | None" = None,
    fast: bool = False,
    rfam: bool = False,
    run_started: float | None = None,
) -> AnnotateResult:
    """Annotate one barcode's plasmid with pLannotate, or copy the annotation from *cache*
    (*fast*: pLannotate's own fast mode; *rfam*: the full search includes Rfam).
    *run_started* (seconds since the epoch) is when the run began: an entry stored since then
    was made by pLannotate in this run, so its source is "plannotate" (AnnotateResult)."""
    if progress is not None:
        progress.start(barcode, 0)
    start = time.perf_counter()
    out_dir.mkdir(parents=True, exist_ok=True)
    # Clear this barcode's outputs from any earlier run first: if pLannotate fails this time,
    # a leftover .gbk/.html would otherwise be picked up and shipped as if it were current.
    for suffix in (".gbk", ".html", ".csv"):
        for old in out_dir.glob(f"{barcode}*{suffix}"):
            if old.stem == barcode or old.stem.startswith(barcode + "_"):
                old.unlink(missing_ok=True)
    key_file = out_dir / f"{barcode}{CACHE_KEY_SUFFIX}"
    key_file.unlink(missing_ok=True)

    options = plannotate_options(fast, rfam)
    if NO_RFAM in options and _sources_without_rfam() is None:
        # pLannotate's source list can't be found to leave Rfam out: search as it is (and key
        # the cache so), rather than fail the annotation
        log.warning("%s: annotating with Rfam, as pLannotate's source list wasn't found",
                    barcode)
        options = tuple(o for o in options if o != NO_RFAM)
    key = annotate_cache.key_for(cache, fasta_path, options) if cache is not None else None
    source, hit = "plannotate", False
    if key is not None and annotate_cache.fetch(cache, key, out_dir, barcode):
        hit, status = True, "ok"
        stored = annotate_cache.stored_at(cache, key)
        if run_started is not None and stored is not None and stored >= run_started:
            log.info("%s: annotation taken from the cache entry an identical sample of this "
                     "run stored (entry %s)", barcode, key[:12])
        else:
            log.info("%s: annotation taken from the cache (entry %s)", barcode, key[:12])
            source = "cache"
    else:
        status = _run_plannotate(barcode, fasta_path, out_dir, options, threads)

    gbk = _own_output(out_dir, barcode, ".gbk") if status == "ok" else None
    html = _own_output(out_dir, barcode, ".html") if status == "ok" else None
    if status == "ok" and gbk is None:
        status = "failed"
    n_features = _count_features(gbk) if gbk else None
    _steady_map(html)                 # before it is stored: an entry holds the steady map
    if key is not None and not hit and status == "ok":
        annotate_cache.store(cache, key, out_dir, barcode)
    if key is not None and status == "ok":
        # which cache entry this annotation is (hit or stored), so the portal can remove the
        # entry once the last sample that used it is deleted; not a deliverable
        try:
            key_file.write_text(key + "\n", encoding="utf-8")
        except OSError:
            pass

    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    return AnnotateResult(barcode, gbk, html, n_features, status, elapsed, source)


def _run_plannotate(barcode: str, fasta_path: Path, out_dir: Path, options, threads: int) -> str:
    """Run pLannotate on one barcode: "ok" or "failed"."""
    cmd = [
        "plannotate", "batch",
        "--input", str(fasta_path),
        "--output", str(out_dir),
        "--file_name", barcode,
        *_cli_options(options),
        # Run the annotation sources (swissprot/Rfam/snapgene/fpbase) in parallel — the full
        # search is Infernal-bound, so this is the main pLannotate speed lever.
        "--cores", str(max(1, threads)),
    ]
    # Per-barcode wall-clock caps. pLannotate's Infernal (cmscan) search can wedge on a
    # pathological input; with no cap one barcode stalls the whole batch (the pLannotate
    # analogue of the Flye barcode45 hang). A real annotation takes seconds to a minute, so
    # the first attempt is killed at 5 minutes and tried once more for up to 25 (a hang is
    # rarely repeatable; a genuinely slow machine gets its time). Then the barcode is
    # unannotated, a WARN, and the report still completes. PLASVALIDATE_ANNOTATE_TIMEOUT and
    # PLASVALIDATE_ANNOTATE_RETRY_TIMEOUT override them (seconds; 0 = no cap, no retry).
    caps = [_env_seconds("PLASVALIDATE_ANNOTATE_TIMEOUT", ANNOTATE_TIMEOUT)]
    if caps[0] > 0:
        caps.append(_env_seconds("PLASVALIDATE_ANNOTATE_RETRY_TIMEOUT", ANNOTATE_RETRY_TIMEOUT))
    status = "failed"
    # the pipeline process's pLannotate helper, when PATH's plannotate is pLannotate's own
    # script: the same run without importing pLannotate again (plannotate_helper)
    script = plannotate_helper.console_script() if plannotate_helper.enabled() else None
    for attempt, timeout in enumerate(caps, start=1):
        if script is not None:
            try:
                returncode, stdout = plannotate_helper.run_script(
                    script[0], script[1], cmd[1:], timeout if timeout > 0 else None)
            except plannotate_helper.HelperTimeout:
                log.warning("%s: pLannotate exceeded the %.0fs timeout (attempt %d of %d); "
                            "killed%s", barcode, timeout, attempt, len(caps),
                            "; trying once more" if attempt < len(caps)
                            else " and treating as unannotated (the pipeline continues)")
                continue
            if returncode != 0:
                log.warning("%s: pLannotate failed (exit %d): %s", barcode, returncode,
                            _error_line(stdout))
            else:
                status = "ok"
            break
        try:
            proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    text=True)
        except FileNotFoundError as exc:
            raise RuntimeError(
                "'plannotate' not found on PATH (conda install -c bioconda plannotate)"
            ) from exc
        try:
            stdout, _ = proc.communicate(timeout=timeout if timeout > 0 else None)
        except subprocess.TimeoutExpired:
            # Kill pLannotate AND its Infernal/BLAST children (a plain timeout only kills the
            # direct child, leaving the search running), same as the Flye/Medaka timeouts.
            _kill_proc_tree(proc.pid)
            try:
                proc.communicate(timeout=30)          # bounded drain
            except subprocess.TimeoutExpired:
                pass
            log.warning("%s: pLannotate exceeded the %.0fs timeout (attempt %d of %d); killed%s",
                        barcode, timeout, attempt, len(caps),
                        "; trying once more" if attempt < len(caps)
                        else " and treating as unannotated (the pipeline continues)")
            continue
        if proc.returncode != 0:
            log.warning("%s: pLannotate failed (exit %d): %s", barcode, proc.returncode,
                        _error_line(stdout))
        else:
            status = "ok"
        break
    return status


def _annotate_worker(task) -> AnnotateResult:
    barcode, fasta_path, out_dir, threads, cache, fast, rfam, run_started = task
    return annotate_barcode(barcode, fasta_path, out_dir, threads=threads, progress=None,
                            cache=cache, fast=fast, rfam=rfam, run_started=run_started)


def write_summary(path: Path, results: list[AnnotateResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tn_features\tgbk\thtml\tstatus\tsource\n")
        for r in results:
            gbk = r.gbk.name if r.gbk else ""
            html = r.html.name if r.html else ""
            nf = "" if r.n_features is None else r.n_features
            fh.write(f"{r.barcode}\t{nf}\t{gbk}\t{html}\t{r.status}\t{r.source}\n")


def run(
    input_dir: Path,
    output_dir: Path,
    *,
    processes: int = 1,
    threads: int = 1,
    progress: "BarcodeProgress | None" = None,
    cache: "annotate_cache.AnnotateCache | None" = None,
    fast: bool = False,
    rfam: bool = False,
    run_started: float | None = None,
) -> list[AnnotateResult]:
    """Annotate every FASTA in *input_dir* with pLannotate (through *cache*, when given).
    *run_started*: when the run began (annotate_barcode); None counts every hit as "cache"."""
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    processes = max(1, processes)

    output_dir.mkdir(parents=True, exist_ok=True)
    fastas = sorted(input_dir.glob("*.fasta"))
    if not fastas:
        # Nothing assembled/polished upstream — skip annotation gracefully so a failed
        # sample completes (FAIL verdict) rather than erroring the whole pipeline.
        log.warning("no FASTA to annotate in %s — assembly failed, skipping annotation", input_dir)
        write_summary(output_dir / SUMMARY_FILENAME, [])   # marker so the stage reads 'done'
        return []

    tasks = [(fasta.stem, fasta, output_dir, threads, cache, fast, rfam, run_started)
             for fasta in fastas]

    results: list[AnnotateResult] = []
    if processes == 1:
        for bc, fasta, od, th, ch, fa, rf, rs in tasks:
            results.append(annotate_barcode(bc, fasta, od, threads=th, progress=progress,
                                            cache=ch, fast=fa, rfam=rf, run_started=rs))
    else:
        with mp.Pool(processes=processes) as pool:
            for result in pool.imap_unordered(_annotate_worker, tasks):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds)
        results.sort(key=lambda r: r.barcode)

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results
