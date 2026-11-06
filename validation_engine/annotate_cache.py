"""A cache for pLannotate's output, so the same plasmid is annotated once.

Annotation is about 15% of a barcode's CPU (pLannotate 6-9 s, its Infernal search most of
that), and the same delivered sequence gives the same annotation. Repeats are common: the
benchmark has 96 sequences across 384 barcodes, core facilities re-sequence constructs, and
portal users re-run samples.

An entry is keyed on everything that decides pLannotate's output:

  * the delivered sequence: its bases, upper-cased, without the FASTA header or line breaks.
    pLannotate writes neither the header nor the file name into its files (the GenBank LOCUS
    name is always ``construct``), and lower-case input gives the same files, so the same
    plasmid under another barcode is a hit. A file of two or more records adds their headers,
    which pLannotate does write (each record's LOCUS name);
  * pLannotate itself (``plannotate_identity``): a fingerprint of its package folder, which
    holds its code, version and databases, the packages installed beside it (Biopython
    writes the GenBank, Bokeh the map) and the search tools it runs (blastn, diamond,
    cmscan). Worked out once per process;
  * the options it runs with (``--cores`` is left out: 1 and 4 give the same files);
  * on a per-user portal cache, the owner.

Two things in pLannotate's files change from run to run on their own: the GenBank LOCUS line
carries the day it was written, and the map HTML carries random Bokeh element ids. A hit
rewrites the date to today, so the GenBank is the file pLannotate would write today; the
annotate step gives the map steady ids from its content (``steps.annotate.steady_map_ids``),
on a hit as after pLannotate, so an entry stored before 1.3.2 gives the same map as a new one.

Layout: ``<root>/v1/<key[:2]>/<key>/`` holds the files, named by what follows the barcode in
pLannotate's names (``file_pLann.gbk`` for ``barcode01_pLann.gbk``), and ``entry.json``
(each file's sha256). An entry is written in ``<root>/v1/tmp/`` and renamed into
place whole, so a reader never sees half of one, and every file is checked against its
sha256 before it is used. ``entry.json``'s modified time is the entry's last use: a hit
touches it, and pruning removes the least recently used entries once the cache is over its
size cap (and, with an age limit, any unused for longer). A cache error never fails a sample:
the step logs a warning and runs pLannotate.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import importlib.util
import json
import logging
import os
import re
import secrets
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path

log = logging.getLogger(__name__)

CACHE_VERSION = 1                 # bump when the entry layout changes
MANIFEST = "entry.json"
DEFAULT_DIR = "~/.cache/plasvalidate/plannotate"
DEFAULT_MAX_GB = 2.0
_TMP = "tmp"
_STALE_TMP_SECONDS = 3600         # a temporary folder this old was left by a killed worker
_HASH_CONTENT_BELOW = 1 << 20     # identity: hash files under 1 MB, size and mtime above
# The tools pLannotate runs: a different build can find different hits.
_SEARCH_TOOLS = ("blastn", "diamond", "cmscan")
_OUTPUT_SUFFIXES = (".gbk", ".html", ".csv")
# The date at the end of a GenBank LOCUS line ("... circular SYN 01-OCT-2026").
_LOCUS_DATE = re.compile(rb"\A(LOCUS[^\n]* )\d{2}-[A-Z]{3}-\d{4}(\r?\n)")


@dataclass(frozen=True)
class AnnotateCache:
    """Where the cache lives and how big it may grow."""
    root: Path
    max_bytes: int = int(DEFAULT_MAX_GB * 1024 ** 3)     # 0 = no size limit
    # The owner on a per-user portal cache, "" for one cache shared by everyone. The portal
    # shares it by default: identical sequences give identical annotation, so a shared entry
    # tells a user nothing about anyone else's plasmid, except through timing (a fast
    # annotation means someone has annotated that exact construct before). Scoping by owner
    # closes that, at the cost of no hits between users.
    scope: str = ""
    max_age_days: float = 0.0                             # 0 = no age limit

    @property
    def base(self) -> Path:
        return self.root / f"v{CACHE_VERSION}"


def make(enabled: bool, cache_dir: str | os.PathLike, max_gb: float, scope: str = "",
         max_age_days: float = 0.0) -> AnnotateCache | None:
    """An ``AnnotateCache`` from settings, or None when the cache is off."""
    if not enabled:
        return None
    return AnnotateCache(Path(os.path.expanduser(str(cache_dir or DEFAULT_DIR))),
                         max_bytes=max(0, int(float(max_gb) * 1024 ** 3)),
                         scope=str(scope or ""), max_age_days=max(0.0, float(max_age_days)))


def from_config(config) -> AnnotateCache | None:
    """The cache a ``PipelineConfig`` asks for, or None when it is off."""
    return make(config.annotate_cache, config.annotate_cache_dir, config.annotate_cache_max_gb,
                config.annotate_cache_scope, config.annotate_cache_max_days)


# -- the key ------------------------------------------------------------------------------

def sequence_digest(fasta_path: Path) -> str:
    """sha256 of the FASTA's bases, upper-cased, record by record (line breaks left out, a
    separator between records so two records never equal their concatenation). One record's
    header is left out too; with two or more, pLannotate names each record in its GenBank
    (``LOCUS sampleA_contig1``), so their headers are part of the digest: a hit on bases
    alone gave one sample another sample's record names."""
    h = hashlib.sha256()
    headers: list[bytes] = []
    with open(fasta_path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if headers:
                    h.update(b">")
                headers.append(line[1:].strip())
                continue
            h.update(b"".join(line.split()).upper())
    if len(headers) < 2:
        return h.hexdigest()
    return hashlib.sha256(h.hexdigest().encode() + b"\n" + b"\n".join(headers)).hexdigest()


def entry_key(seq_digest: str, identity: str, options, scope: str) -> str:
    payload = json.dumps([CACHE_VERSION, seq_digest, identity, list(options), scope])
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def key_for(cache: AnnotateCache, fasta_path: Path, options) -> str | None:
    """The entry key for annotating *fasta_path* with *options*, or None when pLannotate
    can't be identified (then nothing is cached). Never raises."""
    try:
        identity = plannotate_identity()
        if identity is None:
            return None
        return entry_key(sequence_digest(fasta_path), identity, options, cache.scope)
    except Exception as exc:                  # noqa: BLE001 - a cache error never fails a sample
        log.warning("annotation cache: couldn't key %s (%s); running pLannotate", fasta_path, exc)
        return None


# Computed once per process and PATH (the PATH decides which pLannotate runs).
_IDENTITY: dict[str, str | None] = {}


def plannotate_identity() -> str | None:
    """A fingerprint of the pLannotate that ``plannotate`` on PATH runs, or None."""
    path = os.environ.get("PATH", "")
    if path not in _IDENTITY:
        _IDENTITY[path] = _compute_identity()
        if _IDENTITY[path] is None:
            log.warning("annotation cache: couldn't identify pLannotate or its databases; "
                        "annotating without the cache")
    return _IDENTITY[path]


_CONDA_EXEC = re.compile(r"""^'''exec' (\S+) "\$0" """, re.MULTILINE)


def _script_python(exe: str) -> str | None:
    """The Python a console script runs under: its #! line, or the exec line conda writes
    when that path is too long for #!."""
    try:
        with open(exe, "rb") as fh:
            head = fh.read(1024).decode("utf-8", "replace")
    except OSError:
        return None
    m = re.match(r"#!\s*(\S+)", head)
    if m and "python" in os.path.basename(m.group(1)):
        return m.group(1)
    m = _CONDA_EXEC.search(head)
    return m.group(1) if m else None


def _package_dir() -> Path | None:
    spec = importlib.util.find_spec("plannotate")
    return Path(spec.origin).parent if spec is not None and spec.origin else None


def _compute_identity() -> str | None:
    exe = shutil.which("plannotate")
    if exe is None:
        return None
    # pLannotate keeps its databases in its package (plannotate/data), so its package folder
    # is all there is to fingerprint, version included (__init__.py). When the script runs
    # under this same Python (the paths compared as written: a venv's python is a symlink to
    # a shared one), this process finds that package itself. Otherwise ask the script, which
    # costs about 1 s of CPU, once per process.
    if os.path.normpath(_script_python(exe) or "") == os.path.normpath(sys.executable):
        package = _package_dir()
        if package is None:
            return None
        text, roots = "", [package]
    else:
        try:
            out = subprocess.run([exe, "--version"], capture_output=True, text=True,
                                 timeout=120)
        except (OSError, subprocess.SubprocessError):
            return None
        if out.returncode != 0 or not out.stdout.strip():
            return None
        text = out.stdout
        # pLannotate 2 names its install and database folders; for an older one, fall back
        # to the package this interpreter imports.
        roots = [Path(line.split(":", 1)[1].strip()) for line in text.splitlines()
                 if line.startswith(("install:", "database path:"))]
        if not roots:
            package = _package_dir()
            if package is None:
                return None
            roots = [package]
    h = hashlib.sha256(text.encode("utf-8"))
    for root in roots:
        if not root.is_dir():
            return None
        _fingerprint_tree(root, h)
    # the packages installed beside it, by name and version
    h.update(repr(sorted(p.name for p in roots[0].parent.glob("*.dist-info"))).encode())
    for tool in _SEARCH_TOOLS:
        found = shutil.which(tool)
        if found:
            st = os.stat(os.path.realpath(found))
            h.update(f"{tool}\0{os.path.realpath(found)}\0{st.st_size}\0{st.st_mtime_ns}\n".encode())
    return h.hexdigest()


def _fingerprint_tree(root: Path, h) -> None:
    """Every file under *root* by name, size and mtime, and small files by content too (code,
    settings and the database manifest; the databases themselves are too big to read)."""
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d != "__pycache__")
        for name in sorted(filenames):
            p = Path(dirpath) / name
            st = p.stat()
            h.update(f"{p.relative_to(root)}\0{st.st_size}\0{st.st_mtime_ns}\n".encode())
            if st.st_size < _HASH_CONTENT_BELOW:
                h.update(hashlib.sha256(p.read_bytes()).digest())


# -- reading an entry ---------------------------------------------------------------------

def _entry_dir(cache: AnnotateCache, key: str) -> Path:
    return cache.base / key[:2] / key


def _read_entry(entry: Path, key: str) -> list[tuple[str, bytes]] | None:
    """``[(suffix, bytes)]`` of a whole, matching entry, or None when it is damaged.
    FileNotFoundError when it isn't there (or went while being read)."""
    try:
        manifest = json.loads((entry / MANIFEST).read_text(encoding="utf-8"))
    except ValueError:
        return None
    if not isinstance(manifest, dict) or manifest.get("key") != key:
        return None
    files = manifest.get("files")
    if not isinstance(files, list) or not any(
            isinstance(f, dict) and str(f.get("suffix", "")).endswith(".gbk") for f in files):
        return None
    out = []
    for f in files:
        suffix = f.get("suffix") if isinstance(f, dict) else None
        if not isinstance(suffix, str) or "/" in suffix:      # never outside the folder
            return None
        data = (entry / f"file{suffix}").read_bytes()
        if hashlib.sha256(data).hexdigest() != f.get("sha256"):
            return None
        out.append((suffix, data))
    return out


def _restamp(data: bytes) -> bytes:
    """A GenBank's LOCUS date set to today, as pLannotate writes it."""
    today = dt.date.today().strftime("%d-%b-%Y").upper().encode()
    return _LOCUS_DATE.sub(lambda m: m.group(1) + today + m.group(2), data, count=1)


def fetch(cache: AnnotateCache, key: str, out_dir: Path, barcode: str) -> bool:
    """Write a stored annotation into *out_dir* under *barcode*'s names, as pLannotate would.
    False on a miss or any error (with nothing left behind); never raises."""
    entry = _entry_dir(cache, key)
    written: list[Path] = []
    try:
        try:
            files = _read_entry(entry, key)
        except FileNotFoundError:
            if not entry.is_dir():
                return False                    # a miss (or evicted as we read it)
            files = None                        # entries appear whole, so one is missing a file
        if files is None:
            log.warning("annotation cache: ignoring a damaged entry %s; it will be rebuilt", key)
            _remove(cache, entry)
            return False
        for suffix, data in files:
            dest = out_dir / f"{barcode}{suffix}"
            written.append(dest)
            dest.write_bytes(_restamp(data) if suffix.endswith(".gbk") else data)
        try:
            os.utime(entry / MANIFEST)          # last used: now
        except OSError:
            pass
        return True
    except Exception as exc:                   # noqa: BLE001 - never fail a sample on the cache
        log.warning("annotation cache: couldn't read entry %s (%s); running pLannotate", key, exc)
    for p in written:
        p.unlink(missing_ok=True)
    return False


def stored_at(cache: AnnotateCache, key: str) -> float | None:
    """When the entry *key* was stored (seconds since the epoch), or None when that can't be
    read. Never raises."""
    try:
        manifest = json.loads((_entry_dir(cache, key) / MANIFEST).read_text(encoding="utf-8"))
        stored = manifest.get("stored") if isinstance(manifest, dict) else None
        return float(stored) if isinstance(stored, (int, float)) else None
    except (OSError, ValueError):
        return None


# -- writing an entry ---------------------------------------------------------------------

def _own_outputs(out_dir: Path, barcode: str) -> list[Path]:
    return sorted(p for p in out_dir.iterdir()
                  if p.is_file() and p.suffix in _OUTPUT_SUFFIXES
                  and (p.stem == barcode or p.stem.startswith(barcode + "_")))


def _write_entry(cache: AnnotateCache, key: str, out_dir: Path, barcode: str) -> None:
    outputs = _own_outputs(out_dir, barcode)
    if not any(p.suffix == ".gbk" for p in outputs):
        return
    tmp_root = cache.base / _TMP
    tmp_root.mkdir(parents=True, exist_ok=True)
    tmp = tmp_root / f"{key}.{os.getpid()}.{secrets.token_hex(4)}"
    tmp.mkdir()
    try:
        files = []
        for p in outputs:
            data = p.read_bytes()
            suffix = p.name[len(barcode):]
            (tmp / f"file{suffix}").write_bytes(data)
            files.append({"suffix": suffix, "sha256": hashlib.sha256(data).hexdigest()})
        (tmp / MANIFEST).write_text(json.dumps({"key": key, "files": files,
                                                "stored": time.time()}), encoding="utf-8")
        final = _entry_dir(cache, key)
        final.parent.mkdir(parents=True, exist_ok=True)
        try:
            os.rename(tmp, final)            # whole or not at all
        except OSError:
            if not final.is_dir():           # not "another worker stored it first"
                raise
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def store(cache: AnnotateCache, key: str, out_dir: Path, barcode: str) -> bool:
    """Store *barcode*'s pLannotate outputs in *out_dir* under *key*, then prune. Never raises."""
    try:
        _write_entry(cache, key, out_dir, barcode)
    except Exception as exc:                 # noqa: BLE001 - never fail a sample on the cache
        log.warning("annotation cache: couldn't store %s (%s)", barcode, exc)
        return False
    prune(cache)
    return True


# -- eviction -----------------------------------------------------------------------------

def remove(cache: AnnotateCache, key: str) -> bool:
    """Remove the entry *key* now (the portal does when the last sample that used it is
    deleted). True when there was one. Never raises."""
    if not isinstance(key, str) or not re.fullmatch(r"[0-9a-f]{64}", key):
        return False
    entry = _entry_dir(cache, key)
    try:
        if not entry.is_dir():
            return False
    except OSError:
        return False
    _remove(cache, entry)
    return not entry.exists()


def _remove(cache: AnnotateCache, entry: Path) -> None:
    """Take an entry out of use at once (rename), then delete it."""
    try:
        trash = cache.base / _TMP / f"{entry.name}.gone.{os.getpid()}.{secrets.token_hex(4)}"
        trash.parent.mkdir(parents=True, exist_ok=True)
        os.rename(entry, trash)
    except OSError:
        return
    shutil.rmtree(trash, ignore_errors=True)


def prune(cache: AnnotateCache) -> None:
    """Drop entries unused for longer than the age limit, then the least recently used until
    the cache is under its size cap, and temporary folders a killed worker left. Never raises."""
    try:
        now = time.time()
        tmp_root = cache.base / _TMP
        if tmp_root.is_dir():
            for p in tmp_root.iterdir():
                try:
                    if now - p.stat().st_mtime > _STALE_TMP_SECONDS:
                        shutil.rmtree(p, ignore_errors=True)
                except OSError:
                    pass
        entries = []                         # (last used, bytes, folder)
        for shard in (cache.base.iterdir() if cache.base.is_dir() else ()):
            if shard.name == _TMP or not shard.is_dir():
                continue
            for entry in shard.iterdir():
                try:
                    used = (entry / MANIFEST).stat().st_mtime
                    size = sum(f.stat().st_size for f in entry.iterdir())
                except OSError:
                    continue                 # being written, removed, or has no manifest yet
                entries.append((used, size, entry))
        # Least recently used first: the entries past the age limit are a run at the start,
        # and so are the ones to drop for the size cap.
        entries.sort()
        cutoff = now - cache.max_age_days * 86400 if cache.max_age_days > 0 else None
        total = sum(size for _used, size, _entry in entries)
        for used, size, entry in entries:
            aged = cutoff is not None and used < cutoff
            if not aged and (cache.max_bytes <= 0 or total <= cache.max_bytes):
                break
            _remove(cache, entry)
            total -= size
    except Exception as exc:                 # noqa: BLE001 - never fail a sample on the cache
        log.warning("annotation cache: couldn't prune %s (%s)", cache.root, exc)
