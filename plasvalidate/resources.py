"""Core and memory allocation - split the machine between the web tier and the pipeline.

Model::

    cores          = detected (all by default; --cores / PLASVALIDATE_CORES override)
    memory         = the smallest of MemTotal and the service's hard memory limit (cgroup
                     memory.max, or memory.limit_in_bytes on cgroup v1); PLASVALIDATE_MEMORY_GB
                     overrides it
    web_workers    = 1 when memory is under 12 GB, else 2 (Gunicorn/uvicorn processes)
    pipeline cores = max(1, cores - web_workers)          # "the rest"
    memory workers = max(1, (memory - 2 GB) / 2.3 GB)     # 2.6 GB each with scratch in RAM
    pipeline_workers = min(pipeline cores // threads, memory workers)

The pipeline is CPU-bound (Flye/Medaka) and barcodes are independent, so the default gives
one pipeline worker per free core with a single external-tool thread each, unless memory
holds fewer: a barcode at its peak needs about 2.3 GB, and the system and web tier about 2 GB.
An explicit worker count (argument or env) still wins, with a warning when memory holds
fewer. Trade concurrency for per-barcode speed by raising ``pipeline_threads`` (workers are
reduced to keep the invariant ``workers x threads <= pipeline cores``).

Both the web launcher and the worker launcher read one :class:`Resources` so the split is
computed exactly once (``cli._apply_env`` pins it for the children).
"""

from __future__ import annotations

import math
import os
from dataclasses import dataclass, field
from pathlib import Path

# Web processes reserved when nothing says otherwise. The site's own requests are light next to
# the pipeline, so on the 8-core production server 2 web workers leave 6 cores for barcodes
# (4 left 4). Under SMALL_MACHINE_GB of memory one web worker is the default.
DEFAULT_WEB_WORKERS = 2
SMALL_MACHINE_GB = 12.0

# What one pipeline worker needs at its peak, and what the system and the web tier keep, in GB
# (GiB). Scratch in RAM (tmpfs) adds SCRATCH_RAM_GB per worker: its intermediates live there.
WORKER_GB = 2.3
RESERVED_GB = 2.0
SCRATCH_RAM_GB = 0.3

_GIB = 1024 ** 3


def detect_cores() -> int:
    """Cores available to *this* process - cgroup/affinity-aware inside containers."""
    try:
        # Correct under Linux cgroups / taskset; not present on Windows/macOS.
        return len(os.sched_getaffinity(0))  # type: ignore[attr-defined]
    except (AttributeError, OSError):
        return os.cpu_count() or 1


def _env_int(name: str, default: int) -> int:
    raw = os.environ.get(name)
    if raw is None or raw == "":
        return default
    try:
        return int(raw)
    except ValueError:
        return default


def _env_float(name: str, default: float | None) -> float | None:
    raw = os.environ.get(name)
    if raw is None or raw.strip() == "":
        return default
    try:
        value = float(raw)
    except ValueError:
        return default
    return value if value > 0 else default


def _read(path: Path) -> str | None:
    try:
        return path.read_text(encoding="utf-8").strip()
    except (OSError, UnicodeDecodeError):
        return None


def _mem_total(proc: Path) -> int | None:
    text = _read(proc / "meminfo")
    for line in (text or "").splitlines():
        if line.startswith("MemTotal:"):
            parts = line.split()
            try:
                return int(parts[1]) * 1024          # kB
            except (IndexError, ValueError):
                return None
    return None


def _cgroup_limits(proc: Path, cgroup_root: Path) -> list[tuple[int, str]]:
    """Every hard memory limit on this process's cgroup and its parents: ``[(bytes, source)]``.
    cgroup v2 ``memory.max`` ("max" is no limit) and cgroup v1 ``memory.limit_in_bytes``. Not
    ``memory.high``: that throttles rather than kills, and with the documented MemoryHigh=13G
    it would plan 4 where the measured 5 is right."""
    text = _read(proc / "self" / "cgroup")
    out: list[tuple[int, str]] = []
    for line in (text or "").splitlines():
        parts = line.split(":", 2)
        if len(parts) != 3:
            continue
        _hier, controllers, rel = parts
        rel = rel.strip() or "/"
        if controllers == "":                         # cgroup v2: "0::/path"
            base, fname, source = cgroup_root, "memory.max", "cgroup memory.max"
        elif "memory" in controllers.split(","):      # cgroup v1: "4:memory:/path"
            base, fname = cgroup_root / "memory", "memory.limit_in_bytes"
            source = "cgroup memory.limit_in_bytes"
        else:
            continue
        node = Path(rel)
        while True:
            value = _read(base / str(node).lstrip("/") / fname)
            if value and value != "max":
                try:
                    out.append((int(value), source))
                except ValueError:
                    pass
            if node == node.parent:
                break
            node = node.parent
    return out


def detect_memory(proc_root: str | os.PathLike = "/proc",
                  cgroup_root: str | os.PathLike = "/sys/fs/cgroup") -> tuple[int | None, str]:
    """The memory this process can use: the smallest of MemTotal and every hard cgroup limit on
    it, as ``(bytes, source)``; ``(None, "")`` where none can be read (macOS, Windows). Swap is
    not counted."""
    proc, root = Path(proc_root), Path(cgroup_root)
    found: list[tuple[int, str]] = []
    total = _mem_total(proc)
    if total:
        found.append((total, "MemTotal"))
    found += [(b, s) for b, s in _cgroup_limits(proc, root) if b > 0]
    if not found:
        return None, ""
    # the smallest wins; on a tie MemTotal is named (a limit no lower than RAM limits nothing)
    return min(found, key=lambda x: (x[0], x[1] != "MemTotal"))


def scratch_in_ram(path: str | os.PathLike | None,
                   mounts: str | os.PathLike = "/proc/self/mounts") -> bool:
    """True when *path* is on a tmpfs or ramfs (the longest mount point that holds it)."""
    if not path:
        return False
    text = _read(Path(mounts))
    if not text:
        return False
    try:
        target = os.path.abspath(os.path.realpath(os.fspath(path)))
    except (OSError, ValueError):
        return False
    best, best_type = "", ""
    for line in text.splitlines():
        parts = line.split()
        if len(parts) < 3:
            continue
        point = parts[1].replace("\\040", " ")
        inside = target == point or target.startswith(point.rstrip("/") + "/") or point == "/"
        if inside and len(point) >= len(best):
            best, best_type = point, parts[2]
    return best_type in ("tmpfs", "ramfs")


def _gb(n: int | float | None) -> str:
    return "?" if n is None else f"{n / _GIB:.1f} GB"


@dataclass(frozen=True)
class Resources:
    """A resolved core and memory split. Immutable; carries any warnings for logging, and
    the reasoning for ``plasvalidate plan``."""

    cores: int
    web_workers: int
    pipeline_workers: int
    pipeline_threads: int
    warnings: tuple[str, ...] = field(default_factory=tuple)
    memory_bytes: int | None = None
    memory_source: str = ""
    memory_workers: int | None = None
    notes: tuple[str, ...] = field(default_factory=tuple)

    @property
    def pipeline_cores(self) -> int:
        return max(1, self.cores - self.web_workers)

    @property
    def pipeline_cores_used(self) -> int:
        return self.pipeline_workers * self.pipeline_threads

    def summary(self) -> str:
        text = (
            f"{self.cores} core(s) -> {self.web_workers} web worker(s) + "
            f"{self.pipeline_workers} pipeline worker(s) x {self.pipeline_threads} "
            f"thread(s) (uses {self.pipeline_cores_used}/{self.pipeline_cores} pipeline core(s))"
        )
        if self.memory_bytes is not None and self.memory_workers is not None:
            text += (f"; memory {_gb(self.memory_bytes)} ({self.memory_source}) allows "
                     f"{self.memory_workers}")
        return text

    def as_dict(self) -> dict:
        return {
            "cores": self.cores,
            "web_workers": self.web_workers,
            "pipeline_cores": self.pipeline_cores,
            "pipeline_workers": self.pipeline_workers,
            "pipeline_threads": self.pipeline_threads,
            "memory_bytes": self.memory_bytes,
            "memory_source": self.memory_source,
            "memory_workers": self.memory_workers,
            "warnings": list(self.warnings),
        }


def plan(
    *,
    cores: int | None = None,
    web_workers: int | None = None,
    pipeline_workers: int | None = None,
    pipeline_threads: int | None = None,
    memory_bytes: int | None = None,
    scratch_dir: str | os.PathLike | None = None,
) -> Resources:
    """Compute the core and memory split.

    Explicit arguments win; otherwise the ``PLASVALIDATE_*`` env vars; otherwise the defaults
    (all detected cores and memory, 1 or 2 web workers by memory, one pipeline worker per
    remaining core unless memory holds fewer, 1 thread each). The invariant
    ``pipeline_workers x threads <= pipeline cores`` is enforced by clamping
    ``pipeline_workers`` down (with a warning). *memory_bytes* stands in for the machine's
    memory (tests pass it, so a 7 GB CI runner plans as the host under test would).
    """
    warnings: list[str] = []
    notes: list[str] = []

    # -- memory -------------------------------------------------------------------------
    if memory_bytes is not None:
        memory, source = int(memory_bytes), "given"
    else:
        env_gb = _env_float("PLASVALIDATE_MEMORY_GB", None)
        if env_gb is not None:
            memory, source = int(env_gb * _GIB), "PLASVALIDATE_MEMORY_GB"
        else:
            memory, source = detect_memory()
    worker_gb = _env_float("PLASVALIDATE_WORKER_MEMORY_GB", WORKER_GB) or WORKER_GB
    reserved_gb = _env_float("PLASVALIDATE_RESERVED_MEMORY_GB", RESERVED_GB) or RESERVED_GB
    in_ram = scratch_in_ram(scratch_dir)
    per_worker = worker_gb + (SCRATCH_RAM_GB if in_ram else 0.0)
    mem_workers = None
    if memory is not None:
        mem_gb = memory / _GIB
        mem_workers = max(1, math.floor((mem_gb - reserved_gb) / per_worker))
        scratch_note = (f"scratch {scratch_dir} is in RAM, so {per_worker:.1f} GB per worker"
                        if in_ram else f"{per_worker:.1f} GB per worker")
        notes.append(f"memory: {mem_gb:.1f} GB ({source}); {scratch_note} after {reserved_gb:.1f} GB "
                     f"for the system and the web tier: ({mem_gb:.1f} - {reserved_gb:.1f}) / "
                     f"{per_worker:.1f} = {(mem_gb - reserved_gb) / per_worker:.1f}, so "
                     f"{mem_workers} pipeline worker(s) fit")
        if mem_gb < reserved_gb + per_worker:
            warnings.append(f"memory ({mem_gb:.1f} GB) is less than one pipeline worker needs "
                            f"({reserved_gb + per_worker:.1f} GB); running 1")
    else:
        notes.append("memory: unknown on this system, so the worker count follows the cores")

    # -- cores and web workers ----------------------------------------------------------
    if cores is not None:
        total, cores_how = cores, "given"
    elif os.environ.get("PLASVALIDATE_CORES"):
        total, cores_how = _env_int("PLASVALIDATE_CORES", detect_cores()), "PLASVALIDATE_CORES"
    else:
        total, cores_how = detect_cores(), "detected"
    total = max(1, total)
    notes.insert(0, f"cores: {total} ({cores_how})")

    small = memory is not None and memory / _GIB < SMALL_MACHINE_GB
    if web_workers is not None:
        web, web_how = web_workers, "given"
    elif os.environ.get("PLASVALIDATE_WEB_WORKERS"):
        web = _env_int("PLASVALIDATE_WEB_WORKERS", DEFAULT_WEB_WORKERS)
        web_how = "PLASVALIDATE_WEB_WORKERS"
    else:
        web = 1 if small else DEFAULT_WEB_WORKERS
        web_how = (f"memory is under {SMALL_MACHINE_GB:g} GB" if small
                   else "the default")
    web = max(1, web)
    if web >= total:
        warnings.append(
            f"web_workers ({web}) >= cores ({total}); reserving 1 core for the pipeline"
        )
        web = max(1, total - 1)
    notes.insert(1, f"web workers: {web} ({web_how})")

    pipeline_cores = max(1, total - web)
    notes.insert(2, f"pipeline cores: {pipeline_cores} (the cores left after the web workers)")

    threads = (
        pipeline_threads if pipeline_threads is not None
        else _env_int("PLASVALIDATE_PIPELINE_THREADS", 1)
    )
    threads = max(1, threads)
    if threads > pipeline_cores:
        warnings.append(
            f"pipeline_threads ({threads}) > pipeline cores ({pipeline_cores}); clamped"
        )
        threads = pipeline_cores

    # -- pipeline workers ---------------------------------------------------------------
    explicit = pipeline_workers
    if explicit is None:
        env_workers = _env_int("PLASVALIDATE_PIPELINE_WORKERS", 0)
        explicit = env_workers if env_workers > 0 else None
    by_cores = max(1, pipeline_cores // threads)
    if explicit is not None:
        workers = max(1, explicit)
        how = "given" if pipeline_workers is not None else "PLASVALIDATE_PIPELINE_WORKERS"
        notes.append(f"pipeline workers: {workers} ({how})")
        if mem_workers is not None and workers > mem_workers:
            warnings.append(
                f"pipeline_workers ({workers}) is more than memory holds ({mem_workers}: "
                f"{_gb(memory)}, {per_worker:.1f} GB per worker after {reserved_gb:.1f} GB); "
                f"running {workers} as asked")
    else:
        workers = by_cores if mem_workers is None else min(by_cores, mem_workers)
        why = ("one per pipeline core" if mem_workers is None or by_cores <= mem_workers
               else f"memory holds {mem_workers}, fewer than the {by_cores} the cores allow")
        notes.append(f"pipeline workers: {workers} ({why})")

    if workers * threads > pipeline_cores:
        clamped = max(1, pipeline_cores // threads)
        warnings.append(
            f"pipeline_workers x threads ({workers}x{threads}={workers * threads}) "
            f"> pipeline cores ({pipeline_cores}); clamped workers to {clamped}"
        )
        workers = clamped

    return Resources(total, web, workers, threads, tuple(warnings),
                     memory_bytes=memory, memory_source=source if memory is not None else "",
                     memory_workers=mem_workers, notes=tuple(notes))
