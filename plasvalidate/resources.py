"""Core allocation - split the machine between the web tier and the pipeline.

Model::

    cores          = detected (all by default; --cores / PLASVALIDATE_CORES override)
    web_workers    = 2 by default (Gunicorn/uvicorn processes serving FastAPI)
    pipeline cores = max(1, cores - web_workers)          # "the rest"
    pipeline_workers x pipeline_threads <= pipeline cores # one worker/core, 1 thread by default

The pipeline is CPU-bound (Flye/Medaka) and barcodes are independent, so the
default gives one pipeline worker per free core with a single external-tool thread
each - maximum barcode concurrency for a batch. Trade concurrency for per-barcode
speed by raising ``pipeline_threads`` (workers are reduced to keep the invariant).

Both the web launcher and the worker launcher read one :class:`Resources` so the
split is computed exactly once.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field

# Web processes reserved when nothing says otherwise. The site's own requests are light next to
# the pipeline, so on the 8-core production server 2 web workers leave 6 barcodes running at
# once (4 left 4).
DEFAULT_WEB_WORKERS = 2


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


@dataclass(frozen=True)
class Resources:
    """A resolved core split. Immutable; carries any clamp warnings for logging."""

    cores: int
    web_workers: int
    pipeline_workers: int
    pipeline_threads: int
    warnings: tuple[str, ...] = field(default_factory=tuple)

    @property
    def pipeline_cores(self) -> int:
        return max(1, self.cores - self.web_workers)

    @property
    def pipeline_cores_used(self) -> int:
        return self.pipeline_workers * self.pipeline_threads

    def summary(self) -> str:
        return (
            f"{self.cores} core(s) -> {self.web_workers} web worker(s) + "
            f"{self.pipeline_workers} pipeline worker(s) x {self.pipeline_threads} "
            f"thread(s) (uses {self.pipeline_cores_used}/{self.pipeline_cores} pipeline core(s))"
        )

    def as_dict(self) -> dict:
        return {
            "cores": self.cores,
            "web_workers": self.web_workers,
            "pipeline_cores": self.pipeline_cores,
            "pipeline_workers": self.pipeline_workers,
            "pipeline_threads": self.pipeline_threads,
            "warnings": list(self.warnings),
        }


def plan(
    *,
    cores: int | None = None,
    web_workers: int | None = None,
    pipeline_workers: int | None = None,
    pipeline_threads: int | None = None,
) -> Resources:
    """Compute the core split.

    Explicit arguments win; otherwise the ``PLASVALIDATE_*`` env vars; otherwise the
    defaults (all detected cores, 2 web workers, one pipeline worker per remaining
    core, 1 thread each). The invariant ``pipeline_workers x threads <= pipeline
    cores`` is enforced by clamping ``pipeline_workers`` down (with a warning).
    """
    warnings: list[str] = []

    total = cores if cores is not None else _env_int("PLASVALIDATE_CORES", detect_cores())
    total = max(1, total)

    web = (
        web_workers if web_workers is not None
        else _env_int("PLASVALIDATE_WEB_WORKERS", DEFAULT_WEB_WORKERS)
    )
    web = max(1, web)
    if web >= total:
        warnings.append(
            f"web_workers ({web}) >= cores ({total}); reserving 1 core for the pipeline"
        )
        web = max(1, total - 1)

    pipeline_cores = max(1, total - web)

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

    if pipeline_workers is not None:
        workers = max(1, pipeline_workers)
    else:
        env_workers = _env_int("PLASVALIDATE_PIPELINE_WORKERS", 0)
        workers = env_workers if env_workers > 0 else max(1, pipeline_cores // threads)

    if workers * threads > pipeline_cores:
        clamped = max(1, pipeline_cores // threads)
        warnings.append(
            f"pipeline_workers x threads ({workers}x{threads}={workers * threads}) "
            f"> pipeline cores ({pipeline_cores}); clamped workers to {clamped}"
        )
        workers = clamped

    return Resources(total, web, workers, threads, tuple(warnings))
