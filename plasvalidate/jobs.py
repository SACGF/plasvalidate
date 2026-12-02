"""Job queue (RQ/Redis) + the per-barcode worker task.

Enqueuing a sample pushes one job onto Redis; a pipeline worker pops it and runs
``validation_engine.pipeline.run_barcode`` for that single barcode - isolated in a
tmpfs scratch subtree - then flushes the small deliverables to persistent disk and
writes the outcome back to the ``job`` row. This is the same per-barcode unit the
CLI ``run-barcode`` uses, now driven by the queue.
"""

from __future__ import annotations

import json
import logging
import os
import re
import shutil
import socket
import subprocess
import tempfile
import time
from pathlib import Path
from urllib.parse import urlparse

import redis
from rq import Queue

from validation_engine.samplesheet import sanitize_alias

from . import models, usage
from .config import redact_url, settings

log = logging.getLogger("plasvalidate.jobs")

_redis = redis.from_url(settings.redis_url)
queue = Queue("plasvalidate", connection=_redis)
# Lowest-priority lane for anonymous one-click sample runs. The worker listens to
# [queue, queue_low] IN THAT ORDER, and RQ drains an earlier lane before a later one, so a
# signed-in user's job is always taken before a queued sample run (a sample run already on
# the single worker still finishes; only the waiting line is reordered). Every RQ
# introspection below spans both lanes via QUEUES.
queue_low = Queue("plasvalidate-low", connection=_redis)
QUEUES = [queue, queue_low]

# An absolute server path inside an error message: a "/" that starts a token (so not the one
# in "1/2", "and/or" or "./x"), running up to whitespace, a quote, a colon, a comma or a
# bracket, and not taking a full stop that ends the sentence. A URL with a host is matched
# first and kept as it is.
_ERROR_PATH = re.compile(
    r"(?P<url>\b[A-Za-z][A-Za-z0-9+.-]*://[^\s/'\"<>][^\s'\"<>]*)"
    r"|(?<![\w./~-])/[^\s'\"`:,;()\[\]{}<>]*[^\s'\"`:,;()\[\]{}<>.]")


def public_error(msg: str | None) -> str | None:
    """A stored job error as someone other than an administrator may see it.

    Job errors are stored as ``"<ExceptionType>: <message>"`` and the message often names a
    server path (``Malformed FASTQ header in /var/lib/plasvalidate/user/1/uploads/...``, a
    tool's stderr, ``No space left on device: '/var/...'``), which shows the data layout,
    internal user ids and upload tokens to whoever opens a shared report. Every absolute
    path becomes ``<path>``; the rest of the text, which says what went wrong, is kept. The
    full text stays in the job row, the log and the admin views."""
    if not msg:
        return msg
    return _ERROR_PATH.sub(lambda m: m.group("url") or "<path>", msg)


# What a stored job error means, for someone who isn't an administrator: matched on the
# error's own words (lower case), most specific first. (headline, advice)
_ERROR_HELP = (
    # before "stalled", which "isn't installed" holds
    (("isn't installed, and this server is offline",),
     "This server is offline and lacks the Medaka model these reads need",
     "The server's administrator can install it with validation-engine models fetch."),
    (("jobtimeoutexception", "maximum timeout"),
     "It ran longer than the 4-hour limit for one sample",
     "Very long or repeat-rich plasmids can take hours. Run it with fewer reads (a lower depth "
     "configuration), or get in touch."),
    (("stalled",),
     "It stopped making progress and was stopped",
     "Requeue it. If it stalls again, get in touch with the report link."),
    (("worker lost",),
     "The server stopped while it was running (a restart or an update)",
     "Nothing is wrong with your reads: requeue it."),
    (("no space left", "errno 28"),
     "The server ran out of storage while it was running",
     "Try again later, or get in touch."),
    (("memoryerror", "cannot allocate memory", "out of memory", "killed"),
     "It ran out of memory",
     "Requeue it. If it happens again, get in touch with the report link."),
    (("fastqformaterror", "malformed fastq", "truncated fastq", "badgzipfile",
      "compressed file ended", "not a gzipped file", "invalid gzip"),
     "A read file is damaged or isn't a FASTQ",
     "Export the reads from MinKNOW or Dorado again and upload them again."),
    (("no reads", "too few reads", "no fastq", "not enough reads"),
     "There were too few reads to work with",
     "Check that the barcode received reads; a sample needs at least a few hundred reads "
     "of its plasmid."),
    (("force-killed",),
     "It was stopped by the run's owner",
     "Requeue it to run it again."),
)


def explain_error(msg: str | None) -> dict | None:
    """A job error in plain words: ``{"headline", "advice"}``, the raw text (paths hidden,
    :func:`public_error`) kept for the details. None without an error."""
    if not msg:
        return None
    low = msg.lower()
    for keys, headline, advice in _ERROR_HELP:
        if any(k in low for k in keys):
            return {"headline": headline, "advice": advice}
    return {"headline": "The pipeline stopped with an error",
            "advice": "Requeue it. If it fails again, get in touch with the report link."}


# Pipelines take minutes (Flye + Medaka); give jobs plenty of headroom. The largest repeat
# plasmid we have (22 kb, ELP p12) took 3 h 14 min on one thread, so 4 h, not 2.
JOB_TIMEOUT = int(os.environ.get("PLASVALIDATE_JOB_TIMEOUT", str(4 * 3600)))

# Watchdog: a RUNNING job with no scratch-subtree file activity for this long is
# considered hung - it's force-stopped and marked errored. A RUNNING job whose RQ job
# has vanished (worker crashed/lost) is errored after a short grace instead.
#
# It must never be the first to stop a step that runs within its own timeout, or a slow step
# errors the whole job with no deliverables instead of ending the way the step's timeout
# would (an unannotated WARN, a Flye timeout). A step can write nothing for its whole run:
# pLannotate gets 5 minutes, then one retry of up to 25 (ANNOTATE_BUDGET), and Flye up to the
# portal's 30 minute cap. So the limit is the longest of those plus 10 minutes. A real hang
# is still caught, later; the 4 h job timeout bounds the lot.
ANNOTATE_BUDGET = 30 * 60
STALL_TIMEOUT = int(os.environ.get("PLASVALIDATE_STALL_TIMEOUT", str(40 * 60)))
LOST_GRACE = int(os.environ.get("PLASVALIDATE_LOST_GRACE", "90"))
# what a comparison the watchdog finds without a worker is ended with
_LOST_COMPARISON = "the worker running this comparison was lost; start it again (auto-reaped)"
# A queued job that looks orphaned is looked at again after this long before it is requeued.
ORPHAN_RECHECK_SECONDS = 0.5


def queue_available() -> bool:
    """True if the Redis broker is reachable (so we can fail fast with a message)."""
    try:
        return bool(_redis.ping())
    except Exception:
        return False


def uploads_paused() -> bool:
    """True while a redeploy refuses new uploads (scripts/redeploy.sh, 'plasvalidate uploads
    pause'). Fails open: a broker blip must not stop uploads."""
    from .queue_drain import UPLOADS_PAUSED_KEY
    try:
        return bool(_redis.exists(UPLOADS_PAUSED_KEY))
    except Exception:
        return False


def ensure_redis(timeout: float = 6.0) -> bool:
    """Make sure Redis is reachable; if it's down and the broker is LOCAL, start
    ``redis-server`` (detached, no on-disk persistence) and wait for it to come up.

    Returns True if Redis is reachable afterwards. Only auto-starts a *local* broker -
    a remote REDIS_URL is left alone (start it there). No-op if already up.
    """
    if queue_available():
        return True

    host = (urlparse(settings.redis_url).hostname or "localhost").lower()
    if host not in ("localhost", "127.0.0.1", "::1", ""):
        log.warning("Redis not reachable at %s - it's not local, start it there.", redact_url(settings.redis_url))
        return False

    exe = shutil.which("redis-server")
    if not exe:
        log.warning("Redis not running and 'redis-server' is not on PATH - install it "
                    "(e.g. `sudo apt install redis-server`) or start it manually.")
        return False

    port = urlparse(settings.redis_url).port or 6379
    # Listen on loopback only, never on every interface: the queue's jobs run as this user.
    bind = "::1" if host == "::1" else "127.0.0.1"
    # Loud, because it matters on a server: this broker keeps nothing on disk, and under
    # systemd it lives in the service's cgroup, so every restart empties the queue. The
    # watchdog re-queues lost QUEUED jobs, but a RUNNING one is lost with its worker.
    log.warning("Redis not running - starting a private redis-server on port %d WITHOUT "
                "persistence: every job in the queue is lost whenever it stops, a service "
                "restart included. For a public server run a system redis-server with "
                "persistence (and set REDIS_URL) instead.", port)
    try:
        subprocess.Popen(
            [exe, "--bind", bind, "--port", str(port), "--save", "", "--appendonly", "no"],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            start_new_session=True,      # detach: survives the portal, immune to its Ctrl+C
        )
    except OSError as exc:
        log.warning("could not start redis-server: %s", exc)
        return False

    deadline = time.time() + timeout
    while time.time() < deadline:
        if queue_available():
            log.info("Redis is up on port %d.", port)
            return True
        time.sleep(0.15)
    log.warning("started redis-server but it didn't become reachable within %.0fs.", timeout)
    return False


def enqueue_sample(sample_id: int, job_id: str | None = None, *, low_priority: bool = False) -> str:
    """Queue one barcode's pipeline job. Returns the RQ job id.

    A precomputed *job_id* lets the caller persist the DB row's ``rq_id`` in the SAME commit
    as ``status='queued'`` (before enqueue), so a worker can never pop a job whose DB rq_id
    is not yet set -- closing the launch race at the source. ``low_priority`` routes the job
    to the ``plasvalidate-low`` lane (anonymous sample runs), so signed-in work is always
    dequeued first."""
    q = queue_low if low_priority else queue
    job = q.enqueue(run_sample_job, sample_id, job_timeout=JOB_TIMEOUT, job_id=job_id)
    return job.id


def enqueue_reference_validation(validation_id: int, *, low_priority: bool = False) -> str:
    """Queue an on-demand reference validation. Returns the RQ job id. ``low_priority``
    routes it to the sample lane (a no-login run's), behind signed-in users' work."""
    q = queue_low if low_priority else queue
    job = q.enqueue(run_reference_validation, validation_id, job_timeout=JOB_TIMEOUT)
    return job.id


def queue_positions() -> dict:
    """Map each QUEUED RQ job id to its 1-based place in the waiting line, spanning both
    lanes in dequeue order (normal lane first, then the low-priority sample lane). Running
    jobs aren't included -- they've already left the queue. Empty dict if the broker is down."""
    pos: dict = {}
    try:
        i = 1
        for q in QUEUES:
            for jid in q.job_ids:
                pos[jid] = i
                i += 1
    except Exception:
        return {}
    return pos


# --- anonymous sample-run flood guard (one active demo run per client IP) --------------
_SAMPLE_GUARD_TTL = JOB_TIMEOUT   # a slot auto-frees after the run's max lifetime


def sample_run_guard(ip: str) -> tuple[bool, "str | None"]:
    """Atomically reserve the one-sample-run-at-a-time slot for *ip*.

    Returns ``(acquired, existing_public_id)``. ``acquired`` True means the caller may start a
    sample run and must then call :func:`store_sample_run`. False means one is already in
    flight for this IP; ``existing_public_id`` is its report token (or None if it hasn't been
    stored yet). Fails OPEN (acquired True) if Redis is unreachable -- a broker blip must not
    break the public demo."""
    key = f"pv:sample:{ip}"
    try:
        if _redis.set(key, "1", nx=True, ex=_SAMPLE_GUARD_TTL):
            return True, None
        v = _redis.get(key)
        pid = v.decode() if isinstance(v, (bytes, bytearray)) else v
        return False, (pid if pid and pid != "1" else None)
    except Exception:
        return True, None


def store_sample_run(ip: str, public_id: str) -> None:
    """Record the report token for this IP's active sample run, so a repeat click within the
    window is redirected to the same report instead of queuing another."""
    try:
        _redis.set(f"pv:sample:{ip}", public_id, ex=_SAMPLE_GUARD_TTL)
    except Exception:
        pass


def peek_sample_run(ip: str) -> "str | None":
    """What *ip*'s anonymous-run slot holds (the stored /r/ path), without claiming it."""
    try:
        v = _redis.get(f"pv:sample:{ip}")
    except Exception:
        return None
    v = v.decode() if isinstance(v, (bytes, bytearray)) else v
    return v if v and v != "1" else None


def release_sample_run(ip: str) -> None:
    """Free *ip*'s anonymous-run slot (its run finished, or starting it failed)."""
    try:
        _redis.delete(f"pv:sample:{ip}")
    except Exception:
        pass


def cancel_job(rq_id: str | None) -> None:
    """Best-effort cancel + delete of a queued RQ job.

    No-op if it's already started, gone, or the broker is unreachable. Combined with
    the worker's status guard, this makes Clear/Requeue safe.
    """
    if not rq_id:
        return
    try:
        from rq.job import Job as RQJob
        rjob = RQJob.fetch(rq_id, connection=_redis)
        rjob.cancel()
        rjob.delete()
    except Exception:
        pass


def _worker_name() -> str:
    return f"{socket.gethostname()}:{os.getpid()}"


def _current_rq_id() -> str | None:
    """This worker's own RQ job id (authoritative, available immediately), or None when
    not running inside an RQ worker (e.g. synchronous tests). Used to detect a Clear/
    force-kill/requeue that lands mid-run without depending on when _launch commits rq_id
    -- reading job.rq_id at start races that commit and could discard a good result."""
    try:
        from rq import get_current_job
        job = get_current_job()
        return job.id if job is not None else None
    except Exception:
        return None


def _still_ours(db, job_pk, owned_rq) -> bool:
    """True if the job is still THIS invocation's RUNNING job -- not cleared/force-killed/
    requeued out from under us mid-run. The caller must first make the session see the
    committed row (db.expire/rollback). ``job_pk`` None means RUNNING was never committed
    (a genuine early failure, safe to record); ``owned_rq`` None (no RQ, e.g. sync tests)
    falls back to a status-only check."""
    if job_pk is None:
        return True
    cur = db.get(models.Job, job_pk)
    if cur is None or cur.status != models.JOB_RUNNING:
        return False
    return owned_rq is None or cur.rq_id == owned_rq


def _gzip_input_reads(raw_dir: Path) -> None:
    """Compress a barcode's persistent raw FASTQ in place to reclaim disk. Called only
    after the report is ready, so it never delays readiness; the pipeline reads ``.gz``
    transparently if the barcode is ever re-run."""
    from validation_engine.fastq import gzip_open
    if not raw_dir.is_dir():
        return
    for f in sorted(raw_dir.glob("*")):
        name = f.name
        if not f.is_file() or name.endswith(".gz") or not (name.endswith(".fastq") or name.endswith(".fq")):
            continue
        gz = f.with_name(name + ".gz")
        with open(f, "rb") as fin, gzip_open(gz, "wb", compresslevel=4) as fout:
            shutil.copyfileobj(fin, fout, 1024 * 1024)
        f.unlink()


def _reap_scratch(subtree: Path) -> None:
    """Delete a finished barcode's scratch tree - plus any multi-size candidate siblings
    (``{barcode}__size{N}``) - now that its deliverables and baked report are safely on
    persistent disk. Scratch is transient tmpfs/RAM working space: a completed job serves
    the baked static report, so nothing reads the subtree afterwards, and holding it just
    accumulates RAM (one full intermediate tree per barcode). Best-effort and never raises -
    a leftover tree is harmless (it's wiped at the start of the next run of the barcode, and
    sweep_idle_scratch removes one left idle). On failure it is called after the partial
    report is baked; the watchdog calls it for a job it reaps."""
    try:
        base = Path(subtree)
        parent, prefix = base.parent, base.name + "__size"
        shutil.rmtree(base, ignore_errors=True)
        if parent.is_dir():
            for sib in parent.iterdir():
                if sib.name.startswith(prefix):
                    shutil.rmtree(sib, ignore_errors=True)
    except Exception:
        log.warning("scratch reap failed for %s (non-fatal)", subtree)


# (and each read's alignment to the delivered sequence, read_alignments.SUFFIX: ~0.1 MB, so
# a design given after the run, or Compare, measures any insertion or deletion, #7; and the
# linearisation at a cut site, only made with one, #43)
_SUPPORT_KEPT = ("base_support.tsv", "homopolymers.tsv", "indel_runs.tsv",
                 "read_alignments.tsv.gz", "linearisation.tsv")


def _keep_support(subtree: Path, barcode: str, deliv: Path) -> None:
    """Keep the per-base read support beside the deliverables, in ``support/`` (not a
    download: an export zips only the files at the top). The scratch subtree is reaped after
    the run, and a reference validation afterwards needs these to say how many reads carry
    each version of a difference. They go with the deliverables, so they count in the owner's
    disk use and are removed with the run's results."""
    kept = [subtree / "13_support" / f"{barcode}.{name}" for name in _SUPPORT_KEPT]
    # and the unexplained plasmid-length reads, for the run-level source check
    kept += [subtree / "14_heterogeneity" / f"{barcode}.unexplained.{ext}"
             for ext in ("fasta.gz", "json")]
    # and the design's features its check used, for comparing two clones (compare.py)
    kept.append(subtree / "12_variants" / f"{barcode}.design_features.json")
    for f in kept:
        if f.is_file():
            (deliv / "support").mkdir(parents=True, exist_ok=True)
            shutil.copyfile(f, deliv / "support" / f.name)


SECOND_SUFFIX = ".second_plasmid.fasta"


def _keep_second(subtree: Path, sample: "models.Sample", deliv: Path) -> None:
    """Keep the second plasmid assembled from the reads the delivered one leaves (1.2 #42)
    as ``<alias>.second_plasmid.fasta``, a download beside the deliverables, and its summary
    row in ``support/`` for the run-level check. An earlier run's are removed first."""
    from validation_engine.steps import second_plasmid
    for old in deliv.glob(f"*{SECOND_SUFFIX}"):
        old.unlink()
    (deliv / "support" / second_plasmid.SUMMARY_FILENAME).unlink(missing_ok=True)
    folder = subtree / "16_second"
    fa = folder / f"{sample.barcode}{second_plasmid.SUFFIX}.fasta"
    summary = folder / second_plasmid.SUMMARY_FILENAME
    if fa.is_file():
        stem = sanitize_alias(sample.alias) or sample.barcode
        shutil.copyfile(fa, deliv / f"{stem}{SECOND_SUFFIX}")
    if summary.is_file():
        (deliv / "support").mkdir(parents=True, exist_ok=True)
        shutil.copyfile(summary, deliv / "support" / summary.name)


VERSION_SUFFIX = ".second_version.fasta"


def _keep_second_version(subtree: Path, deliv: Path) -> None:
    """Keep the second-version summary (1.3.4: the sites, the reads used, the share, and why
    none was delivered) in ``support/``, for the run page and the export zip; the FASTA,
    ``<alias>.second_version.fasta``, is the exporter's. An earlier run's goes first."""
    from validation_engine.steps import second_version
    (deliv / "support" / second_version.SUMMARY_FILENAME).unlink(missing_ok=True)
    summary = subtree / "16_second" / second_version.SUMMARY_FILENAME
    if summary.is_file():
        (deliv / "support").mkdir(parents=True, exist_ok=True)
        shutil.copyfile(summary, deliv / "support" / summary.name)


def _support_for(sample: "models.Sample", assembly_path: Path):
    """``(support rows, run-length counts, features)`` kept for *sample*, each empty when
    missing. The rows are used by the engine only if they were made on this sequence. The
    counts measure any other stretch from the kept read alignments, when there are any
    (read_alignments.ReadRuns; a sample run before they were kept has none)."""
    import csv
    import tempfile

    from validation_engine.read_alignments import ReadRuns, path_for
    from validation_engine.reference_support import read_runs
    from validation_engine.steps.variants import load_features

    from . import references as references_mod

    deliv = assembly_path.parent
    # kept beside the deliverables, or still in the run's scratch folder
    folders = [deliv / "support"]
    if sample.job is not None and sample.job.subtree_path:
        folders.append(Path(sample.job.subtree_path) / "13_support")
    sup = next((f for f in folders if (f / f"{sample.barcode}.base_support.tsv").is_file()),
               folders[0])
    rows = None
    track = sup / f"{sample.barcode}.base_support.tsv"
    if track.is_file():
        with open(track, encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
    runs = ReadRuns(path=path_for(sup, sample.barcode),
                    seq=references_mod.load_seq(assembly_path) or "")
    for name in ("homopolymers.tsv", "indel_runs.tsv"):
        runs.update(read_runs(sup / f"{sample.barcode}.{name}"))
    features = []
    csvs = sorted(deliv.glob("*.annotations.csv"))
    if csvs:
        # load_features reads pLannotate's own file name (<barcode>_pLann.csv)
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copyfile(csvs[0], Path(tmp) / f"{sample.barcode}_pLann.csv")
            features = load_features(Path(tmp), sample.barcode)
    return rows, runs, features


_FINISHED = (models.JOB_DONE, models.JOB_ERROR)
# A blank well's verdict before the run-level check judges it (run_crosscheck)
CONTROL_WAITING = ("negative control: judged once every sample of the run has finished, by "
                   "matching its reads against the run's plasmids")
CONTROL_UNCHECKED = ("negative control: not judged, because the cross-check is off for this run "
                     "and a blank is judged by matching its reads against the run's plasmids")
_SECOND_PLASMID_REASONS = ("not a single plasmid", "possible second plasmid")


def _short_source(src, names: dict, *, full: bool = False) -> str:
    """"barcode24 (pUC-GFP) 31%", or for a group of plasmids the reads can't tell apart "one
    of 5 too alike to tell apart (barcode39, barcode64, barcode67, barcode68 or barcode70) 71%"
    (*full*: every member)."""
    from validation_engine.crosscheck import group_name
    if len(src.barcodes) == 1:
        bc = src.barcodes[0]
        who = f"{bc} ({names[bc]})" if names.get(bc) and names[bc] != bc else bc
    elif len(src.barcodes) <= 4:
        who = group_name(src.barcodes) + (" (too alike for the reads to tell apart)"
                                          if full else "")
    else:
        members = ", ".join(src.barcodes) if full else group_name(src.barcodes)
        who = f"one of {len(src.barcodes)} too alike to tell apart ({members})"
    return f"{who} {src.share * 100:.0f}%"


def run_crosscheck(db, run_id: int) -> bool:
    """Once every sample of the run has finished, name where each sample's second plasmid
    comes from among the run's other plasmids (validation_engine.crosscheck), which of them
    an assembled second plasmid is, and judge each blank well against the run; store the
    labels on each sample (and a blank's verdict on its job). Returns whether it ran.
    Idempotent: two samples finishing together may both run it, with the same result."""
    import statistics

    from validation_engine import crosscheck
    from validation_engine.steps import second_plasmid

    db.expire_all()
    run = db.get(models.Run, run_id)
    if run is None or not run.crosscheck or not run.samples:
        return False
    if any(s.job is None or s.job.status not in _FINISHED for s in run.samples):
        return False
    plasmids, loaded = [], []
    seconds: dict[str, str] = {}
    second_rows: dict[str, tuple[dict, str]] = {}
    for s in run.samples:
        if s.job.status != models.JOB_DONE or not s.job.deliverables_path:
            continue
        deliv = Path(s.job.deliverables_path)
        fa = next(iter(sorted(deliv.glob("*.final.fasta"))), None)
        seq = _fasta_seq(fa)
        smp = crosscheck.load_sample(deliv / "support", s.barcode, seq)
        plasmids.append((s, smp or crosscheck.Sample(s.barcode, seq, [])))
        if smp is not None:
            loaded.append((s, smp))
        fa2 = next(iter(sorted(deliv.glob(f"*{SECOND_SUFFIX}"))), None)
        if fa2 is not None and _fasta_seq(fa2):
            seconds[s.barcode] = _fasta_seq(fa2)
        row = second_plasmid.read_summary(
            deliv / "support" / second_plasmid.SUMMARY_FILENAME).get(s.barcode)
        if row:
            second_rows[s.barcode] = (row, fa2.name if fa2 is not None else "")
    if not plasmids:
        return False
    results = crosscheck.match([smp for _, smp in loaded]) if loaded else {}
    same = crosscheck.same_plasmids([smp for _, smp in plasmids])
    group_of = {bc: g for g in crosscheck.same_groups(same) for bc in g[0]}
    length_of = {smp.barcode: len(smp.plasmid) for _, smp in plasmids if smp.plasmid}

    def group_label(bc):
        members, diffs = group_of[bc]
        # the identity from the group's shortest plasmid: the lowest for its most bases
        return _same_group_label(members, diffs,
                                 min(length_of.get(b, 0) for b in members) or None)
    delivered = [smp for _, smp in plasmids if smp.plasmid]
    second_match = crosscheck.second_matches(delivered, seconds) if seconds else {}
    # a blank's stray reads are weighed against a typical sample's plasmid-length reads
    informative = [smp.informative for _, smp in loaded if not smp.control and smp.informative]
    typical = statistics.median(informative) if informative else None
    names = {s.barcode: s.alias for s in run.samples if s.alias}
    best = _best_clones(run, plasmids, results)
    for s, smp in plasmids:
        r = results.get(s.barcode) or crosscheck.Result(s.barcode)
        mixes = [x for x in r.sources if x.level == "mix"]     # 2% or more (crosscheck.py)
        flagged = any(k in (s.job.verdict_reason or "") for k in _SECOND_PLASMID_REASONS)
        # The other samples are stored by barcode (sources, same); the words naming them
        # are made from those with the names they have now (crosscheck_named), so stored
        # text is only a fallback and a renamed sample is never shown by its old name.
        label = {
            "mix_share": round(sum(x.share for x in mixes), 4),
            "sources": [{"barcodes": list(x.barcodes), "reads": x.reads, "share": x.share,
                         "level": x.level} for x in r.sources],
            "unmatched": flagged and not mixes,
            "reads_checked": r.reads_checked, "bleed_cut": r.bleed_cut,
            "same": [list(p) for p in same.get(s.barcode) or []],
            "plasmid_length": length_of.get(s.barcode),       # the identity in the SAME words
            "same_group": group_label(s.barcode) if s.barcode in group_of else None}
        if smp.control:
            label["control"] = {"reads_long": smp.informative, "typical": typical,
                                "ecoli": smp.ecoli}
            verdict, note = crosscheck.control_verdict(smp.informative, r.sources, typical,
                                                       names, smp.ecoli)
            s.job.verdict, s.job.verdict_reason = verdict, (note if verdict != "PASS" else None)
        if s.barcode in second_rows:
            row, fname = second_rows[s.barcode]
            m = second_match.get(s.barcode)
            label["second"] = {
                "row": {k: row.get(k, "") for k in ("status", "length", "design",
                                                    "design_differences", "verdict")},
                "match": list(m) if m else None,
                "url": f"/samples/{s.id}/download/second" if s.barcode in seconds else None,
                "file": fname or None}
        if s.id in best:
            label["best"] = best[s.id]
        s.crosscheck = json.dumps(crosscheck_named(label, names))
    db.commit()
    return True


def _best_clones(run, plasmids, results) -> dict:
    """compare.best_clones for the run, leaving out every clone that carries another plasmid
    (#34). Best-effort: the other labels are stored whatever happens here."""
    from validation_engine import crosscheck

    from . import compare
    mixed = set()
    for s, _smp in plasmids:
        r = results.get(s.barcode) or crosscheck.Result(s.barcode)
        if (any(x.level == "mix" for x in r.sources)
                or any(k in (s.job.verdict_reason or "") for k in _SECOND_PLASMID_REASONS)):
            mixed.add(s.id)
    try:
        return compare.best_clones([s for s, _ in plasmids], excluded=mixed)
    except Exception:
        log.warning("best clones for run %s not found (non-fatal)", run.id, exc_info=True)
        return {}


def _fasta_seq(path: Path | None) -> str:
    if path is None or not path.is_file():
        return ""
    return "".join(ln.strip() for ln in path.read_text(encoding="utf-8").splitlines()
                   if not ln.startswith(">")).upper()


def crosscheck_named(label: dict, names: dict) -> dict:
    """A sample's stored run-level labels with the words that name other samples (re)made
    from their barcodes and *names* (barcode -> display name, as they are now). A label
    stored before the barcodes were (no "same" pairs) keeps its stored same-plasmid words."""
    from validation_engine import crosscheck
    from validation_engine.steps import second_plasmid
    out = dict(label)
    srcs = [crosscheck.Source(tuple(x["barcodes"]), x.get("reads", 0), x["share"], x["level"])
            for x in label.get("sources") or []]
    control = label.get("control")
    if control:
        # a blank has no plasmid of its own: what its reads match is its verdict, not a mix
        verdict, note = crosscheck.control_verdict(control.get("reads_long") or 0, srcs,
                                                   control.get("typical"), names,
                                                   control.get("ecoli") or 0)
        out["lines"] = [{"text": note[:1].upper() + note[1:], "level": "control"}]
        out["control_text"], out["control_verdict"] = note, verdict
        out["second_plasmid"] = None
        out["mixes"] = []
        return out
    mixes = [x for x in srcs if x.level == "mix"]
    unmatched = label.get("unmatched")
    if unmatched is None:                       # stored before the flag: read it off the lines
        unmatched = any(ln.get("level") == "none" for ln in label.get("lines") or [])
    out["lines"] = [{"text": crosscheck.describe(x, names), "level": x.level} for x in mixes]
    if unmatched:
        out["lines"].append({"text": "The second plasmid doesn't match any other sample in "
                                     "this run", "level": "none"})
    second = label.get("second")
    if second:
        m = second.get("match")
        text = second_plasmid.describe(second.get("row"), tuple(m) if m else None, names)
        if text:
            out["second_text"] = text
            out["lines"].append({"text": text[:1].upper() + text[1:], "level": "second",
                                 "url": second.get("url"), "file": second.get("file")})
    out["second_plasmid"] = ", ".join(_short_source(x, names) for x in mixes) or None
    out["mixes"] = [{"name": _short_source(x, names, full=True), "share": x.share}
                    for x in mixes]
    if "same" in label:
        out["same_text"] = (crosscheck.describe_same([tuple(p) for p in label["same"]], names,
                                                     label.get("plasmid_length"))
                            if label["same"] else None)
    return out


def _same_group_label(members: tuple, diffs: int, length: int | None = None) -> str:
    """"barcode11 and barcode21 have 99.92% identity (6,356/6,361 bp): possibly the same
    plasmid, or a mix-up between wells", with "at least" for a group of three or more (*diffs*
    is the most any two of them differ by, *length* the shortest plasmid's), and "barcode11 and
    barcode21 have 100% identity (6,361/6,361 bp)" when no base differs (1.3.5, Ashi). Without
    the length (a label stored before 1.2.2), the words before 1.3.5."""
    from validation_engine import crosscheck
    bcs = list(members)
    who = (", ".join(bcs[:-1]) + " and " + bcs[-1]) if len(bcs) <= 5 else \
        (", ".join(bcs[:4]) + f" and {len(bcs) - 4} more")
    said = crosscheck.identity_bp(diffs, length, at_least=len(bcs) > 2)
    if said:
        return f"{who} have {said}" + (f": {crosscheck.SAME_MEANING}" if diffs else "")
    if diffs == 0:
        return f"{who} have identical plasmids"
    pct = crosscheck.identity(diffs, length)
    if len(bcs) > 2:
        how = f"differ by up to {crosscheck.bases(diffs)}" + (
            f" (at least {pct} identical)" if pct else "")
    else:
        how = f"differ by only {crosscheck.bases(diffs)}" + (f" ({pct} identical)" if pct else "")
    return f"{who} {how}: {crosscheck.SAME_MEANING}"


# -- a design's map on the References page (#33) ------------------------------------------
# Its features are kept beside its FASTA, made once: a GenBank design's own, or pLannotate's
# (6-9 s, in the low lane, never in a page request). A pending marker stops a second queue.
DESIGN_MAP_SUFFIX = ".map.json"
DESIGN_MAP_PENDING_S = 600


def design_map_path(ref: "models.Reference") -> Path:
    return Path(ref.full_path).with_name(Path(ref.full_path).stem + DESIGN_MAP_SUFFIX)


def design_map(ref: "models.Reference") -> dict | None:
    """``{"features": [...], "source": "GenBank" | "pLannotate"}`` when made, else None (a
    GenBank design's is made here and now: reading its own features takes no time)."""
    path = design_map_path(ref)
    genbank = bool(ref.genbank_path and Path(ref.genbank_path).is_file())
    try:
        kept = json.loads(path.read_text(encoding="utf-8"))
        # never another design's, kept before; a GenBank design's own features over any other
        if kept.get("sha") == _design_sha(ref) and (kept.get("source") == "GenBank") == genbank:
            return kept
    except (OSError, ValueError, AttributeError):
        pass
    if genbank:
        from validation_engine.design_features import genbank_features
        feats = next(iter(genbank_features(Path(ref.genbank_path)).values()), [])
        return _keep_design_map(ref, feats, "GenBank")
    return None


def _design_sha(ref: "models.Reference") -> str:
    import hashlib

    from . import references as references_mod
    return hashlib.sha256(references_mod.load_seq(ref.full_path).encode()).hexdigest()[:16]


def _keep_design_map(ref: "models.Reference", feats, source: str) -> dict:
    path = design_map_path(ref)
    out = {"features": [list(f) for f in feats or ()], "source": source, "sha": _design_sha(ref)}
    try:
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(out), encoding="utf-8")
        tmp.replace(path)
    except OSError as exc:
        log.warning("design map not kept: %s", exc)
    path.with_suffix(".pending").unlink(missing_ok=True)
    return out


def request_design_map(ref: "models.Reference") -> str:
    """Queue the design's annotation unless it is made or already queued: "ready", "queued"
    or "failed" (the queue is down)."""
    if design_map(ref) is not None:
        return "ready"
    pending = design_map_path(ref).with_suffix(".pending")
    try:
        if time.time() - pending.stat().st_mtime < DESIGN_MAP_PENDING_S:
            return "queued"
    except OSError:
        pass
    try:
        pending.write_text(str(time.time()), encoding="utf-8")
        queue_low.enqueue(annotate_design_job, ref.id, job_timeout=DESIGN_MAP_PENDING_S)
    except Exception:
        log.warning("design map for reference %s not queued", ref.id, exc_info=True)
        pending.unlink(missing_ok=True)
        return "failed"
    return "queued"


def annotate_design_job(ref_id: int) -> str:
    """The worker's side of request_design_map: pLannotate on the design, through the
    samples' annotation cache, kept as its map."""
    from .db import SessionLocal

    db = SessionLocal()
    try:
        ref = db.get(models.Reference, ref_id)
        if ref is None:
            return "gone"
        if design_map(ref) is not None:
            return "done"
        from validation_engine import annotate_cache as _ac
        from validation_engine.config import PipelineConfig
        from validation_engine.design_features import DesignAnnotator

        from . import references as references_mod
        cfg = PipelineConfig()
        _set_annotate_cache(cfg, ref.ref_set.owner_id if ref.ref_set else None)
        with tempfile.TemporaryDirectory(prefix="pv-design-map-") as tmp:
            feats = DesignAnnotator(cache=_ac.from_config(cfg), out_dir=Path(tmp),
                                    threads=settings.resources.pipeline_threads)(
                ref.name, references_mod.load_seq(ref.full_path))
        _keep_design_map(ref, feats, "pLannotate")
        return "done"
    finally:
        db.close()


def enqueue_crosscheck(run_id: int) -> str:
    """Queue the run-level labels on their own (after samples were removed from a finished
    run, when no sample job will finish to trigger them). Low lane: seconds of work."""
    return queue_low.enqueue(run_crosscheck_job, run_id, job_timeout=900).id


def run_crosscheck_job(run_id: int) -> str:
    from .db import SessionLocal

    db = SessionLocal()
    try:
        return "done" if run_crosscheck(db, run_id) else "skipped"
    finally:
        db.close()


def _after_sample(db, run_id: int) -> None:
    """A sample has finished: the run-level checks that wait for the whole run. Best-effort,
    never fails the (finished) sample."""
    try:
        run_crosscheck(db, run_id)
    except Exception:
        db.rollback()
        log.warning("second-plasmid source check for run %s failed (non-fatal)", run_id,
                    exc_info=True)
    try:
        from . import mail
        mail.run_finished(db, run_id)        # "email me when it finishes", if asked for
    except Exception:
        db.rollback()
        log.warning("run-finished mail for run %s failed (non-fatal)", run_id, exc_info=True)


def _flush_deliverables(subtree: Path, sample: "models.Sample", sheet: Path | None,
                        verdict: str | None = None) -> Path:
    """Copy the durable deliverables out of the tmpfs subtree to persistent disk.

    Reuses the engine's exporter (alias-named final FASTA + annotations), adds the
    VCF and QC summary if present, and bakes a static self-contained report.
    """
    from validation_engine import export as export_mod
    from . import reporting

    deliv = settings.user_deliverables_dir(sample.run.owner_id) / f"run{sample.run_id}" / sample.barcode
    deliv.mkdir(parents=True, exist_ok=True)

    # an earlier run's second version goes first (its alias may have changed): the exporter
    # writes this run's, when it has one
    for old in deliv.glob(f"*{VERSION_SUFFIX}"):
        old.unlink()
    # alias-named final.fasta + annotations (.gbk/.csv/.plasmid_map.html) + provenance.json
    res = export_mod.export_barcode(subtree, sample.barcode, sample.alias, deliv,
                                    verdict=verdict)
    if res.status == "no_assembly":        # nothing assembled: what produced it, still
        export_mod.copy_provenance(subtree, sample.barcode, deliv,
                                   sanitize_alias(sample.alias) or sample.barcode)

    # variant calls, if a reference was supplied
    vcf = subtree / "12_variants" / f"{sample.barcode}.vcf"
    if vcf.exists():
        # Sanitise the user-editable alias before it becomes a filename (matches the
        # engine exporter and the download route's _alias_stem, so an alias with a space
        # produces the same name on both sides and can't escape the deliverables dir).
        stem = sanitize_alias(sample.alias) or sample.barcode
        shutil.copyfile(vcf, deliv / f"{stem}.variants.vcf")

    # QC summary row (the alias cell made safe to open in a spreadsheet)
    qc = subtree / "qc_summary.tsv"
    if qc.exists():
        _export_qc_summary(qc, deliv / "qc_summary.tsv")
        try:                                   # the same record as JSON (qc_json.py)
            from . import qc_json
            qc_json.write(deliv, qc, sample.barcode)
        except Exception as exc:
            log.warning("qc.json for %s not written: %s", sample.barcode, exc)

    # each primer pair's insert, as a table (the FASTA is the exporter's)
    ins = subtree / "12b_inserts" / "insert_summary.tsv"
    if ins.exists():
        _export_qc_summary(ins, deliv / "inserts.tsv")

    _keep_support(subtree, sample.barcode, deliv)
    _keep_second(subtree, sample, deliv)
    _keep_second_version(subtree, deliv)

    # baked, self-contained report (works after the scratch subtree is reaped)
    try:
        data = reporting.extract(subtree, sample.barcode, sheet)
        reporting.add_download_urls(data, sample.id)
        (deliv / "report.html").write_text(reporting.build_static(data), encoding="utf-8")
    except Exception as exc:  # a report failure shouldn't lose the other deliverables
        log.warning("report bake failed for %s: %s", sample.barcode, exc)

    return deliv


# A cell a spreadsheet reads as a formula. (An alias never starts with a tab or CR: it is
# stripped wherever it is set.)
_FORMULA_START = ("=", "+", "-", "@")


def _export_qc_summary(src: Path, dest: Path) -> None:
    """Copy the engine's ``qc_summary.tsv`` into the deliverables, with a ``'`` put in front
    of an alias that a spreadsheet would run as a formula (``=HYPERLINK(...)``). The alias
    is the only cell that starts with text the run's owner typed (other cells that quote
    an alias start with fixed words), and the file can be downloaded from a share link and
    opened in Excel by someone else. Only this downloadable copy changes: the engine's own
    file, which nothing here reads back, stays byte for byte as written."""
    with open(src, encoding="utf-8", newline="") as fh:       # newline="": bytes as written
        lines = fh.read().split("\n")
    header = lines[0].split("\t") if lines else []
    if "alias" not in header:
        shutil.copyfile(src, dest)
        return
    col = header.index("alias")
    for i in range(1, len(lines)):
        cells = lines[i].split("\t")
        if len(cells) > col and cells[col].startswith(_FORMULA_START):
            cells[col] = "'" + cells[col]
            lines[i] = "\t".join(cells)
    with open(dest, "w", encoding="utf-8", newline="") as fh:
        fh.write("\n".join(lines))


def _flush_partial_report(sample: "models.Sample", error_msg: str) -> Path | None:
    """Bake a PARTIAL report from a failed run's scratch subtree, so the operator can open
    the report and see how far the pipeline got and what failed. The report can be shared
    by link, so its error text has server paths hidden (see :func:`public_error`). Returns
    the deliverables dir (or None if nothing could be written)."""
    from . import reporting

    error_msg = public_error(error_msg)

    job = sample.job
    subtree = Path(job.subtree_path) if (job and job.subtree_path) else None
    deliv = settings.user_deliverables_dir(sample.run.owner_id) / f"run{sample.run_id}" / sample.barcode
    deliv.mkdir(parents=True, exist_ok=True)

    data = {"sample": {"barcode": sample.barcode, "alias": sample.alias},
            "progress": [], "_done": True, "error": error_msg}
    if subtree and subtree.exists():
        try:
            sub_sheet = subtree / "sample_sheet.csv"      # fresh DB-derived sheet if written
            sheet = sub_sheet if sub_sheet.exists() else (
                Path(sample.run.sample_sheet_path) if sample.run.sample_sheet_path else None)
            data = reporting.extract(subtree, sample.barcode, sheet)
            reporting.add_download_urls(data, sample.id)
        except Exception:
            pass
        try:                            # what produced it, for an errored sample too
            from validation_engine import export as export_mod
            export_mod.copy_provenance(subtree, sample.barcode, deliv,
                                       sanitize_alias(sample.alias) or sample.barcode)
        except Exception:
            pass
    data["error"] = error_msg           # surface the failure regardless of how far it got
    data["_done"] = True
    try:
        (deliv / "report.html").write_text(reporting.build_static(data), encoding="utf-8")
    except Exception as exc:
        log.warning("partial report bake failed for %s: %s", sample.barcode, exc)
        return None
    return deliv


def purge_queue() -> dict:
    """Empty the queue and clear the failed/finished registries.

    Useful after deleting runs whose (older) jobs weren't tracked by ``rq_id`` and so
    couldn't be cancelled individually. Running jobs are left alone. Returns how many
    entries were removed from each.
    """
    from rq.registry import FailedJobRegistry, FinishedJobRegistry

    removed = {"queued": 0, "failed": 0, "finished": 0}
    try:
        for q in QUEUES:
            removed["queued"] += q.count
            q.empty()
            for key, reg in (("failed", FailedJobRegistry(queue=q)),
                             ("finished", FinishedJobRegistry(queue=q))):
                ids = reg.get_job_ids()
                removed[key] += len(ids)
                for jid in ids:
                    try:
                        reg.remove(jid, delete_job=True)
                    except Exception:
                        pass
    except Exception:
        pass
    return removed


def system_status(resolve=None) -> dict:
    """Snapshot of the RQ system for the operator log page.

    ``resolve(sample_id) -> {alias, barcode, run_id}`` (or None) turns a job's args
    (a sample id) into a readable sample. Returns ``{ok: False, error}`` if the
    broker is down, else workers + queue counts + the queued / failed lists.
    """
    from rq import Worker
    from rq.job import Job as RQJob
    from rq.registry import (
        DeferredJobRegistry, FailedJobRegistry, FinishedJobRegistry, StartedJobRegistry,
    )

    try:
        _redis.ping()
    except Exception as exc:  # broker down - the page shows this instead of erroring
        return {"ok": False, "error": f"Redis not reachable: {exc}"}

    resolve = resolve or (lambda sid: {"sample_id": sid})

    def arg0(job):
        try:
            return job.args[0] if (job and job.args) else None
        except Exception:
            return None

    workers = []
    for w in Worker.all(connection=_redis):
        cur = w.get_current_job()
        workers.append({
            "name": w.name,
            "state": w.get_state(),                       # 'busy' | 'idle' | ...
            "current": resolve(arg0(cur)) if cur else None,
            "successful": w.successful_job_count,
            "failed": w.failed_job_count,
        })
    workers.sort(key=lambda x: x["name"])

    # Registries are per-queue, so aggregate across both lanes.
    started = [StartedJobRegistry(queue=q) for q in QUEUES]
    finished = [FinishedJobRegistry(queue=q) for q in QUEUES]
    failed = [FailedJobRegistry(queue=q) for q in QUEUES]
    deferred = [DeferredJobRegistry(queue=q) for q in QUEUES]

    def _fetch_many(job_ids):
        """RQ jobs in ONE round trip instead of a fetch per id (this page polls every 2 s)."""
        ids = list(job_ids)
        if not ids:
            return []
        try:
            return [j for j in RQJob.fetch_many(ids, connection=_redis) if j is not None]
        except Exception:
            out = []
            for jid in ids:                      # older RQ, or a partial failure
                try:
                    out.append(RQJob.fetch(jid, connection=_redis))
                except Exception:
                    continue
            return out

    def sample_list(job_ids, limit=40, with_error=False):
        out = []
        for j in _fetch_many(list(job_ids)[:limit]):
            item = dict(resolve(arg0(j)) or {"sample_id": arg0(j)})
            if with_error and j.exc_info:
                item["error"] = j.exc_info.strip().splitlines()[-1][:200]
            out.append(item)
        return out

    # Waiting line spans both lanes in dequeue order (normal first, then the sample lane),
    # so each queued row carries its true 1-based position.
    queued = []
    for i, j in enumerate(_fetch_many([jid for q in QUEUES for jid in q.job_ids][:40])):
        item = dict(resolve(arg0(j)) or {"sample_id": arg0(j)})
        item["pos"] = i + 1
        queued.append(item)
    failed_ids = [jid for reg in failed for jid in reg.get_job_ids()]

    return {
        "ok": True,
        "workers": workers,
        "counts": {
            "queued": sum(q.count for q in QUEUES),
            "running": sum(r.count for r in started),
            "finished": sum(r.count for r in finished),
            "failed": sum(r.count for r in failed),
            "deferred": sum(r.count for r in deferred),
            "workers": len(workers),
        },
        "queued": queued,
        "failed": sample_list(failed_ids, with_error=True),
    }


def _stop_rq_job(rq_id: str | None) -> None:
    """Force-stop a RUNNING RQ job (kills its work-horse, i.e. the Flye/Medaka process
    tree), then delete it. Best-effort - no-op if already gone or the broker is down."""
    if not rq_id:
        return
    try:
        from rq.command import send_stop_job_command
        send_stop_job_command(_redis, rq_id)
    except Exception:
        pass
    cancel_job(rq_id)


def _subtree_last_activity(subtree_path: str | None) -> float | None:
    """Newest file mtime (epoch) anywhere in the job's scratch - the pipeline writes
    stage/tool files as it works, so a frozen mtime means no progress. That includes the
    ``<barcode>__size<N>`` siblings the multi-size fan-out and the tandem re-run work in:
    while those candidates assemble, the base subtree itself sees no writes at all."""
    if not subtree_path:
        return None
    root = Path(subtree_path)
    roots = [root] + sorted(root.parent.glob(f"{root.name}__size*"))
    newest = None
    for r in roots:
        if not r.exists():
            continue
        for dirpath, _dirs, files in os.walk(r):
            for name in files:
                try:
                    mt = os.stat(os.path.join(dirpath, name)).st_mtime
                except OSError:
                    continue
                if newest is None or mt > newest:
                    newest = mt
    return newest


def _epoch(d: "models.dt.datetime | None") -> float | None:
    """UTC epoch seconds for a DB datetime. Timestamps are written as aware UTC, but
    SQLite (DateTime(timezone=True)) drops the tzinfo on read-back, so a naive value
    would be read as LOCAL time by .timestamp() and skew the watchdog's elapsed math on
    a non-UTC host. Treat a naive value as the UTC it was stored as."""
    if d is None:
        return None
    if d.tzinfo is None:
        d = d.replace(tzinfo=models.dt.timezone.utc)
    return d.timestamp()


def _active_rq_ids() -> "set | None":
    """RQ job ids currently started or queued - used to spot a RUNNING db job whose RQ
    job has vanished (its worker crashed). None when the registries can't be read: an empty
    set there would make every running job look lost and every queued one orphaned, even
    while the broker still answers ping."""
    try:
        from rq.registry import StartedJobRegistry
        active: set = set()
        for q in QUEUES:
            active |= set(StartedJobRegistry(queue=q).get_job_ids())
            active |= set(q.job_ids)
        return active
    except Exception:
        return None


def scratch_compress_setting():
    """How a portal job compresses its scratch intermediates. An engine with the tri-state
    ``compress`` setting (auto | on | off) gets "auto": plain while the scratch filesystem has
    room, gzip once it is filling, so a big barcode can't exhaust RAM-backed scratch. An
    engine with the old on/off flag keeps plain, as before."""
    from validation_engine.config import PipelineConfig
    return "auto" if isinstance(PipelineConfig().compress, str) else False


def _on_low_lane(job: "models.Job") -> bool:
    """No-login runs (owned by the internal anonymous account) run on the low-priority lane."""
    from .config import ANON_OWNER_EMAIL
    run = job.sample.run if job.sample is not None else None
    return bool(run and run.owner and run.owner.email == ANON_OWNER_EMAIL)


def reap_stalled_jobs(stall_seconds: int = STALL_TIMEOUT) -> int:
    """Fail RUNNING jobs that are hung (no subtree activity for *stall_seconds*) or whose
    worker was lost (RQ job vanished past a short grace). Returns how many were reaped."""
    from sqlalchemy import select, update

    from .db import SessionLocal

    db = SessionLocal()
    reaped = 0
    reaped_trees: list = []
    ended: list = []                  # (job, reason) and validations it ended, for usage.py
    ended_validations: list = []
    try:
        running = db.scalars(
            select(models.Job).where(models.Job.status == models.JOB_RUNNING)).all()
        queued = db.scalars(
            select(models.Job).where(models.Job.status == models.JOB_QUEUED)).all()
        comparisons = db.scalars(
            select(models.RefValidation).where(models.RefValidation.status.in_(
                (models.JOB_QUEUED, models.JOB_RUNNING)))).all()
        if not running and not queued and not comparisons:
            return 0
        now = time.time()
        active = _active_rq_ids()
        registry_ok = active is not None     # None: can't tell lost from alive, so don't guess
        active = active or set()
        broker_up = queue_available()
        for job in running:
            started = _epoch(job.started_at)
            last = _subtree_last_activity(job.subtree_path) or started
            reason = None
            if last is not None and now - last > stall_seconds:
                mins = int((now - last) / 60)
                reason = f"stalled - no pipeline activity for {mins} min (auto-reaped)"
            elif (broker_up and registry_ok and job.rq_id and job.rq_id not in active
                  and started is not None and now - started > LOST_GRACE):
                reason = "worker lost communication - job vanished from the queue (auto-reaped)"
            if reason:
                # Re-check status atomically: only reap a row that is STILL running. A worker
                # runs in a separate session and may have committed JOB_DONE after our SELECT
                # (line 510) but before this write - the batch commit below has no version
                # column, so a plain job.status = ERROR would emit an unconditional
                # UPDATE...WHERE id=:id that clobbers that DONE. The WHERE status==RUNNING guard
                # makes the write a no-op in that race (0 rows), symmetric to the worker's own
                # _still_ours guard. Only when we actually win the row do we stop the horse.
                won = db.execute(
                    update(models.Job)
                    .where(models.Job.id == job.id, models.Job.status == models.JOB_RUNNING)
                    .values(status=models.JOB_ERROR, error=reason,
                            finished_at=models.dt.datetime.now(models.dt.timezone.utc),
                            rq_id=None)
                    .execution_options(synchronize_session=False)).rowcount
                if won:
                    _stop_rq_job(job.rq_id)
                    reaped += 1
                    reaped_trees.append(job.subtree_path)
                    ended.append((job, reason))
        # Recover QUEUED jobs orphaned from RQ: their RQ job vanished (a restart of the
        # non-persistent broker, a flush, the admin purge, a worker crash) or was never
        # registered (a failure mid-launch left rq_id None). Without this they hang QUEUED
        # forever, pinning the run's raw input. They are queued again, on their run's lane:
        # parking them at PENDING for "a re-launch" left a no-login run, which has no owner to
        # press Run, pending for good. Only when the broker is up and its registries readable,
        # else an empty `active` during an outage would look like every job was lost.
        if broker_up and registry_ok:
            import uuid
            from sqlalchemy import update as _update
            # Grace window: a job _launch just committed as QUEUED (rq_id=None) is not yet
            # enqueued for a sub-second, so without this the watchdog would race the launch
            # and strand it. Only recover an orphan that has sat past LOST_GRACE.
            orphans = [job for job in queued
                       if job.rq_id not in active                 # None (never enqueued) or gone
                       and (_epoch(job.queued_at) is None
                            or now - _epoch(job.queued_at) > LOST_GRACE)]
            if any(job.rq_id for job in orphans):
                # A worker's pop takes the id off the queue a few ms before the job is
                # registered as started, so a job popped while we looked seems lost; requeueing
                # it superseded the run just started. Look again: it shows up as started.
                time.sleep(ORPHAN_RECHECK_SECONDS)
                again = _active_rq_ids()
                orphans = [job for job in orphans
                           if not job.rq_id or (again is not None and job.rq_id not in again)]
            for job in orphans:
                # Claim it with the NEW id in a conditional write, committed BEFORE the
                # enqueue (so a worker never pops a job whose DB rq_id isn't yet set), and only
                # if nothing re-launched it meanwhile (status and old id unchanged).
                new_id = uuid.uuid4().hex
                won = db.execute(
                    _update(models.Job)
                    .where(models.Job.id == job.id, models.Job.status == models.JOB_QUEUED,
                           (models.Job.rq_id == job.rq_id) if job.rq_id else models.Job.rq_id.is_(None))
                    .values(rq_id=new_id,
                            queued_at=models.dt.datetime.now(models.dt.timezone.utc))
                    .execution_options(synchronize_session=False)).rowcount
                db.commit()
                if not won:
                    continue
                try:
                    enqueue_sample(job.sample_id, job_id=new_id,
                                   low_priority=_on_low_lane(job))
                except Exception:
                    db.execute(
                        _update(models.Job)
                        .where(models.Job.id == job.id, models.Job.rq_id == new_id)
                        .values(status=models.JOB_PENDING, rq_id=None)
                        .execution_options(synchronize_session=False))
                reaped += 1
        # A design comparison whose worker died (killed, out of memory, a restart) stayed
        # QUEUED or RUNNING for good: nothing else finishes it, and a no-login visitor behind
        # it could never start another. Fail it once its RQ job is gone past the grace, on the
        # same evidence and with the same second look as a lost sample job.
        if broker_up and registry_ok:
            lost = [v for v in comparisons
                    if v.rq_id not in active
                    and _epoch(v.created_at) is not None
                    and now - _epoch(v.created_at) > LOST_GRACE]
            if any(v.rq_id for v in lost):
                time.sleep(ORPHAN_RECHECK_SECONDS)
                again = _active_rq_ids()
                lost = [v for v in lost
                        if not v.rq_id or (again is not None and v.rq_id not in again)]
            for v in lost:
                won = db.execute(
                    update(models.RefValidation)
                    .where(models.RefValidation.id == v.id,
                           models.RefValidation.status == v.status,
                           (models.RefValidation.rq_id == v.rq_id) if v.rq_id
                           else models.RefValidation.rq_id.is_(None))
                    .values(status=models.JOB_ERROR, error=_LOST_COMPARISON,
                            finished_at=models.dt.datetime.now(models.dt.timezone.utc))
                    .execution_options(synchronize_session=False)).rowcount
                reaped += won
                if won:
                    ended_validations.append(v)
        if reaped:
            db.commit()
            log.warning("watchdog reaped/reconciled %d stalled/lost/orphaned job(s)", reaped)
        now_dt = models.dt.datetime.now(models.dt.timezone.utc)
        for job, reason in ended:
            usage.record_sample(db, job.sample, job, error=reason, finished_at=now_dt)
        for v in ended_validations:
            usage.record_validation(db, v, error=_LOST_COMPARISON)
        # nothing reads a reaped job's scratch again, and it is RAM by default
        for tree in reaped_trees:
            if tree:
                _reap_scratch(Path(tree))
        return reaped
    except Exception:
        db.rollback()
        log.exception("watchdog reap failed")
        return 0
    finally:
        db.close()


def try_monitor_lock(ttl: int) -> "bool | None":
    """Redis lock so exactly ONE web worker runs the watchdog per interval (SET NX EX). None
    when Redis can't be reached: the caller falls back to :func:`try_file_monitor_lock`, or
    no worker would run the watchdog, and the retention purges the privacy page promises
    would stop with it."""
    try:
        return bool(_redis.set("pv:monitor:lock", str(os.getpid()), nx=True, ex=ttl))
    except Exception:
        return None


WATCHDOG_STAMP = ".watchdog_last"


def try_file_monitor_lock(ttl: int) -> bool:
    """The watchdog's turn without Redis: under a lock file in the data directory, the
    worker that finds the last tick at least *ttl* seconds old takes this one."""
    import fcntl
    stamp = settings.data_dir / WATCHDOG_STAMP
    try:
        with open(settings.data_dir / ".monitor.lock", "a+", encoding="utf-8") as fh:
            try:
                fcntl.flock(fh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError:
                return False                    # another worker is deciding right now
            try:
                last = stamp.stat().st_mtime
            except OSError:
                last = 0.0
            if time.time() - last < ttl:
                return False
            stamp.touch()
            return True
    except OSError:
        return False


def record_watchdog_tick() -> None:
    """When the watchdog last finished a tick (for /health/ready): a file, so it is there
    when Redis isn't."""
    try:
        (settings.data_dir / WATCHDOG_STAMP).touch()
    except OSError:
        pass


def last_watchdog_tick() -> "float | None":
    try:
        return (settings.data_dir / WATCHDOG_STAMP).stat().st_mtime
    except OSError:
        return None


# Scratch with no queued or running job behind it, untouched this long, belongs to a job that
# ended without cleaning up (a killed worker, a restart): nothing will read it again.
IDLE_SCRATCH_SECONDS = 3600
_SCRATCH_RUN_RE = re.compile(r"^run(\d+)$")


def sweep_idle_scratch(idle_seconds: int = IDLE_SCRATCH_SECONDS) -> int:
    """Remove scratch trees (``run<id>/<barcode>``, and its ``__size<N>`` candidates) whose
    job is neither queued nor running and that have been idle over *idle_seconds*. Scratch
    is RAM by default, and counts against the service's memory limit. Returns how many."""
    from sqlalchemy import select

    from .db import SessionLocal

    root = settings.scratch_dir
    if not root.is_dir():
        return 0
    db = SessionLocal()
    removed = 0
    try:
        live = {(run_id, barcode) for run_id, barcode in db.execute(
            select(models.Sample.run_id, models.Sample.barcode).join(models.Job)
            .where(models.Job.status.in_((models.JOB_QUEUED, models.JOB_RUNNING)))).all()}
        now = time.time()
        for run_dir in root.iterdir():
            m = _SCRATCH_RUN_RE.match(run_dir.name)
            if not m or not run_dir.is_dir():
                continue
            run_id = int(m.group(1))
            for tree in run_dir.iterdir():
                barcode = tree.name.split("__size", 1)[0]
                if (run_id, barcode) in live:
                    continue
                last = _subtree_last_activity(str(tree))
                if last is not None and now - last < idle_seconds:
                    continue
                shutil.rmtree(tree, ignore_errors=True)
                removed += 1
            try:
                run_dir.rmdir()                 # only once empty
            except OSError:
                pass
        if removed:
            log.info("removed %d idle scratch tree(s)", removed)
        return removed
    except Exception:
        log.exception("idle scratch sweep failed")
        return removed
    finally:
        db.close()


def _write_sample_sheet(sample: "models.Sample", dest: Path, approx: int | None) -> Path:
    """Write a one-row sample sheet from the sample's CURRENT DB values (alias + resolved
    expected size + client). QC and the report read expected size from a sheet, so using
    this fresh sheet - not the run's static uploaded one - makes console edits (e.g.
    clearing the size to 'predict') actually take effect for the run's QC + report."""
    import csv
    dest.parent.mkdir(parents=True, exist_ok=True)
    with open(dest, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["barcode", "alias", "approx_size", "client"])
        w.writerow([sample.barcode, sample.alias or sample.barcode,
                    approx if approx else "",
                    sample.client.name if sample.client else ""])
    return dest


def _candidate_sizes(subtree: Path, barcode: str) -> list:
    """Distinct read-length size peaks for this barcode (from the trim histogram)."""
    from validation_engine.steps.predict import find_candidate_peaks, read_length_hist
    hp = subtree / "03_trim" / "length_hist.tsv"
    if not hp.exists():
        return []
    return find_candidate_peaks(read_length_hist(hp).get(barcode, {}))


def _refine_mean_agreement(sub: Path, barcode: str) -> float:
    import csv
    p = sub / "08b_refine" / "refine_summary.tsv"
    if not p.exists():
        return 0.0
    with open(p, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("barcode") == barcode:
                try:
                    return float(row.get("mean_agreement") or 0)
                except ValueError:
                    return 0.0
    return 0.0


def _refine_basechanges(sub: Path, barcode: str) -> tuple[int, int, int]:
    """(subs, inserted_bp, deleted_bp) the read-anchored consensus made for this barcode,
    from that run's refine summary. (0, 0, 0) if unavailable."""
    import csv
    p = sub / "08b_refine" / "refine_summary.tsv"
    if not p.exists():
        return (0, 0, 0)
    with open(p, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("barcode") == barcode:
                def _i(k: str) -> int:
                    try:
                        return int(row.get(k) or 0)
                    except ValueError:
                        return 0
                return (_i("subs"), _i("inserted_bp"), _i("deleted_bp"))
    return (0, 0, 0)


def _feature_count(sub: Path, barcode: str) -> int:
    p = sub / "11_annotate" / f"{barcode}_pLann.csv"
    if not p.exists():
        return 0
    try:
        with open(p, encoding="utf-8") as fh:
            return max(0, sum(1 for _ in fh) - 1)
    except OSError:
        return 0


def _tandem_copies_of(sub: Path, barcode: str) -> int:
    """How many tandem copies the candidate's final sequence is (1 = not a tandem), by the
    same read-supported rule QC applies."""
    from validation_engine import qc as qc_mod
    found = qc_mod.tandem_of(sub, barcode)
    return found[0] if found else 1


def _size_run_score(sub: Path, barcode: str, result) -> tuple:
    """Rank a candidate-size run: produced > NOT a tandem repeat > circular > agreement > genes.
    A tandem (k copies of one unit - a concatemer) is demoted below any real single-copy
    plasmid, so the monomer is chosen as the primary result and the tandem is only an
    alternative."""
    not_tandem = 1 if _tandem_copies_of(sub, barcode) < 2 else 0
    return (1 if result.produced else 0, not_tandem, 1 if result.circular else 0,
            _refine_mean_agreement(sub, barcode), _feature_count(sub, barcode),
            result.length or 0)


def _same_plasmid(a, b) -> bool:
    """Two candidate-size runs recovered the SAME molecule: same circularity and a final
    length within tolerance (a few bp of polishing/subsampling jitter). Different predicted
    peaks routinely converge on one real plasmid - so we don't want to list them as
    alternatives."""
    if bool(getattr(a, "produced", False)) != bool(getattr(b, "produced", False)):
        return False
    if bool(a.circular) != bool(b.circular):
        return False
    la, lb = a.length or 0, b.length or 0
    if not la or not lb:
        return la == lb
    return abs(la - lb) <= max(30, 0.005 * max(la, lb))


def _write_size_candidates(best_sub: Path, barcode: str, runs: list, chosen: int) -> None:
    """Record every candidate size + its result into the chosen run's subtree so the report
    can show the alternatives and which size was picked."""
    with open(best_sub / "size_candidates.tsv", "w", encoding="utf-8") as fh:
        fh.write("size\tproduced\tcircular\tlength\tagreement\tfeatures\tchosen\ttandem\t"
                 "subs\tins\tdel\n")
        for size, sub, r in runs:
            tandem = _tandem_copies_of(sub, barcode) if r.produced else 1
            subs, ins, dels = _refine_basechanges(sub, barcode) if r.produced else (0, 0, 0)
            fh.write(f"{size}\t{'yes' if r.produced else 'no'}\t{'yes' if r.circular else 'no'}\t"
                     f"{r.length or ''}\t{_refine_mean_agreement(sub, barcode):.4f}\t"
                     f"{_feature_count(sub, barcode)}\t{'yes' if size == chosen else 'no'}\t{tandem}\t"
                     f"{subs}\t{ins}\t{dels}\n")


# Scratch a finished candidate no longer needs: its reads, its per-subsample draws and the
# assembler working dirs. Summary TSVs, FASTAs, annotations and the support track stay, which
# is everything the scoring, the alternatives table and the deliverables read.
_CANDIDATE_BULK = ("01_concat", "03_trim", "05_subsample", "06_assemble")


def _prune_candidate_scratch(sub: Path) -> int:
    freed = 0
    for stage in _CANDIDATE_BULK:
        d = sub / stage
        if not d.is_dir():
            continue
        for f in d.rglob("*"):
            if f.is_file() and f.suffix in (".fastq", ".gz", ".fa", ".fasta", ".gfa", ".bam", ".bai"):
                if f.name in ("stats.tsv", "length_hist.tsv"):
                    continue
                try:
                    freed += f.stat().st_size
                    f.unlink()
                except OSError:
                    pass
    return freed


def _run_candidate_sizes(barcode, raw_dir, base_subtree, config, candidates, run_id, sheet,
                         baseline, alias="", owner_id=None, references=None,
                         found_by=None) -> tuple:
    """Run the whole pipeline once per candidate size (the dominant one is the already-done
    *baseline*), persist each size's OWN full deliverables + report, and return
    ``(best_subtree, best_result)`` - best by circularity, then consensus agreement, then
    gene count."""
    from validation_engine import export as export_mod
    from validation_engine import pipeline as pl
    from . import reporting

    def bake_candidate(size, sub):
        try:
            sd = settings.user_deliverables_dir(owner_id) / f"run{run_id}" / barcode / f"size_{size}"
            sd.mkdir(parents=True, exist_ok=True)
            # Full deliverables for THIS size (alias-named FASTA/GenBank/map/CSV, + VCF if a
            # reference ran), so a single candidate size can be exported on its own - scratch
            # is reaped after the run, so we must capture them now, while ``sub`` still exists.
            export_mod.export_barcode(sub, barcode, alias, sd)
            vcf = sub / "12_variants" / f"{barcode}.vcf"
            if vcf.exists():
                stem = sanitize_alias(alias) or barcode
                shutil.copyfile(vcf, sd / f"{stem}.variants.vcf")
            data = reporting.extract(sub, barcode, sheet)
            (sd / "report.html").write_text(reporting.build_static(data), encoding="utf-8")
        except Exception:
            log.warning("candidate deliverables bake failed for %s size %s", barcode, size)

    # Marker so the live report knows a multi-size fan-out is in progress: while these
    # per-size assemblies run, the baseline subtree may look stuck (its dominant size may
    # not assemble), so the report shows "validating N sizes - still running" instead of a
    # frozen spinner. Removed when the fan-out finishes.
    marker = base_subtree / "_multisize.json"
    try:
        marker.write_text(json.dumps({"n": len(candidates), "sizes": candidates}), encoding="utf-8")
    except OSError:
        pass

    runs = [(candidates[0], baseline[1], baseline[2])]   # dominant = baseline (already ran)
    bake_candidate(candidates[0], baseline[1])
    for size in candidates[1:]:
        sub = base_subtree.parent / f"{barcode}__size{size}"
        shutil.rmtree(sub, ignore_errors=True)
        sub.mkdir(parents=True, exist_ok=True)
        r = pl.run_barcode(barcode, raw_dir, sub, config, force_size=size,
                           references=references, **(found_by or {}))
        runs.append((size, sub, r))
        bake_candidate(size, sub)
        # This candidate's deliverables are captured; everything that follows (scoring, the
        # alternatives table, the winner's deliverables) reads only summary TSVs and FASTAs.
        # Drop its bulk now instead of holding every candidate's reads and assemblies - in
        # tmpfs, i.e. RAM - until the whole job ends. Up to 4 candidates run per barcode.
        _prune_candidate_scratch(sub)

    marker.unlink(missing_ok=True)          # fan-out done - clear the "still running" flag

    runs.sort(key=lambda it: _size_run_score(it[1], barcode, it[2]), reverse=True)
    best_size, best_sub, best_r = runs[0]

    # Collapse candidates that recovered the SAME plasmid: keep the best-scoring run of each
    # distinct molecule (runs are best-first, so the first of each group is its best). When
    # several predicted peaks all converge on one plasmid, there's nothing to choose between
    # - only write the alternatives table (and show the "multiple sizes" banner) if genuinely
    # different plasmids remain; otherwise it renders as a single confident result.
    distinct: list = []
    for item in runs:
        if not any(_same_plasmid(item[2], d[2]) for d in distinct):
            distinct.append(item)
    if len(distinct) > 1:
        _write_size_candidates(best_sub, barcode, distinct, best_size)
        log.info("%s: %d candidate sizes %s -> %d distinct plasmid(s), chose %s bp",
                 barcode, len(candidates), candidates, len(distinct), best_size)
    else:
        log.info("%s: %d candidate sizes %s all converged on one %s bp plasmid",
                 barcode, len(candidates), candidates, best_r.length)
    return best_sub, best_r


def _set_offline(config) -> None:
    """An offline server (PLASVALIDATE_OFFLINE): a missing Medaka model errors the sample,
    and its error says the server is offline (explain_error)."""
    config.offline = settings.offline
    if settings.offline:
        from validation_engine.steps import polish as polish_step
        polish_step.OFFLINE_WHERE = "server"


def _set_annotate_cache(config, owner_id: int) -> None:
    """Point a job's pLannotate cache at the server's (see Settings.annotate_cache_dir for the
    shared versus per-user trade-off)."""
    config.annotate_cache = settings.annotate_cache_enabled
    config.annotate_cache_dir = str(settings.annotate_cache_dir)
    config.annotate_cache_max_gb = settings.annotate_cache_gb
    config.annotate_cache_max_days = settings.annotate_cache_days
    config.annotate_cache_scope = str(owner_id) if settings.annotate_cache_per_user else ""


def _sample_references(sample: "models.Sample", subtree: Path):
    """The designs *sample* is checked against, written into its scratch: ``(path, mode,
    inserts)`` for the pipeline (``references=``, ``config.reference_match``,
    ``config.reference_inserts``), or None when the run has no references or the sample is
    set to none. The closest: every design of the run's set; a chosen one: that one alone."""
    run = sample.run
    rs = run.ref_set if run is not None else None
    if rs is None or not rs.references or sample.reference_mode == models.REF_NONE:
        return None
    if sample.reference_mode == models.REF_CHOSEN and sample.reference is not None \
            and sample.reference.set_id == rs.id:
        refs, mode = [sample.reference], "name"
    else:
        refs, mode = list(rs.references), "closest"
    from . import references as references_mod
    out = subtree / "_references" / "designs.fasta"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", encoding="utf-8") as fh:
        for ref in refs:
            seq = references_mod.load_seq(ref.full_path)
            if seq:
                fh.write(f">{ref.name}\n{seq}\n")
    if out.stat().st_size == 0:
        return None
    # the designs uploaded as GenBank keep their own features through the run (the pipeline
    # gives the others pLannotate's)
    from validation_engine.design_features import genbank_features, write_sidecar
    own = {}
    for ref in refs:
        if ref.genbank_path and Path(ref.genbank_path).is_file():
            feats = next(iter(genbank_features(Path(ref.genbank_path)).values()), [])
            if feats:
                own[ref.name] = feats
    if own:
        write_sidecar(out, own)
    _write_design_inserts(refs, out.parent / "inserts.fasta")
    return out, mode, tuple(r.name for r in refs if r.is_insert)


def _write_design_inserts(refs, dest: Path) -> None:
    """The designs' own stored inserts by design name (``_references/inserts.fasta``), where
    the primers' insert is placed against them. Nothing is written when none has one."""
    from . import references as references_mod
    recs = []
    for ref in refs:
        if ref.insert_path and Path(ref.insert_path).is_file():
            seq = references_mod.load_seq(ref.insert_path)
            if seq:
                recs.append(f">{ref.name}\n{seq}\n")
    if recs:
        dest.write_text("".join(recs), encoding="utf-8")


def _sample_primers(run: "models.Run", subtree: Path) -> Path | None:
    """The run's primers (its own, else its reference set's), copied into the scratch as
    ``_references/primers.tsv``, or None when the run has none."""
    from . import primers as primers_mod
    src = primers_mod.for_run(run)
    if src is None:
        return None
    dest = subtree / "_references" / "primers.tsv"
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, dest)
    return dest


def _reference_result(subtree: Path, barcode: str) -> str | None:
    """The sample's check against its reference as JSON for Job.reference_result (the run
    page's batch table), or None without one. Best-effort."""
    try:
        from validation_engine.reference_validation import run_summary
        summary = run_summary(subtree, barcode)
    except Exception as exc:
        log.warning("reference summary for %s failed: %s", barcode, exc)
        return None
    if not summary:
        return None
    summary.pop("failures", None)
    summary.pop("warnings", None)
    return json.dumps(summary)


def _length_range(subtree: Path, barcode: str, length: int | None) -> str | None:
    """The sizes the plasmid could be if its long homopolymers are miscounted, "lo-hi", for
    the run page; None when the reads agree on every run. Best-effort."""
    try:
        from validation_engine import homopolymers
        from validation_engine.steps.support import HOMOPOLYMER_MEASURE_MIN
        rng = homopolymers.size_range(length, homopolymers.table(
            subtree, barcode, min_length=HOMOPOLYMER_MEASURE_MIN))
    except Exception as exc:
        log.warning("size range for %s failed: %s", barcode, exc)
        return None
    return f"{rng[0]}-{rng[1]}" if rng else None


def _linearisation(subtree: Path, barcode: str) -> str | None:
    """How much of the sample was cut at its cut site (validation_engine.linearisation, a
    record without the per-bin read ends), as JSON for the run page and the results CSV;
    None without a cut site. Best-effort."""
    try:
        from validation_engine import linearisation
        rec = linearisation.record(linearisation.read(
            linearisation.path_for(subtree / "13_support", barcode)))
    except Exception as exc:
        log.warning("linearisation for %s not read: %s", barcode, exc)
        return None
    return json.dumps(rec) if rec else None


def _annotate_keys(subtree: Path, barcode: str) -> str | None:
    """The annotation-cache entries this sample's annotation used or made (the annotate step
    writes ``11_annotate/<barcode>.cache_key``), its size candidates' too, space-separated, so
    deleting the sample can remove them (services._drop_annotation_entries). None without."""
    import re
    keys = []
    for sub in [subtree] + sorted(subtree.parent.glob(f"{barcode}__size*")):
        try:
            key = (sub / "11_annotate" / f"{barcode}.cache_key").read_text(encoding="utf-8").strip()
        except OSError:
            continue
        if re.fullmatch(r"[0-9a-f]{64}", key) and key not in keys:
            keys.append(key)
    return " ".join(keys) or None


def _auto_validate(db, sample: "models.Sample") -> None:
    """Queue the sample's reference validation report once it has finished, against the
    design it was checked against (the closest of the run's set, or the one chosen for it),
    when the run asks for it. Best-effort: the sample is done whatever happens here."""
    run = sample.run
    if (run is None or not run.auto_validate or run.ref_set is None
            or sample.reference_mode == models.REF_NONE):
        return
    from . import references as references_mod
    from . import services
    low = services.is_anonymous_run(run)
    try:
        if (sample.reference_mode == models.REF_CHOSEN and sample.reference is not None
                and sample.reference.set_id == run.ref_set_id):
            references_mod.start_reference_validation(db, sample.id, sample.reference_id,
                                                      low_priority=low)
        else:
            references_mod.start_set_validation(db, sample.id, run.ref_set_id, low_priority=low)
    except Exception as exc:
        log.warning("automatic reference validation for sample %s not queued: %s",
                    sample.id, exc)


def run_sample_job(sample_id: int) -> str:
    """RQ task: run the whole pipeline for one barcode and record the result.

    Runs in a pipeline worker process. Opens its own DB session, drives
    ``run_barcode`` into the tmpfs scratch subtree, flushes deliverables, and
    updates the ``job`` row. Never raises out of the worker - failures are recorded
    on the job.
    """
    from sqlalchemy.orm import Session

    from validation_engine import qc as qc_mod
    from validation_engine import pipeline as pl
    from validation_engine.steps import concat as concat_step

    from .db import SessionLocal

    db: Session = SessionLocal()
    subtree = None
    owned_rq = job_pk = None            # set once RUNNING is committed; guards the terminal writes
    try:
        sample = db.get(models.Sample, sample_id)
        if sample is None:
            return "missing-sample"
        run = sample.run
        job = sample.job or models.Job(sample_id=sample.id)
        if job.id is None:
            db.add(job)

        # Guard: only run a still-queued job. If Clear reset it to pending (or a
        # newer Requeue superseded it), skip silently rather than run a stale job.
        if job.id is not None and job.status != models.JOB_QUEUED:
            return "skipped"

        subtree = settings.scratch_dir / f"run{run.id}" / sample.barcode
        deliv_dir = settings.user_deliverables_dir(run.owner_id) / f"run{run.id}" / sample.barcode
        # Fresh start: wipe any stale scratch intermediates AND old deliverables from a
        # prior run of this barcode, so a re-run never mixes new results with old files.
        # (A requeue archives the old deliverables into a separate run dir first, so this
        # only removes the live copy - the archive is untouched.)
        shutil.rmtree(subtree, ignore_errors=True)
        shutil.rmtree(deliv_dir, ignore_errors=True)
        subtree.mkdir(parents=True, exist_ok=True)
        (subtree / "_start.json").write_text(json.dumps({"t": time.time()}), encoding="utf-8")

        # Keep EVERY intermediate in RAM. Flye (--out-dir) and Medaka (-o) already write
        # into the scratch subtree, but tools they shell out to (samtools sort, etc.) fall
        # back to $TMPDIR - which defaults to the system /tmp on disk. Pin the temp dir to
        # a subdir of the tmpfs subtree so nothing spills to disk; it's reaped with the
        # subtree. RQ forks a child per job on POSIX, so this env write is per-job scoped.
        tmp_dir = subtree / "_tmp"
        tmp_dir.mkdir(exist_ok=True)
        for _var in ("TMPDIR", "TEMP", "TMP"):
            os.environ[_var] = str(tmp_dir)

        job.status = models.JOB_RUNNING
        job.worker = _worker_name()
        job.subtree_path = str(subtree)
        job.started_at = models.dt.datetime.now(models.dt.timezone.utc)
        job.error = None
        db.commit()
        # Remember what we own, to detect a Clear/force-kill/requeue that lands mid-run.
        # Use our OWN RQ job id (not job.rq_id, which _launch may not have committed yet on
        # a multi-sample run -- reading it here would race that commit and later discard a
        # good result). It equals the rq_id _launch persists for this job.
        owned_rq, job_pk = _current_rq_id(), job.id

        # Build this sample's pipeline config from its assigned configuration (or the
        # editable default), and resolve its expected size (sample's own, else the
        # configuration's default_approx_size).
        from . import configs
        cfg_row = configs.resolve_for_sample(sample, db)
        config = configs.merge_pipeline_config(
            cfg_row, threads=settings.resources.pipeline_threads
        )
        # Scratch intermediates live in tmpfs (RAM) and are thrown away: plain while it has
        # room (gzipping only delays the report), gzip once it is under pressure (see
        # scratch_compress_setting). The persistent raw reads are compressed AFTER the report
        # is ready (see below).
        config.compress = scratch_compress_setting()
        # Scratch is tmpfs (RAM): free each stage's read copy as soon as the next stage has
        # consumed it, instead of holding ~250 MB per running barcode until the job ends.
        config.free_consumed_reads = True
        # The pLannotate cache belongs to the server, not to a configuration: set after the
        # merge so a stored configuration can't point it elsewhere or into another user's scope.
        _set_annotate_cache(config, run.owner_id)
        _set_offline(config)
        if sample.cut_site:                     # its sample sheet's, over its configuration's
            config.cut_site = sample.cut_site
        approx_size = configs.resolve_approx_size(sample, cfg_row)

        # Sheet for QC + report: written fresh from the CURRENT DB values (not the run's
        # static uploaded sheet), so an operator clearing/editing the expected size in the
        # console actually reflects in this run's QC + report (not the stale sheet value).
        sheet = _write_sample_sheet(sample, subtree / "sample_sheet.csv", approx_size)

        # Resolve this barcode's raw reads under the run's fastq_pass.
        resolved = concat_step.resolve_input_dir(Path(run.raw_path))
        raw_dir = resolved / sample.barcode
        if not raw_dir.is_dir():
            raise FileNotFoundError(f"barcode dir '{sample.barcode}' not found under {resolved}")

        # The run's designs: every one, for the closest, or the one chosen for this sample.
        refs = _sample_references(sample, subtree)
        references = None
        if refs is not None:
            references, config.reference_match, config.reference_inserts = refs
        # the run's primers, when it has any: each sample's insert is found by them (a label)
        primers = _sample_primers(run, subtree)
        design_inserts = subtree / "_references" / "inserts.fasta"
        found_by = {"primers": primers,
                    "insert_references": design_inserts if design_inserts.is_file() else None}

        result = pl.run_barcode(
            sample.barcode, raw_dir, subtree, config, approx_size=approx_size,
            references=references, role=sample.role or "", **found_by,
        )
        if result.status == "error":
            raise RuntimeError(result.error or "pipeline error")

        # Multi-size: with NO operator size, if the reads show several distinct size peaks,
        # run the whole pipeline once per candidate and keep the best (circular > consensus
        # agreement > gene count). Each candidate also gets its own baked report.
        eff_subtree = subtree
        did_multisize = False
        if not approx_size and not result.control:     # a blank is not assembled at all
            candidates = _candidate_sizes(subtree, sample.barcode)
            if len(candidates) > 1:
                eff_subtree, result = _run_candidate_sizes(
                    sample.barcode, raw_dir, subtree, config, candidates, run.id, sheet,
                    baseline=(candidates[0], subtree, result), alias=sample.alias or "",
                    owner_id=run.owner_id, references=references, found_by=found_by)
                did_multisize = True

        # Tandem auto-recovery: if the chosen assembly is a k-copy tandem (concatemer), run
        # the MONOMER size too - right now, while the reads are still here - and present both
        # reports (monomer picked as primary, tandem shown as an alternative). We don't retain
        # reads for a later manual re-run; we always do the re-run inline.
        if (not did_multisize and result.produced and result.length
                and not config.qc_disable_tandem_fail):
            copies = _tandem_copies_of(eff_subtree, sample.barcode)
            if copies >= 2:
                monomer = max(1, round(result.length / copies))
                if abs(monomer - result.length) > max(30, 0.005 * result.length):
                    log.info("%s: %s bp is a %d× tandem - auto-running monomer ~%s bp",
                             sample.barcode, result.length, copies, monomer)
                    eff_subtree, result = _run_candidate_sizes(
                        sample.barcode, raw_dir, subtree, config,
                        [result.length, monomer], run.id, sheet,
                        baseline=(result.length, subtree, result),
                        alias=sample.alias or "", owner_id=run.owner_id,
                        references=references, found_by=found_by)

        # QC verdict for this sample (on the chosen run).
        verdict = None
        verdict_reason = None
        qc_steps = None
        recs = qc_mod.run(eff_subtree, sheet)
        if recs:
            verdict = recs[0].verdict
            # the QC by step, for the run page's ring (1.3.5)
            qc_steps = json.dumps(qc_mod.qc_steps(recs[0].failures, recs[0].warnings))
            # Persist the WARN/FAIL reasons so the console pill can explain the verdict
            # (e.g. an un-polished-draft WARN) without opening the report.
            if recs[0].reasons:
                verdict_reason = "; ".join(recs[0].reasons)
        if result.control:
            # a blank is judged against the whole run, once every sample has finished
            # (run_crosscheck); until then, or for good with the check off, it is not judged
            verdict, verdict_reason = "WARN", (CONTROL_WAITING if run.crosscheck
                                               else CONTROL_UNCHECKED)
            qc_steps = None                   # a blank has no steps: the run judges it

        deliv = _flush_deliverables(eff_subtree, sample, sheet, verdict)

        # A Clear/force-kill/requeue may have reset or removed this job WHILE the pipeline
        # ran (it kills the horse, but the stop signal is asynchronous). Re-read the
        # committed row; if the job is no longer ours, discard the result rather than
        # resurrecting a sample the operator cleared.
        db.expire(job)
        if not _still_ours(db, job_pk, owned_rq):
            log.info("sample %s was cleared/killed mid-run; discarding stale result", sample_id)
            _reap_scratch(subtree)
            return "superseded"

        job.status = models.JOB_DONE
        job.verdict = verdict
        job.verdict_reason = verdict_reason
        job.qc_steps = qc_steps
        job.length = result.length
        job.circular = result.circular
        job.agreement = result.agreement or None
        # read-anchored consensus base changes (from the chosen run's refine summary)
        job.refine_subs, job.refine_inserted_bp, job.refine_deleted_bp = \
            _refine_basechanges(eff_subtree, sample.barcode)
        job.reference_result = _reference_result(eff_subtree, sample.barcode)
        job.length_range = _length_range(eff_subtree, sample.barcode, result.length)
        job.linearisation = _linearisation(eff_subtree, sample.barcode)
        job.annotate_key = _annotate_keys(subtree, sample.barcode)
        # the run page names a preset other than the default, and the checks it did not run
        job.preset = config.preset if config.preset != "default" else None
        job.deliverables_path = str(deliv)
        job.finished_at = models.dt.datetime.now(models.dt.timezone.utc)
        db.commit()
        usage.record_sample(db, sample, job)
        _after_sample(db, run.id)
        _auto_validate(db, sample)

        # Report is ready. Raw input is RETAINED (for ~24h, so the sample can be requeued /
        # re-run with a new size or config without re-uploading), but compressed now that the
        # first run is done, to reclaim space. Best-effort; never fails the (done) job.
        try:
            _gzip_input_reads(raw_dir)
        except Exception:
            log.warning("post-run input compression failed for %s (non-fatal)", sample.barcode)
        # Scratch is transient RAM: with deliverables + the baked report on disk, drop the
        # barcode's intermediate tree (and any multi-size candidate siblings) so it doesn't
        # accumulate in tmpfs. (The failure path reaps too, after baking its partial report.)
        _reap_scratch(subtree)
        return "done"
    except Exception as exc:
        db.rollback()
        sample = db.get(models.Sample, sample_id)
        job = sample.job if sample is not None else None
        # Only record the failure on a job we STILL OWN. A Clear/force-kill that landed
        # mid-run is often exactly what raised (its rmtree yanked the scratch out); recording
        # ERROR + re-baking a partial report here would resurrect the sample the operator just
        # cleared (the same class the success path already guards).
        if job is not None and _still_ours(db, job_pk, owned_rq):
            job.status = models.JOB_ERROR
            job.error = f"{type(exc).__name__}: {exc}"
            job.finished_at = models.dt.datetime.now(models.dt.timezone.utc)
            # Bake a partial report of how far it got + the error, so the operator can
            # open it and diagnose the failure (best-effort - never mask the original).
            try:
                deliv = _flush_partial_report(sample, job.error)
                if deliv is not None:
                    job.deliverables_path = str(deliv)
            except Exception:
                log.warning("partial report for %s failed (non-fatal)", sample_id)
            db.commit()
            usage.record_sample(db, sample, job)
            _after_sample(db, sample.run_id)
        log.exception("job failed for sample %s", sample_id)
        # The partial report is now baked to persistent disk, so the intermediate tree is
        # no longer needed even on failure. Storage is tight - reap it rather than leaving
        # a full scratch tree behind (in RAM, or on the volume if scratch is redirected).
        if subtree is not None:
            _reap_scratch(subtree)
        # Raw input is kept on failure too, so the operator can fix a size/config and requeue.
        return "error"
    finally:
        db.close()


def _differences_csv(diffs: list[dict]) -> str:
    """A validation's differences as a spreadsheet (validation_report.differences_csv)."""
    from validation_engine.validation_report import differences_csv
    return differences_csv(diffs)


def _marked_genbank(asm: Path, our: str, alias: str, diffs: list[dict],
                    design_features=None) -> str | None:
    """The clone's GenBank (its pLannotate annotation) with each difference from the
    reference added as a feature, and a GenBank design's own features carried over
    (design_features, on the clone), for SnapGene; None without Biopython."""
    try:
        from Bio import SeqIO
        from Bio.Seq import Seq
        from Bio.SeqFeature import FeatureLocation, SeqFeature
        from Bio.SeqRecord import SeqRecord
    except ImportError:
        return None
    import io as _io
    gbk = sorted(asm.parent.glob("*.annotations.gbk"))
    rec = None
    if gbk:
        try:
            rec = next(SeqIO.parse(str(gbk[0]), "genbank"))
        except (StopIteration, ValueError):
            rec = None
    from validation_engine.export import locus_name
    if rec is None or str(rec.seq).upper() != our:
        name = locus_name(alias)
        rec = SeqRecord(Seq(our), id=name, name=name, description=alias or "plasmid",
                        annotations={"molecule_type": "DNA", "topology": "circular"})
    # its own name and description (the exported GenBank's), and what was added
    # (no full stop: the GenBank writer adds one)
    rec.description = ((rec.description or alias or "plasmid").rstrip(". ")
                       + "; differences from the reference marked")
    n = len(our)
    for f in design_features or ():
        if len(f) > 6 and f[6] != "design":
            continue             # pLannotate's on a FASTA design: the clone's record has its own
        name, ftype, start, end, strand = f[:5]
        if start <= end:
            loc = FeatureLocation(start - 1, end, strand=strand)
        else:                                  # across base 1
            loc = FeatureLocation(start - 1, n, strand=strand) + FeatureLocation(0, end, strand=strand)
        rec.features.append(SeqFeature(loc, type=ftype or "misc_feature", qualifiers={
            "label": [name], "note": ["from the reference's own GenBank"
                                      + (" (part of it)" if len(f) > 5 and f[5] else "")]}))
    for d in diffs:
        p = d.get("plasmid_pos")
        if not p:
            continue
        span = max(1, len(d.get("plasmid") or "")) if d.get("kind") == "INS" else 1
        start = p - 1
        end = min(n, start + span)
        note = d.get("change") or ""
        if d.get("consequence"):
            note += "; " + d["consequence"]
        if d.get("plasmid_share") is not None:
            note += f"; {d['plasmid_share'] * 100:.0f}% of reads as here"
        label = (d.get("coding") or {}).get("short") or f"{d.get('kind', '')} {p:,}"
        rec.features.append(SeqFeature(FeatureLocation(start, end, strand=1), type="variation",
                                       qualifiers={"label": [label], "note": [note]}))
    buf = _io.StringIO()
    SeqIO.write(rec, buf, "genbank")
    return buf.getvalue()


def _bake_validation(db, v, our, best_ref, best_full, ranked, by_key, res, insert_check,
                     _now) -> None:
    """The validation report and its downloads (differences CSV, VCF, marked GenBank)."""
    from validation_engine import __version__
    from validation_engine.validation_report import candidates as _candidates

    from . import references as references_mod
    from . import refreport, services
    check, full_detail, features = res["check"], res["full_detail"], res.get("features")
    sample = v.sample
    run = sample.run
    owner = run.owner_id
    out_dir = settings.user_refval_dir(owner)
    out_dir.mkdir(parents=True, exist_ok=True)
    # an id can come round again (SQLite reuses the highest one): nothing left from an
    # earlier validation of that id may stand as this one's
    for suffix in refreport.VALIDATION_SUFFIXES:
        (out_dir / f"{v.id}{suffix}").unlink(missing_ok=True)
    runner = res["runner"]
    if runner:
        runner = dict(runner, name=by_key[runner["name"]].name)
    picks = res["iupac"]

    # the sample's own result, so a clean validation can't hide a WARN about the sample
    job = sample.job
    xc = None
    if sample.crosscheck:
        try:
            xc = [ln.get("text") for ln in json.loads(sample.crosscheck).get("lines") or []]
        except ValueError:
            xc = None
    anonymous = services.is_anonymous_run(run)
    mode = ("closest" if (v.set_id and len(ranked) > 1) else "chosen" if not v.set_id
            else "only")
    base = f"/samples/{sample.id}/reference-validation/{v.id}"
    downloads = []
    diffs = check.differences
    csv_path = out_dir / f"{v.id}.differences.csv"
    csv_path.write_text(_differences_csv(diffs), encoding="utf-8")
    downloads.append(("Differences (CSV)", f"{base}/download/differences.csv"))
    try:
        from validation_engine.steps.variants import _write_vcf, compare
        cmp = compare(our, best_full, features=features or None,
                      insert=bool(best_ref.is_insert))
        _write_vcf(out_dir / f"{v.id}.vcf", best_ref.name, best_full, cmp.variants)
        downloads.append(("VCF against this reference", f"{base}/download/variants.vcf"))
    except Exception as exc:
        log.warning("validation %s VCF not written: %s", v.id, exc)
    asm_path = references_mod.assembly_path(sample)
    gbk = (_marked_genbank(asm_path, our, sample.alias or sample.barcode, diffs,
                           design_features=res.get("design_features"))
           if asm_path else None)
    if gbk:
        (out_dir / f"{v.id}.gbk").write_text(gbk, encoding="utf-8")
        downloads.append(("GenBank with the differences marked", f"{base}/download/marked.gbk"))
    if best_ref.genbank_path and Path(best_ref.genbank_path).is_file():
        shutil.copyfile(best_ref.genbank_path, out_dir / f"{v.id}.design.gbk")
        downloads.append(("The reference's own GenBank", f"{base}/download/design.gbk"))

    ctx = {
        "sample_alias": sample.alias, "sample_barcode": sample.barcode,
        "run_name": None if anonymous else run.name, "version": __version__,
        "set_name": (None if anonymous else v.ref_set_name)
                    if v.set_id else (None if anonymous else best_ref.ref_set.name),
        "reference_name": best_ref.name, "reference_len": len(best_full),
        "insert_reference": bool(best_ref.is_insert), "mode": mode,
        "verdict": v.verdict, "assembly_len": len(our),
        "created_at": _now().strftime("%Y-%m-%d %H:%M UTC"),
        "check": check.to_dict(), "msa": full_detail.get("msa"),
        "intended": json.loads(v.details or "{}").get("intended"),
        "candidates": _candidates(ranked, name=lambda c: by_key[c.name].name),
        "runner": runner, "iupac": picks,
        "insert": ({"name": f"{best_ref.name} insert",
                    "length": best_ref.insert_length,
                    "check": insert_check.to_dict()} if insert_check else None),
        "sample_result": {"verdict": job.verdict if job else None,
                          "reasons": (job.verdict_reason or "") if job else "",
                          "length_range": job.length_range if job else None,
                          "crosscheck": xc,
                          "qc_steps": (json.loads(job.qc_steps) if job and job.qc_steps
                                       else None)},
        "downloads": downloads,
    }
    html = refreport.build_ref_report(ctx)
    out = out_dir / f"{v.id}.html"
    out.write_text(html, encoding="utf-8")
    v.report_path = str(out)
    # the downloads this validation wrote: the only ones its routes serve
    try:
        details = json.loads(v.details or "{}")
    except ValueError:
        details = {}
    details["downloads"] = [url.rsplit("/", 1)[-1] for _label, url in downloads]
    v.details = json.dumps(details)


def run_reference_validation(validation_id: int) -> str:
    """RQ task: validate one finished sample's assembly against a reference set (its
    closest design) or one reference, and bake the validation report: what each difference
    does (validation_engine.consequence), against the runner-up design too, an insert check,
    the library positions, and the base-for-base alignment; plus the differences as a CSV,
    a VCF and the clone's GenBank with each difference marked. Never raises out of the
    worker; failures are recorded on the row.
    """
    from pathlib import Path as _Path

    from . import references
    from .db import SessionLocal

    _now = lambda: models.dt.datetime.now(models.dt.timezone.utc)
    db = SessionLocal()
    try:
        v = db.get(models.RefValidation, validation_id)
        if v is None:
            return "missing"
        if v.status != models.JOB_QUEUED:
            return "skipped"                         # superseded / already handled
        v.status = models.JOB_RUNNING
        db.commit()

        asm = references.assembly_path(v.sample)
        if asm is None:
            raise FileNotFoundError("final assembly not found for this sample")
        our = references.load_seq(asm).upper()
        if not our:
            raise ValueError("empty assembly sequence")

        # References to score: the whole set (the closest is used) or one reference.
        if v.set_id and v.ref_set:
            refs = list(v.ref_set.references)
        elif v.reference_id and v.reference:
            refs = [v.reference]
        else:
            raise ValueError("no reference or reference set to validate against")
        if not refs:
            raise ValueError("the reference set has no sequences")

        from validation_engine.validation_report import validate as _validate   # lazy (mappy)

        seqs = {ref.id: references.load_seq(_Path(ref.full_path)).upper() for ref in refs}
        by_key = {f"{ref.name}\x00{ref.id}": ref for ref in refs if seqs[ref.id]}
        if not by_key:
            raise ValueError("no readable reference sequences in the set")
        # Ranked as the pipeline picks the closest (validation_engine.reference_match): fewest
        # differences, whole designs before inserts, then by name, so the run and this name
        # the same design. On a tie the one the run itself was checked against goes first.
        # The check, the runner-up comparison and the library positions are the engine's
        # (validation_engine.validation_report), as the command line's validate makes them.
        run_ref = None
        if v.sample.job is not None and v.sample.job.reference_result:
            try:
                run_ref = json.loads(v.sample.job.reference_result).get("name")
            except ValueError:
                run_ref = None
        rows, runs, features = _support_for(v.sample, asm)
        # a design uploaded as GenBank brings its own features (lifted onto the clone); one
        # uploaded as FASTA gets pLannotate's, annotated only when the report uses it (the
        # closest and the runner-up of a set of up to 96) and cached as the samples' are
        from validation_engine import annotate_cache as _ac
        from validation_engine.config import PipelineConfig
        from validation_engine.design_features import (DesignAnnotator, LazyFeatures,
                                                       genbank_features)
        cache_cfg = PipelineConfig()
        _set_annotate_cache(cache_cfg, v.sample.run.owner_id if v.sample.run else None)
        ann_dir = tempfile.TemporaryDirectory(prefix="pv-design-")
        annotator = DesignAnnotator(cache=_ac.from_config(cache_cfg), out_dir=Path(ann_dir.name),
                                    threads=settings.resources.pipeline_threads)
        design_feats = LazyFeatures(annotator, {k: seqs[r.id] for k, r in by_key.items()})
        for k, r in by_key.items():
            if r.genbank_path and Path(r.genbank_path).is_file():
                design_feats[k] = next(iter(genbank_features(Path(r.genbank_path)).values()), [])
        try:
            res = _validate(our, {k: (seqs[r.id], r.is_insert) for k, r in by_key.items()},
                            features=features, rows=rows, runs=runs, design_features=design_feats,
                            prefer=next((k for k, r in by_key.items() if r.name == run_ref), None))
        finally:
            ann_dir.cleanup()
        res["features"] = features
        ranked, check, full_detail = res["ranked"], res["check"], res["full_detail"]
        best_ref = by_key[res["best"]]
        best_full = seqs[best_ref.id]

        for c in list(v.candidates):          # replace any prior candidates on re-run
            db.delete(c)
        for rank_no, c in enumerate(ranked, 1):
            ref = by_key[c.name]
            db.add(models.RefCandidate(
                validation_id=v.id, reference_id=ref.id, identity=round(c.identity * 100, 3),
                n_snp=c.snps, indel_bp=c.indel_bp, unaligned_bp=c.unaligned_bp,
                redundancy_bp=abs(len(our) - c.length), rank=rank_no, is_best=(rank_no == 1)))
        from validation_engine.reference_validation import reference_verdict

        ident = (check.identity if check.identity is not None
                 else round(full_detail["identity"] * 100, 3))
        v.reference_id = best_ref.id
        v.reference_name, v.reference_length = best_ref.name, best_ref.full_length
        v.set_name = v.ref_set.name if v.ref_set is not None else None
        v.n_candidates = len(ranked)
        v.identity = ident
        v.n_snp = sum(1 for d in check.differences if d["kind"] == "SNP")
        v.indel_bp = sum(d["bases"] for d in check.differences if d["kind"] != "SNP")
        v.redundancy_bp = full_detail["redundancy_bp"]
        details = check.to_dict()
        # a sample named for another design of the set than its closest (a swapped tube):
        # NO MATCH, as the run's own check says (1.3.5)
        if len(by_key) > 1:
            from validation_engine.reference_match import intended_name
            meant = intended_name(v.sample.alias, [r.name for r in by_key.values()],
                                  v.sample.barcode)
            if meant and meant != best_ref.name:
                details["intended"] = meant
        v.details = json.dumps(details)

        # the insert, checked by the engine as a region of the plasmid
        insert_seq = (references.load_seq(_Path(best_ref.insert_path)).upper()
                      if best_ref.insert_path else "")
        insert_check = None
        if insert_seq:
            insert_check = reference_verdict(our, insert_seq, features=features,
                                             support_rows=rows, runs=runs, insert=True)
            v.insert_identity = insert_check.identity
            v.insert_n_snp = sum(1 for d in insert_check.differences if d["kind"] == "SNP")
            v.insert_indel_bp = sum(d["bases"] for d in insert_check.differences
                                    if d["kind"] != "SNP")

        v.verdict = check.verdict

        # Bake the report and its downloads (best-effort; metrics already saved above).
        try:
            _bake_validation(db, v, our, best_ref, best_full, ranked, by_key, res,
                             insert_check, _now)
        except Exception as exc:
            log.warning("ref-validation report bake failed for %s: %s", v.id, exc)

        v.status = models.JOB_DONE
        v.error = None
        v.finished_at = _now()
        db.commit()
        usage.record_validation(db, v)
        return "done"
    except Exception as exc:
        db.rollback()
        v = db.get(models.RefValidation, validation_id)
        if v is not None:
            v.status = models.JOB_ERROR
            v.error = f"{type(exc).__name__}: {exc}"
            v.finished_at = _now()
            db.commit()
            usage.record_validation(db, v)
        log.exception("reference validation %s failed", validation_id)
        return "error"
    finally:
        db.close()
