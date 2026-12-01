"""Database models - the system of record for runs, samples, clients, and jobs.

Relationships mirror the real workflow:
  Run 1─* Sample *─1 Client        (a run holds many barcodes; each maps to a client)
  Sample 1─1 Job                   (one pipeline job per barcode = one run_barcode unit)
  User *─? Client                  (client users are scoped to their Client; operators aren't)
"""

from __future__ import annotations

import datetime as dt
import re
import secrets
import uuid
from typing import Optional

from sqlalchemy import BigInteger, DateTime, ForeignKey, String, Text, UniqueConstraint
from sqlalchemy.orm import Mapped, mapped_column, relationship

from .db import Base

# --- lightweight string enums (kept as plain str for easy templating/JSON) ---
JOB_PENDING = "pending"    # registered, not yet run
JOB_QUEUED = "queued"      # enqueued, waiting for a worker
JOB_RUNNING = "running"
JOB_DONE = "done"
JOB_ERROR = "error"


def _utcnow() -> dt.datetime:
    return dt.datetime.now(dt.timezone.utc)


def _short_token() -> str:
    """A short, human-quotable public id for a run (e.g. 'a1b2c3d4')."""
    return uuid.uuid4().hex[:8]


def _public_id() -> str:
    """An unguessable, URL-safe capability token for a share link.

    128 bits of entropy from :mod:`secrets` (``token_urlsafe(16)`` -> ~22 URL-safe
    chars). Unlike :func:`_short_token` (32-bit, cosmetic, non-unique) this IS the
    security-bearing value: possession of the token grants read/download access to
    the resource via the ``/r/<public_id>`` routes, so it must never be guessable.
    Minted per :class:`Sample` (the share unit is a single report), and also carried on
    :class:`Run` from the earlier run-level scheme (kept but no longer surfaced/routed).
    """
    return secrets.token_urlsafe(16)


# Shape of a valid ``public_id`` (mirrors ``app._TOKEN_RE``). Authorisers validate against
# this before touching the DB so a malformed token is a cheap 404, never a query.
PUBLIC_ID_RE = re.compile(r"^[A-Za-z0-9_-]{22,64}$")


# An OAuth-only user (e.g. "Sign in with GitHub") has no local password, but ``password_hash``
# is a non-nullable column and the additive migration mechanism only ADDs columns (it never
# alters nullability), so for cross-DB safety we store this UNVERIFIABLE sentinel instead of a
# real bcrypt hash. It is deliberately NOT a valid bcrypt hash: ``auth.verify_password`` runs
# ``bcrypt.checkpw`` against it, which raises on a non-hash string and is caught to return
# False - so local password login against an OAuth-only account always fails closed, never
# errors and never succeeds. Any password the user submits (including the empty string) is
# rejected. See ``auth._authenticate_local``.
OAUTH_NO_PASSWORD_SENTINEL = "!oauth:no-local-password!"


class Client(Base):
    """Optional label a user may tag their own samples with (e.g. an end customer). Purely
    descriptive now - access control is by run owner, not by client."""

    __tablename__ = "client"

    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str] = mapped_column(String(200), unique=True)
    contact_email: Mapped[Optional[str]] = mapped_column(String(200), default=None)
    created_at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow)

    samples: Mapped[list["Sample"]] = relationship(back_populates="client")


class User(Base):
    """A single flat role for everyone. ``is_superuser`` (the old 'operator') can see and
    manage every user's runs; a normal user sees and manages only their own uploads."""

    __tablename__ = "user"

    id: Mapped[int] = mapped_column(primary_key=True)     # this is the per-user uid
    email: Mapped[str] = mapped_column(String(200), unique=True, index=True)
    # ``email`` stays the unique handle for every account. ``password_hash`` holds a bcrypt hash
    # for local accounts, or ``OAUTH_NO_PASSWORD_SENTINEL`` for an OAuth-only user (no password).
    password_hash: Mapped[str] = mapped_column(String(255))
    # Optional social-login identity. NULL for a plain email/password account. ``oauth_provider``
    # is the provider name ("github") and ``oauth_sub`` is that provider's STABLE subject id
    # (GitHub's numeric user id, stored as a string) - the immutable key we find-or-create on,
    # so a user renaming their GitHub handle or email still resolves to the same local account.
    oauth_provider: Mapped[Optional[str]] = mapped_column(String(20), default=None)
    oauth_sub: Mapped[Optional[str]] = mapped_column(String(64), default=None, index=True)
    is_superuser: Mapped[bool] = mapped_column(default=False)
    banned: Mapped[bool] = mapped_column(default=False)    # reversible sign-in block (superuser-set)
    # Every session carries the number this held when it began; bumping it ("sign out
    # everywhere", a ban) ends them all without a session store to purge.
    session_gen: Mapped[int] = mapped_column(default=0)
    last_login: Mapped[Optional[dt.datetime]] = mapped_column(DateTime(timezone=True), default=None)
    last_ip: Mapped[Optional[str]] = mapped_column(String(64), default=None)
    created_at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow)
    # A superuser turned the API on for this account (PLASVALIDATE_API=approved; api_tokens.py)
    api_enabled: Mapped[bool] = mapped_column(default=False)


LAB_MEMBER = "member"      # sees the lab's runs, validates, exports, requeues; uses its designs
LAB_MANAGER = "manager"    # also deletes the lab's runs, edits its designs, manages its members
LAB_ROLES = (LAB_MEMBER, LAB_MANAGER)


class Lab(Base):
    """A group of accounts that work as a team (labs.py): runs, reference sets and
    configurations saved to a lab (their ``lab_id``) are its members' as well as their owner's.
    Ownership, quota and retention stay with the owner."""

    __tablename__ = "lab"

    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str] = mapped_column(String(120))
    created_at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow)

    members: Mapped[list["LabMember"]] = relationship(
        back_populates="lab", cascade="all, delete-orphan", order_by="LabMember.id")


class LabMember(Base):
    __tablename__ = "lab_member"
    __table_args__ = (UniqueConstraint("lab_id", "user_id"),)

    id: Mapped[int] = mapped_column(primary_key=True)
    lab_id: Mapped[int] = mapped_column(ForeignKey("lab.id"), index=True)
    user_id: Mapped[int] = mapped_column(ForeignKey("user.id"), index=True)
    role: Mapped[str] = mapped_column(String(10), default=LAB_MEMBER)
    created_at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow)

    lab: Mapped["Lab"] = relationship(back_populates="members")
    user: Mapped["User"] = relationship()


class Run(Base):
    __tablename__ = "run"

    id: Mapped[int] = mapped_column(primary_key=True)
    # Short public identifier, shown in the UI and used to name archive copies, so a run
    # is quotable ("run a1b2c3d4") without leaning on the autoincrement id.
    token: Mapped[str] = mapped_column(String(32), default=_short_token, index=True)
    # RETIRED run-level share token. Sharing is now PER REPORT (see ``Sample.public_id``), so
    # nothing surfaces or routes this any more. The column is KEPT (the additive migration
    # can't cleanly drop it, and it stays populated + unique) but grants no access - there are
    # no run-level ``/r/`` routes. Distinct from the cosmetic ``token`` above.
    public_id: Mapped[str] = mapped_column(
        String(64), default=_public_id, unique=True, index=True
    )
    # Run-level share token for the read-only run page (``/r/run/<share_id>``): lists every
    # sample of THIS run with its status and links each to its own per-report ``/r/`` link.
    # A NEW column rather than reviving ``public_id``, so any link minted under the retired
    # run-level scheme stays dead. 128-bit, from ``secrets``, unique (backfilled in db.py).
    share_id: Mapped[str] = mapped_column(
        String(64), default=_public_id, unique=True, index=True
    )
    name: Mapped[str] = mapped_column(String(300))
    owner_id: Mapped[Optional[int]] = mapped_column(ForeignKey("user.id"), default=None, index=True)
    # The lab it is saved to (labs.py): its members see it too. NULL: the owner's alone.
    lab_id: Mapped[Optional[int]] = mapped_column(ForeignKey("lab.id"), default=None, index=True)
    raw_path: Mapped[str] = mapped_column(Text)                         # fastq_pass on persistent disk
    sample_sheet_path: Mapped[Optional[str]] = mapped_column(Text, default=None)
    status: Mapped[str] = mapped_column(String(20), default="registered")
    # A run is a DRAFT until the operator submits it from the configure screen. Drafts are
    # hidden from the console and discarded if the operator leaves without submitting; only
    # on submit is it queued and shown. (Raw input is deleted once a run finishes - a re-run
    # means re-uploading - so all configuration happens on the pre-submit configure screen.)
    submitted: Mapped[bool] = mapped_column(default=False, index=True)
    # Once every sample has finished, look for where a sample's second plasmid comes from
    # among the run's other plasmids (validation_engine.crosscheck). Set on the configure
    # screen; labels only.
    crosscheck: Mapped[bool] = mapped_column(default=True)
    # The designs this run's samples are checked against (New run, or the configure screen):
    # a reference set, each sample against its closest design or the one chosen for it
    # (Sample.reference_mode). NULL: checked against nothing, as before.
    ref_set_id: Mapped[Optional[int]] = mapped_column(
        ForeignKey("reference_set.id"), default=None)
    # The primer pairs each sample's insert is found by (validation_engine.inserts), uploaded
    # on the configure screen. NULL: the reference set's stored primers, if it has any.
    primers_path: Mapped[Optional[str]] = mapped_column(Text, default=None)
    # Once a sample finishes, make its reference validation report too (the closest or the
    # chosen design), so the differences' reading is a click away.
    auto_validate: Mapped[bool] = mapped_column(default=True)
    # The owner lets this run's share links (the run page's, and each report's) open its
    # samples' validation reports, read-only. Off unless they turn it on.
    share_validations: Mapped[bool] = mapped_column(default=False)
    # Email when it finishes and before its results are deleted (mail.py): the address someone
    # asked for it at (the owner's, or one given on the no-login page), deleted with the run;
    # and when each message went, so each goes once (a requeue clears them).
    notify_email: Mapped[Optional[str]] = mapped_column(String(200), default=None)
    notified_done_at: Mapped[Optional[dt.datetime]] = mapped_column(DateTime(timezone=True), default=None)
    reminded_at: Mapped[Optional[dt.datetime]] = mapped_column(DateTime(timezone=True), default=None)
    # Archive bookkeeping: a requeue snapshots the run into a read-only copy first.
    # ``is_archived`` marks the frozen copy; ``archived_of`` points back at the live run
    # it was snapshotted from; ``archived_at`` stamps when.
    is_archived: Mapped[bool] = mapped_column(default=False)
    archived_of: Mapped[Optional[int]] = mapped_column(ForeignKey("run.id"), default=None)
    archived_at: Mapped[Optional[dt.datetime]] = mapped_column(DateTime(timezone=True), default=None)
    created_at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow)
    # The owner's retention choice (services.result_retention_days): days its results are kept
    # after the last sample finishes, 0 until they delete them, NULL the server's default. And
    # hours its raw reads are kept, 0 deleted as soon as every sample has finished, NULL the
    # default. When its raw reads were deleted on request ("Delete raw reads now").
    keep_results_days: Mapped[Optional[int]] = mapped_column(default=None)
    keep_reads_hours: Mapped[Optional[int]] = mapped_column(default=None)
    reads_deleted_at: Mapped[Optional[dt.datetime]] = mapped_column(DateTime(timezone=True), default=None)

    owner: Mapped[Optional["User"]] = relationship()
    lab: Mapped[Optional["Lab"]] = relationship()
    samples: Mapped[list["Sample"]] = relationship(
        back_populates="run", cascade="all, delete-orphan"
    )
    ref_set: Mapped[Optional["ReferenceSet"]] = relationship()


# Sample.role: a blank well (validation_engine.samplesheet.ROLE_NEGATIVE), or "" for a sample.
ROLE_NEGATIVE = "negative_control"

# Sample.reference_mode: which design of the run's reference set a sample is checked against.
REF_CLOSEST = "closest"     # the design its plasmid differs from least
REF_CHOSEN = "chosen"       # Sample.reference_id
REF_NONE = "none"           # no reference for this sample
REF_MODES = (REF_CLOSEST, REF_CHOSEN, REF_NONE)


class Configuration(Base):
    """A named, reusable bundle of pipeline settings assignable to samples.

    ``settings_json`` holds only the knobs this config overrides (a subset of
    ``validation_engine.PipelineConfig`` fields); everything else falls back to the
    engine defaults at run time. ``default_approx_size`` supplies an expected plasmid
    size for samples that don't carry their own (e.g. a '7 kb plasmids' config), which
    then anchors reconcile instead of relying on the read-length prediction. Configs are
    per-user (``owner_id``); a sample with no config uses the engine's hardcoded default
    (there is no editable default row - see ``configs.py``).
    """

    __tablename__ = "configuration"

    id: Mapped[int] = mapped_column(primary_key=True)
    owner_id: Mapped[Optional[int]] = mapped_column(ForeignKey("user.id"), default=None, index=True)
    lab_id: Mapped[Optional[int]] = mapped_column(ForeignKey("lab.id"), default=None)   # labs.py
    name: Mapped[str] = mapped_column(String(120))
    is_default: Mapped[bool] = mapped_column(default=False)   # unused now (the default is built-in)
    # A built-in configuration the portal keeps (1.3.1): the engine preset's key ("fast"),
    # owned by no one and read-only, its settings always the engine's (configs.py). NULL for a
    # user's own.
    builtin: Mapped[Optional[str]] = mapped_column(String(20), default=None)
    settings_json: Mapped[str] = mapped_column(Text, default="{}")
    default_approx_size: Mapped[Optional[int]] = mapped_column(default=None)
    notes: Mapped[Optional[str]] = mapped_column(Text, default=None)
    created_at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow)

    samples: Mapped[list["Sample"]] = relationship(back_populates="configuration")
    lab: Mapped[Optional["Lab"]] = relationship()


class Sample(Base):
    __tablename__ = "sample"

    id: Mapped[int] = mapped_column(primary_key=True)
    run_id: Mapped[int] = mapped_column(ForeignKey("run.id"), index=True)
    # Unguessable capability token for login-free sharing of THIS ONE report: every sample
    # gets its own, and the read/download-only ``/r/<public_id>`` routes resolve a sample by
    # it. The share unit is a single report - a sample's token exposes only that sample's
    # report + its own downloads, never its siblings in the same run. 128-bit, from
    # ``secrets``, unique. Nullable during migration, then always populated (see db.py).
    public_id: Mapped[str] = mapped_column(
        String(64), default=_public_id, unique=True, index=True
    )
    barcode: Mapped[str] = mapped_column(String(50))
    alias: Mapped[str] = mapped_column(String(300))
    client_id: Mapped[Optional[int]] = mapped_column(ForeignKey("client.id"), default=None)
    approx_size: Mapped[Optional[int]] = mapped_column(default=None)
    configuration_id: Mapped[Optional[int]] = mapped_column(
        ForeignKey("configuration.id"), default=None
    )
    # The run-level second-plasmid source check for this sample, as JSON (jobs.run_crosscheck):
    # NULL until the whole run has finished (or with the check off).
    crosscheck: Mapped[Optional[str]] = mapped_column(Text, default=None)
    # Which of the run's references this sample is checked against (REF_MODES); with
    # REF_CHOSEN, reference_id is the design. Ignored while the run has no references.
    reference_mode: Mapped[str] = mapped_column(String(10), default=REF_CLOSEST)
    reference_id: Mapped[Optional[int]] = mapped_column(
        ForeignKey("reference.id"), default=None)
    # ROLE_NEGATIVE for a blank well (the sample sheet's type column, or the configure
    # screen): its reads are matched against the run's plasmids, not assembled, and it is
    # judged once the whole run has finished (jobs.run_crosscheck). "" for a sample.
    role: Mapped[str] = mapped_column(String(20), default="")
    # The site its linearisation is measured at (the sample sheet's cut_site, 1.3.4 #43): an
    # enzyme's name or 5-30 bases, winning over its configuration's; "" for none.
    cut_site: Mapped[str] = mapped_column(String(40), default="")

    run: Mapped["Run"] = relationship(back_populates="samples")
    client: Mapped[Optional["Client"]] = relationship(back_populates="samples")
    configuration: Mapped[Optional["Configuration"]] = relationship(back_populates="samples")
    job: Mapped[Optional["Job"]] = relationship(
        back_populates="sample", uselist=False, cascade="all, delete-orphan"
    )
    reference: Mapped[Optional["Reference"]] = relationship()


class Job(Base):
    __tablename__ = "job"

    id: Mapped[int] = mapped_column(primary_key=True)
    sample_id: Mapped[int] = mapped_column(ForeignKey("sample.id"), unique=True)
    status: Mapped[str] = mapped_column(String(20), default=JOB_PENDING)
    verdict: Mapped[Optional[str]] = mapped_column(String(10), default=None)  # PASS|WARN|FAIL
    # WARN/FAIL reasons (joined), so the console pill can explain the verdict at a glance
    # (e.g. an un-polished-draft WARN) without opening the report.
    verdict_reason: Mapped[Optional[str]] = mapped_column(Text, default=None)
    length: Mapped[Optional[int]] = mapped_column(default=None)
    circular: Mapped[Optional[bool]] = mapped_column(default=None)
    agreement: Mapped[Optional[str]] = mapped_column(String(20), default=None)
    # read-anchored consensus base changes (for the report + run-average of the 3 stats)
    refine_subs: Mapped[Optional[int]] = mapped_column(default=None)
    refine_inserted_bp: Mapped[Optional[int]] = mapped_column(default=None)
    refine_deleted_bp: Mapped[Optional[int]] = mapped_column(default=None)
    # The sample's check against the run's references, as JSON (reference_validation.
    # run_summary): which design, identity, differences, verdict. NULL without references.
    reference_result: Mapped[Optional[str]] = mapped_column(Text, default=None)
    # The sizes the plasmid could be if its long homopolymers are miscounted, "lo-hi"
    # (homopolymers.size_range); NULL when the reads agree on every run.
    length_range: Mapped[Optional[str]] = mapped_column(String(40), default=None)
    # The annotation-cache entries its delivered sequence used or made (validation_engine.
    # annotate_cache keys, space-separated: one per size candidate), so deleting the sample
    # can drop them unless another sample still uses the same sequence. NULL before 1.3.1.
    annotate_key: Mapped[Optional[str]] = mapped_column(Text, default=None)
    # The engine preset it ran with when not the default ("fast", 1.3.1), so the run page can
    # say a check was not run; NULL for the default.
    preset: Mapped[Optional[str]] = mapped_column(String(20), default=None)
    # How much of the sample was cut at its cut site, as JSON (validation_engine.linearisation.
    # record; information only), for the run page and the results CSV. NULL without a cut site.
    linearisation: Mapped[Optional[str]] = mapped_column(Text, default=None)
    # The QC by step (validation_engine.qc.qc_steps), as JSON, for the run page's QC ring
    # (1.3.5). NULL for a blank well, and for a sample that finished before 1.3.5.
    qc_steps: Mapped[Optional[str]] = mapped_column(Text, default=None)
    stage: Mapped[Optional[str]] = mapped_column(String(40), default=None)     # furthest stage while running
    worker: Mapped[Optional[str]] = mapped_column(String(100), default=None)
    rq_id: Mapped[Optional[str]] = mapped_column(String(64), default=None)   # RQ job id (for cancel)
    error: Mapped[Optional[str]] = mapped_column(Text, default=None)
    subtree_path: Mapped[Optional[str]] = mapped_column(Text, default=None)    # scratch (tmpfs) work dir
    deliverables_path: Mapped[Optional[str]] = mapped_column(Text, default=None)  # persistent output dir
    queued_at: Mapped[Optional[dt.datetime]] = mapped_column(DateTime(timezone=True), default=None)
    started_at: Mapped[Optional[dt.datetime]] = mapped_column(DateTime(timezone=True), default=None)
    finished_at: Mapped[Optional[dt.datetime]] = mapped_column(DateTime(timezone=True), default=None)

    sample: Mapped["Sample"] = relationship(back_populates="job")

    @property
    def is_viewable(self) -> bool:
        """A report can be shown once the job is running, finished, or errored (an errored
        job shows a partial report of how far it got + the failure)."""
        return self.status in (JOB_RUNNING, JOB_DONE, JOB_ERROR)


# --- reference library + on-demand reference validation (#4) ---------------
class ReferenceSet(Base):
    """A named upload of expected references - the reusable global library.

    Sequences live on disk under ``settings.references_dir/<set id>/`` (files, not the
    DB); each ``Reference`` row holds the paths + cached lengths.
    """

    __tablename__ = "reference_set"

    id: Mapped[int] = mapped_column(primary_key=True)
    owner_id: Mapped[Optional[int]] = mapped_column(ForeignKey("user.id"), default=None, index=True)
    lab_id: Mapped[Optional[int]] = mapped_column(ForeignKey("lab.id"), default=None)   # labs.py
    name: Mapped[str] = mapped_column(String(200))
    notes: Mapped[Optional[str]] = mapped_column(Text, default=None)
    # SHA-256 of its records (references.content_hash): designs uploaded again with another
    # run reuse this set instead of adding a copy. NULL until first worked out.
    content_hash: Mapped[Optional[str]] = mapped_column(String(64), default=None)
    created_at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow)

    references: Mapped[list["Reference"]] = relationship(
        back_populates="ref_set", cascade="all, delete-orphan"
    )
    lab: Mapped[Optional["Lab"]] = relationship()


class Reference(Base):
    """One named expected sequence: the full construct (required) + optional insert
    reference and primers (EPI2ME keeps all three)."""

    __tablename__ = "reference"

    id: Mapped[int] = mapped_column(primary_key=True)
    set_id: Mapped[int] = mapped_column(ForeignKey("reference_set.id"))
    name: Mapped[str] = mapped_column(String(300))
    full_path: Mapped[str] = mapped_column(Text)                                  # full-construct FASTA
    full_length: Mapped[Optional[int]] = mapped_column(default=None)
    insert_path: Mapped[Optional[str]] = mapped_column(Text, default=None)        # optional insert FASTA
    insert_length: Mapped[Optional[int]] = mapped_column(default=None)
    primers_path: Mapped[Optional[str]] = mapped_column(Text, default=None)       # optional primers TSV
    # The design's own GenBank record, when it came as GenBank: its features are lifted onto
    # the clone (validation_engine.design_features) and it is offered as a download.
    genbank_path: Mapped[Optional[str]] = mapped_column(Text, default=None)
    # Check this design as an insert (a region of the plasmid) whatever its length; otherwise
    # one under half the plasmid's length is an insert.
    is_insert: Mapped[bool] = mapped_column(default=False)
    created_at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow)

    ref_set: Mapped["ReferenceSet"] = relationship(back_populates="references")
    # No delete cascade: a validation outlives its reference (its report keeps the design's
    # name and length, copied when it finished), and deleting the reference only detaches it.
    validations: Mapped[list["RefValidation"]] = relationship(
        back_populates="reference", cascade="save-update, merge"
    )


class RefValidation(Base):
    """An on-demand validation of one finished sample against a reference SET.

    Scores the assembly against every reference in the set (``candidates``), picks the
    best match (``reference_id``), and records full-construct + insert metrics. The rich
    HTML report (candidates, QC, variants, base-for-base MSA) is baked to ``report_path``.
    A ``reference_id`` with no ``set_id`` is the legacy single-reference form.
    """

    __tablename__ = "ref_validation"

    id: Mapped[int] = mapped_column(primary_key=True)
    sample_id: Mapped[int] = mapped_column(ForeignKey("sample.id"), index=True)
    set_id: Mapped[Optional[int]] = mapped_column(ForeignKey("reference_set.id"), default=None)
    reference_id: Mapped[Optional[int]] = mapped_column(ForeignKey("reference.id"), default=None)  # best match
    n_candidates: Mapped[Optional[int]] = mapped_column(default=None)
    status: Mapped[str] = mapped_column(String(20), default=JOB_PENDING)
    verdict: Mapped[Optional[str]] = mapped_column(String(10), default=None)      # PASS|WARN|FAIL
    identity: Mapped[Optional[float]] = mapped_column(default=None)
    n_snp: Mapped[Optional[int]] = mapped_column(default=None)
    indel_bp: Mapped[Optional[int]] = mapped_column(default=None)
    redundancy_bp: Mapped[Optional[int]] = mapped_column(default=None)
    insert_identity: Mapped[Optional[float]] = mapped_column(default=None)
    insert_n_snp: Mapped[Optional[int]] = mapped_column(default=None)
    insert_indel_bp: Mapped[Optional[int]] = mapped_column(default=None)
    # The engine's reference check as JSON (reference_validation.ReferenceCheck.to_dict()):
    # verdict reasons and each difference with its reads, so the report can be rebuilt
    # from the row alone. NULL for validations run before it was kept.
    details: Mapped[Optional[str]] = mapped_column(Text, default=None)
    # The design it was checked against and its set, copied when it finished: the report keeps
    # them once the set is deleted (deleting a set detaches its validations, it doesn't delete
    # them).
    reference_name: Mapped[Optional[str]] = mapped_column(String(300), default=None)
    reference_length: Mapped[Optional[int]] = mapped_column(default=None)
    set_name: Mapped[Optional[str]] = mapped_column(String(200), default=None)
    report_path: Mapped[Optional[str]] = mapped_column(Text, default=None)
    rq_id: Mapped[Optional[str]] = mapped_column(String(64), default=None)
    error: Mapped[Optional[str]] = mapped_column(Text, default=None)
    created_at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow)
    finished_at: Mapped[Optional[dt.datetime]] = mapped_column(DateTime(timezone=True), default=None)

    sample: Mapped["Sample"] = relationship()
    reference: Mapped[Optional["Reference"]] = relationship(back_populates="validations")
    ref_set: Mapped[Optional["ReferenceSet"]] = relationship()
    candidates: Mapped[list["RefCandidate"]] = relationship(
        back_populates="validation", cascade="all, delete-orphan",
        order_by="RefCandidate.rank",
    )

    @property
    def ref_name(self) -> Optional[str]:
        """The design's name: from the reference while it exists, else the copy."""
        return self.reference.name if self.reference is not None else self.reference_name

    @property
    def ref_length(self) -> Optional[int]:
        return (self.reference.full_length if self.reference is not None
                else self.reference_length)

    @property
    def ref_set_name(self) -> Optional[str]:
        return self.ref_set.name if self.ref_set is not None else self.set_name


class RefCandidate(Base):
    """One reference's score within a set validation - so a 5-plasmid set logs the
    identity/variants of every candidate, not just the winner."""

    __tablename__ = "ref_candidate"

    id: Mapped[int] = mapped_column(primary_key=True)
    validation_id: Mapped[int] = mapped_column(ForeignKey("ref_validation.id"))
    reference_id: Mapped[int] = mapped_column(ForeignKey("reference.id"))
    identity: Mapped[Optional[float]] = mapped_column(default=None)
    n_snp: Mapped[Optional[int]] = mapped_column(default=None)
    indel_bp: Mapped[Optional[int]] = mapped_column(default=None)
    unaligned_bp: Mapped[Optional[int]] = mapped_column(default=None)
    redundancy_bp: Mapped[Optional[int]] = mapped_column(default=None)
    rank: Mapped[Optional[int]] = mapped_column(default=None)
    is_best: Mapped[bool] = mapped_column(default=False)

    validation: Mapped["RefValidation"] = relationship(back_populates="candidates")
    reference: Mapped["Reference"] = relationship()


class UsageEvent(Base):
    """One thing the portal did, for usage statistics (usage.py): a run submitted, a sample
    finished or failed, a validation, a cancelled upload, an account made. It names no one: the
    day only (no time), and no account, run, IP address, file name or sequence, so it is kept
    when the run, and the account, are deleted."""

    __tablename__ = "usage_event"

    id: Mapped[int] = mapped_column(primary_key=True)
    day: Mapped[str] = mapped_column(String(10), index=True)          # YYYY-MM-DD, UTC
    event: Mapped[str] = mapped_column(String(30))
    signed_in: Mapped[Optional[bool]] = mapped_column(default=None)    # False: no-login
    n_samples: Mapped[Optional[int]] = mapped_column(default=None)     # run_submitted
    verdict: Mapped[Optional[str]] = mapped_column(String(10), default=None)
    error_class: Mapped[Optional[str]] = mapped_column(String(100), default=None)
    queue_wait_s: Mapped[Optional[int]] = mapped_column(default=None)
    run_s: Mapped[Optional[int]] = mapped_column(default=None)
    size_kb: Mapped[Optional[int]] = mapped_column(default=None)       # plasmid, whole kb
    version: Mapped[Optional[str]] = mapped_column(String(20), default=None)


class ErrorEvent(Base):
    """One ERROR the website or a pipeline worker logged (errorlog.py), for the superuser
    /admin/errors page. Unlike a UsageEvent it is a technical record and may name an account,
    a file or an address, so it is deleted after errorlog.KEEP_DAYS."""

    __tablename__ = "error_event"

    id: Mapped[int] = mapped_column(primary_key=True)
    at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow, index=True)
    level: Mapped[str] = mapped_column(String(10))
    process: Mapped[str] = mapped_column(String(40))                   # "web 1234", "worker 5678"
    logger: Mapped[str] = mapped_column(String(100))
    origin: Mapped[str] = mapped_column(String(200))                   # module:function:line
    message: Mapped[str] = mapped_column(Text)
    traceback: Mapped[Optional[str]] = mapped_column(Text, default=None)
    version: Mapped[Optional[str]] = mapped_column(String(20), default=None)


# --- retention, deletion and the audit trail (1.3.1, D1) ---------------------------------
class AuditEvent(Base):
    """Something deleted or changed in a run or an account (audit.py): what, when, who did it
    and to whose run. It holds no sequence, file name, path or internet address, and no email
    address: an account is named by its id and its email is looked up when the page is shown.
    Kept for portal_settings.audit_days (365 by default), and deleted with the account it
    belongs to."""

    __tablename__ = "audit_event"

    id: Mapped[int] = mapped_column(primary_key=True)
    at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow, index=True)
    action: Mapped[str] = mapped_column(String(30))
    actor_kind: Mapped[str] = mapped_column(String(10))   # user|lab|admin|link|system|token
    actor_id: Mapped[Optional[int]] = mapped_column(default=None)        # no FK: outlives the account
    owner_id: Mapped[Optional[int]] = mapped_column(default=None, index=True)
    lab_id: Mapped[Optional[int]] = mapped_column(default=None)
    run_id: Mapped[Optional[int]] = mapped_column(default=None)
    run_token: Mapped[Optional[str]] = mapped_column(String(32), default=None)
    run_name: Mapped[Optional[str]] = mapped_column(String(300), default=None)
    sample_count: Mapped[Optional[int]] = mapped_column(default=None)
    n_bytes: Mapped[Optional[int]] = mapped_column(BigInteger, default=None)
    detail: Mapped[Optional[str]] = mapped_column(Text, default=None)   # small JSON: numbers, keys


class ApiToken(Base):
    """A personal API token (api_tokens.py, 1.3.1 P1b). Only its sha256 is kept: the token is
    shown once, when it is made. ``scopes`` is "read" or "read,submit". Deleted when revoked,
    when it expires (the clean-up) and with the account. A token never carries superuser
    rights."""

    __tablename__ = "api_token"

    id: Mapped[int] = mapped_column(primary_key=True)
    user_id: Mapped[int] = mapped_column(ForeignKey("user.id"), index=True)
    name: Mapped[str] = mapped_column(String(80))
    token_hash: Mapped[str] = mapped_column(String(64), unique=True, index=True)
    prefix: Mapped[str] = mapped_column(String(12))
    scopes: Mapped[str] = mapped_column(String(40), default="read")
    created_at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow)
    last_used_at: Mapped[Optional[dt.datetime]] = mapped_column(DateTime(timezone=True), default=None)
    expires_at: Mapped[Optional[dt.datetime]] = mapped_column(DateTime(timezone=True), default=None)
    revoked_at: Mapped[Optional[dt.datetime]] = mapped_column(DateTime(timezone=True), default=None)


class PortalSetting(Base):
    """A setting a superuser changed on the Settings page (portal_settings.py). A missing row
    means the environment's default."""

    __tablename__ = "portal_setting"

    key: Mapped[str] = mapped_column(String(60), primary_key=True)
    value: Mapped[str] = mapped_column(Text)
    updated_at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow)
    updated_by: Mapped[Optional[int]] = mapped_column(default=None)
