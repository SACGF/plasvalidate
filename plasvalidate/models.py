"""Database models — the system of record for runs, samples, clients, and jobs.

Relationships mirror the real workflow:
  Run 1─* Sample *─1 Client        (a run holds many barcodes; each maps to a client)
  Sample 1─1 Job                   (one pipeline job per barcode = one run_barcode unit)
  User *─? Client                  (client users are scoped to their Client; operators aren't)
"""

from __future__ import annotations

import datetime as dt
from typing import Optional

from sqlalchemy import DateTime, ForeignKey, String, Text, func
from sqlalchemy.orm import Mapped, mapped_column, relationship

from .db import Base

# --- lightweight string enums (kept as plain str for easy templating/JSON) ---
ROLE_OPERATOR = "operator"
ROLE_CLIENT = "client"

JOB_PENDING = "pending"    # registered, not yet run
JOB_QUEUED = "queued"      # enqueued, waiting for a worker
JOB_RUNNING = "running"
JOB_DONE = "done"
JOB_ERROR = "error"


def _utcnow() -> dt.datetime:
    return dt.datetime.now(dt.timezone.utc)


class Client(Base):
    __tablename__ = "client"

    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str] = mapped_column(String(200), unique=True)
    contact_email: Mapped[Optional[str]] = mapped_column(String(200), default=None)
    created_at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow)

    samples: Mapped[list["Sample"]] = relationship(back_populates="client")
    users: Mapped[list["User"]] = relationship(back_populates="client")


class User(Base):
    __tablename__ = "user"

    id: Mapped[int] = mapped_column(primary_key=True)
    email: Mapped[str] = mapped_column(String(200), unique=True, index=True)
    role: Mapped[str] = mapped_column(String(20), default=ROLE_CLIENT)
    password_hash: Mapped[str] = mapped_column(String(255))
    client_id: Mapped[Optional[int]] = mapped_column(ForeignKey("client.id"), default=None)
    created_at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow)

    client: Mapped[Optional["Client"]] = relationship(back_populates="users")

    @property
    def is_operator(self) -> bool:
        return self.role == ROLE_OPERATOR


class Run(Base):
    __tablename__ = "run"

    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str] = mapped_column(String(300))
    operator_id: Mapped[Optional[int]] = mapped_column(ForeignKey("user.id"), default=None)
    raw_path: Mapped[str] = mapped_column(Text)                         # fastq_pass on persistent disk
    sample_sheet_path: Mapped[Optional[str]] = mapped_column(Text, default=None)
    status: Mapped[str] = mapped_column(String(20), default="registered")
    created_at: Mapped[dt.datetime] = mapped_column(DateTime(timezone=True), default=_utcnow)

    samples: Mapped[list["Sample"]] = relationship(
        back_populates="run", cascade="all, delete-orphan"
    )


class Sample(Base):
    __tablename__ = "sample"

    id: Mapped[int] = mapped_column(primary_key=True)
    run_id: Mapped[int] = mapped_column(ForeignKey("run.id"))
    barcode: Mapped[str] = mapped_column(String(50))
    alias: Mapped[str] = mapped_column(String(300))
    client_id: Mapped[Optional[int]] = mapped_column(ForeignKey("client.id"), default=None)
    approx_size: Mapped[Optional[int]] = mapped_column(default=None)

    run: Mapped["Run"] = relationship(back_populates="samples")
    client: Mapped[Optional["Client"]] = relationship(back_populates="samples")
    job: Mapped[Optional["Job"]] = relationship(
        back_populates="sample", uselist=False, cascade="all, delete-orphan"
    )


class Job(Base):
    __tablename__ = "job"

    id: Mapped[int] = mapped_column(primary_key=True)
    sample_id: Mapped[int] = mapped_column(ForeignKey("sample.id"), unique=True)
    status: Mapped[str] = mapped_column(String(20), default=JOB_PENDING)
    verdict: Mapped[Optional[str]] = mapped_column(String(10), default=None)  # PASS|WARN|FAIL
    length: Mapped[Optional[int]] = mapped_column(default=None)
    circular: Mapped[Optional[bool]] = mapped_column(default=None)
    agreement: Mapped[Optional[str]] = mapped_column(String(20), default=None)
    stage: Mapped[Optional[str]] = mapped_column(String(40), default=None)     # furthest stage while running
    worker: Mapped[Optional[str]] = mapped_column(String(100), default=None)
    rq_id: Mapped[Optional[str]] = mapped_column(String(64), default=None)   # RQ job id (for cancel)
    error: Mapped[Optional[str]] = mapped_column(Text, default=None)
    subtree_path: Mapped[Optional[str]] = mapped_column(Text, default=None)    # scratch (tmpfs) work dir
    deliverables_path: Mapped[Optional[str]] = mapped_column(Text, default=None)  # persistent output dir
    started_at: Mapped[Optional[dt.datetime]] = mapped_column(DateTime(timezone=True), default=None)
    finished_at: Mapped[Optional[dt.datetime]] = mapped_column(DateTime(timezone=True), default=None)

    sample: Mapped["Sample"] = relationship(back_populates="job")

    @property
    def is_viewable(self) -> bool:
        """A report can be shown once the job is running or finished."""
        return self.status in (JOB_RUNNING, JOB_DONE)
