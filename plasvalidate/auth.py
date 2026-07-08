"""Authentication + access control — the per-client isolation the product exists for.

Two roles: ``operator`` (sees/manages everything) and ``client`` (sees only their
own samples). Sessions are signed cookies (Starlette ``SessionMiddleware``);
passwords are bcrypt-hashed. The key rule lives in :func:`authorize_sample`.
"""

from __future__ import annotations

import bcrypt
from fastapi import Depends, HTTPException, Request, status
from sqlalchemy.orm import Session

from . import models
from .db import get_session


def hash_password(password: str) -> str:
    # bcrypt hashes at most 72 bytes; truncate explicitly (its own behaviour) so a
    # long passphrase can't raise. Use the maintained bcrypt lib directly (passlib
    # is unmaintained and breaks with modern bcrypt).
    return bcrypt.hashpw(password.encode("utf-8")[:72], bcrypt.gensalt()).decode("utf-8")


def verify_password(password: str, password_hash: str) -> bool:
    try:
        return bcrypt.checkpw(password.encode("utf-8")[:72], password_hash.encode("utf-8"))
    except (ValueError, TypeError):
        return False


def login_session(request: Request, user: models.User) -> None:
    request.session["user_id"] = user.id


def logout_session(request: Request) -> None:
    request.session.clear()


def current_user(
    request: Request, db: Session = Depends(get_session)
) -> models.User:
    """Resolve the logged-in user or 401. Use for any authenticated route."""
    uid = request.session.get("user_id")
    if not uid:
        raise HTTPException(status.HTTP_401_UNAUTHORIZED, "not authenticated")
    user = db.get(models.User, uid)
    if user is None:
        request.session.clear()
        raise HTTPException(status.HTTP_401_UNAUTHORIZED, "session invalid")
    return user


def optional_user(
    request: Request, db: Session = Depends(get_session)
) -> models.User | None:
    """Like :func:`current_user` but returns None instead of raising (for landing pages)."""
    uid = request.session.get("user_id")
    return db.get(models.User, uid) if uid else None


def require_operator(user: models.User = Depends(current_user)) -> models.User:
    if not user.is_operator:
        raise HTTPException(status.HTTP_403_FORBIDDEN, "operator access required")
    return user


def authorize_sample(sample: models.Sample, user: models.User) -> None:
    """Raise 404 unless *user* may see *sample*.

    Operators may see everything. Clients may see only samples assigned to their
    client. We use 404 (not 403) so a client can't probe which sample ids exist.
    """
    if user.is_operator:
        return
    if sample.client_id is not None and sample.client_id == user.client_id:
        return
    raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
