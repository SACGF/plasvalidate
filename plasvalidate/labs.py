"""Lab groups: accounts that work as a team (C3).

A run, reference set or configuration belongs to one account (its owner, whose quota and
retention apply), and may also be saved to one of the owner's labs (``lab_id``). Every member
of that lab can then see and use it:

* a member sees the lab's runs, validates, exports and requeues them, and uses the lab's
  reference sets and configurations;
* a manager can also delete the lab's runs and their samples, reset their share links, edit
  and delete the lab's sets and configurations, and manage the lab's members.

Members are added by the email of an existing account (nothing is sent). Leaving a lab ends
access to what others saved to it; what you saved to it stays (that is the lab's work) until
you take it back. Deleting a lab gives its things back to their owners alone; nothing is
deleted.
"""

from __future__ import annotations

from sqlalchemy import false, or_, select, update
from sqlalchemy.orm import Session

from . import models

MAX_LABS_PER_USER = 20
MAX_MEMBERS = 200


def memberships(db: Session, user_id: int) -> dict[int, str]:
    """``{lab id: role}`` for every lab *user_id* is in."""
    return dict(db.execute(select(models.LabMember.lab_id, models.LabMember.role)
                           .where(models.LabMember.user_id == user_id)).all())


def role(db: Session, user_id: int, lab_id: int | None) -> str | None:
    if lab_id is None:
        return None
    return db.scalar(select(models.LabMember.role).where(
        models.LabMember.lab_id == lab_id, models.LabMember.user_id == user_id))


def user_labs(db: Session, user_id: int) -> list[models.Lab]:
    return db.scalars(select(models.Lab).join(models.LabMember)
                      .where(models.LabMember.user_id == user_id)
                      .order_by(models.Lab.name, models.Lab.id)).all()


def may(db: Session, user, owner_id: int | None, lab_id: int | None, *,
        manage: bool = False) -> bool:
    """True if *user* may use (or, with *manage*, change or delete) a thing owned by
    *owner_id* and saved to *lab_id*: its owner, a superuser, or a member (manager) of its lab."""
    if user is None:
        return False
    if user.is_superuser or (owner_id is not None and owner_id == user.id):
        return True
    r = role(db, user.id, lab_id)
    return r == models.LAB_MANAGER if manage else r is not None


def visible(column_owner, column_lab, db: Session, user):
    """A WHERE clause for the rows *user* sees: their own and their labs'."""
    labs = list(memberships(db, user.id))
    return or_(column_owner == user.id, column_lab.in_(labs) if labs else false())


def check_lab_choice(db: Session, user, lab_id: int | None) -> int | None:
    """*lab_id* if *user* may save something to it (a member, or a superuser), None for "me";
    ValueError otherwise."""
    if lab_id is None:
        return None
    if db.get(models.Lab, lab_id) is None or not (
            user.is_superuser or role(db, user.id, lab_id) is not None):
        raise ValueError("you are not a member of that lab")
    return lab_id


def _name(name: str) -> str:
    name = " ".join((name or "").split())[:120]
    if not name:
        raise ValueError("give the lab a name")
    return name


def create_lab(db: Session, user, name: str) -> models.Lab:
    if len(memberships(db, user.id)) >= MAX_LABS_PER_USER:
        raise ValueError(f"an account can be in at most {MAX_LABS_PER_USER} labs")
    lab = models.Lab(name=_name(name))
    db.add(lab)
    db.flush()
    db.add(models.LabMember(lab_id=lab.id, user_id=user.id, role=models.LAB_MANAGER))
    db.commit()
    return lab


def rename_lab(db: Session, lab: models.Lab, name: str) -> None:
    lab.name = _name(name)
    db.commit()


def add_member(db: Session, lab: models.Lab, email: str,
               role_: str = models.LAB_MEMBER) -> models.User:
    from .config import is_internal_email
    if role_ not in models.LAB_ROLES:
        raise ValueError("unknown role")
    email = (email or "").strip().lower()
    user = db.scalar(select(models.User).where(models.User.email == email))
    if user is None or is_internal_email(email):
        raise ValueError(f"there is no account {email or '(blank)'}; they need to sign up first")
    if role(db, user.id, lab.id) is not None:
        raise ValueError(f"{email} is already in this lab")
    if len(_members(db, lab)) >= MAX_MEMBERS:
        raise ValueError(f"a lab can have at most {MAX_MEMBERS} members")
    if len(memberships(db, user.id)) >= MAX_LABS_PER_USER:
        raise ValueError(f"{email} is already in {MAX_LABS_PER_USER} labs")
    lab.members.append(models.LabMember(user_id=user.id, role=role_))
    db.commit()
    return user


def _members(db: Session, lab: models.Lab) -> list[models.LabMember]:
    """The lab's members as the database has them now (the session keeps objects across
    commits, and another request may have changed them)."""
    db.refresh(lab, ["members"])
    return list(lab.members)


def _managers(members) -> list[models.LabMember]:
    return [m for m in members if m.role == models.LAB_MANAGER]


def set_role(db: Session, lab: models.Lab, user_id: int, role_: str) -> None:
    if role_ not in models.LAB_ROLES:
        raise ValueError("unknown role")
    members = _members(db, lab)
    m = next((m for m in members if m.user_id == user_id), None)
    if m is None:
        raise ValueError("not a member of this lab")
    if (m.role == models.LAB_MANAGER and role_ != models.LAB_MANAGER
            and len(_managers(members)) == 1):
        raise ValueError("a lab needs a manager: make someone else a manager first")
    m.role = role_
    db.commit()


def remove_member(db: Session, lab: models.Lab, user_id: int) -> None:
    """Take *user_id* out of *lab* (leaving, or removed by a manager). The last manager can't
    leave while there are other members; the last member leaving deletes the lab."""
    members = _members(db, lab)
    m = next((m for m in members if m.user_id == user_id), None)
    if m is None:
        raise ValueError("not a member of this lab")
    if len(members) == 1:
        delete_lab(db, lab)
        return
    if m.role == models.LAB_MANAGER and len(_managers(members)) == 1:
        raise ValueError("a lab needs a manager: make someone else a manager first, "
                         "or delete the lab")
    lab.members.remove(m)
    db.commit()


def delete_lab(db: Session, lab: models.Lab) -> None:
    """Delete a lab. Its runs, reference sets and configurations stay, their owners' alone."""
    for model in (models.Run, models.ReferenceSet, models.Configuration):
        db.execute(update(model).where(model.lab_id == lab.id).values(lab_id=None)
                   .execution_options(synchronize_session=False))
    db.delete(lab)
    db.commit()
    db.expire_all()


def forget_user(db: Session, user_id: int) -> None:
    """Before an account is deleted: take it out of its labs. A lab left with no members is
    deleted; one left with no manager makes its longest-standing member a manager."""
    for lab in user_labs(db, user_id):
        members = _members(db, lab)
        rest = [m for m in members if m.user_id != user_id]
        if not rest:
            delete_lab(db, lab)
            continue
        for m in members:
            if m.user_id == user_id:
                lab.members.remove(m)
        if not _managers(rest):
            rest[0].role = models.LAB_MANAGER
        db.commit()
