"""Line-ups on the run page (validation_engine.lineup): versions of one sequence in a run, side
by side, only where they differ.

Two kinds, both with no design to compare against (a design's clones have their own page,
compare.design_clones):

* ``insert``: each sample's insert between the run's primers (one primer pair at a time),
  when it has no insert reference;
* ``plasmid``: finished plasmids that weren't checked against a design (or didn't align to
  one), blank wells left out.

Worked out when the page is opened and kept as JSON beside the run's deliverables
(``run<id>/_lineup/``), keyed on each member's job, so opening it again is instant and a
re-run of any member is noticed. No table in the database. A label only: nothing here
changes a sequence or a verdict.
"""

from __future__ import annotations

import json
import logging
import re
from pathlib import Path

from validation_engine import lineup as engine

from . import models
from . import references as references_mod
from .config import settings

log = logging.getLogger(__name__)

CACHE_VERSION = 1
KINDS = engine.KINDS


def _rr(s: models.Sample) -> dict:
    try:
        return json.loads(s.job.reference_result or "{}") or {}
    except (ValueError, AttributeError):
        return {}


def _done(s: models.Sample) -> bool:
    return (s.job is not None and s.job.status == models.JOB_DONE
            and s.role != models.ROLE_NEGATIVE)


def _name(s: models.Sample) -> str:
    return s.alias or s.barcode


def _report(s: models.Sample) -> str:
    return f"/samples/{s.id}/report"


def _insert_rows(folder: Path | None) -> list[dict]:
    from validation_engine.steps.inserts import read_summary
    return read_summary(Path(folder) / "inserts.tsv") if folder else []


def _insert_seq(folder: Path, set_name: str) -> str:
    for fa in sorted(Path(folder).glob("*.insert.fasta")):
        for chunk in fa.read_text(encoding="utf-8").split(">")[1:]:
            head, _, body = chunk.partition("\n")
            if re.search(r"\bprimers=" + re.escape(set_name) + r"(\s|$)", head):
                return body.replace("\n", "").upper()
    return ""


def _usable_insert(row: dict) -> bool:
    return row.get("status") == "found" and not row.get("insert_reference")


def options(run: models.Run, deliverables) -> list[dict]:
    """The line-ups the run page offers: each with two or more members."""
    out = []
    sets: dict[str, int] = {}
    plasmids = 0
    for s in run.samples:
        if not _done(s):
            continue
        for r in _insert_rows(deliverables(s)):
            if _usable_insert(r):
                sets[r["primers"]] = sets.get(r["primers"], 0) + 1
        if not _rr(s).get("aligned") and s.job.length:
            plasmids += 1
    for name, n in sorted(sets.items()):
        if n >= 2:
            out.append({"kind": "insert", "set": name, "n": n, "label": f"Inserts ({name})"})
    if plasmids >= 2:
        out.append({"kind": "plasmid", "set": "", "n": plasmids,
                    "label": "Plasmids without a design"})
    return out


def _members(run: models.Run, kind: str, set_name: str, deliverables):
    members, by_key = [], {}
    for s in sorted(run.samples, key=lambda s: s.barcode):
        if not _done(s):
            continue
        folder = deliverables(s)
        extra = {"id": s.id, "barcode": s.barcode, "report": _report(s)}
        if kind == "insert":
            rows = [r for r in _insert_rows(folder) if r.get("primers") == set_name]
            if len(rows) != 1 or not _usable_insert(rows[0]):
                continue
            seq = _insert_seq(folder, set_name)
            asm = references_mod.assembly_path(s)
            L = len(references_mod.load_seq(asm)) if asm else 0
            if not seq or not L:
                continue
            r = rows[0]
            start, end = int(r["start"]), int(r["end"])
            if r.get("strand") == "-":
                extra["to_own"] = lambda i, e=end, n=L: (e - 1 - i) % n + 1
            else:
                extra["to_own"] = lambda i, b=start, n=L: (b - 1 + i) % n + 1
        else:
            if _rr(s).get("aligned"):
                continue
            asm = references_mod.assembly_path(s)
            seq = references_mod.load_seq(asm).upper() if asm else ""
            if not seq:
                continue
        m = engine.Member(s.barcode, _name(s), seq, s.job.verdict or "", extra)
        members.append(m)
        by_key[s.barcode] = s
    return members, by_key


def _key(by_key: dict) -> str:
    return "|".join(f"{bc}:{s.job.id}:{s.job.finished_at}" for bc, s in sorted(by_key.items()))


def _cache_path(run: models.Run, kind: str, set_name: str) -> Path:
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", set_name or "all")
    return (settings.user_deliverables_dir(run.owner_id) / f"run{run.id}" / "_lineup"
            / f"{kind}_{safe}.json")


def lineup(run: models.Run, kind: str, set_name: str, deliverables) -> dict:
    """The run's line-up of *kind* (and primer set): ``{"groups", "too_many", "n"}``, each
    group with its members (name, verdict, report), events (words, carriers and where each is
    on the carrier's own sequence) and aligned rows. Cached (see the module docstring)."""
    if kind not in KINDS:
        raise ValueError(kind)
    members, by_key = _members(run, kind, set_name, deliverables)
    key = f"{CACHE_VERSION}|{kind}|{set_name}|{_key(by_key)}"
    path = _cache_path(run, kind, set_name)
    try:
        kept = json.loads(path.read_text(encoding="utf-8"))
        if kept.get("key") == key:
            return kept
    except (OSError, ValueError):
        pass
    res = engine.line_up_all(members, circular=(kind == "plasmid"))
    groups = []
    for g in res["groups"]:
        if not g.get("names"):
            continue
        groups.append({
            "members": [{"name": m.name, "barcode": m.extra.get("barcode"),
                         "verdict": m.verdict, "report": m.extra.get("report")}
                        for m in g["members"]],
            "left_out": g["left_out"], "frame": g["frame"],
            "frame_length": g["frame_length"],
            "events": [{k: e[k] for k in ("kind", "pos", "frame", "alts", "carriers", "text",
                                          "at")} for e in g["events"]],
            "names": g["names"], "rows": g["rows"], "consensus": g["consensus"]})
    out = {"key": key, "kind": kind, "set": set_name, "groups": groups,
           "too_many": res["too_many"], "n": res["n"]}
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(out), encoding="utf-8")
    except OSError:
        log.warning("line-up cache for run %s not kept", run.id)
    return out


def fasta(group: dict) -> str:
    return engine.fasta(group)


def tsv(m: dict) -> str:
    rows = []
    for n, g in enumerate(m["groups"], 1):
        rows += engine.table_rows(g, group=n, kind=m["kind"], set_name=m["set"])
    return engine.tsv(rows)
