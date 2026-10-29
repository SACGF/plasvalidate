"""The Redeploy button on the Workers page: ask the server to run scripts/redeploy.sh.

The website can't run the redeploy itself: redeploy.sh stops the service the website runs in,
and needs root for that. So the button only leaves a request file in the data directory. A
root-owned systemd path unit on the server (plasvalidate-redeploy.path, see "Redeploy from the
admin page" in docs/deploy.md) sees it and starts plasvalidate-redeploy.service, which deletes
the request and runs scripts/redeploy_requested.sh: redeploy.sh as the checkout's owner, as an
operator would over SSH (drain, regression check, pull, restart). Without those units nothing
picks the request up, and the page says so.

That script writes its progress to STATE_DIR (status.json and redeploy.log), a directory
systemd creates root-owned and readable by the portal's group; this module only reads it. The
website writes nothing a root process reads, so a bug in the website can't become root
through this: the most a forged request can do is redeploy the branch the server already
tracks.
"""

from __future__ import annotations

import datetime as dt
import json
import os
import re
from pathlib import Path

from .config import settings
from .errorlog import redact

REQUEST_NAME = "redeploy.request"
LAST_NAME = "last_request.json"
STALE_RUNNING = dt.timedelta(hours=3)      # a "running" status this old didn't finish
UNCLAIMED = dt.timedelta(seconds=90)       # a request nobody has taken after this: no units?
LOG_LINES = 80
REPO = Path(__file__).resolve().parents[1]
# A terminal's escape sequences: redeploy.sh colours its headings and warnings, and its log keeps
# the codes, which the Deploy card showed as text ("[1;36m==> Checking ...[0m").
_ANSI = re.compile(r"\x1b(?:\[[0-?]*[ -/]*[@-~]|\][^\x07\x1b]*(?:\x07|\x1b\\)|[@-Z\\-_])")


def request_dir() -> Path:
    return settings.data_dir / "deploy"


def state_dir() -> Path:
    return Path(os.environ.get("PLASVALIDATE_REDEPLOY_STATE", "/var/lib/plasvalidate-redeploy"))


def _now() -> dt.datetime:
    return dt.datetime.now(dt.timezone.utc)


def _when(text) -> dt.datetime | None:
    try:
        t = dt.datetime.fromisoformat(str(text).replace("Z", "+00:00"))
    except (TypeError, ValueError):
        return None
    return t if t.tzinfo else t.replace(tzinfo=dt.timezone.utc)


def _read_json(path: Path) -> dict:
    try:
        data = json.loads(path.read_text())
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _write_json(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(data))
    os.replace(tmp, path)


def deployed_commit() -> str | None:
    """The short commit the checkout is on, read from .git without running git (the service's
    user doesn't own the checkout, and git refuses to run in it)."""
    git = REPO / ".git"
    try:
        head = (git / "HEAD").read_text().strip()
        if not head.startswith("ref: "):
            return head[:7] or None
        ref = head[5:]
        loose = git / ref
        if loose.is_file():
            return loose.read_text().strip()[:7] or None
        for line in (git / "packed-refs").read_text().splitlines():
            if line.endswith(" " + ref):
                return line.split(" ", 1)[0][:7]
    except OSError:
        pass
    return None


def strip_ansi(text: str) -> str:
    """*text* without terminal colour codes and other escape sequences."""
    return _ANSI.sub("", text)


def status() -> dict:
    """What the Deploy card shows: a waiting request, the redeploy running or the last one's
    result, and the end of its log."""
    now = _now()
    out: dict = {"state": "idle", "request": None, "unclaimed": False, "last": None,
                 "log": "", "commit": deployed_commit()}
    req_path = request_dir() / REQUEST_NAME
    if req_path.exists():
        req = _read_json(req_path)
        out["request"] = {"by": req.get("by"), "at": _when(req.get("at"))}
        at = out["request"]["at"]
        out["unclaimed"] = at is None or now - at > UNCLAIMED
    last_req = _read_json(request_dir() / LAST_NAME)
    st = _read_json(state_dir() / "status.json")
    if st:
        started, finished = _when(st.get("started")), _when(st.get("finished"))
        state = st.get("state")
        if state == "running" and started is not None and now - started > STALE_RUNNING:
            state = "stale"
        # how far a redeploy got (None in a status from before these were recorded):
        # whether it stopped the service, pulled the code and the site answered at the end
        out["last"] = {"state": state, "started": started, "finished": finished,
                       "exit": st.get("exit"), "before": st.get("before"),
                       "after": st.get("after"), "by": last_req.get("by"),
                       "stopped": st.get("stopped"), "pulled": st.get("pulled"),
                       "answered": st.get("answered")}
        try:
            lines = (state_dir() / "redeploy.log").read_text(errors="replace").splitlines()
            out["log"] = redact(strip_ansi("\n".join(lines[-LOG_LINES:])))
        except OSError:
            pass
    if out["request"] is not None:
        out["state"] = "requested"
    elif out["last"] and out["last"]["state"] == "running":
        out["state"] = "running"
    return out


def busy() -> bool:
    return status()["state"] in ("requested", "running")


def request(by: str) -> bool:
    """Leave the request for the path unit. False when one is waiting or a redeploy is running."""
    if busy():
        return False
    stamp = {"by": by, "at": _now().isoformat()}
    _write_json(request_dir() / LAST_NAME, stamp)
    _write_json(request_dir() / REQUEST_NAME, stamp)
    return True


def cancel() -> bool:
    """Withdraw a request nothing has picked up yet."""
    try:
        (request_dir() / REQUEST_NAME).unlink()
        return True
    except FileNotFoundError:
        return False


def api_view(st: dict) -> dict:
    """status() for JSON: the page polls it and reloads when the state changes."""
    last = st["last"] or {}
    return {"state": st["state"], "commit": st["commit"],
            "last_state": last.get("state"), "last_finished": str(last.get("finished") or "")}
