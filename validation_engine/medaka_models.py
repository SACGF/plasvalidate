"""Medaka's models: which ones a run can need, which are installed, and fetching them (1.3.1).

An offline site installs every model it can need ahead of time (``validation-engine models
fetch``), and an ``--offline`` run (or ``PLASVALIDATE_OFFLINE=1``) stops at the start when a
model the reads need isn't installed, naming it, instead of letting Medaka try to download it.
Without that, a missing model made the polish fail (a FAIL whose reason was to run the sample
again), and behind a firewall that drops packets Medaka's download, which has no timeout, could
hang.

Everything about the models is read from Medaka's own tables, in Medaka's own Python (the one
its ``medaka`` script runs with), in one subprocess per process:

- ``catalogue``: the model names Medaka knows, its basecaller-to-model table, the bacterial
  methylation model and the basecaller models it suits, Medaka's default consensus model and
  the folders it keeps models in;
- ``model_set``: the default set (the bacterial model, PlasValidate's ``--no-bacteria`` model,
  Medaka's default, and every hac basecaller's own model, worked out from the tables) or all;
- ``models_for_reads``: the models each barcode's reads need, as ``polish_barcode`` would pick
  them, from the first reads' headers;
- ``fetch``: download (``resolve_model``, in Medaka's Python, with a socket timeout) or copy
  from a folder of ``*_model_pt.tar.gz`` files, checking that each file opens.

The basecaller plan for ``--basecaller-model`` (I3b) is here too, so the polish and the pre-run
check agree on it.
"""

from __future__ import annotations

import difflib
import functools
import json
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

MODEL_SUFFIX = "_model_pt.tar.gz"
_TIMEOUT = 120
# seconds a download in ``fetch`` may wait on the network before it gives up
DOWNLOAD_TIMEOUT = 60


class ModelMissing(RuntimeError):
    """A Medaka model the reads need isn't installed, and the run is offline."""


@dataclass(frozen=True)
class Catalogue:
    known: tuple[str, ...]                    # every model name Medaka accepts
    basecallers: dict                         # basecaller model -> its consensus model
    bacterial: str                            # the bacterial methylation model
    bacterial_compatible: tuple[str, ...]     # consensus models the bacterial model suits
    default_consensus: str                    # Medaka's default (no model in the headers)
    stores: tuple[str, ...]                   # folders Medaka looks for model files in


_CATALOGUE = """
import json, medaka.options as o
print(json.dumps({
    "known": list(o.allowed_models),
    "basecallers": {k: v[0] for k, v in o.basecaller_models.items() if v[0]},
    "bacterial": o.bact_methyl_model,
    "bacterial_compatible": list(o.bact_methyl_compatible_models),
    "default_consensus": o.default_models["consensus"],
    "stores": [str(p) for p in o.model_stores]}))
"""

# {barcode: consensus model of its reads' basecaller, or null}: Medaka's own reading of the
# headers (model_from_basecaller, without the bacterial override)
_READS_MODEL = """
import json, sys, logging
logging.disable(logging.CRITICAL)
import medaka.models as mdl
out = {}
for bc, path in json.loads(sys.argv[1]).items():
    try:
        out[bc] = mdl.model_from_basecaller(path, variant=False, bacteria=False)
    except Exception:
        out[bc] = None
print(json.dumps(out))
"""

_FETCH = """
import json, os, socket, sys, logging
logging.disable(logging.CRITICAL)
socket.setdefaulttimeout(float(sys.argv[2]))
import medaka.models as mdl
out = {}
for name in json.loads(sys.argv[1]):
    try:
        path = mdl.resolve_model(name)
        with mdl.open_model(path) as m:
            m.get_meta("model_function")
        out[name] = {"path": os.path.abspath(path)}
    except Exception as exc:
        out[name] = {"error": f"{type(exc).__name__}: {exc}"}
print(json.dumps(out))
"""

_CHECK_FILE = """
import json, sys, logging
logging.disable(logging.CRITICAL)
import medaka.models as mdl
try:
    with mdl.open_model(sys.argv[1]) as m:
        m.get_meta("model_function")
    print(json.dumps({"ok": True}))
except Exception as exc:
    print(json.dumps({"error": f"{type(exc).__name__}: {exc}"}))
"""


def medaka_python(medaka_cmd: str = "medaka_consensus") -> str | None:
    """The Python Medaka's ``medaka`` script runs with, or None without Medaka."""
    from .steps.polish import _script_python
    medaka = shutil.which("medaka")
    return _script_python(medaka) if medaka else None


def _run(script: str, *args: str, timeout: float = _TIMEOUT) -> dict | None:
    python = medaka_python()
    if not python:
        return None
    try:
        out = subprocess.run([python, "-c", script, *args], capture_output=True, text=True,
                             timeout=timeout, check=True).stdout
        return json.loads(out.strip().splitlines()[-1])
    except (OSError, subprocess.SubprocessError, ValueError, IndexError):
        return None


@functools.lru_cache(maxsize=1)
def catalogue(medaka_cmd: str = "medaka_consensus") -> Catalogue | None:
    """Medaka's tables (see the module docstring), or None without Medaka. Cached for the
    process."""
    got = _run(_CATALOGUE)
    if not got:
        return None
    return Catalogue(tuple(got["known"]), dict(got["basecallers"]), got["bacterial"],
                     tuple(got["bacterial_compatible"]), got["default_consensus"],
                     tuple(got["stores"]))


def installed(cat: Catalogue, name: str) -> Path | None:
    """Where the model *name* is installed (or *name* itself when it is a file), else None."""
    if not name:
        return None
    if os.path.sep in name or name.endswith(MODEL_SUFFIX):
        return Path(name) if Path(name).is_file() else None
    for store in cat.stores:
        p = Path(store) / f"{name}{MODEL_SUFFIX}"
        if p.is_file():
            return p
    return None


def consensus_model(cat: Catalogue, name: str) -> str:
    """A model name as Medaka resolves it: ``<basecaller>:consensus`` gives that basecaller's
    consensus model; any other name is itself."""
    if ":" in name and not os.path.exists(name):
        bc, variety = name.rsplit(":", 1)
        if variety == "consensus" and bc in cat.basecallers:
            return cat.basecallers[bc]
    return name


def _consensus_models(cat: Catalogue) -> list[str]:
    return [m for m in cat.known if "_variant" not in m and "_snp" not in m]


def model_set(cat: Catalogue, which: str = "default") -> list[str]:
    """The models to install: "default" (the bacterial model, PlasValidate's --no-bacteria
    model, Medaka's default and every hac basecaller's own model, from Medaka's tables) or
    "all" (every consensus model Medaka knows)."""
    from .config import PipelineConfig
    if which == "all":
        return sorted(set(_consensus_models(cat)))
    if which != "default":
        raise ValueError(f"model set must be default or all, not {which!r}")
    hac = {m for bc, m in cat.basecallers.items() if "_hac@" in bc}
    base = [cat.bacterial, PipelineConfig.medaka_model, cat.default_consensus]
    out = list(dict.fromkeys(base))
    out += sorted(hac - set(out))
    return out


def unknown_basecaller(cat: Catalogue, name: str) -> str | None:
    """An error naming the three closest known basecaller models, or None when *name* is one
    Medaka knows."""
    if name in cat.basecallers:
        return None
    close = difflib.get_close_matches(name, list(cat.basecallers), n=3, cutoff=0.0)
    return (f"--basecaller-model {name!r} is not a basecaller model Medaka knows"
            + (f"; the closest are {', '.join(close)}" if close else ""))


@dataclass(frozen=True)
class Plan:
    """How one barcode is polished for a basecaller model given (``--basecaller-model``)."""
    model: str            # the first pass's -m (Medaka's form)
    bacteria: bool        # always False: the model is named
    hybrid: bool          # a hac model, then the bacterial pass (the strand hybrid)
    label: str            # polish_summary.tsv's model column


def basecaller_plan(basecaller: str, bacteria: bool, cat: Catalogue | None) -> Plan:
    """The polish for reads from *basecaller* (see docs/pipeline-settings.md):

    - bacteria on, a basecaller the bacterial model suits, not hac: the bacterial model, named;
    - bacteria on, a hac basecaller it suits: its own consensus model, then the bacterial pass;
    - a basecaller the bacterial model doesn't suit (R9, v3.5, 260 bps), or --no-bacteria:
      its own consensus model, one pass.
    """
    own = f"{basecaller}:consensus"
    consensus = cat.basecallers.get(basecaller, "") if cat else ""
    suits = bool(cat) and consensus in cat.bacterial_compatible
    if bacteria and suits and "_hac@" not in basecaller:
        bact = cat.bacterial
        return Plan(bact, False, False,
                    f"bacterial methylation, for the basecaller model given ({basecaller})")
    if bacteria and suits:
        return Plan(own, False, True, f"hac model, matched to the basecaller model given ({own})")
    return Plan(own, False, False, f"the basecaller model's own model, as given ({own})")


def _first_reads_file(source: Path, tmp: Path, n: int = 100, *,
                      name: str = "reads.fastq") -> Path | None:
    """A FASTQ of the first *n* reads' headers (each with a one-base read) from a barcode's
    folder or read file, for Medaka to read the basecaller from."""
    from .fastq import peek_reads
    heads = peek_reads(source, n)
    if not heads:
        return None
    out = tmp / name
    with open(out, "w", encoding="utf-8") as fh:
        for h in heads:
            fh.write(f"{h}\nN\n+\n!\n")
    return out


def reads_models(sources: dict[str, Path]) -> dict[str, str | None]:
    """{barcode: the consensus model of its reads' basecaller, or None when the headers name
    none Medaka knows}, by Medaka's own reading of the first reads, in one subprocess."""
    with tempfile.TemporaryDirectory(prefix="pv-models-") as d:
        files = {}
        for i, (bc, src) in enumerate(sorted(sources.items())):
            f = _first_reads_file(Path(src), Path(d), name=f"{i}.fastq")
            if f is not None:
                files[bc] = str(f)
        got = _run(_READS_MODEL, json.dumps(files)) if files else {}
    return {bc: (got or {}).get(bc) for bc in sources}


def _reads_hac(source: Path, n: int = 50) -> bool:
    """polish._reads_are_hac on the first reads' headers."""
    from .fastq import peek_reads
    return any("_hac@" in h for h in peek_reads(source, n))


def models_for_reads(samples: dict[str, Path], *, bacteria: bool, model_arg: str | None,
                     basecaller: str = "", hac_hybrid: bool = True,
                     cat: Catalogue | None = None) -> dict[str, list[str]]:
    """{barcode: the Medaka models its polish needs}, by name, as polish_barcode picks them:

    - ``model_arg`` (an explicit ``--medaka-model``): that model (``auto``: the reads' own, or
      Medaka's default); a model file needs nothing installed;
    - ``basecaller`` given: its plan (``basecaller_plan``);
    - bacteria on: hac reads their own model, and the bacterial model with the hybrid; other
      reads the bacterial model (named when --bacteria refuses the reads);
    - bacteria off with no ``model_arg``: Medaka's default for reads it can't place.
    """
    cat = cat or catalogue()
    if cat is None:
        return {}
    out: dict[str, list[str]] = {}
    need_reads = []
    for bc in samples:
        if model_arg and model_arg.lower() != "auto":
            out[bc] = [] if os.path.exists(model_arg) else [consensus_model(cat, model_arg)]
        elif basecaller and not model_arg:
            plan = basecaller_plan(basecaller, bacteria, cat)
            names = [consensus_model(cat, plan.model)]
            if plan.hybrid and hac_hybrid:
                names.append(cat.bacterial)
            out[bc] = names
        elif bacteria and not model_arg:
            if _reads_hac(Path(samples[bc])):
                need_reads.append(bc)
            else:
                out[bc] = [cat.bacterial]
        else:
            need_reads.append(bc)                 # auto: Medaka chooses from the headers
    if need_reads:
        found = reads_models({bc: samples[bc] for bc in need_reads})
        for bc in need_reads:
            own = found.get(bc) or cat.default_consensus
            hybrid = bacteria and not model_arg and hac_hybrid
            out[bc] = [own] + ([cat.bacterial] if hybrid and own != cat.bacterial else [])
    return out


def missing(needs: dict[str, list[str]], cat: Catalogue) -> dict[str, list[str]]:
    """{model: barcodes that need it} for the models in *needs* that aren't installed."""
    out: dict[str, list[str]] = {}
    for bc, names in sorted(needs.items()):
        for name in names:
            if installed(cat, name) is None:
                out.setdefault(name, []).append(bc)
    return out


def check_offline(model: str, cat: Catalogue | None, where: str = "run") -> None:
    """Raise ModelMissing when *model* (a name, ``<basecaller>:consensus`` or a file) isn't
    installed. Nothing without Medaka to ask (the polish then fails as it would)."""
    if cat is None or not model:
        return
    name = consensus_model(cat, model)
    if installed(cat, name) is None:
        raise ModelMissing(f"Medaka model {name} isn't installed, and this {where} is offline")


@dataclass(frozen=True)
class FetchResult:
    name: str
    outcome: str          # installed | downloaded | copied | failed
    detail: str           # the path, or why it failed


def _writable_store(cat: Catalogue) -> Path | None:
    for store in cat.stores:
        p = Path(store)
        try:
            p.mkdir(parents=True, exist_ok=True)
        except OSError:
            continue
        if os.access(p, os.W_OK):
            return p
    return None


def fetch(names: list[str], cat: Catalogue, *, source_dir: Path | None = None) -> list[FetchResult]:
    """Install each model: already there; downloaded (Medaka's resolve_model, with a
    DOWNLOAD_TIMEOUT on the network); or copied from *source_dir* into the first writable
    store, after checking the file opens as a Medaka model."""
    results: list[FetchResult] = []
    todo = []
    for name in names:
        have = installed(cat, name)
        if have is not None:
            results.append(FetchResult(name, "installed", str(have)))
        else:
            todo.append(name)
    if not todo:
        return results
    if source_dir is not None:
        store = _writable_store(cat)
        for name in todo:
            src = Path(source_dir) / f"{name}{MODEL_SUFFIX}"
            if not src.is_file():
                results.append(FetchResult(name, "failed", f"{src.name} is not in {source_dir}"))
                continue
            if store is None:
                results.append(FetchResult(name, "failed", "no model folder can be written: "
                                           + " or ".join(cat.stores)))
                continue
            ok = _run(_CHECK_FILE, str(src))
            if not ok or "error" in ok:
                why = " ".join((ok or {}).get("error", "Medaka could not be asked").split())
                results.append(FetchResult(name, "failed", f"{src.name} doesn't open as a "
                                           f"Medaka model ({why})"))
                continue
            dest = store / src.name
            try:
                shutil.copyfile(src, dest)
            except OSError as exc:
                results.append(FetchResult(name, "failed", f"could not copy into {store}: {exc}"))
                continue
            results.append(FetchResult(name, "copied", str(dest)))
    else:
        got = _run(_FETCH, json.dumps(todo), str(DOWNLOAD_TIMEOUT),
                   timeout=DOWNLOAD_TIMEOUT * 2 * len(todo) + _TIMEOUT) or {}
        for name in todo:
            r = got.get(name) or {"error": "Medaka could not be asked"}
            if "path" in r:
                results.append(FetchResult(name, "downloaded", r["path"]))
            else:
                results.append(FetchResult(name, "failed", " ".join(r["error"].split())))
    order = {n: i for i, n in enumerate(names)}
    return sorted(results, key=lambda r: order.get(r.name, len(order)))
