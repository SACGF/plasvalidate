"""Line-ups across samples: versions of one sequence side by side, only where they differ.

Two cases with no design to compare against (with a design, the clones-of-one-design page
already lines every clone up against it):

* the inserts ``--primers`` found (validation_engine.inserts) that have no insert reference,
  one per sample and primer pair;
* whole delivered plasmids that have no design but are clearly one family.

Samples are grouped first: lining up every insert of a run at once (as EPI2ME does) mixes
different designs, and on FBC24981 one alignment of its 28 different inserts differed at
13,897 of 14,044 columns. Two members are kin when one aligns over at least 95% of both with
its edits and unaligned ends at most 2% of the length; kin of kin join one family. Each
family of two or more is lined up with abPOA, and every column where a member differs from
the frame (the consensus for three or more, the better-verdict member of two) is listed as
an event: a substitution, or an insertion or deletion shifted left as a VCF places it.

A label only: nothing here changes a sequence or a verdict.
"""

from __future__ import annotations

import csv
import logging
import re
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

log = logging.getLogger(__name__)

FAMILY_FRACTION = 0.02       # edits plus unaligned ends at most this share of the length
MIN_ALIGNED = 0.95           # aligned over at least this share of both
MAX_MEMBERS = 200            # more than this are not lined up (the page says so)
KINDS = ("insert", "plasmid")
_ORDER = {"PASS": 0, "WARN": 1, "FAIL": 2}
DIR = "lineup"
TABLE = "run_lineup.tsv"
TABLE_COLUMNS = ("group", "kind", "set", "frame", "position", "frame_bases", "change",
                 "carriers", "n_of")


@dataclass
class Member:
    key: str                  # unique in the run (the barcode, or a sample id)
    name: str                 # what the page and the FASTA call it (the alias)
    seq: str
    verdict: str = ""
    extra: dict = field(default_factory=dict)    # anything the caller wants back (a URL)


# -------------------------------------------------------------------------------------------
# families
# -------------------------------------------------------------------------------------------
def index(pairs: list[tuple[str, str]], doubled: bool):
    """A mappy index of *pairs* ``(name, seq)``: each sequence twice over when *doubled*, for
    a circle, so a member that starts elsewhere still aligns end to end."""
    import mappy  # lazy - worker env only
    if not pairs:
        return None
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as fh:
        for name, seq in pairs:
            fh.write(f">{name}\n{seq}{seq if doubled else ''}\n")
        path = fh.name
    try:
        aligner = mappy.Aligner(path, preset="map-ont", best_n=max(10, len(pairs)))
    finally:
        Path(path).unlink(missing_ok=True)
    return aligner if aligner else None


def _kin_edges(members: list[Member], circular: bool) -> list[tuple[int, int]]:
    import mappy  # lazy - worker env only
    aligner = index([(str(i), m.seq) for i, m in enumerate(members)], circular)
    if aligner is None:
        return []
    buf = mappy.ThreadBuffer()
    edges = []
    for i, m in enumerate(members):
        Lq = len(m.seq)
        for h in aligner.map(m.seq, buf=buf):
            j = int(h.ctg)
            if j == i:
                continue
            Lt = len(members[j].seq)
            longest = max(Lq, Lt)
            if abs(Lq - Lt) > FAMILY_FRACTION * longest:
                continue
            q_aln, r_aln = h.q_en - h.q_st, h.r_en - h.r_st
            if q_aln < MIN_ALIGNED * Lq or r_aln < MIN_ALIGNED * Lt:
                continue
            if h.NM + (Lq - q_aln) > FAMILY_FRACTION * longest:
                continue
            edges.append((min(i, j), max(i, j)))
    return sorted(set(edges))


def families(members: list[Member], *, circular: bool) -> list[list[Member]]:
    """Groups of two or more kin (see the module docstring), each sorted by key, the groups
    by their first member's key."""
    parent = list(range(len(members)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a, b in _kin_edges(members, circular):
        ra, rb = root(a), root(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)
    groups: dict[int, list[Member]] = {}
    for i, m in enumerate(members):
        groups.setdefault(root(i), []).append(m)
    out = [sorted(g, key=_sort_key) for g in groups.values() if len(g) >= 2]
    return sorted(out, key=lambda g: _sort_key(g[0]))


def _natural(text: str):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", text)]


def _sort_key(m: Member):
    return _natural(m.key)


def _seed(group: list[Member]) -> Member:
    """The best verdict, then the lowest key."""
    return min(group, key=lambda m: (_ORDER.get(m.verdict or "", 3), _sort_key(m)))


# -------------------------------------------------------------------------------------------
# the alignment and its events
# -------------------------------------------------------------------------------------------
def _msa(seqs: list[str]) -> list[str]:
    """abPOA's gapped rows for *seqs*, then its consensus row. Defaults only: an unknown
    keyword argument crashes pyabpoa 1.5.6."""
    import pyabpoa
    res = pyabpoa.msa_aligner().msa(seqs, out_cons=True, out_msa=True)
    return list(res.msa_seq)


def _differences(row: str, frame: str) -> list[tuple]:
    """A member's differences from the frame row, both gapped and of equal length:
    ``("SNP", pos, frame_base, base)``, ``("DEL", first_pos, bases)`` or
    ``("INS", after_pos, bases)``, positions 1-based on the frame without its gaps."""
    out: list[tuple] = []
    pos = 0                                   # frame bases so far
    run = None                                # an open ("DEL", start, bases) or ("INS", after, bases)
    for fb, rb in zip(frame, row):
        if fb == "-" and rb == "-":
            continue
        if fb != "-":
            pos += 1
        if fb != "-" and rb == "-":
            if run and run[0] == "DEL" and run[1] + len(run[2]) == pos:
                run = ("DEL", run[1], run[2] + fb)
            else:
                if run:
                    out.append(run)
                run = ("DEL", pos, fb)
            continue
        if fb == "-":
            if run and run[0] == "INS" and run[1] == pos:
                run = ("INS", pos, run[2] + rb)
            else:
                if run:
                    out.append(run)
                run = ("INS", pos, rb)
            continue
        if run:
            out.append(run)
            run = None
        if fb != rb:
            out.append(("SNP", pos, fb, rb))
    if run:
        out.append(run)
    return out


def _left_shift(d: tuple, F: str) -> tuple:
    """An insertion or deletion moved as far left as it can go (as a VCF places it)."""
    if d[0] == "DEL":
        _, p, bases = d
        k = len(bases)
        while p > 1 and F[p - 2] == F[p + k - 2]:
            p -= 1
        return ("DEL", p, F[p - 1:p - 1 + k])
    if d[0] == "INS":
        _, a, bases = d
        while a > 0 and F[a - 1] == bases[-1]:
            bases = bases[-1] + bases[:-1]
            a -= 1
        return ("INS", a, bases)
    return d


def events(rows: list[str], names: list[str], frame_row: str) -> list[dict]:
    """Every difference any row has from *frame_row*, positions on the frame without its
    gaps. A substitution lists each base found there with its carriers (``alts``); runs of
    adjacent substitutions carried by the same members, one base each, are one event."""
    F = frame_row.replace("-", "")
    carriers: dict[tuple, list[str]] = {}
    for row, name in zip(rows, names):
        for d in _differences(row, frame_row):
            carriers.setdefault(_left_shift(d, F), []).append(name)
    by_key: dict[tuple, dict] = {}
    for d, c in carriers.items():
        who = sorted(set(c), key=_natural)
        if d[0] == "SNP":
            e = by_key.setdefault(("SNP", d[1]), {"kind": "SNP", "pos": d[1], "frame": d[2],
                                                  "alts": []})
            e["alts"].append({"alt": d[3], "carriers": who})
        elif d[0] == "INS":
            by_key[("INS", d[1], d[2])] = {"kind": "INS", "pos": d[1], "frame": "",
                                           "alts": [{"alt": d[2], "carriers": who}]}
        else:
            by_key[("DEL", d[1], d[2])] = {"kind": "DEL", "pos": d[1], "frame": d[2],
                                           "alts": [{"alt": "", "carriers": who}]}
    evs = sorted(by_key.values(), key=lambda e: (e["pos"], {"SNP": 0, "DEL": 1, "INS": 2}[
        e["kind"]], e["alts"][0]["alt"]))
    merged: list[dict] = []
    for e in evs:
        e["alts"].sort(key=lambda a: (-len(a["carriers"]), a["alt"]))
        last = merged[-1] if merged else None
        if (last and e["kind"] == "SNP" and last["kind"] == "SNP"
                and len(e["alts"]) == 1 and len(last["alts"]) == 1
                and last["pos"] + len(last["frame"]) == e["pos"]
                and last["alts"][0]["carriers"] == e["alts"][0]["carriers"]):
            last["frame"] += e["frame"]
            last["alts"][0]["alt"] += e["alts"][0]["alt"]
            continue
        merged.append(e)
    for e in merged:
        e["carriers"] = sorted({n for a in e["alts"] for n in a["carriers"]}, key=_natural)
    return merged


def _bases(seq: str) -> str:
    return seq if len(seq) <= 12 else f"{len(seq):,} bp"


def describe(e: dict, n_of: int, frame_name: str | None = None) -> str:
    """One event in words, for a phone: where on the frame, then what and who. With a member
    as the frame (*frame_name*), its base is named after the others'."""
    if e["kind"] == "SNP":
        end = e["pos"] + len(e["frame"]) - 1
        where = f"{e['pos']:,}" if end == e["pos"] else f"{e['pos']:,} to {end:,}"
        alts = "; ".join(f"{a['alt']} in {_and(a['carriers'])}" for a in e["alts"])
        if frame_name is not None:
            return f"{where} · {alts}; {e['frame']} in {frame_name}"
        rest = n_of - len(e["carriers"])
        return f"{where} · {e['frame']} in {rest} of {n_of}; {alts}"
    who = _and(e["carriers"])
    if e["kind"] == "INS":
        k = len(e["alts"][0]["alt"])
        return (f"after {e['pos']:,} · {k:,} extra base{'' if k == 1 else 's'} "
                f"({_bases(e['alts'][0]['alt'])}) in {who}")
    k = len(e["frame"])
    end = e["pos"] + k - 1
    where = f"{e['pos']:,}" if k == 1 else f"{e['pos']:,} to {end:,}"
    return f"{where} · {k:,} base{'' if k == 1 else 's'} ({_bases(e['frame'])}) missing in {who}"



def _and(names: list[str]) -> str:
    if len(names) <= 1:
        return "".join(names)
    if len(names) > 6:
        return f"{len(names)} samples ({', '.join(names[:4])} and {len(names) - 4} more)"
    return ", ".join(names[:-1]) + " and " + names[-1]


def _framed(group: list[Member], circular: bool) -> tuple[list[Member], list[str]]:
    """The members turned and rotated onto the seed (a circle), seed first then by key, and
    the names of any that couldn't be."""
    seed = _seed(group)
    ordered = [seed] + [m for m in group if m is not seed]
    if not circular:
        return ordered, []
    from .steps.reorient import orient
    out, left_out = [seed], []
    for m in ordered[1:]:
        try:
            rotated, _cov, status, _map = orient(m.seq, seed.seq)
        except Exception:                       # a member that can't be framed is left out
            rotated, status = None, "error"
        if rotated is None or status != "ok":
            left_out.append(m.name)
            continue
        own = m.extra.get("to_own")
        at = (lambda i, f=_map, g=own: g(f(i) - 1)) if own else (lambda i, f=_map: f(i))
        out.append(Member(m.key, m.name, rotated, m.verdict, {**m.extra, "to_own": at}))
    return out, left_out


def _own_positions(evs: list[dict], framed: list[Member], rows: list[str],
                   frame_row: str) -> None:
    """Each event's position on each carrier's own sequence (``e["at"]``), through the
    member's ``to_own`` when it has one (a 0-based index -> its own 1-based position), so a
    page can open that sample's report there."""
    fcol = [c for c, ch in enumerate(frame_row) if ch != "-"]
    by_name = {m.name: (m, row) for m, row in zip(framed, rows)}
    counts: dict[str, list[int]] = {}
    for e in evs:
        e["at"] = {}
        col = fcol[min(len(fcol) - 1, max(0, e["pos"] - (0 if e["kind"] == "INS" else 1)))]
        for name in e["carriers"]:
            m, row = by_name[name]
            if name not in counts:
                c, acc = 0, []
                for ch in row:
                    acc.append(c)
                    c += ch != "-"
                counts[name] = acc
            idx = max(0, min(len(m.seq) - 1, counts[name][col]))
            own = m.extra.get("to_own")
            e["at"][name] = int(own(idx)) if own else idx + 1


def line_up(group: list[Member], *, circular: bool) -> dict:
    """One family lined up: its rows, frame and events (see the module docstring)."""
    framed, left_out = _framed(group, circular)
    if len(framed) < 2:
        return {"members": [], "left_out": left_out, "events": [], "rows": [], "frame": None}
    rows = _msa([m.seq for m in framed])
    cons, rows = rows[-1], rows[:-1]
    names = [m.name for m in framed]
    if len(framed) >= 3:
        frame_name, frame_row = None, cons
    else:
        frame_name, frame_row = framed[0].name, rows[0]
    evs = events(rows, names, frame_row)
    for e in evs:
        e["text"] = describe(e, len(framed), frame_name)
    _own_positions(evs, framed, rows, frame_row)
    return {"members": framed, "left_out": left_out, "events": evs, "rows": rows,
            "names": names, "consensus": cons, "frame": frame_name,
            "frame_length": len(frame_row.replace("-", ""))}


def line_up_all(members: list[Member], *, circular: bool) -> dict:
    """Every family of *members* lined up: ``{"groups": [...], "too_many": bool}``."""
    if len(members) > MAX_MEMBERS:
        return {"groups": [], "too_many": True, "n": len(members)}
    return {"groups": [line_up(g, circular=circular)
                       for g in families(members, circular=circular)],
            "too_many": False, "n": len(members)}


def fasta(lined: dict, width: int = 60) -> str:
    """One group's alignment as aligned FASTA: the members, then the consensus."""
    out = []
    for name, row in list(zip(lined["names"], lined["rows"])) + [("consensus", lined["consensus"])]:
        out.append(">" + re.sub(r"\s+", "_", name))
        out += [row[i:i + width] for i in range(0, len(row), width)]
    return "\n".join(out) + "\n"


def table_rows(lined: dict, *, group: int, kind: str, set_name: str) -> list[dict]:
    frame = lined["frame"] or "consensus"
    n_of = len(lined["names"])
    rows = []
    for e in lined["events"]:
        for a in e["alts"]:
            change = {"SNP": a["alt"], "INS": "+" + a["alt"], "DEL": "-" + e["frame"]}[e["kind"]]
            rows.append({"group": group, "kind": kind, "set": set_name, "frame": frame,
                         "position": e["pos"], "frame_bases": e["frame"], "change": change,
                         "carriers": ",".join(a["carriers"]), "n_of": n_of})
    return rows


def tsv(rows: list[dict]) -> str:
    lines = ["\t".join(TABLE_COLUMNS)]
    for r in rows:
        lines.append("\t".join(str(r.get(c, "")).replace("\t", " ") for c in TABLE_COLUMNS))
    return "\n".join(lines) + "\n"


# -------------------------------------------------------------------------------------------
# the command line: a finished `auto` run folder
# -------------------------------------------------------------------------------------------
def _read(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _fasta_records(path: Path) -> dict[str, str]:
    """{"<primer set>\t<record id>": sequence} of an insert FASTA."""
    if not path.is_file():
        return {}
    out: dict[str, str] = {}
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    for chunk in text.split(">")[1:]:
        head, _, body = chunk.partition("\n")
        m = re.search(r"\bprimers=(\S+)", head)
        rid = head.split()[0] if head.split() else ""
        out[f"{m.group(1) if m else ''}\t{rid}"] = body.replace("\n", "").upper()
    return out


def insert_members(out: Path) -> dict[str, list[Member]]:
    """{primer set: members} from a run's 12b_inserts: each sample's one insert of the set,
    when it has no insert reference. Samples with more than one are left out."""
    verdicts = {r.get("barcode"): r.get("verdict", "") for r in _read(out / "qc_summary.tsv")}
    sets: dict[str, list[Member]] = {}
    rows = _read(out / "12b_inserts" / "insert_summary.tsv")
    for r in rows:
        if r.get("status") != "found" or r.get("insert_reference"):
            continue
        bc, name = r["barcode"], r["primers"]
        recs = _fasta_records(out / "12b_inserts" / f"{bc}.insert.fasta")
        seq = next((s for k, s in recs.items() if k.split("\t")[0] == name), None)
        if seq:
            sets.setdefault(name, []).append(
                Member(bc, r.get("alias") or bc, seq, verdicts.get(bc, "")))
    return sets


def plasmid_members(out: Path) -> list[Member]:
    """The run's delivered plasmids with no design (none checked, or none aligned), blank
    wells left out."""
    from .export import _final_fasta
    from .steps.reorient import _longest_seq
    qc = _read(out / "qc_summary.tsv")
    designed = {r.get("barcode") for r in _read(out / "12_variants" / "variant_summary.tsv")
                if r.get("status") not in ("", None, "no_alignment", "reference_not_found",
                                           "reference_unusable")}
    blanks = {r.get("barcode") for r in _read(out / "14_heterogeneity" / "control_summary.tsv")}
    members = []
    for r in qc:
        bc = r.get("barcode")
        if not bc or bc in designed or bc in blanks:
            continue
        fa = _final_fasta(out, bc)
        seq = (_longest_seq(fa) or "").upper() if fa else ""
        if seq:
            members.append(Member(bc, r.get("alias") or bc, seq, r.get("verdict", "")))
    return members


def run(out: Path, *, inserts: bool, plasmids: bool) -> list[Path]:
    """Write ``lineup/<kind>_<set>_<n>.msa.fasta`` and ``run_lineup.tsv`` for a finished run
    folder. Returns the files written."""
    out = Path(out)
    folder = out / DIR
    jobs: list[tuple[str, str, list[Member], bool]] = []
    if inserts:
        for name, members in sorted(insert_members(out).items()):
            jobs.append(("insert", name, members, False))
    if plasmids:
        jobs.append(("plasmid", "", plasmid_members(out), True))
    if folder.is_dir():
        for old in folder.glob("*.msa.fasta"):
            old.unlink()
    written: list[Path] = []
    table: list[dict] = []
    for kind, set_name, members, circular in jobs:
        res = line_up_all(members, circular=circular)
        if res["too_many"]:
            log.warning("%s line-up: %d members, more than %d, not lined up", kind,
                        len(members), MAX_MEMBERS)
            continue
        for n, g in enumerate(res["groups"], 1):
            if not g.get("names"):
                continue
            folder.mkdir(parents=True, exist_ok=True)
            stem = f"{kind}_{set_name}_{n}" if set_name else f"{kind}_{n}"
            path = folder / f"{_safe(stem)}.msa.fasta"
            path.write_text(fasta(g), encoding="utf-8")
            written.append(path)
            table += table_rows(g, group=n, kind=kind, set_name=set_name)
    (out / TABLE).write_text(tsv(table), encoding="utf-8")
    written.append(out / TABLE)
    return written


def _safe(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]", "_", text)


def say(written: list[Path], out: Path) -> str:
    n = sum(1 for p in written if p.name.endswith(".msa.fasta"))
    if not n:
        return ("no two samples are within 2% of each other: nothing to line up "
                f"-> {Path(out) / TABLE}")
    return (f"{n} group{'' if n == 1 else 's'} lined up -> {Path(out) / DIR}/, "
            f"{Path(out) / TABLE}")
