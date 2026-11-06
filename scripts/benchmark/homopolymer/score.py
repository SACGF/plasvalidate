"""Score run-length rules on the stretches ``measure.py`` measured (GitHub #8).

Each rule looks at one stretch at a time (a homopolymer, or the stretch one or two bases wider
either side) with at least ``MIN_READS`` reads, and says whether the reads back its length.
Scored per basecaller and per half of the designs (README.md, "The split"):

- **correct clones warned**: sequences exactly their design with any stretch flagged;
- **wrong runs caught**: one-base errors (planted, or the engine's own) with a flag on a
  stretch whose length is wrong there;
- **lost**: wrong runs today's rule catches and the rule doesn't;
- for a re-call: right runs it would change, and wrong runs it would repair.

    python scripts/benchmark/homopolymer/score.py --data $O/*.jsonl --set tune --tune
    python scripts/benchmark/homopolymer/score.py --data $O/*.jsonl --set test \
        --rule '<the rule chosen on the tuning set>'

The test set is scored only with ``--set test``, which refuses to run unless README.md's
pre-registration is committed.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import subprocess
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

HERE = Path(__file__).resolve().parent
MIN_READS = 20                       # qc.HOMOPOLYMER_MIN_READS
EXCLUDE = {"barcode02", "barcode19"}  # their published designs differ from the clones
CHEMS = ("hac", "sup")
# K1's depth tiers (measure.py --tag) scored: full depth and 100x. Below that a sample FAILs on
# depth without a design and a wrong one FAILs on the design with one, so a run-length rule
# can't change whether a wrong sequence passes there.
SCORED_TAGS = ("", "full", "x100")


def tune_half(bc: str) -> bool:
    """Designs whose md5 is even tune; odd ones are held out (paper_numbers.holdout_half)."""
    return int(hashlib.md5(bc.encode()).hexdigest(), 16) % 2 == 0


@dataclass
class Stretch:
    lo: int
    hi: int
    base: str
    run_len: int
    pad: int
    D: int                           # the stretch's length in the sequence judged
    truth: int | None
    c: Counter
    fwd: Counter
    rev: Counter
    n: int = 0

    @property
    def wrong(self) -> bool:
        return self.truth is not None and self.truth != self.D


@dataclass
class Sample:
    chem: str
    fc: str
    bc: str
    kind: str                        # delivered | planted
    exact: bool
    tag: str
    stretches: list[Stretch] = field(default_factory=list)
    sites: list[list[int]] = field(default_factory=list)   # wrong stretches, by error

    @property
    def key(self) -> str:
        return f"{self.tag or 'bench'}:{self.chem}:{self.fc}:{self.bc}:{self.kind}"


def _counter(d: dict) -> Counter:
    return Counter({int(k): int(v) for k, v in d.items()})


def load(paths) -> list[Sample]:
    out = []
    for p in paths:
        op = gzip.open if str(p).endswith(".gz") else open
        with op(p, "rt") as fh:
            for ln in fh:
                d = json.loads(ln)
                if d["bc"] in EXCLUDE or d.get("tag", "") not in SCORED_TAGS:
                    continue
                s = Sample(d["chem"], d["fc"], d["bc"], d["kind"], d["exact"], d.get("tag", ""))
                for x in d["stretches"]:
                    fwd, rev = _counter(x["fwd"]), _counter(x["rev"])
                    c = fwd + rev
                    s.stretches.append(Stretch(x["lo"], x["hi"], x["base"], x["run_len"],
                                               x["pad"], x["len"], x["truth"], c, fwd, rev,
                                               sum(c.values())))
                s.sites = _sites(s.stretches)
                out.append(s)
    return out


def _sites(stretches: list[Stretch]) -> list[list[int]]:
    """The wrong stretches grouped by the error they hold (overlapping or within 3 bases),
    where every one is a base off."""
    wrong = sorted((i for i, s in enumerate(stretches) if s.wrong),
                   key=lambda i: stretches[i].lo)
    groups: list[list[int]] = []
    end = -10
    for i in wrong:
        s = stretches[i]
        if groups and s.lo <= end + 3:
            groups[-1].append(i)
            end = max(end, s.hi)
        else:
            groups.append([i])
            end = s.hi
    # one-base errors only: a site beside a large difference (a collapsed repeat, a missing
    # stretch) is not a run-length error
    return [g for g in groups if all(abs(stretches[i].truth - stretches[i].D) == 1 for i in g)]


# --- rules -------------------------------------------------------------------------------
def _alt(c: Counter, D: int, side: int = 0) -> int:
    """The most reads any other length has (side -1: shorter only, +1: longer only)."""
    best = 0
    for k, v in c.items():
        if k == D or (side < 0 and k > D) or (side > 0 and k < D):
            continue
        best = max(best, v)
    return best


class Model:
    """Each run length's error profile, from the right stretches of exactly-right sequences:
    P(a read shows length X + o | the stretch is X long), per basecaller, pad and run length
    (runs of 12 or more pooled), offsets -4..+4 (the rest pooled), add-half smoothed."""

    OFF = 4

    def __init__(self, samples: list[Sample]):
        acc: dict = defaultdict(Counter)
        for smp in samples:
            if not (smp.kind == "delivered" and smp.exact):
                continue
            for s in smp.stretches:
                if s.n < MIN_READS:
                    continue
                key = (smp.chem, s.pad, min(s.run_len, 12))
                for k, v in s.c.items():
                    acc[key][max(-self.OFF - 1, min(self.OFF + 1, k - s.D))] += v
        self.p: dict = {}
        for key, cnt in acc.items():
            tot = sum(cnt.values()) + 0.5 * (2 * self.OFF + 3)
            self.p[key] = {o: (cnt.get(o, 0) + 0.5) / tot
                           for o in range(-self.OFF - 1, self.OFF + 2)}

    def logp(self, chem: str, pad: int, run_len: int, o: int) -> float:
        key = (chem, pad, max(4, min(run_len, 12)))
        while key not in self.p and key[2] < 12:
            key = (chem, pad, key[2] + 1)
        p = self.p.get(key)
        if p is None:
            return math.log(1e-3)
        return math.log(p[max(-self.OFF - 1, min(self.OFF + 1, o))])

    def llr(self, chem: str, s: Stretch, delta: int, c: Counter | None = None) -> float:
        """Per read, how much better the reads fit the stretch being D + delta long than D."""
        c = s.c if c is None else c
        n = sum(c.values())
        if not n:
            return 0.0
        tot = 0.0
        for k, v in c.items():
            tot += v * (self.logp(chem, s.pad, s.run_len + delta, k - (s.D + delta))
                        - self.logp(chem, s.pad, s.run_len, k - s.D))
        return tot / n


@dataclass(frozen=True)
class Rule:
    family: str                      # today | asym | modal | strand | lik
    min_len: int = 6
    pads: tuple = (0,)
    a: float = 0.7                   # longer lengths: share of the delivered length's reads
    b: float = 0.7                   # shorter lengths
    t: float = 0.0                   # lik: per-read log-likelihood ratio

    def label(self) -> str:
        pads = "+".join(str(p) for p in self.pads)
        if self.family in ("today", "strand"):
            par = f"r={self.a:g}"
        elif self.family == "asym":
            par = f"a={self.a:g},b={self.b:g}"
        elif self.family == "modal":
            par = f"m={self.a:g}"
        elif self.family == "today+lik":
            par = f"r={self.a:g},t={self.t:g}"
        elif self.family == "asym+lik":
            par = f"a={self.a:g},b={self.b:g},t={self.t:g}"
        else:
            par = f"t={self.t:g}"
        return f"{self.family}({par};min{self.min_len};pad{pads})"

    def flags(self, smp: Sample, s: Stretch, model: Model | None) -> bool:
        if "+" in self.family:
            # a ratio on the runs today's rule judges (pad 0, 6 or more), or the likelihood on
            # this rule's stretches
            first = self.family.split("+")[0]
            if s.pad == 0 and s.run_len >= 6 and Rule(first, 6, (0,), self.a, self.b).flags(
                    smp, s, model):
                return True
            return Rule("lik", self.min_len, self.pads, t=self.t).flags(smp, s, model)
        if s.pad not in self.pads or s.run_len < self.min_len or s.n < MIN_READS:
            return False
        D, c = s.D, s.c
        here = c.get(D, 0)
        if self.family == "today":
            return _alt(c, D) >= self.a * here and _alt(c, D) > 0
        if self.family == "asym":
            return (_alt(c, D, +1) >= self.a * here and _alt(c, D, +1) > 0) or \
                   (_alt(c, D, -1) >= self.b * here and _alt(c, D, -1) > 0)
        if self.family == "modal":
            return _alt(c, D) > (1 + self.a) * here
        if self.family == "strand":
            def one(cc):
                h = cc.get(D, 0)
                return sum(cc.values()) >= MIN_READS // 2 and _alt(cc, D) >= self.a * h \
                    and _alt(cc, D) > 0
            return one(s.fwd) and one(s.rev)
        if self.family == "lik":
            return max(model.llr(smp.chem, s, -1), model.llr(smp.chem, s, +1)) > self.t
        raise ValueError(self.family)


TODAY = Rule("today")


def parse_rule(text: str) -> Rule:
    """``family(k=v,...;minN;padA+B)``, as Rule.label writes it."""
    fam, rest = text.split("(", 1)
    par, mn, pd = rest.rstrip(")").split(";")
    kw: dict = {"min_len": int(mn[3:]), "pads": tuple(int(x) for x in pd[3:].split("+"))}
    for item in par.split(","):
        k, v = item.split("=")
        k = {"r": "a", "m": "a"}.get(k, k)
        kw[k] = float(v)
    return Rule(fam, **kw)


# --- scoring -----------------------------------------------------------------------------
def score(rule: Rule, samples: list[Sample], model: Model | None) -> dict:
    """Per basecaller: correct clones warned (and of how many), wrong runs caught (planted,
    engine's own), and the wrong runs as sets of keys (for 'lost')."""
    out = {ch: {"clones": 0, "warned": 0, "warned_keys": set(), "sites": 0, "caught": set(),
                "planted": 0, "planted_caught": 0, "real": 0, "real_caught": 0,
                "site_keys": []} for ch in CHEMS}
    for smp in samples:
        o = out[smp.chem]
        flagged = [rule.flags(smp, s, model) for s in smp.stretches]
        if smp.kind == "delivered" and smp.exact and not smp.tag:
            o["clones"] += 1
            if any(flagged):
                o["warned"] += 1
                o["warned_keys"].add(smp.key)
        for k, site in enumerate(smp.sites):
            key = f"{smp.key}:{k}"
            o["sites"] += 1
            o["site_keys"].append(key)
            hit = any(flagged[i] for i in site)
            kind = "planted" if smp.kind == "planted" else "real"
            o[kind] += 1
            if hit:
                o["caught"].add(key)
                o[f"{kind}_caught"] += 1
    return out


class Prepared:
    """The same scoring as :func:`score`, with each stretch's numbers worked out once, for the
    grid (thousands of rules)."""

    def __init__(self, samples: list[Sample], model: Model | None):
        import numpy as np
        self.np = np
        cols = defaultdict(list)
        self.samples = samples
        self.site_owner, self.site_members, self.site_kind, self.site_key = [], [], [], []
        self.clone_owner = []                       # per sample: index if a scored clone
        idx = 0
        for si, smp in enumerate(samples):
            for s in smp.stretches:
                here = s.c.get(s.D, 0)

                def ratio(alt, h):
                    return 0.0 if alt == 0 else (math.inf if h == 0 else alt / h)

                def strand(cc):
                    if sum(cc.values()) < MIN_READS // 2:
                        return 0.0
                    return ratio(_alt(cc, s.D), cc.get(s.D, 0))
                cols["sample"].append(si)
                cols["pad"].append(s.pad)
                cols["run_len"].append(s.run_len)
                cols["n"].append(s.n)
                cols["r_all"].append(ratio(_alt(s.c, s.D), here))
                cols["r_plus"].append(ratio(_alt(s.c, s.D, +1), here))
                cols["r_minus"].append(ratio(_alt(s.c, s.D, -1), here))
                cols["r_strand"].append(min(strand(s.fwd), strand(s.rev)))
                cols["llr"].append(max(model.llr(smp.chem, s, -1), model.llr(smp.chem, s, +1))
                                   if model and s.n >= MIN_READS else -math.inf)
            for k, site in enumerate(smp.sites):
                self.site_owner.append(si)
                self.site_members.append([idx + i for i in site])
                self.site_kind.append("planted" if smp.kind == "planted" else "real")
                self.site_key.append(f"{smp.key}:{k}")
            idx += len(smp.stretches)
        self.c = {k: np.array(v) for k, v in cols.items()}
        self.n_stretch = idx
        self.chem = [s.chem for s in samples]
        self.is_clone = np.array([s.kind == "delivered" and s.exact and not s.tag
                                  for s in samples])

    def mask(self, rule: Rule):
        c = self.c
        if "+" in rule.family:
            first = rule.family.split("+")[0]
            return self.mask(Rule(first, 6, (0,), rule.a, rule.b)) | \
                self.mask(Rule("lik", rule.min_len, rule.pads, t=rule.t))
        np = self.np
        scope = (np.isin(c["pad"], rule.pads) & (c["run_len"] >= rule.min_len)
                 & (c["n"] >= MIN_READS))
        if rule.family == "today":
            f = c["r_all"] >= rule.a
        elif rule.family == "asym":
            f = (c["r_plus"] >= rule.a) | (c["r_minus"] >= rule.b)
        elif rule.family == "modal":
            f = c["r_all"] > 1 + rule.a
        elif rule.family == "strand":
            f = c["r_strand"] >= rule.a
        elif rule.family == "lik":
            f = c["llr"] > rule.t
        else:
            raise ValueError(rule.family)
        return scope & f

    def score(self, rule: Rule) -> dict:
        np = self.np
        m = self.mask(rule)
        per_sample = np.zeros(len(self.samples), dtype=bool)
        np.logical_or.at(per_sample, self.c["sample"], m)
        out = {ch: {"clones": 0, "warned": 0, "warned_keys": set(), "sites": 0, "caught": set(),
                    "planted": 0, "planted_caught": 0, "real": 0, "real_caught": 0,
                    "site_keys": []} for ch in CHEMS}
        for si in np.nonzero(self.is_clone)[0]:
            o = out[self.chem[si]]
            o["clones"] += 1
            if per_sample[si]:
                o["warned"] += 1
                o["warned_keys"].add(self.samples[si].key)
        for owner, members, kind, key in zip(self.site_owner, self.site_members,
                                             self.site_kind, self.site_key):
            o = out[self.chem[owner]]
            o["sites"] += 1
            o["site_keys"].append(key)
            o[kind] += 1
            if m[members].any():
                o["caught"].add(key)
                o[f"{kind}_caught"] += 1
        return out


def summary_line(rule: Rule, res: dict, base: dict | None) -> str:
    parts = [f"{rule.label():44s}"]
    for ch in CHEMS:
        r = res[ch]
        lost = len(base[ch]["caught"] - r["caught"]) if base else 0
        parts.append(f"{ch}: warned {r['warned']}/{r['clones']} caught {len(r['caught'])}/"
                     f"{r['sites']} (planted {r['planted_caught']}/{r['planted']}, real "
                     f"{r['real_caught']}/{r['real']}) lost {lost}")
    return " | ".join(parts)


def grid() -> list[Rule]:
    rules = []
    for mn in (4, 5, 6):
        for pads in ((0,), (0, 2), (0, 1, 2)):
            for r in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5):
                rules.append(Rule("today", mn, pads, a=r))
                rules.append(Rule("strand", mn, pads, a=r))
            for a in (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0):
                for b in (0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0, 3.0):
                    rules.append(Rule("asym", mn, pads, a=a, b=b))
            for m in (0.0, 0.1, 0.25, 0.5):
                rules.append(Rule("modal", mn, pads, a=m))
            for t in (0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5):
                rules.append(Rule("lik", mn, pads, t=t))
            for t in (0.1, 0.2, 0.3, 0.5, 0.75, 1.0):
                for r in (0.7, 0.8, 0.9, 1.0, 1.2):
                    rules.append(Rule("today+lik", mn, pads, a=r, t=t))
                for a in (0.5, 0.6, 0.7, 0.8, 0.9):
                    for b in (0.7, 0.8, 0.9, 1.0, 1.2):
                        rules.append(Rule("asym+lik", mn, pads, a=a, b=b, t=t))
    return rules


SIMPLER = {"today": 0, "asym": 1, "modal": 2, "strand": 3, "lik": 4, "today+lik": 5,
           "asym+lik": 6}


MARGIN = 0.1


def looser(rule: Rule) -> Rule:
    """The rule with every threshold MARGIN (10%) harder to reach: it flags less."""
    from dataclasses import replace
    up = 1 + MARGIN
    if rule.family == "modal":
        return replace(rule, a=rule.a + MARGIN)
    return replace(rule, a=rule.a * up, b=rule.b * up, t=rule.t + MARGIN / 2)


def choose(results: list[tuple[Rule, dict]], base: dict, prep: "Prepared") -> \
        tuple[Rule, dict] | None:
    """README.md's pre-registered choice. A rule qualifies when, on each basecaller, it warns
    no more correct clones than today's rule, and it loses none of the wrong runs today's
    rule catches even with its thresholds 10% harder to reach (``looser``: a margin, so a
    threshold isn't set at the edge of one tuning error). Of those, the one that catches the
    most; then the fewest correct clones warned; then the simpler family, the fewer pads,
    the higher run minimum."""
    ok = []
    for rule, res in results:
        if not all(res[ch]["warned"] <= base[ch]["warned"] for ch in CHEMS):
            continue
        loose = prep.score(looser(rule))
        if all(not (base[ch]["caught"] - loose[ch]["caught"]) for ch in CHEMS):
            caught = sum(len(res[ch]["caught"]) for ch in CHEMS)
            warned = sum(res[ch]["warned"] for ch in CHEMS)
            # a rule that needs the fitted error model (a table per basecaller to ship and
            # refit) has to catch more, not just warn less
            ok.append(((-caught, "lik" in rule.family, warned, SIMPLER[rule.family],
                        len(rule.pads), -rule.min_len), rule, res))
    if not ok:
        return None
    ok.sort(key=lambda x: x[0])
    return ok[0][1], ok[0][2]


def preregistered() -> bool:
    """README.md's pre-registration section is committed and unchanged."""
    try:
        diff = subprocess.run(["git", "diff", "--quiet", "HEAD", "--", "README.md"], cwd=HERE)
        shown = subprocess.run(["git", "show", "HEAD:scripts/benchmark/homopolymer/README.md"],
                               cwd=HERE, capture_output=True, text=True)
    except OSError:
        return False
    return diff.returncode == 0 and "## Pre-registration" in shown.stdout


RECALL_T = (0.25, 0.5, 1.0)


def recall(samples: list[Sample], model: Model, t: float) -> dict:
    """A re-call of a run (the run alone, pad 0) to D - 1 or D + 1: where the reads fit that
    length better than D by more than *t* per read and the reads of each strand (10 or more)
    most often show it. Counts the right runs it would change (in sequences exactly their
    design, and in any sequence) and the wrong runs it would repair or change wrongly."""
    out = Counter()
    for smp in samples:
        for s in smp.stretches:
            if s.pad or s.n < MIN_READS or s.truth is None:
                continue
            gain, d = max((model.llr(smp.chem, s, d), d) for d in (-1, 1))
            if gain <= t:
                continue
            modes = [max(cc, key=lambda k: (cc[k], -abs(k - s.D))) for cc in (s.fwd, s.rev)
                     if sum(cc.values()) >= MIN_READS // 2]
            if len(modes) < 2 or any(m != s.D + d for m in modes):
                continue
            kind = "planted" if smp.kind == "planted" else ("tier" if smp.tag else "real")
            if not s.wrong:
                out["right changed"] += 1
                if smp.kind == "delivered" and smp.exact:
                    out["right changed in exact sequences"] += 1
            elif s.D + d == s.truth:
                out[f"wrong repaired ({kind})"] += 1
            else:
                out[f"wrong changed wrongly ({kind})"] += 1
    return out


def breakdown(rule: Rule, prep: Prepared) -> dict:
    """Planted runs caught by basecaller, true run length (5-6, 7-8, 9-12) and direction."""
    m = prep.mask(rule)
    out = defaultdict(lambda: [0, 0])
    for owner, members, kind in zip(prep.site_owner, prep.site_members, prep.site_kind):
        if kind != "planted":
            continue
        smp = prep.samples[owner]
        first = members[0] - sum(len(x.stretches) for x in prep.samples[:owner])
        s = smp.stretches[first]
        true_run = s.truth - 2 * s.pad
        cls = "5-6" if true_run <= 6 else ("7-8" if true_run <= 8 else "9-12")
        key = (smp.chem, cls, "+1" if s.D > s.truth else "-1")
        out[key][1] += 1
        out[key][0] += bool(m[members].any())
    return dict(sorted(out.items()))


def tier_warned(rule: Rule, prep: Prepared, tag: str = "x100") -> tuple[int, int]:
    """Correct clones warned in a depth tier (reported, not part of the choice)."""
    m = prep.mask(rule)
    per = np_any_by_sample(prep, m)
    idx = [i for i, s in enumerate(prep.samples)
           if s.tag == tag and s.kind == "delivered" and s.exact]
    return sum(bool(per[i]) for i in idx), len(idx)


def np_any_by_sample(prep: Prepared, m):
    per = prep.np.zeros(len(prep.samples), dtype=bool)
    prep.np.logical_or.at(per, prep.c["sample"], m)
    return per


def report(rule: Rule, prep: Prepared, samples, model) -> None:
    print(f"  {rule.label()}: 100x tier correct clones warned {tier_warned(rule, prep)}")
    for k, (c, n) in breakdown(rule, prep).items():
        print(f"    planted {k}: {c}/{n}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", nargs="+", type=Path, required=True)
    ap.add_argument("--set", choices=("tune", "test"), default="tune")
    ap.add_argument("--tune", action="store_true", help="score the whole grid and choose")
    ap.add_argument("--rule", action="append", default=[], help="a rule to score (label form)")
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args(argv)
    if a.set == "test" and not preregistered():
        print("the pre-registration in README.md is not committed: not scoring the test set")
        return 2
    every = load(a.data)
    tune = [s for s in every if tune_half(s.bc)]
    samples = tune if a.set == "tune" else [s for s in every if not tune_half(s.bc)]
    model = Model(tune)                      # fitted on the tuning half only, always
    prep = Prepared(samples, model)
    base = prep.score(TODAY)
    assert base == score(TODAY, samples, model)          # the fast path is the plain one
    print(f"set {a.set}: {len(samples)} measured sequences")
    print(summary_line(TODAY, base, None))
    rules = [parse_rule(r) for r in a.rule]
    if a.tune:
        rules = grid()
    results = [(r, prep.score(r)) for r in rules]
    for r in rules[:: max(1, len(rules) // 25)]:            # spot-check against the plain path
        assert prep.score(r) == score(r, samples, model), r.label()
    for r, res in results:
        if a.verbose or not a.tune:
            print(summary_line(r, res, base))
    if not a.tune:
        for r in [TODAY] + rules:
            report(r, prep, samples, model)
        for t in RECALL_T:
            print(f"  re-call at {t}: {dict(recall(samples, model, t))}")
    if a.tune:
        best = choose(results, base, prep)
        print("chosen:" if best else "no rule meets the constraints")
        if best:
            print(summary_line(best[0], best[1], base))
        fams = defaultdict(list)
        for r, res in results:
            fams[r.family].append((r, res))
        for fam, rr in fams.items():
            b = choose(rr, base, prep)
            print(f"best {fam}: " + (summary_line(b[0], b[1], base) if b else "none"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
