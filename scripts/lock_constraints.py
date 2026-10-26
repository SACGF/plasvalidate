#!/usr/bin/env python3
"""Print pip constraints from environment.lock.yml's pip section: the exact Python package
versions the benchmark environment ran with ("fastapi==0.139.2", extras dropped). CI installs
against them (the "locked" job) and audits them for known vulnerabilities.

    python scripts/lock_constraints.py environment.lock.yml > constraints.txt
"""
from __future__ import annotations

import re
import sys
from pathlib import Path


def constraints(text: str) -> list[str]:
    out, in_pip = [], False
    for line in text.splitlines():
        stripped = line.strip()
        if re.match(r"^-\s*pip:\s*$", stripped):
            in_pip = True
            continue
        if in_pip:
            if stripped.startswith("#") or not stripped:
                continue
            m = re.match(r"^-\s*([A-Za-z0-9_.\-]+)(\[[^\]]*\])?\s*==\s*([^\s#]+)", stripped)
            if m:
                out.append(f"{m.group(1)}=={m.group(3)}")
            elif not stripped.startswith("-"):
                break                      # the pip section is over
    return out


if __name__ == "__main__":
    print("\n".join(constraints(Path(sys.argv[1]).read_text(encoding="utf-8"))))
