#!/usr/bin/env python3
"""Fail when text that would go public names a person or a machine.

Looks for public IPv4 addresses (not private, loopback, link-local or the documentation
ranges 192.0.2.0/24, 198.51.100.0/24 and 203.0.113.0/24), email addresses other than the
project's own and placeholders (noreply, contact@plasvalidate.com, example and test
domains), and home-directory paths (/home/<name>/, /Users/<name>/). A line carrying
``private-ok`` is allowed (an intentional example). Binary files are skipped.

    python scripts/check_private.py            # every tracked file (CI, and before going public)
    python scripts/check_private.py --staged   # what is staged for the next commit (the hook)

Exits 1, listing each finding as path:line: what, when there are any.
"""
from __future__ import annotations

import ipaddress
import re
import subprocess
import sys

# (not inside a longer run of numbers: an SVG path's "-1.23.82.72", a version "1.0.3.4.5")
_IPV4 = re.compile(r"(?<![\w.-])(\d{1,3}(?:\.\d{1,3}){3})(?![\w.]*\d)")
# a real domain ends in letters: not a Medaka model "..._sup@v5.0.0", nor "user@127.0.0.1"
_EMAIL = re.compile(r"(?<![\w.+-])([\w.+-]+@(?:[A-Za-z0-9-]+\.)+[A-Za-z]{2,})(?![\w.-]*\d)")
# a path on this machine, not one inside a URL ("https://site/home/about/")
_HOME = re.compile(r"(?<![\w.:/-])(?:/home|/Users)/(?!user\b|username\b|you\b|<)[A-Za-z0-9._-]+/")
_DOC_NETS = [ipaddress.ip_network(n) for n in ("192.0.2.0/24", "198.51.100.0/24",
                                               "203.0.113.0/24")]
_OK_EMAIL = re.compile(
    r"(noreply|no-reply)@|@users\.noreply\.github\.com$|^contact@plasvalidate\.com$"
    r"|@plasvalidate\.internal$|@(example|test|invalid|localhost)(\.\w+)*$"
    r"|\.(test|invalid|example|local)$|^git@github\.com$"
    r"|^(you|me|someone|user|name|admin)@", re.I)        # placeholders in the docs
_BINARY = (".png", ".jpg", ".jpeg", ".gif", ".ico", ".pdf", ".gz", ".zip", ".bam", ".pod5",
           ".fast5", ".sqlite", ".db", ".woff", ".woff2", ".ttf")


def _public_ip(text: str) -> bool:
    try:
        ip = ipaddress.ip_address(text)
    except ValueError:
        return False
    return not (ip.is_private or ip.is_loopback or ip.is_link_local or ip.is_multicast
                or ip.is_unspecified or ip.is_reserved or any(ip in n for n in _DOC_NETS))


def findings(path: str, text: str) -> list[str]:
    out = []
    for no, line in enumerate(text.splitlines(), 1):
        if "private-ok" in line:
            continue
        # an SVG path's numbers ("1.23.82.72") are not addresses
        for m in _IPV4.finditer(re.sub(r'\b(?:d|points|viewBox)="[^"]*"', "", line)):
            if _public_ip(m.group(1)):
                out.append(f"{path}:{no}: an IP address ({m.group(1)})")
        for m in _EMAIL.finditer(line):
            addr = m.group(1).rstrip(".")
            if not _OK_EMAIL.search(addr):
                out.append(f"{path}:{no}: an email address ({addr})")
        for m in _HOME.finditer(line):
            out.append(f"{path}:{no}: a home folder path ({m.group(0)})")
    return out


def _git(*args: str) -> str:
    return subprocess.run(["git", *args], capture_output=True, text=True, check=True).stdout


def main(argv: list[str]) -> int:
    staged = "--staged" in argv
    paths = (_git("diff", "--cached", "--name-only", "--diff-filter=ACMR").split() if staged
             else _git("ls-files").split())
    found = []
    for path in paths:
        if path.lower().endswith(_BINARY) or path == "scripts/check_private.py":
            continue
        try:
            text = _git("show", f":{path}") if staged else open(path, encoding="utf-8").read()
        except (UnicodeDecodeError, OSError, subprocess.CalledProcessError):
            continue
        if "\x00" in text[:4096]:
            continue
        found += findings(path, text)
    for f in found:
        print(f)
    if found:
        print(f"\n{len(found)} finding(s): remove them, or mark an intentional example with "
              "'private-ok' on its line.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
