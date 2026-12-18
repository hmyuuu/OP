#!/usr/bin/env python3
"""Check entries before publishing. Standard library only.

Usage:
    python3 -IS tools/check_entry.py                 # all entries in problems/ and research/
    python3 -IS tools/check_entry.py problems/<entry> [--redact TERM ...]

For each entry:
  1. required files (problems/: README.md, proof.md, verify_all.py, verification_output.txt, log.md,
     trace/, SHA256SUMS; research/: README.md);
  2. SHA256SUMS matches the files (problems/ entries);
  3. privacy scan of all text files: e-mail addresses, home paths, temporary paths, access tokens,
     and any extra TERM given with --redact (for example your user name).
Exit code 1 if anything fails.
"""
import hashlib
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REQUIRED = {
    "problems": ["README.md", "proof.md", "verify_all.py", "verification_output.txt", "log.md", "trace", "SHA256SUMS"],
    "research": ["README.md"],
    "reviews": ["README.md"],
}
PATTERNS = {
    "email": r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+(\.[A-Za-z0-9-]+)*\.[A-Za-z]{2,}",
    "home path": r"/Users/[A-Za-z0-9._-]+|/home/[A-Za-z0-9._-]+|C:\\Users\\[A-Za-z0-9._-]+",
    "temp path": r"/private/(var|tmp)/|/var/folders/",
    "token": r"gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|sk-[A-Za-z0-9_-]{20,}|xox[abp]-[A-Za-z0-9-]{10,}|AKIA[0-9A-Z]{16}",
}
# Addresses that may appear on purpose (none by default).
ALLOWED_EMAILS = set()
BINARY_SUFFIXES = {".npy", ".npz", ".pdf", ".png", ".jpg", ".gz", ".zip"}


def show(p):
    try:
        return p.relative_to(ROOT).as_posix()
    except ValueError:
        return str(p)


def entries():
    for kind in REQUIRED:
        d = ROOT / kind
        if d.is_dir():
            for e in sorted(d.iterdir()):
                if e.is_dir():
                    yield kind, e


def check_sums(entry):
    sums = entry / "SHA256SUMS"
    bad, listed = [], set()
    for line in sums.read_text().splitlines():
        h, name = line.split("  ", 1)
        listed.add(name)
        f = entry / name
        if not f.is_file() or hashlib.sha256(f.read_bytes()).hexdigest() != h:
            bad.append(name)
    present = {p.relative_to(entry).as_posix() for p in entry.rglob("*")
               if p.is_file() and p.name not in ("SHA256SUMS", ".DS_Store") and "__pycache__" not in p.parts}
    return bad, sorted(present - listed)


def scan(entry, extra):
    hits = []
    pats = dict(PATTERNS)
    for t in extra:
        pats["term " + t] = re.escape(t)
    for p in sorted(entry.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts:
            continue
        data = p.read_bytes()
        text = data.decode("utf-8", "replace") if p.suffix not in BINARY_SUFFIXES else data.decode("latin-1")
        for name, pat in pats.items():
            for m in re.finditer(pat, text, re.I if name.startswith("term") else 0):
                if name == "email" and m.group(0).lower() in ALLOWED_EMAILS:
                    continue
                hits.append("%s: %s: %r" % (show(p), name, m.group(0)[:40]))
    return hits


def main():
    args = sys.argv[1:]
    extra = []
    while "--redact" in args:
        i = args.index("--redact")
        extra.append(args[i + 1])
        del args[i:i + 2]
    todo = [(Path(a).resolve().parent.name, Path(a).resolve()) for a in args] or list(entries())
    failed = False
    for kind, e in todo:
        problems = [f for f in REQUIRED.get(kind, []) if not (e / f).exists()]
        if kind == "problems" and (e / "SHA256SUMS").exists():
            bad, unlisted = check_sums(e)
            problems += ["hash mismatch: " + b for b in bad] + ["not in SHA256SUMS: " + u for u in unlisted]
        problems += ["privacy: " + h for h in scan(e, extra)]
        print("%s %s" % ("OK  " if not problems else "FAIL", show(e)))
        for pr in problems[:40]:
            print("     " + pr)
        failed |= bool(problems)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
