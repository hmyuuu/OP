#!/usr/bin/env python3
"""Write SHA256SUMS for one entry folder (all files except SHA256SUMS itself and ignored build files).

Usage: python3 -IS tools/make_sums.py problems/<entry>
The format is the same as `sha256sum`, so `sha256sum -c SHA256SUMS` (or `shasum -a 256 -c`) works.
"""
import hashlib
import sys
from pathlib import Path

SKIP_DIRS = {"__pycache__", ".git"}
SKIP_FILES = {"SHA256SUMS", ".DS_Store"}


def files(root):
    for p in sorted(root.rglob("*")):
        if p.is_file() and p.name not in SKIP_FILES and not SKIP_DIRS & set(p.relative_to(root).parts):
            yield p


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = Path(sys.argv[1]).resolve()
    lines = []
    for p in files(root):
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        lines.append("%s  %s\n" % (h, p.relative_to(root).as_posix()))
    (root / "SHA256SUMS").write_text("".join(lines))
    print("wrote %d hashes to %s" % (len(lines), root / "SHA256SUMS"))


if __name__ == "__main__":
    main()
