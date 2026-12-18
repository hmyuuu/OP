#!/usr/bin/env python3
"""Independent check script for a Physics Commons review. Standard library only.

Run from any directory:  python3 -IS verify_review.py
Print one JSON line per check, then PASS or FAIL. Exit code 1 on FAIL.
"""
import json
import sys
from fractions import Fraction


def check_example():
    val = Fraction(1, 2) + Fraction(1, 2)
    return {"check": "example_recheck", "value": str(val), "ok": val == 1}


def main():
    results = [check_example()]
    for r in results:
        print(json.dumps(r))
    ok = all(r["ok"] for r in results)
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
