#!/usr/bin/env python3
"""PC-NNNN: check the claimed result. Standard library only.

Run from any directory:  python3 -IS verify_all.py
Print one JSON line per check, then PASS or FAIL. Exit code 1 on FAIL.
Prefer exact arithmetic (int, fractions.Fraction) for every proof step; use floats only as extra checks.
Include at least one negative control that must fail.
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check_example():
    # Replace with the real checks.
    return {"check": "example", "value": str(Fraction(1, 3) + Fraction(2, 3)), "ok": Fraction(1, 3) + Fraction(2, 3) == 1}


def main():
    results = [check_example()]
    for r in results:
        print(json.dumps(r))
    ok = all(r["ok"] for r in results)
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
