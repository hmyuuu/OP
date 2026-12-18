#!/usr/bin/env python3
"""Standalone reproduction for a Physics Commons challenge. Standard library only.

Run from any directory:  python3 -IS repro_challenge.py
Print one JSON line per check, then CONFIRMED or NOT_CONFIRMED. Exit code 1 if NOT_CONFIRMED.
"""
import json
import sys


def check_repro():
    # Replace with the minimal non-sensitive reproduction check.
    return {"check": "example_repro", "confirmed": True}


def main():
    results = [check_repro()]
    for r in results:
        print(json.dumps(r))
    ok = all(r["confirmed"] for r in results)
    print("CONFIRMED" if ok else "NOT_CONFIRMED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
