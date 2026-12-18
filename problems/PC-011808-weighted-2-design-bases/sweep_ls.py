"""Run d1u_ls over all abelian groups B with orders in [lo, hi], for a domain A.

Usage: python sweep_ls.py A lo hi seeds seconds workers out.jsonl
Stops trying larger seeds for a B once one seed succeeds.
"""
import sys, json, subprocess
from concurrent.futures import ThreadPoolExecutor
from math import prod
from run_sat import abelian_groups, two_torsion


def run(A, B, seeds, secs):
    for s in range(1, seeds + 1):
        out = subprocess.run(["./d1u_ls", A, ",".join(map(str, B)), str(s), str(secs)],
                             capture_output=True, text=True).stdout.strip()
        r = json.loads(out)
        if r["cost"] == 0:
            return r
    return r


if __name__ == "__main__":
    A, lo, hi, seeds, secs, workers, outp = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
    d = prod(int(t) for t in A.split(","))
    jobs = [B for n in range(lo, hi + 1) for B in abelian_groups(n)
            if not (d % 2 == 0 and n - two_torsion(B) < d)]
    with ThreadPoolExecutor(workers) as ex:
        for r in ex.map(lambda B: run(A, B, seeds, secs), jobs):
            line = json.dumps(r)
            print(line, flush=True)
            open(outp, "a").write(line + "\n")
