"""Run d1u_sat.py over many (A, B) pairs, each in its own process with a hard time limit.

Usage: python run_sat.py A min_order max_order timeout workers out.jsonl
  A: comma-separated cyclic orders of the domain group.
Skips groups B that fail the necessary condition |B| - |B[2]| >= |A| when A has an
involution (for an involution a, x -> f(x+a)-f(x) maps into B minus its 2-torsion).
"""
import sys, json, subprocess, itertools
from concurrent.futures import ThreadPoolExecutor
from math import prod


def partitions(n, maxpart=None):
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield []
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            yield [k] + rest


def factor(n):
    out, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def abelian_groups(n):
    """Invariant-factor lists for all abelian groups of order n."""
    fac = factor(n)
    choices = [[(p, part) for part in partitions(e)] for p, e in fac.items()]
    res = []
    for combo in itertools.product(*choices):
        k = max(len(part) for _, part in combo) if combo else 1
        inv = [1] * k
        for p, part in combo:
            for i, e in enumerate(part):
                inv[i] *= p ** e
        res.append(sorted(inv))
    return res or [[1]]


def two_torsion(ns):
    return prod(2 if n % 2 == 0 else 1 for n in ns)


def run_one(args):
    A, B, timeout = args
    cmd = [sys.executable, "d1u_sat.py", A, ",".join(map(str, B)), str(timeout)]
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 30).stdout.strip()
        return json.loads(out.splitlines()[-1])
    except subprocess.TimeoutExpired:
        return {"A": [int(t) for t in A.split(",")], "B": B, "status": "UNKNOWN", "seconds": timeout}


if __name__ == "__main__":
    A, lo, hi, timeout, workers, outpath = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    Ans = [int(t) for t in A.split(",")]
    d = prod(Ans)
    has_inv = d % 2 == 0
    jobs = []
    for n in range(lo, hi + 1):
        for B in abelian_groups(n):
            if has_inv and n - two_torsion(B) < d:
                with open(outpath, "a") as fh:
                    fh.write(json.dumps({"A": Ans, "B": B, "status": "UNSAT-by-2-torsion-bound"}) + "\n")
                continue
            jobs.append((A, B, timeout))
    with ThreadPoolExecutor(workers) as ex:
        for r in ex.map(run_one, jobs):
            line = json.dumps({k: v for k, v in r.items()})
            print(line, flush=True)
            with open(outpath, "a") as fh:
                fh.write(line + "\n")
