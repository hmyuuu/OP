"""Try all (u, m) pairs with ord(m) | ord(u), u a unit of Z_d (u != 1), m a unit of Z_n, for n in [lo, hi].
One representative m per cyclic subgroup is not tried; all m are tried. Each run has a hard timeout.
Usage: python sym_sweep.py d lo hi timeout workers out.jsonl"""
import sys, json, subprocess
from math import gcd
from concurrent.futures import ThreadPoolExecutor
d, lo, hi, tmo, W, outp = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
def order(x, mod):
    k, t = 1, x % mod
    while t != 1: t = t * x % mod; k += 1
    return k
units = lambda N: [x for x in range(1, N) if gcd(x, N) == 1]
# one u per cyclic subgroup <u> (generator choice does not matter up to relabeling m)
Us, seen = [], set()
for u in units(d):
    if u == 1: continue
    H = frozenset(pow(u, k, d) for k in range(order(u, d)))
    if H in seen: continue
    seen.add(H); Us.append(u)
jobs = []
for n in range(lo, hi + 1):
    if d % 2 == 0 and n % 2 == 0 and n - 2 < d: continue
    if d % 2 == 0 and n < d + 1: continue
    for u in Us:
        r = order(u, d)
        for m in units(n):
            if r % order(m, n) == 0:
                jobs.append((n, u, m))
divs = [v for v in range(1, d) if d % v == 0]
for n in range(lo, hi + 1):
    if d % 2 == 0 and n < d + 1: continue
    for v in divs:
        r = d // v
        for m in units(n):
            if r % order(m, n) != 0: continue
            if m != 1:
                jobs.append((n, 1, m, v, 0))
            else:
                for w in range(1, n):
                    if r * w % n == 0: jobs.append((n, 1, 1, v, w))
def run(j):
    n, u, m = j[:3]
    v, w = (j[3], j[4]) if len(j) > 3 else (0, 0)
    try:
        o = subprocess.run([sys.executable, "d1u_sym.py", str(d), str(n), str(u), str(m), "0", str(v), str(w)], capture_output=True, text=True, timeout=tmo).stdout.strip()
        return json.loads(o)
    except subprocess.TimeoutExpired:
        return {"d": d, "n": n, "u": u, "m": m, "v": v, "w": w, "status": "UNKNOWN"}
print(len(jobs), "jobs", flush=True)
with ThreadPoolExecutor(W) as ex:
    for r in ex.map(run, jobs):
        open(outp, "a").write(json.dumps(r) + "\n")
        if r["status"] == "SAT": print(json.dumps(r), flush=True)
