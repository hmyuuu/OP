"""For each d (neither d nor d+1 a prime power), find the smallest prime power q for which the
cyclotomic search (cyclo.py, cyclic A = Z_d, h | gcd(d, q-1), h >= 2) finds a d1u map Z_d -> F_q.
Compare with the published McConnell-Gross bound (arXiv:0710.1502, Theorem 4 and Theorem 6).

Usage: python table.py dmin dmax per_instance_seconds out.jsonl
"""
import sys, json, subprocess
from cyclo import search, GF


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


def is_pp(n):
    return n > 1 and len(factor(n)) == 1


def mg_bound(d):
    """McConnell-Gross: C(d) <= 2 C(q) (d odd) or 3 C(q) (d even) for q >= d-1, using the known values
    C(q) = q for odd prime powers q and C(q) <= q+1 for q = p^k - 1 (Theorem 4 of 0710.1502)."""
    fac = 2 if d % 2 else 3
    best = None
    for q in range(d - 1, 4 * d):
        cq = None
        if is_pp(q) and q % 2 == 1:
            cq = q
        elif is_pp(q + 1):
            cq = q + 1
        if cq is not None:
            v = fac * cq
            best = v if best is None else min(best, v)
    return best


def inclusion_bound(d):
    """Elementary: H <= F_q^* of order d (needs d | q-1), f = inclusion, is d1u. Smallest such prime power q."""
    q = d + 1
    while not (is_pp(q) and (q - 1) % d == 0):
        q += 1
    return q


if __name__ == "__main__":
    dmin, dmax, tl, outp = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
    for d in range(dmin, dmax + 1):
        if is_pp(d) or is_pp(d + 1):
            continue
        mg = mg_bound(d)
        inc = inclusion_bound(d)
        start = d + 1
        best = None
        tried = []
        q = start
        while q < min(mg, inc):
            if is_pp(q) and not (d % 2 == 0 and q % 2 == 0):
                for h in sorted([h for h in range(2, d + 1) if d % h == 0 and (q - 1) % h == 0], reverse=True):
                    if len(factor(q)) == 1 and list(factor(q).values())[0] == 1:  # q prime: C program
                        r = json.loads(subprocess.run(["./cyclo_c", str(d), str(q), str(h), str(tl)], capture_output=True, text=True).stdout)
                        tried.append({"q": q, "h": h, "found": r["found"], "complete": r["complete"], "seconds": r["seconds"], "solver": "C"})
                        if r["found"]:
                            best = {"q": q, "h": h, "B": [q], "f": [[v] for v in r["f"]]}
                            break
                        continue
                    sols, nodes, dt, F = search(d, q, h, 1, tl)
                    tried.append({"q": q, "h": h, "found": len(sols), "complete": dt < tl, "seconds": round(dt, 2), "solver": "py"})
                    if sols:
                        best = {"q": q, "h": h, "B": [F.p] * F.k, "f": sols[0]}
                        break
                if best:
                    break
            q += 1
        rec = {"d": d, "MG_C_bound": mg, "MG_bases": mg + 1, "inclusion_q": inc,
               "new_q": best["q"] if best else None, "new_bases": best["q"] + 1 if best else None,
               "best": best, "tried": tried}
        open(outp, "a").write(json.dumps(rec) + "\n")
        print(d, "MG bases", mg + 1, "| inclusion", inc + 1, "| cyclotomic", (best["q"] + 1, "h=%d" % best["h"]) if best else None, flush=True)
