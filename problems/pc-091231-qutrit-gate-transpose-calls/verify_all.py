#!/usr/bin/env python3
"""Exact verifier for proof.md (PC-91231).  Python standard library only.

Every accept/reject decision uses fractions.Fraction or int.  No floating point
decides anything.  The certificates are read from certificates.json; that file is
only data, all inequalities and identities are recomputed here from scratch.
Exit status 0 iff all checks pass and all negative controls are rejected.
"""
import copy, json, os, sys
from fractions import Fraction as Q
from math import isqrt

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------- dominant weights of U(d) -------------------------------------------------
def plus_box(w):
    """[(row, w+e_row)] for all rows where the result is dominant."""
    r = []
    for i in range(len(w)):
        if i == 0 or w[i - 1] > w[i]:
            v = list(w); v[i] += 1; r.append((i, tuple(v)))
    return r
def plus(w): return [v for _, v in plus_box(w)]
def wdim(w):
    num = den = 1
    for i in range(len(w)):
        for j in range(i + 1, len(w)):
            num *= w[i] - w[j] + j - i; den *= j - i
    assert num % den == 0
    return num // den
def middles(lam, rho):
    """m with lam < m < rho (one box each time), ordered by increasing row of the first box."""
    return [m for m in plus(lam) if rho in plus(m)]
def content(m, lam):
    (i,) = [k for k in range(len(m)) if m[k] != lam[k]]
    return m[i] - 1 - i                                  # column minus row
def s11_s22(lam, ms):
    """diagonal of the swap matrix in the basis (e_m1, e_m2)  (Lemma 3)."""
    D = content(ms[1], lam) - content(ms[0], lam)
    return Q(1, D), Q(-1, D)

def structure(d, n):
    """supports L[0..n] (L[j] is L_{j+1} of the proof) and blocks B[0..n-1]."""
    start = ((0,) * (d - 1) + (-1,), (0,) * d)
    L, B = [{start}], []
    for _ in range(n):
        bl = {(l, r) for (l, m) in L[-1] for r in plus(m)}
        B.append({(l, r): middles(l, r) for (l, r) in bl})
        L.append({(m, r) for (l, r), ms in B[-1].items() for m in ms})
    return L, B
def key(a, b): return ",".join(map(str, a)) + "|" + ",".join(map(str, b))

# ---------- representation-theory self checks -----------------------------------------
def check_rep(d, n, diag=s11_s22):
    """dimension / trace identities that the recoupling data must obey, for all blocks used."""
    L, _ = structure(d, n)
    for l in {p[0] for lev in L for p in lev}:
        ups = plus(l)
        if sum(map(wdim, ups)) != d * wdim(l): return False      # V (x) W_l
        tr = {m: Q(0) for m in ups}
        for r in {r for m in ups for r in plus(m)}:
            ms = middles(l, r)
            if len(ms) == 2:
                a, b = diag(l, ms)
                if a + b != 0 or not 0 < a * a < 1: return False
                tr[ms[0]] += wdim(r) * a; tr[ms[1]] += wdim(r) * b
            elif len(ms) == 1:
                m = ms[0]; i = [k for k in range(d) if m[k] != l[k]][0]; j = [k for k in range(d) if r[k] != m[k]][0]
                tr[m] += wdim(r) * (1 if i == j else -1)          # row: +1, column: -1
            else: return False
        # partial trace of the swap:  sum_rho d_rho <e_m|S|e_m> = Tr[S (E_m (x) 1)] = d_m
        if any(tr[m] != wdim(m) for m in ups): return False
    return True

# ---------- dual certificate (upper bound, Theorem 2) ---------------------------------
def check_dual(d, n, cert):
    """returns the certified bound w_1, or None if any condition fails."""
    L, B = structure(d, n)
    if len(cert) != n + 1: return None
    W = []
    for lev, c in zip(L, cert):
        if set(c) != {key(*p) for p in lev}: return None
        W.append({p: Q(c[key(*p)]) for p in lev})
        if min(W[-1].values()) <= 0: return None
    for j in range(n):
        up, dn = W[j], W[j + 1]
        for (l, r), ms in B[j].items():
            if len(ms) == 1:
                if up[l, ms[0]] < dn[ms[0], r]: return None
                continue
            c2 = s11_s22(l, ms)[0] ** 2; x, y = dn[ms[0], r], dn[ms[1], r]
            m11, m22, m12sq = c2 * x + (1 - c2) * y, (1 - c2) * x + c2 * y, c2 * (1 - c2) * (x - y) ** 2
            g = [up[l, m] - v if (l, m) in up else None for m, v in zip(ms, (m11, m22))]
            if any(v is not None and v < 0 for v in g): return None
            if None not in g and g[0] * g[1] < m12sq: return None
    for l in {p[0] for p in L[n]}:
        if sum(Q(wdim(m), d * wdim(l)) / W[n][l, m] for m in plus(l) if (l, m) in W[n]) > 1: return None
    (s,) = W[0].values()
    return s

# ---------- primal certificate (achievability, Theorem 3) -----------------------------
def run_primal(d, n, cert):
    """checks positivity and all comb equalities; returns final weights a_{n+1}, or None."""
    L, B = structure(d, n)
    if len(cert) != n: return None
    a = {next(iter(L[0])): Q(1)}
    for j in range(n):
        names = {key(*b): b for b in B[j]}
        if not set(cert[j]) <= set(names): return None
        used, out = {}, {}
        for nm, vals in cert[j].items():
            l, r = names[nm]; ms = B[j][l, r]; v = [Q(t) for t in vals]
            if len(v) != (1 if len(ms) == 1 else 3): return None
            if min(v[:len(ms)]) < 0: return None
            for m, x in zip(ms, v):
                if (l, m) not in L[j] and x != 0: return None
                used[l, m] = used.get((l, m), 0) + x
            if len(ms) == 1: o = [v[0]]
            else:
                c2 = s11_s22(l, ms)[0] ** 2
                if v[2] ** 2 > 4 * c2 * (1 - c2) * v[0] * v[1]: return None        # X >= 0
                o = [c2 * v[0] + (1 - c2) * v[1] + v[2], (1 - c2) * v[0] + c2 * v[1] - v[2]]
            for m, x in zip(ms, o):
                if x < 0: return None
                out[m, r] = out.get((m, r), 0) + x
        if any(used.get(p, 0) != a.get(p, 0) for p in set(used) | set(a)): return None
        a = out
    return a if sum(a.values()) == 1 else None
def is_exact(d, a):
    """a(l,m) = c_l d_m/(d d_l) for every m in l+box."""
    if a is None: return False
    for l in {p[0] for p in a}:
        c = sum(a.get((l, m), Q(0)) for m in plus(l))
        if any(a.get((l, m), Q(0)) != c * Q(wdim(m), d * wdim(l)) for m in plus(l)): return False
    return True
def fidelity_lower(d, a, P=10 ** 30):
    if a is None: return None
    F = Q(0)
    for l in {p[0] for p in a}:
        F += sum(Q(isqrt((a[l, m] * Q(wdim(m), d * wdim(l)) * P * P).__floor__()), P) for m in plus(l) if (l, m) in a) ** 2
    return F

# ---------- driver --------------------------------------------------------------------
def main():
    C = json.load(open(os.path.join(HERE, "certificates.json"))); ok = True
    def say(name, good, extra=""):
        nonlocal ok
        ok &= bool(good); print(("PASS  " if good else "FAIL  ") + name + (("   " + extra) if extra else ""))
    print("== recoupling data (exact identities) ==")
    for d, n in ((3, 7), (4, 9), (5, 11)): say(f"dimension and swap-trace identities d={d}, all weights up to n={n}", check_rep(d, n))
    print("== upper bounds (dual certificates) ==")
    for nm, d, n, top in (("dual_d3_n6", 3, 6, Q(1999, 2000)), ("dual_d4_n8", 4, 8, Q(999, 1000)), ("dual_d5_n10", 5, 10, Q(999, 1000))):
        b = check_dual(d, n, C[nm]); say(f"d={d}: every {n}-call circuit has average fidelity <= {top} < 1", b == top and b < 1)
    hi = check_dual(3, 6, C["dual_tight_d3_n6"]); say("d=3, n=6 tight upper bound", hi is not None and hi < Q(998243016, 10 ** 9), f"F6 <= {hi}")
    print("== lower bounds (primal certificates) ==")
    lo = fidelity_lower(3, run_primal(3, 6, C["primal_near_d3_n6"]))
    say("d=3, n=6 explicit comb weights", lo is not None and lo > Q(998243014, 10 ** 9), f"F6 >= {Q((lo * 10**15).__floor__(), 10**15) if lo else None}")
    say("enclosure 0.998243014 < F6 < 0.998243016", lo and hi and Q(998243014, 10**9) < lo <= hi < Q(998243016, 10**9))
    for nm, d, n in (("primal_d3_n7", 3, 7), ("primal_d4_n9", 4, 9), ("primal_d5_n11", 5, 11)):
        say(f"d={d}: exact {n}-call transposition weights", is_exact(d, run_primal(d, n, C[nm])))
    print("== negative controls (each must be rejected) ==")
    D = C["dual_d3_n6"]; P7 = C["primal_d3_n7"]
    say("scaled dual (bound 0.99*0.9995 below the true optimum) rejected",
        check_dual(3, 6, [{k: str(Q(v) * Q(99, 100)) for k, v in x.items()} for x in D]) is None)
    t = copy.deepcopy(D); t[0] = {k: "998/1000" for k in t[0]}; say("dual with only w_1 lowered to 0.998 rejected", check_dual(3, 6, t) is None)
    miss = []
    for j in range(1, 7):
        for k in D[j]:
            t = copy.deepcopy(D); t[j][k] = str(3 * Q(t[j][k])); miss.append(check_dual(3, 6, t) is None)
    say("raising any single non-initial weight threefold rejected", all(miss), f"{sum(miss)}/{len(miss)}")
    t = copy.deepcopy(D); t[3].pop(next(iter(t[3]))); say("dual with one missing weight rejected", check_dual(3, 6, t) is None)
    say("six-call dual presented as a seven-call bound rejected", check_dual(3, 7, D) is None)
    say("six-call dual padded by copying its last level (n=7) rejected", check_dual(3, 7, D + [D[-1]]) is None)
    t = copy.deepcopy(P7); k = next(k for k, v in t[2].items() if len(v) == 3); t[2][k][0] = str(Q(t[2][k][0]) + Q(1, 10 ** 6))
    say("seven-call point with one entry moved by 1e-6 rejected", not is_exact(3, run_primal(3, 7, t)))
    t = copy.deepcopy(P7); k = max((k for k, v in t[6].items() if len(v) == 3), key=lambda k: abs(Q(t[6][k][2]))); t[6][k][2] = str(-Q(t[6][k][2]))
    say("seven-call point with one coherence sign flipped rejected", not is_exact(3, run_primal(3, 7, t)))
    say("near-optimal six-call point is not exact", not is_exact(3, run_primal(3, 6, C["primal_near_d3_n6"])))
    say("truncating the seven-call point to six calls is not exact", not is_exact(3, run_primal(3, 6, P7[:6])))
    def bad(l, ms):
        D_ = content(ms[1], l) - content(ms[0], l); D_ += 1 if D_ > 0 else -1; return Q(1, D_), Q(-1, D_)
    say("wrong axial distance rejected by the trace identity", not check_rep(3, 7, bad))
    print("ALL CHECKS PASSED" if ok else "VERIFICATION FAILED"); return 0 if ok else 1
if __name__ == "__main__": sys.exit(main())
