#!/usr/bin/env python3
"""Exact checks for spin states whose moments are isotropic to a given order.

Python standard library only, single-threaded, no floating point in any test.

  python3 -I verify_proposal.py                    benchmarks, exclusions, controls
  python3 -I verify_proposal.py --candidate FILE   test a state (exit 0 if valid)

A spin-n/2 state is sum_k sqrt(C(n,k)) x_k |n/2, n/2-k>, k = 0..n. Put
  G_ab = sum_l C(n-t,l) x_{a+l} conj(x_{b+l}),   0 <= a,b <= t.
The reduced state of t of the n qubits has entries sqrt(C(t,a) C(t,b)) G_ab.
The state has order t exactly when that matrix is a positive multiple of the
identity: G_ab = 0 for a != b, and C(t,a) G_aa does not depend on a.

Candidate JSON (numbers are [c0,c1,..] = c0 + c1 theta + .., rational strings):
  {"n": 9, "order": 3, "minpoly": ["-42","0","1"], "root": ["6","7"],
   "x": [[re_0, im_0], ..., [re_n, im_n]]}
"minpoly" runs from the constant to the leading term 1 and must change sign on
"root". Use an irreducible polynomial, or a valid state could be rejected.

Scope: the script decides order 3 for every spin up to 81/2 except 9/2. The proposal
proves the two families for all larger spins. Spin 9/2 is open.
"""
import argparse
import json
import sys
from fractions import Fraction as F
from math import comb

if sys.flags.optimize:
    sys.exit("Run without -O.")


# ---------- the field Q(theta), theta a real root of a monic polynomial ----------
class Field:
    def __init__(self, minpoly, lo, hi):
        self.f = [F(c) for c in minpoly]
        self.d = len(self.f) - 1
        if self.d < 1 or self.f[-1] != 1:
            raise ValueError("minpoly must be monic of degree at least 1")
        lo, hi = F(lo), F(hi)

        def ev(x):
            return sum(c * x ** i for i, c in enumerate(self.f))
        if lo >= hi or ev(lo) * ev(hi) >= 0:
            raise ValueError("no sign change on the root interval")
        up = ev(hi) > 0
        for _ in range(100):
            m = (lo + hi) / 2
            if (ev(m) > 0) == up:
                hi = m
            else:
                lo = m
        self.lo, self.hi = lo, hi

    def num(self, c):
        c = [F(v) for v in (c if isinstance(c, (list, tuple)) else [c])]
        if len(c) > self.d:
            raise ValueError("too many coefficients")
        return tuple(c + [F(0)] * (self.d - len(c)))

    def mul(self, a, b):
        out = [F(0)] * (2 * self.d - 1)
        for i, p in enumerate(a):
            if p:
                for j, q in enumerate(b):
                    out[i + j] += p * q
        for i in range(len(out) - 1, self.d - 1, -1):
            for j in range(self.d):
                out[i - self.d + j] -= out[i] * self.f[j]
        return tuple(out[:self.d])

    def positive(self, a):
        """True only if interval arithmetic proves a > 0."""
        lo = hi = F(0)
        for c in reversed(a):
            p = [u * v for u in (lo, hi) for v in (self.lo, self.hi)]
            lo, hi = min(p) + c, max(p) + c
        return lo > 0


def add(a, b):
    return tuple(p + q for p, q in zip(a, b))


def scale(r, a):
    return tuple(r * p for p in a)


# ---------- the order test ----------
def gram(K, n, t, x):
    """Matrix G as pairs (real part, imaginary part)."""
    G = [[None] * (t + 1) for _ in range(t + 1)]
    for a in range(t + 1):
        for b in range(t + 1):
            re = im = K.num(0)
            for l in range(n - t + 1):
                (p, q), (r, s), c = x[a + l], x[b + l], comb(n - t, l)
                re = add(re, scale(c, add(K.mul(p, r), K.mul(q, s))))
                im = add(im, scale(c, add(K.mul(q, r), scale(-1, K.mul(p, s)))))
            G[a][b] = (re, im)
    return G


def has_order(K, n, t, x):
    if len(x) != n + 1 or not 1 <= t <= n:
        raise ValueError("need n+1 coordinates and 1 <= order <= n")
    G = gram(K, n, t, x)
    first = G[0][0][0]
    if not K.positive(first):
        return False
    for a in range(t + 1):
        for b in range(t + 1):
            re, im = G[a][b]
            if any(im):
                return False
            if a != b and any(re):
                return False
            if a == b and scale(comb(t, a), re) != first:
                return False
    return True


Q = Field([0, 1], -1, 1)            # the rationals


def state(K, n, entries):
    """entries: {k: (re, im)}; other coordinates vanish."""
    zero = (K.num(0), K.num(0))
    return [tuple(K.num(c) for c in entries[k]) if k in entries else zero
            for k in range(n + 1)]


# ---------- spread supports: only the weights |amplitude|^2 matter ----------
def spread_order(n, t, w):
    """w: {k: weight}. Exact test for supports whose gaps all exceed t."""
    ks = sorted(k for k in w if w[k])
    if min([b - a for a, b in zip(ks, ks[1:])] + [t + 1]) <= t:
        raise ValueError("support gap too small")
    if any(v < 0 for v in w.values()) or sum(w.values()) != 1:
        return False
    return all(p == F(1, t + 1) for p in reduced_diagonal(n, t, w))


def reduced_diagonal(n, t, w):
    """Diagonal of the t-qubit reduced state."""
    return [comb(t, a) * sum(comb(n - t, l) * w.get(a + l, F(0)) / comb(n, a + l)
                             for l in range(n - t + 1)) for a in range(t + 1)]


def family(n):
    """Order-3 weights for spin j = n/2, integer j >= 4 or half-integer j >= 13/2."""
    j = F(n, 2)
    if n % 2 == 0:
        w = (j + 1) / (6 * j)
        return {0: w, n: w, n // 2: 1 - 2 * w}
    inner = F(25, 4)
    w = (j * (j + 1) / 3 - inner) / (j * j - inner) / 2
    return {0: w, n: w, (n - 5) // 2: F(1, 2) - w, (n + 5) // 2: F(1, 2) - w}


# ---------- linear algebra ----------
def solve(rows, rhs):
    """Exact solution set of rows*y = rhs: None, or (y, unique)."""
    M = [list(map(F, r)) + [F(b)] for r, b in zip(rows, rhs)]
    m, piv, r = len(rows[0]), [], 0
    for c in range(m):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        M[r] = [v / M[r][c] for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                M[i] = [u - M[i][c] * v for u, v in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    if any(row[-1] for row in M[r:]):
        return None
    y = [F(0)] * m
    for i, c in enumerate(piv):
        y[c] = M[i][-1]
    return y, len(piv) == m


def weights_on(n, t, support):
    """Weights on the support that make the t-qubit diagonal uniform."""
    rows = [[F(comb(t, a) * comb(n - t, k - a), comb(n, k)) if 0 <= k - a <= n - t
             else F(0) for k in support] for a in range(t + 1)]
    return solve(rows, [F(1, t + 1)] * (t + 1))


def trace_identity(n, t):
    """Diagonal of tr_{n-t}(identity on spin n/2); it is diagonal by weight."""
    return reduced_diagonal(n, t, {k: F(1) for k in range(n + 1)})


# ---------- report ----------
def check(label, ok):
    if ok is not True:
        print("FAIL", label)
        sys.exit(1)
    print("PASS", label)


R42 = Field([-42, 0, 1], 6, 7)
R51 = Field([-51, 0, 1], 7, 8)
ONE, ROOT = (1, 0), ([0, 1], 0)


def table_state(sign):
    """(|9/2>+|-9/2>)/sqrt6 + sign (|3/2>+|-3/2>)/sqrt3, multiplied by sqrt(252)."""
    return state(R42, 9, {0: ROOT, 3: (sign, 0), 6: (sign, 0), 9: ROOT})


def default_run():
    print("[1] Spins that have an order-3 state")
    octa = state(Q, 6, {1: ONE, 5: ONE})
    check("spin 3: octahedron state has order 3", has_order(Q, 6, 3, octa))
    e112 = state(R51, 11, {0: ROOT, 11: ROOT, 3: (0, 1), 8: (0, 1)})
    check("spin 11/2: published state (sqrt17, i sqrt55, i sqrt55, sqrt17)/12 has order 3",
          has_order(R51, 11, 3, e112))
    check("spin 11/2: the amplitudes of that state match",
          F(51) / 1 == F(17, 144) / F(55, 144 * comb(11, 3)))
    check("integer spins 4..40: three-level family has order 3",
          all(spread_order(n, 3, family(n)) for n in range(8, 81, 2)))
    check("half-integer spins 13/2..81/2: four-level family has order 3",
          all(spread_order(n, 3, family(n)) for n in range(13, 82, 2)))
    # weights 5/24, 7/12, 5/24 give x_4^2/x_0^2 = (7/12)/70/(5/24) = 1/25
    cube = state(Q, 8, {0: (5, 0), 8: (5, 0), 4: ONE})
    check("spin 4: the full test agrees with the weight test",
          has_order(Q, 8, 3, cube) and family(8) == {0: F(5, 24), 8: F(5, 24), 4: F(7, 12)})

    print("[2] Spins that have none (arbitrary pure states)")
    check("spins 1/2..5/2: rank bound, some s <= 3 has s+1 > n-s+1",
          all(any(s + 1 > n - s + 1 for s in range(1, min(n, 3) + 1)) for n in range(1, 6)))
    check("spin 3 and above pass the rank bound",
          all(s + 1 <= n - s + 1 for n in range(6, 60) for s in range(1, 4)))
    check("spin 7/2: tracing one qubit from I_5 gives (5/4) I_4",
          trace_identity(4, 3) == [F(5, 4)] * 4)
    # rho_4 = (I_5 - |phi><phi|)/4, so tr_1 |phi><phi| = (5/4 - 1) I_4 has rank 4,
    # but |phi> is bipartite between one qubit (dimension 2) and three qubits.
    need = sum(1 for v in trace_identity(4, 3) if v - 1 != 0)
    check("spin 7/2: rank 4 would be needed where at most 2 is possible",
          need == 4 and min(1 + 1, 3 + 1) == 2)

    print("[3] Spin 9/2: what is known")
    for sign, source in ((1, "2015 table, plus sign"), (-1, "2022 table, minus sign")):
        T = table_state(sign)
        check("%s: order 2 holds" % source, has_order(R42, 9, 2, T))
        G = gram(R42, 9, 3, T)
        rest = [G[a][b][0] for a in range(4) for b in range(a + 1, 4) if (a, b) != (0, 3)]
        check("%s: order 3 fails, only because G_03 = 20 %s 2 sqrt42 > 0"
              % (source, "+" if sign > 0 else "-"),
              not has_order(R42, 9, 3, T) and G[0][3][0] == (F(20), F(2 * sign))
              and R42.positive(G[0][3][0]) and not any(any(g) for g in rest))
    check("2022 table: the printed multipole (10 sqrt429 - 3 sqrt2002)/1287 is not zero",
          100 * 429 != 9 * 2002)
    w = {9: F(13, 64), 5: F(15, 32), 1: F(21, 64)}
    check("2020 paper, Eq. (65): order 2 holds", spread_order(9, 2, w))
    p = reduced_diagonal(9, 3, w)
    check("2020 paper, Eq. (65): the order-3 measure is 2347/2352 < 1",
          F(4, 3) * (1 - sum(q * q for q in p)) == F(2347, 2352))
    left = []
    for k in range(3, 10):
        for r in range(k):
            sup = list(range(r, 10, k))
            sol = weights_on(9, 3, sup)
            if sol is not None and min(sol[0]) >= 0:
                left.append((k, sup, sol))
    check("rotation symmetry of order 3..9: one support survives the diagonal equations",
          left == [(3, [0, 3, 6, 9], ([F(1, 6), F(1, 3), F(1, 3), F(1, 6)], True))])
    y0, y3 = F(1, 6), F(1, 3) / comb(9, 3)
    check("that support fails G_03 = 0 for all phases: 20 y3 > 2 sqrt(y0 y3)",
          (20 * y3) ** 2 > 4 * y0 * y3)
    check("order 10 and above: a single level fails",
          all(weights_on(9, 3, [k]) is None for k in range(10)))
    # A g-fold Majorana point at a pole means m >= A = g - j. With <m> = <m^3> = 0 and
    # <m^2> = V, <(m-A)(m-sqrt V)^2> = -2V(A + sqrt V) >= 0 forces A <= -sqrt V.
    V = F(33, 4)
    check("no double Majorana point: (5/2)^2 < 33/4, while (7/2)^2 >= 33/4",
          F(5, 2) ** 2 < V <= F(7, 2) ** 2)
    check("equation count: 15 real conditions, 15 real parameters",
          4 ** 2 - 1 == 15 and 2 * 10 - 2 - 3 == 15)

    print("[4] Negative controls (each defective input must be rejected)")
    check("reject the 2022 spin-9/2 table entry as an order-3 state",
          not has_order(R42, 9, 3, table_state(-1)))
    flipped = state(R42, 9, {0: ROOT, 3: ONE, 6: (-1, 0), 9: ROOT})
    check("reject the same state with one sign changed", not has_order(R42, 9, 3, flipped))
    check("reject the octahedron state at order 4", not has_order(Q, 6, 4, octa))
    bad = state(Q, 6, {1: ONE, 5: (F(10 ** 9 + 1, 10 ** 9), 0)})
    check("reject an amplitude error of 1e-9", not has_order(Q, 6, 3, bad))
    real = state(R51, 11, {0: ROOT, 11: ROOT, 3: ONE, 8: ONE})
    check("reject the spin-11/2 state without its phases", not has_order(R51, 11, 3, real))
    coh = state(Q, 9, {0: ONE})
    check("reject a coherent state at order 1", not has_order(Q, 9, 1, coh))
    check("reject the zero vector", not has_order(Q, 9, 3, state(Q, 9, {})))
    fam9 = {0: F(1, 6), 9: F(1, 6), 3: F(1, 3), 6: F(1, 3)}
    try:
        spread_order(9, 3, fam9)
        caught = False
    except ValueError:
        caught = True
    check("reject the weight test on a support with gap 3", caught)
    ghz = {0: F(1, 2), 5: F(1, 2)}
    check("reject the spin-5/2 cat state at order 3", not spread_order(5, 3, ghz))
    shifted = dict(family(13))
    shifted[0] += F(1, 1000)
    shifted[4] -= F(1, 1000)
    check("reject shifted weights at spin 13/2", not spread_order(13, 3, shifted))
    try:
        Field([1, 0, 1], -1, 1)
        caught = False
    except ValueError:
        caught = True
    check("reject a field without a real root", caught)
    print("ALL CHECKS PASSED: order 3 occurs at spins 3, 4, 5, 11/2, 6, ..., 81/2; "
          "not at 1/2..5/2 or 7/2.")
    print("Larger spins: the moment identity in proposal.md covers both families.")
    print("Not decided: whether a spin-9/2 state has order 3.")


def candidate(path):
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    K = Field(d.get("minpoly", ["0", "1"]), *d.get("root", ["-1", "1"]))
    n, t = int(d.get("n", 9)), int(d.get("order", 3))
    x = [(K.num(re), K.num(im)) for re, im in d["x"]]
    ok = has_order(K, n, t, x)
    print("%s: spin %s, order %d" % ("VALID" if ok else "INVALID", F(n, 2), t))
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate")
    args = ap.parse_args()
    if args.candidate:
        sys.exit(candidate(args.candidate))
    default_run()
