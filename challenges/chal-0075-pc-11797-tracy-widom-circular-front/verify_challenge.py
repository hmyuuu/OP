#!/usr/bin/env python3
"""Independent verifier for the challenge to PC-11797 (pure Python 3 standard library).

Card:    C/C_sat -> F_1(u),        u = (v_B t - r)/(c t^{1/3}),  "GOE ... governing circular KPZ growth"
Source:  C/C_sat -> 1 - F_2(-u)    (Nahum-Vijay-Haah, arXiv:1705.08975, Eqs. (37)-(40), GUE)

Part A is a certificate in exact rational arithmetic.  At u = 0 the free scale c drops out.
  A_s is the operator on L^2(0,oo) with kernel Ai(x+y+s).
  F_1(s) = det(1 - A_s)                      (Ferrari-Spohn 2005)
  F_2(s) = det(1 - A_s^2)                    (Tracy-Widom 1994; Airy kernel = A_s^2)
  At s = 0:  Tr A = int_0^oo Ai(2x) dx = 1/6
             Tr A^2 = int_0^oo u Ai(u)^2 du = -Ai(0)Ai'(0)/3 = 1/(6 sqrt(3) pi) =: q
  A is self-adjoint with ||A||^2 <= q < 1, so
     1 - q <= F_2(0) <= exp(-q)      and      (1 - q) exp(-1/6) <= F_1(0) <= exp(-1/6).
Part B recomputes F_1(0), F_2(0) from Fredholm determinants (floating point cross-check).
Part C is an exactly solvable growing droplet (PNG droplet), finite t, no Tracy-Widom input.
Part D holds the negative controls.
"""
import math
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q

FAILED = []


def check(name, ok, info=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({info})" if info else ""))
    if not ok:
        FAILED.append(name)


# ---------------------------------------------------------------- Part A: exact rational bounds
def atan_inv(n, terms):
    """Rational enclosure of arctan(1/n) from its alternating series."""
    s = Q(0)
    for k in range(terms):
        s += Q((-1) ** k, (2 * k + 1) * n ** (2 * k + 1))
    nxt = Q((-1) ** terms, (2 * terms + 1) * n ** (2 * terms + 1))
    return min(s, s + nxt), max(s, s + nxt)


def exp_neg(x, terms=30):
    """Rational enclosure of exp(-x), 0 <= x <= 1, from its alternating series."""
    assert 0 <= x <= 1
    s, term = Q(0), Q(1)
    for k in range(terms):
        s += term
        term *= -x / (k + 1)
    return min(s, s + term), max(s, s + term)


def poly_derivative(p):
    """d/du of a polynomial in (u, Ai, Ai'), using Ai'' = u Ai.  Keys: exponents (i, j, k)."""
    out = {}

    def add(key, val):
        out[key] = out.get(key, 0) + val
    for (i, j, k), c in p.items():
        if i:
            add((i - 1, j, k), c * i)
        if j:
            add((i, j - 1, k + 1), c * j)
        if k:
            add((i + 1, j + 1, k - 1), c * k)
    return {key: v for key, v in out.items() if v}


def certified_brackets():
    a5, a239 = atan_inv(5, 30), atan_inv(239, 12)
    pi = (16 * a5[0] - 4 * a239[1], 16 * a5[1] - 4 * a239[0])
    n = 10 ** 40
    r = math.isqrt(3 * n * n)
    rt3 = (Q(r, n), Q(r + 1, n))
    q = (1 / (6 * rt3[1] * pi[1]), 1 / (6 * rt3[0] * pi[0]))
    F2 = (1 - q[1], exp_neg(q[0])[1])
    e6 = exp_neg(Q(1, 6))
    F1 = (F2[0] * e6[0], e6[1])
    return pi, q, F1, F2


def reflect(I):
    return 1 - I[1], 1 - I[0]


def overlap(I, J):
    return max(I[0], J[0]) <= min(I[1], J[1])


def show(I):
    return f"[{float(I[0]):.6f}, {float(I[1]):.6f}]"


# ---------------------------------------------------------------- Part B: Fredholm determinants
def airy(x, h=0.05, T=7.0):
    """Ai(x), x >= 0: contour-shifted integral with a Gaussian factor, trapezoid rule."""
    s = 0.5
    for k in range(1, int(round(T / h)) + 1):
        t = k * h
        s += math.exp(-t * t) * math.cos(t ** 3 / 3 + (x - 1) * t)
    return math.exp(1 / 3 - x) / math.pi * s * h


def gauss_legendre(m, a, b):
    X, W = [], []
    for i in range(m):
        x = math.cos(math.pi * (i + 0.75) / (m + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, m + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = m * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-15:
                break
        X.append((b - a) / 2 * x + (a + b) / 2)
        W.append((b - a) / ((1 - x * x) * dp * dp))
    return X, W


def det(M):
    M = [r[:] for r in M]
    n, d = len(M), 1.0
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(M[r][i]))
        if p != i:
            M[i], M[p] = M[p], M[i]
            d = -d
        d *= M[i][i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            for c in range(i, n):
                M[r][c] -= f * M[i][c]
    return d


def fredholm(m):
    """Return det(1 - A_0) and det(1 + A_0)."""
    X, W = gauss_legendre(m, 0.0, 10.0)
    A = [[math.sqrt(W[i] * W[j]) * airy(X[i] + X[j]) for j in range(m)] for i in range(m)]
    one = lambda s: [[(i == j) + s * A[i][j] for j in range(m)] for i in range(m)]
    return det(one(-1)), det(one(+1))


# ---------------------------------------------------------------- Part C: exact droplet
def droplet_cdf(t, lmax):
    """P(h <= l), l = 0..lmax, for the PNG droplet height h(0,t), a growing interface started
    from a point.  h is the longest increasing subsequence of Poisson(t^2) many points, and
    P(h <= l) = exp(-t^2) det[I_{j-k}(2t)]_{l x l}  (Gessel; Baik-Deift-Johansson).
    The matrix is positive definite, so one LDL^T pass gives every leading minor."""
    getcontext().prec = 90
    tt = D(t) * D(t)
    bes = []
    for n in range(lmax + 1):
        term = D(t) ** n / D(math.factorial(n))
        s, k = D(0), 0
        while term > D(10) ** -80:
            s += term
            k += 1
            term = term * tt / (k * (k + n))
        bes.append(s)
    M = [[bes[abs(i - j)] for j in range(lmax)] for i in range(lmax)]
    cdf, minor = [(-tt).exp()], D(1)
    for i in range(lmax):
        piv = M[i][i]
        assert piv > 0
        minor *= piv
        cdf.append(minor * cdf[0])
        for r in range(i + 1, lmax):
            f = M[i][r] / piv
            for c in range(r, lmax):
                M[r][c] -= f * M[i][c]
    return [float(x) for x in cdf]


def skewness(cdf):
    p = [cdf[0]] + [cdf[i] - cdf[i - 1] for i in range(1, len(cdf))]
    mu = sum(i * x for i, x in enumerate(p))
    m2 = sum((i - mu) ** 2 * x for i, x in enumerate(p))
    m3 = sum((i - mu) ** 3 * x for i, x in enumerate(p))
    return mu, m2, m3 / m2 ** 1.5


# ---------------------------------------------------------------- main
def main():
    print("PC-11797 verifier: F_1(u) on the card versus 1 - F_2(-u) in the cited source\n")

    print("A. Exact rational certificate at u = 0")
    lemma = poly_derivative({(2, 2, 0): Q(1, 3), (1, 0, 2): Q(-1, 3), (0, 1, 1): Q(1, 3)})
    check("d/du [(u^2 Ai^2 - u Ai'^2 + Ai Ai')/3] = u Ai^2", lemma == {(1, 2, 0): Q(1)})
    pi, q, F1, F2 = certified_brackets()
    check("pi enclosure is valid and tight",
          Q(314159265358979, 10 ** 14) < pi[0] <= pi[1] < Q(314159265358980, 10 ** 14))
    check("||A||^2 <= Tr A^2 < 1", q[1] < 1, f"Tr A^2 = {float(q[0]):.9f}")
    card, source = F1, reflect(F2)
    print(f"      F_1(0) in {show(F1)}    F_2(0) in {show(F2)}")
    print(f"      card   C/C_sat at r = v_B t : {show(card)}")
    print(f"      source C/C_sat at r = v_B t : {show(source)}")
    check("card and source values are disjoint for every c > 0", not overlap(card, source),
          f"gap >= {float(card[0] - source[1]):.4f}, ratio >= {float(card[0] / source[1]):.1f}")

    print("\nB. Floating-point Fredholm determinants (independent of the trace bounds)")
    (m24, p24), (m32, p32) = fredholm(24), fredholm(32)
    f1, f2 = m32, m32 * p32
    check("quadrature converged", abs(m24 - m32) < 1e-12 and abs(p24 - p32) < 1e-12)
    check("F_1(0) lies in its certified bracket", F1[0] <= f1 <= F1[1], f"{f1:.12f}")
    check("F_2(0) lies in its certified bracket", F2[0] <= f2 <= F2[1], f"{f2:.12f}")

    print("\nC. Exactly solvable growing droplet at finite t (v_B = 2, c = 1)")
    rows = []
    for t in (8, 16, 32):
        cdf = droplet_cdf(t, 2 * t + 24)
        mu, var, sk = skewness(cdf)
        lo, hi = 1 - cdf[2 * t], 1 - cdf[2 * t - 1]
        rows.append((lo, hi, sk))
        print(f"      t={t:3d}: P(h>2t)={lo:.5f}  P(h>=2t)={hi:.5f}  "
              f"(mean-2t)/t^(1/3)={(mu - 2 * t) / t ** (1 / 3):+.4f}  skewness={sk:+.4f}  "
              f"norm defect={1 - cdf[-1]:.1e}")
    check("source value 1-F_2(0) is bracketed by P(h>2t), P(h>=2t) at each t",
          all(a < 1 - f2 < b for a, b, _ in rows))
    check("card value F_1(0) is outside that bracket at each t", all(f1 > 5 * b for _, b, _ in rows))
    check("droplet skewness is positive (the card's F_1(u) is a reflected GOE law, so negative skewness)",
          all(s > 0.15 for *_, s in rows))

    print("\nD. Negative controls")
    variants = {"F_1(u)      [card]": F1, "1 - F_1(-u) [reflection fixed only]": reflect(F1),
                "F_2(u)      [ensemble fixed only]": F2, "1 - F_2(-u) [source]": reflect(F2)}
    verdict = {k: overlap(v, source) for k, v in variants.items()}
    for k, v in variants.items():
        print(f"      {k:38s} {show(v)}  matches source: {verdict[k]}")
    check("the test accepts the source formula", verdict["1 - F_2(-u) [source]"])
    check("the test rejects the three other formulas", sum(verdict.values()) == 1)
    check("a wrong-sign kernel det(1 + A) leaves the F_1 bracket", not F1[0] <= p32 <= F1[1],
          f"{p32:.6f}")
    check("a wrong lemma (sign of the u Ai'^2 term flipped) is rejected",
          poly_derivative({(2, 2, 0): Q(1, 3), (1, 0, 2): Q(1, 3), (0, 1, 1): Q(1, 3)})
          != {(1, 2, 0): Q(1)})

    print()
    if FAILED:
        print("RESULT: NOT CONFIRMED -", "; ".join(FAILED))
        return 1
    print("RESULT: CHALLENGE CONFIRMED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
