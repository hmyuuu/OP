#!/usr/bin/env python3
"""Exact finite benchmarks for Pál et al., Phys. Rev. Research 3, 023101.

Python 3 standard library. No optimizer or floating point. The main examples
use a real Sylvester Hadamard in Eq. (25). They test attainability only.
Sparse matrices have keys (row, column) with basis labels (A, B, A', B').
Run with --negative-control to submit a Bell probe to the PPT test (exit 1).
"""
import sys
from collections import defaultdict
from fractions import Fraction
from math import isqrt


class CheckError(Exception):
    pass


def check(condition, message):
    if not condition:
        raise CheckError(message)


def add(*matrices):
    out = defaultdict(int)
    for matrix in matrices:
        for key, value in matrix.items():
            out[key] += value
    return {key: v for key, v in out.items() if v}


def scale(c, m):
    return {key: c * v for key, v in m.items() if c * v}


def mul(a, b):
    rows = defaultdict(list)
    for (i, j), v in b.items():
        rows[i].append((j, v))
    out = defaultdict(int)
    for (i, k), u in a.items():
        for j, v in rows[k]:
            out[i, j] += u * v
    return {key: v for key, v in out.items() if v}


def trace(m):
    return sum(v for (i, j), v in m.items() if i == j)


def transpose(m):
    return {(j, i): v for (i, j), v in m.items()}


def gamma(m):
    # Transpose Bob's qubit AND his d-dimensional ancilla.
    return {((a, e, i, l), (c, b, k, j)): v
            for ((a, b, i, j), (c, e, k, l)), v in m.items()}


def h(label):
    return (1 - 2 * label[0]) + (1 - 2 * label[1])


def comm(m):
    return {(i, j): (h(i) - h(j)) * v
            for (i, j), v in m.items() if h(i) != h(j)}


def sld_numerator(m, k):
    """Check L = -i K at theta=0, then compute Tr(M L^2) for real M.

    The SLD equation is linear in M, so we can check the two coefficients
    of M0 + sqrt(d) M1 separately, even when d is a square.
    """
    check(transpose(k) == scale(-1, k), "non-Hermitian SLD")
    check(add(mul(m, k), mul(k, m)) == scale(2, comm(m)), "SLD equation")
    return -trace(mul(m, mul(k, k)))


def family(d):
    """Return C, X, P with R = C + X + sqrt(d) P proportional to rho_F1."""
    check(d >= 1 and (d & (d - 1)) == 0, "Sylvester order")
    c, x, p = {}, {}, {}
    for i in range(d):
        u = (0, 1, i, i)
        v = (1, 0, i, i)
        p[u, u] = p[v, v] = 1
        for j in range(d):
            sign = (-1) ** bin(i & j).count("1")
            a, b = (0, 0, i, j), (1, 1, j, i)
            c[a, a] = c[b, b] = 1
            c[a, b] = c[b, a] = sign
            w = (1, 0, j, j)
            x[u, w] = x[w, u] = sign
    return c, x, p


def benchmark(d):
    c, x, p = family(d)
    r = add(c, x)
    check(all(transpose(m) == m for m in (c, x, p)), "symmetry")
    check(mul(c, c) == scale(2, c), "C spectrum")
    check(mul(p, p) == p and mul(p, x) == x, "support")
    check(mul(x, x) == scale(d, p) and trace(x) == 0, "X spectrum")
    check(not mul(c, p), "overlapping supports")
    # C/2 is a projector. On P, X has eigenvalues +/-sqrt(d) in equal
    # numbers. Thus X+sqrt(d)P is PSD and has rank Tr(P)/2.
    t, u = trace(r), trace(p)
    check((t, u) == (2 * d * d, 2 * d), "normalization")
    check(gamma(r) == r and gamma(p) == p, "partial transpose")
    rank = (trace(c) + u) // 2
    check(rank == d * d + d, "rank")

    k = comm(r)
    n = sld_numerator(r, k)
    check(sld_numerator(p, k) == 0, "radical coefficient of QFI numerator")
    # Cross-multiply n/(t + u sqrt(d)) = 16 sqrt(d)/(1 + sqrt(d)).
    check((n, n) == (16 * d * u, 16 * t), "QFI benchmark")
    if d > 1:
        check(n > 8 * t and (n - 8*t)**2 > d * (8*u)**2, "separable limit")
        check(n <= 16 * t and u > 0, "unrestricted limit")
    else:
        check(n == 8 * (t + u), "d=1 boundary")
    s = isqrt(d)
    value = str(Fraction(n, t + u*s)) if s*s == d else f"{n}/({t}+{u}*sqrt({d}))"
    print(f"d={d:2d}  matrix={4*d*d:4d}  rank={rank:3d}  PSD, PPT, SLD pass  F_Q={value}")


def pure(labels, expected):
    # A uniform superposition. M is its unnormalized outer product.
    m = {(a, b): 1 for a in labels for b in labels}
    k = scale(Fraction(2, trace(m)), comm(m))
    check(sld_numerator(m, k) == expected * trace(m), "pure-state QFI")
    return m


def reject_bell():
    # |Phi+> on AB with fixed local ancillas at d=2. Test the principal
    # minor on |01 00>, |10 00> in the normalized partial transpose.
    m = pure([(0, 0, 0, 0), (1, 1, 0, 0)], 16)
    g = gamma(m)
    a, b = (0, 1, 0, 0), (1, 0, 0, 0)
    det = Fraction(g.get((a, a), 0) * g.get((b, b), 0)
                   - g.get((a, b), 0) * g.get((b, a), 0), trace(m)**2)
    check(det >= 0, f"Bell probe F_Q=16 fails PPT (principal minor {det})")


def table_check():
    # Tóth and Vértesi, PRL 120, 020506, Table II, even local size 2d.
    # For 0 < y < 16, y < 16 sqrt(d)/(1+sqrt(d)) iff y^2 < d (16-y)^2.
    reported = ["9.3726", "10.1436", "10.6667", "11.0557", "11.3616"]
    for d, decimal in enumerate(reported, start=2):
        y = Fraction(decimal)
        lo, hi = y - Fraction(1, 20000), y + Fraction(1, 20000)
        check(0 < lo < hi < 16 and lo**2 < d*(16-lo)**2
              and hi**2 > d*(16-hi)**2, f"Table II at local dimension {2*d}")
    print("PRL Table II agrees to four decimals for d=2,...,6 (local size 2d)")


def run():
    for d in (1, 2, 4, 8, 16):
        benchmark(d)
    table_check()
    product = pure([(a, b, 0, 0) for a in range(2) for b in range(2)], 8)
    check(gamma(product) == product, "product PPT")
    print("Product |++> with fixed ancillas passes PPT, F_Q=8")
    a, b = (0, 0, 0, 0), (1, 1, 0, 0)
    m = {(a, a): 1, (b, b): 1}
    check(gamma(m) == m and sld_numerator(m, {}) == 0, "dephased probe")
    check(h(a) + h(b) == 0 and 2 * (h(a)**2 + h(b)**2) == 16, "variance")
    print("Equal incoherent mixture of |00> and |11> passes PPT, F_Q=0, 4 Var(H)=16")
    try:
        reject_bell()
    except CheckError as exc:
        check(str(exc) == "Bell probe F_Q=16 fails PPT (principal minor -1/4)",
              f"unexpected negative control result: {exc}")
        print(f"Expected rejection: {exc}")
    else:
        raise CheckError("negative control was accepted")
    print("PASS. Finite benchmarks only. The universal upper bound remains untested.")


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--negative-control"]:
            reject_bell()
        elif not sys.argv[1:]:
            run()
        else:
            sys.exit("Usage: python3 verify_proposal.py [--negative-control]")
    except CheckError as error:
        sys.exit(f"FAIL: {error}")
