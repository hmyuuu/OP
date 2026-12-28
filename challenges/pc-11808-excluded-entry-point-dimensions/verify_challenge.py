#!/usr/bin/env python3
"""Exact checks for the challenge to PC-11808. Standard library only, one thread.

Every matrix element is a sum of N-th roots of unity with integer multiplicities.
It is reduced modulo the cyclotomic polynomial Phi_N, so "= 0" is an exact test.
No floating-point number is used.
"""
import re
import sys
from fractions import Fraction as F
from math import lcm

STATEMENT = "Let d≥2 with neither d nor d+1 a prime power."
ENTRY_POINT = ("Find improved weighted 2-design constructions with fewer bases "
               "for d=6 or d=10 by numerical optimization.")
PROPOSED = ("Find exact weighted 2-designs with fewer bases than the best known "
            "in the first in-scope dimensions, d=14, d=20 or d=21.")

FAILED = []


def check(name, ok):
    print(("PASS  " if ok else "FAIL  ") + name)
    if not ok:
        FAILED.append(name)


# ---------- scope of the card ----------
def is_prime_power(n):
    if n < 2:
        return False
    p = next(q for q in range(2, n + 1) if n % q == 0)
    while n % p == 0:
        n //= p
    return n == 1


def in_scope(d):
    return d >= 2 and not is_prime_power(d) and not is_prime_power(d + 1)


def dims(text):
    return [int(x) for x in re.findall(r"d=(\d+)", text)]


# ---------- exact cyclotomic arithmetic ----------
def poly_div_exact(a, b):
    a = a[:]
    q = [0] * (len(a) - len(b) + 1)
    for i in range(len(q) - 1, -1, -1):
        c = a[i + len(b) - 1]
        q[i] = c
        for j, bj in enumerate(b):
            a[i + j] -= c * bj
    assert not any(a)
    return q


def cyclotomic(n, memo={}):
    if n not in memo:
        p = [-1] + [0] * (n - 1) + [1]
        for k in range(1, n):
            if n % k == 0:
                p = poly_div_exact(p, cyclotomic(k))
        memo[n] = p
    return memo[n]


def reduce_mod(counts, n):
    """Residue modulo Phi_n of sum_e counts[e] x^e."""
    phi = cyclotomic(n)
    deg = len(phi) - 1
    terms = [(j, c) for j, c in enumerate(phi[:-1]) if c]
    r = counts[:]
    for i in range(n - 1, deg - 1, -1):
        c = r[i]
        if c:
            r[i] = 0
            for j, pj in terms:
                r[i - deg + j] -= c * pj
    return r[:deg]


def is_rational(counts, n, value):
    r = reduce_mod(counts, n)
    return r[0] == value and not any(r[1:])


# ---------- Roy-Scott bases ----------
# Basis 0 is the standard basis.  For c in Z_h the vector j of basis c has
# components d^(-1/2) exp(2 pi i j k/d) exp(2 pi i c f(k)/h).
def orthonormal(d, h, f):
    n = lcm(d, h)
    for c in range(h):
        for j in range(d):
            for l in range(d):
                cnt = [0] * n
                for k in range(d):
                    e1 = j * k * (n // d) + c * f[k] * (n // h)
                    e2 = l * k * (n // d) + c * f[k] * (n // h)
                    cnt[(e2 - e1) % n] += 1
                if not is_rational(cnt, n, d if j == l else 0):
                    return False
    return True


def is_2design(d, h, f, p0, pc):
    """Exact test of sum (p_a/d) P x P = 2 Pi_sym/[d(d+1)], element by element.

    p0 is the probability of the standard basis, pc[c] that of basis c.
    Elements are indexed by k<=l and s<=t: P x P is symmetric in both pairs.
    """
    if p0 + sum(pc) != 1 or p0 < 0 or min(pc) < 0:
        return False
    n = lcm(d, h)
    den = lcm(*[p.denominator for p in pc])
    mult = [int(p * den) for p in pc]
    pairs = [(k, l) for k in range(d) for l in range(k, d)]
    for k, l in pairs:
        for s, t in pairs:
            cnt = [0] * n
            u = (k + l - s - t) * (n // d)
            v = (f[k] + f[l] - f[s] - f[t]) * (n // h)
            for c in range(h):
                if mult[c]:
                    for j in range(d):
                        cnt[(j * u + c * v) % n] += mult[c]
            rhs = F((k == s and l == t) + (k == t and l == s), d * (d + 1))
            if k == l == s == t:
                rhs -= p0 / d
            # cnt/(den d^3) must equal rhs
            if not is_rational(cnt, n, rhs * den * d ** 3):
                return False
    return True


def one_uniform(d, h, f):
    for a in range(d):
        seen = [(f[(x + a) % d] - f[x]) % h for x in range(d)]
        if a and len(set(seen)) != d:
            return False
    return True


def rs_weights(d, h):
    return F(1, d + 1), [F(d, h * (d + 1))] * h


def lower_bound(d):
    """Least m allowed by the frame potential.

    Unit vectors give sum_{j,k} |<a_j|b_k>|^4 >= 1 for a != b, and = d for a = b.
    So 2/[d(d+1)] = Phi >= [1 + (d-1) sum p_a^2]/d^2 >= [1 + (d-1)/m]/d^2.
    """
    m = 1
    while (1 + F(d - 1, m)) / d ** 2 > F(2, d * (d + 1)):
        m += 1
    return m


def main():
    print("== 1. Scope of the statement ==")
    print("statement  :", STATEMENT)
    print("entry_point:", ENTRY_POINT)
    first = [d for d in range(2, 40) if in_scope(d)]
    print("in-scope d < 40:", first)
    check("entry_point names exactly d=6 and d=10", dims(ENTRY_POINT) == [6, 10])
    for d in (6, 10):
        check(f"d={d} is excluded: {d}+1={d+1} is a prime power",
              is_prime_power(d + 1) and not is_prime_power(d) and not in_scope(d))
    check("first three in-scope dimensions are 14, 20, 21", first[:3] == [14, 20, 21])

    print("\n== 2. The excluded cases have known (d+2)-basis designs ==")
    for d, y in ((6, 3), (10, 2)):
        q = d + 1
        f = [pow(y, k, q) for k in range(d)]
        p0, pc = rs_weights(d, q)
        print(f"d={d}: f(k)={y}^k mod {q} = {f}; per-vector weights "
              f"{p0/d} (standard basis), {pc[0]/d} (others)")
        check(f"d={d}: f is differentially 1-uniform", one_uniform(d, q, f))
        check(f"d={d}: all {q} Fourier-type bases are orthonormal", orthonormal(d, q, f))
        check(f"d={d}: {q+1} bases satisfy the card's equation exactly",
              is_2design(d, q, f, p0, pc))
        check(f"d={d}: frame-potential lower bound is m >= {d+1}", lower_bound(d) == d + 1)
        print(f"      so 'fewer bases' can only mean m={d+1}, a complete set of MUBs")

    print("\n== 3. The proposed dimension d=14 is in scope and has a known baseline ==")
    f14 = [0, 4, 3, 10, 18, 12, 17, 13, 15, 18, 9, 15, 16, 11]
    check("every dimension in the proposed entry point is in scope",
          dims(PROPOSED) == [14, 20, 21] and all(map(in_scope, dims(PROPOSED))))
    check("d=14: f: Z_14 -> Z_20 is differentially 1-uniform", one_uniform(14, 20, f14))
    check("d=14: 21 bases satisfy the card's equation exactly",
          is_2design(14, 20, f14, *rs_weights(14, 20)))
    check("d=14: lower bound is m >= 15", lower_bound(14) == 15)

    print("\n== 4. Negative controls (each faulty input must be rejected) ==")
    f6 = [pow(3, k, 7) for k in range(6)]
    p0, pc = rs_weights(6, 7)
    check("rejects the live entry point as in scope",
          not all(map(in_scope, dims(ENTRY_POINT))))
    check("rejects d=6 with 8 equal weights",
          not is_2design(6, 7, f6, F(1, 8), [F(1, 8)] * 7))
    keep = p0 + sum(pc[:-1])
    check("rejects d=6 with one of the 8 bases dropped",
          not is_2design(6, 7, f6, p0 / keep, [x / keep for x in pc[:-1]] + [F(0)]))
    check("rejects d=6 without the standard basis",
          not is_2design(6, 7, f6, F(0), [F(1, 7)] * 7))
    bad = f6[:]
    bad[5] = bad[4]
    check("rejects d=6 with one altered value of f",
          not one_uniform(6, 7, bad) and not is_2design(6, 7, bad, p0, pc))
    check("rejects the linear map f(k)=k on Z_6 -> Z_7",
          not is_2design(6, 7, list(range(6)), p0, pc))
    check("prime-power test rejects 6, 10, 12, 14, 15 and accepts 7, 8, 9, 11, 49",
          not any(map(is_prime_power, (6, 10, 12, 14, 15)))
          and all(map(is_prime_power, (7, 8, 9, 11, 49))))

    print()
    if FAILED:
        print("RESULT: FAIL", FAILED)
        return 1
    print("RESULT: ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
