#!/usr/bin/env python3
"""Exact finite tests of the proposed spin-power QFI ordering. Python >=3.8.

Write R_k = 1/s_k. We compare a global upper bound on R_k with one
feasible lower bound on R_(k+2). No floating point or optimizer is needed.
The global reduction and coefficient formula are proved in sources.md.
"""
import sys
from fractions import Fraction as F
from itertools import product
from math import comb, gcd


class BoundViolation(ArithmeticError):
    """A feasible rational endpoint contradicts a claimed strict upper bound."""


def require(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def spectrum(n, k):
    # Use (2 J_z)^k. Its constant rescaling cancels from the QFI ratio.
    g = [(2 * j - n)**k for j in range(n + 1)]
    width = 2 * n**k if k % 2 else n**k - (n % 2)**k
    require(max(g) - min(g) == width > 0, "spectral width")
    return g, width**2


def value_at(g, width2, a, m, x, d):
    """Normalized QFI for a + Binomial(m,x/d), by direct moments."""
    require(0 <= x <= d and d > 0, "invalid trial probability")
    weights = [comb(m, i) * x**i * (d-x)**(m-i) for i in range(m+1)]
    total = d**m
    require(sum(weights) == total, "binomial normalization")
    first = sum(w*g[a+i] for i, w in enumerate(weights))
    second = sum(w*g[a+i]**2 for i, w in enumerate(weights))
    return F(4 * (total*second - first**2), width2 * total**2)


def witness(n, k):
    """Heuristic selection only. Every trial is an exact feasible point."""
    g, width2 = spectrum(n, k)
    d = 32
    best, x = max((value_at(g, width2, 0, n, i, d), i)
                  for i in range(d//2, d+1))
    for _ in range(28):
        d *= 2
        x *= 2
        best, x = max((value_at(g, width2, 0, n, i, d), i)
                      for i in range(max(0, x-1), min(d, x+1)+1))
    return best, F(x, d)


def coefficients(g, width2, a, m):
    """Bernstein coefficients, including the case m=0, from two iid copies."""
    b = [0] * (2*m+1)
    for i in range(m+1):
        for j in range(i):
            # Symmetry folds both ordered pairs into this one summand.
            b[i+j] += 4 * comb(m, i)*comb(m, j)*(g[a+i]-g[a+j])**2
    return [F(v, width2*comb(2*m, t)) for t, v in enumerate(b)]


def halves(b):
    """de Casteljau at 1/2. A common positive scale preserves the signs."""
    left, right = [], []
    while b:
        shift = len(b)-1
        left.append(b[0] << shift)
        right.append(b[-1] << shift)
        b = [x+y for x, y in zip(b, b[1:])]
    return left, right[::-1]


def certify_below(n, k, bound):
    """Require STRICT upper bound on the entire probability cube."""
    g, width2 = spectrum(n, k)
    count = depth = 0
    for m in range(n+1):
        for a in range(n-m+1):
            # bound minus the normalized QFI, in the Bernstein basis.
            # Convert the coefficients to integers on one common scale.
            diff = [bound-c for c in coefficients(g, width2, a, m)]
            den = 1
            for z in diff:
                den = den // gcd(den, z.denominator) * z.denominator
            stack = [([z.numerator*(den//z.denominator) for z in diff], 0)]
            while stack:
                b, level = stack.pop()
                if min(b) > 0:
                    count += 1
                    depth = max(depth, level)
                    continue
                if b[0] <= 0 or b[-1] <= 0:
                    raise BoundViolation(f"dyadic endpoint, N={n}, k={k}, a={a}, m={m}")
                require(level < 64, f"unresolved interval, N={n}, k={k}")
                stack.extend((child, level+1) for child in halves(b))
    return count, depth


def cross_checks():
    # Compare with an independent sum over bit strings, including boundary
    # components and both parities of n and k.
    for n in (5, 6):
        for k in (1, 2, 3, 4):
            g, width2 = spectrum(n, k)
            a, m = 1, n-2
            x, d = 2, 5
            moment1 = moment2 = 0
            for signs in product((-1, 1), repeat=m):
                weight = F(1)
                for sign in signs:
                    weight *= F(x if sign == 1 else d-x, d)
                y = (sum(signs) + a - (n-m-a))**k
                moment1 += weight*y
                moment2 += weight*y*y
            exact = 4*(moment2-moment1**2)/width2
            b = coefficients(g, width2, a, m)
            poly = sum(c*comb(2*m,t)*x**t*(d-x)**(2*m-t)
                       for t, c in enumerate(b))/d**(2*m)
            require(exact == poly == value_at(g, width2, a, m, x, d),
                    "independent moment checks disagree")
    g, d2 = spectrum(7, 1)
    require(value_at(g, d2, 0, 7, 1, 2) == F(1, 7), "linear check")
    # At N=3, J_z^2 takes only two values. A fair random sign between
    # two fixed equal signs gives exactly the full spectral-diameter QFI.
    g, d2 = spectrum(3, 2)
    require(value_at(g, d2, 2, 1, 1, 2) == 1, "quadratic check")
    print("PASS 8 sign-enumeration / moment / Bernstein checks, linear and quadratic anchors")


def negative_control():
    # The deliberately false extension would require R_3(6) > R_1(6).
    # R_1(n)=1/n by independence. Certify the opposite strict inequality.
    leaves, depth = certify_below(6, 3, F(1, 6))
    print(f"Certified N=6: R_3 < 1/6 = R_1, hence s_3 > s_1"
          f"  [intervals={leaves}, depth={depth}]")
    # The false ordering would imply this strict bound. It must fail
    # because the equal-probability linear trial gives exactly 1/6.
    try:
        certify_below(6, 1, F(1, 6))
    except BoundViolation as exc:
        print(f"FAIL (expected) rejected R_1 < 1/6 at {exc}")
        return 1
    return 0


def main():
    if sys.argv[1:] == ["--negative-control"]:
        return negative_control()
    if len(sys.argv) != 1:
        raise SystemExit("usage: python3 verify_proposal.py [--negative-control]")
    print("R_k = 1/s_k = maximum separable QFI / maximum unrestricted QFI")
    cross_checks()
    require(negative_control() == 1, "false cutoff was accepted")
    # Simple rational witness for the adjacent case. The remaining tests
    # use a finer search solely to obtain a single feasible lower bound.
    g, d2 = spectrum(7, 3)
    cubic = value_at(g, d2, 0, 7, 7, 8)
    require(cubic > F(1, 7), "N=7 crossover")
    print(f"PASS N=7 k=1: at p=7/8, R_3 >= {cubic} > 1/7 = R_1")
    orders = range(1, 65)
    print("For each N, compare every k from 1 through 64 with k+2.")
    total = 0
    for n in range(7, 17):
        leaves = depth = 0
        for k in orders:
            trial, p = witness(n, k+2)
            require(0 < p < 1 and 0 < trial <= 1, "infeasible witness")
            size, level = certify_below(n, k, trial)
            leaves += size
            depth = max(depth, level)
            total += 1
        print(f"PASS N={n:2d}  strict comparisons={len(orders)}"
              f"  intervals={leaves}  maximum depth={depth}")
    print(f"PASS {total} finite comparisons over all products, including unequal local states.")
    print("No conclusion for untested pairs or the universal statement.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
