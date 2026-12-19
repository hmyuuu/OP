#!/usr/bin/env python3
"""Exact finite checks for proof.md. Python standard library, no floating point."""
import os
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def reject(name, test, cause):
    try:
        test()
    except AssertionError as exc:
        if str(exc) != cause:
            raise
        print("CONTROL rejected", name, "-", cause)
    else:
        raise AssertionError("negative control passed: " + name)


def mach_integers():
    """(5+i)^4(239-i) lies at pi/4; 0 < 4 atan(1/5)-atan(1/239) < 1."""
    a, b = 1, 0
    for c, d in [(5, 1)] * 4 + [(239, -1)]:
        a, b = a * c - b * d, a * d + b * c
    check(a == b > 0 and F(4, 5) - F(4, 375) > F(1, 239), "Machin identity")


def atan_bounds(q):
    # Even number of alternating terms gives a lower bound.
    s = sum(F((-1)**j, (2*j+1) * q**(2*j+1)) for j in range(14))
    return s, s + F(1, 29 * q**29)


def enclose_pi():
    mach_integers()
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    lo, hi = F(3141592653589793, 10**15), F(3141592653589794, 10**15)
    check(lo < 16*a - 4*d < 16*b - 4*c < hi, "pi enclosure")
    return lo, hi


def norm_integral(poly, moment=0):
    return sum(F(2, i+j+moment+1)*x*y
               for i, x in enumerate(poly) for j, y in enumerate(poly)
               if (i+j+moment) % 2 == 0)


def check_arcs(lo, hi, width):
    # All shifts below use t=1/(1+pi), z=(1,pi).
    # An affine fractional function of pi has its extrema at endpoints.
    check(0 < width < F(1, 2), "cell width")
    margins = []
    for a, b, k in [(1, 0, 1), (0, 1, 1), (1, 1, 1), (0, 1, 2)]:
        x, y = sorted(k*(b-a*p)/(1+p) for p in (lo, hi))
        m = x // 1
        gap = min(x-m, m+1-y) - 2*width*(abs(a)+abs(b))
        check(gap > 0, "modular support collision")
        margins.append(gap)
    return min(margins)


def example():
    lo, hi = enclose_pi()
    print("PASS Machin bounds   3.141592653589793 < pi < 3.141592653589794")
    w = F(1207, 10000)
    gap = check_arcs(lo, hi, w)
    check(gap > F(53, 10**6), "arc margin")
    print("PASS slopes 0, 1, infinity, pi   all required arc margins > 53/1000000 turns")
    poly = [1, 0, F(-5, 4), 0, F(1, 4)]
    check(sum(poly) == 0 and poly[1::2] == [0, 0], "boundary/parity")
    deriv = [j*x for j, x in enumerate(poly) if j]
    i0, i2, ider = norm_integral(poly), norm_integral(poly, 2), norm_integral(deriv)
    check((i0, i2, ider) == (F(313, 315), F(89, 693), F(103, 42)), "integrals")
    print("PASS envelope integrals I0, I2, ID  ", i0, i2, ider)

    def endpoint(a, b):
        return (2*a*w*w*i2/i0 + ider/(b*w*w*i0)
                + a*(1+a*a)/(1+b)**2)

    check(F(55927, 1000) < endpoint(lo, hi) < endpoint(hi, lo)
          < F(55928, 1000) < 56, "energy enclosure")
    print("PASS polynomial packet   55.927 < E(f) = E(g) < 55.928 < 56")
    reject("widened packet w=121/1000",
           lambda: check_arcs(lo, hi, F(121, 1000)), "modular support collision")


# Coefficients in Q(sqrt(2)), stored as pairs (x,y) for x+y*sqrt(2).
ZERO = (F(0), F(0))
ONE = (F(1), F(0))


def times(z, w):
    a, b = z
    x, y = w
    return a*x+2*b*y, a*y+b*x


def total(terms):
    x, y = ZERO
    for a, b in terms:
        x += a
        y += b
    return x, y


def rows(r):
    result = []
    for signs in product((1, -1), repeat=r):
        row = {0: ONE}
        for j, sign in enumerate(signs):
            factor = {0: (F(0), F(1, 2)), 3**j: (F(sign, 2), F(0)),
                      -3**j: (F(-sign, 2), F(0))}
            row = {k+l: times(a, b) for k, a in row.items() for l, b in factor.items()}
        check(sorted(row) == list(range(-(3**r//2), 3**r//2+1)), "ternary indexing")
        result.append(row)
    return result


def laurent_squared(row):
    # Exact coefficients at every lag of |sum row[k] e^(ikx)|^2.
    return tuple(total(times(a, row.get(k-lag, ZERO)) for k, a in row.items())
                 for lag in range(1-len(row), len(row)))


def verify_rows(family):
    first = family[0]
    sq = laurent_squared(first)
    for j, row in enumerate(family):
        check(all(times(a, a) == times(first[k], first[k]) for k, a in row.items()),
              "component weights differ")
        check(laurent_squared(row) == sq, "unequal Laurent intensities")
    for j, row in enumerate(family):
        check(all(family[-1-j][-k] == a for k, a in row.items()), "reflection")
    for j, a in enumerate(family):
        for k, b in enumerate(family):
            check(total(times(a[n], b[n]) for n in a) == (ONE if j == k else ZERO),
                  "nonidentity Gram matrix")


def many():
    for r in (1, 2, 3):
        family = rows(r)
        verify_rows(family)
        print("PASS", len(family), "states,", len(family[0]),
              "translates   Gram, reflection, weights, all Laurent coefficients")
    pair = rows(1)
    check(total(times(times(a, a), (F(k*k), F(0))) for k, a in pair[0].items())
          == (F(1, 2), F(0)), "energy displacement weight")
    pair[1][1] = pair[1][-1]
    reject("wrong sign on one translate", lambda: verify_rows(pair),
           "unequal Laurent intensities")
    # Generic small-shift prescription, now including three more integer lines.
    lo, hi = enclose_pi()
    t, w = F(1, 1024), F(1, 65536)
    vs = [(1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (1, 2)]
    for a, b in vs:
        x, y = sorted(t*(b-a*p) for p in (lo, hi))
        check(x*y > 0 and min(abs(x), abs(y)) > 2*w*(abs(a)+abs(b))
              and 26*max(abs(x), abs(y)) < F(1, 2), "many-state support")
    print("PASS 6 integer lines plus slope pi   27 translates separated on each integer line")


def det(y, v):
    return y[0]*v[1] - y[1]*v[0]


def angle_bound():
    # The overlap inequality is piecewise linear in the partial period r.
    e = F(1, 9)
    for r in (0, e, 1-e, 1):
        length = min(r, e) + max(0, r-1+e)
        check(length <= 2*e*r + e, "last partial period")
    check(4*(2*e+e/5) == F(44, 45) < 1, "union bound")
    check(2*F(2, 36) == e, "two projected half-widths")
    check(1 + F(36**2, 4) + 2*5**2 == 375, "quadruple energy coefficient")

    # Projective triples of rational unit vectors. Keep lengths squared to
    # avoid taking any irrational square roots in the canonical rescaling.
    def circle(t):
        return (1-t*t)/(1+t*t), 2*t/(1+t*t)

    pool = [circle(F(t)) for t in (0, F(1, 10**6), F(1, 8), F(1, 2), 1, 3, 4)]
    count = 0
    for quad in combinations(pool, 4):
        mu = min(abs(det(x, y)) for x, y in combinations(quad, 2))
        check(mu > 0 and all(x*x+y*y == 1 for x, y in quad), "distinct unit lines")
        for z in quad:
            trio = [u for u in quad if u != z]
            for a in trio:
                b, c = [u for u in trio if u != a]
                size_sq = abs(det(b, c)/(det(a, b)*det(a, c)))
                check(size_sq <= 2/mu, "canonical length")
                target = 1/(2*mu*size_sq)
                m = isqrt(target.numerator // target.denominator)
                m += int(m*m < target)
                check((m-1)**2 < target <= m*m, "rounding")
                check(1/(2*mu) <= m*m*size_sq <= 2/mu, "scaled length")
                check(m*m*size_sq*det(z, a)**2 >= mu/2, "shift lower bound")
            count += 1
    print("PASS quadruple bound   bad fraction <= 44/45, energy factor 375,",
          count, "marked frames")


def index(v, j, p):
    # A_v has one entry per row. Phase unit is exp(pi*i/p).
    a, b = v
    return (j+b) % p, a*(2*j+b) % (2*p)


def compose(u, v, j, p):
    k, a = index(u, j, p)
    l, b = index(v, k, p)
    return l, (a+b) % (2*p)


def lattice(p, vs, y):
    check(p >= 2 and all(p % d for d in range(2, isqrt(p)+1)), "not prime")
    check(all(det(y, v) % p for v in vs), "chosen line is measured")
    height = max(2, max(abs(a)+abs(b) for a, b in vs))
    w = F(1, 2*height)
    check(3*w <= 1-w, "cell seam")
    check(F(1, 2*p*height**2) + p*height**2 ==
          F(2, p)*w**2 + F(p, 4*w**2), "energy coefficient")
    check(F(1, 2*p*height**2) + p*height**2 <
          F(1, 2) + 16*len(vs)**2*height**2, "budget comparison")
    for a, b in vs:
        check(gcd(a, b) == 1 and 2*w*(abs(a)+abs(b)) <= 1, "return inequality")
        for k in range(2*p):  # A_{kv} repeats modulo 2p
            v = (k*a, k*b)
            for j in range(p):
                l, m = compose(y, v, j, p)
                l2, n = compose(v, y, j, p)
                check(l == l2 and (m-n+2*det(y, v)) % (2*p) == 0, "commutator")
                if k % p == 0:
                    check(index(v, j, p) == (j, index(v, 0, p)[1]), "scalar return")
                else:
                    check(m != n, "vanishing expectation criterion")
    print("PASS p=%d, m=%d, L=%d   return bound, commutator, scalar phases, budget"
          % (p, len(vs), height))


def explicit_basis(p, vs, y):
    # Independent direct check for odd p and y=(1,b), b nonzero.
    # C_t(j) = p^(-1/2) exp(2*pi*i*(t*j-j^2/(2b))/p).
    inv = pow(2*y[1], -1, p)
    cs = [[(t*j-inv*j*j) % p for j in range(p)] for t in range(p)]
    flat = Counter(range(p))
    for i, ci in enumerate(cs):
        for j, cj in enumerate(cs):
            counts = Counter((a-b) % p for a, b in zip(ci, cj))
            check(counts == (Counter({0: p}) if i == j else flat), "finite Gram")
        for v in [y] + vs:
            for k in range(1, p):
                phases = []
                for j in range(p):
                    l, ph = index((k*v[0], k*v[1]), j, p)
                    phases.append((ph+2*ci[l]-2*ci[j]) % (2*p))
                if v == y:
                    check(len(set(phases)) == 1, "eigenvector")
                else:
                    check(Counter(((a-phases[0]) % (2*p)) for a in phases)
                          == Counter(range(0, 2*p, 2)), "expectation sum")
    print("PASS p=7   explicit eigenbasis, Gram and zero sums by root multiplicities")


def cross_ratios(ids):
    # Evaluating at two arguments certifies nonconstancy, not an approximation to pi.
    def cr(x):
        lines = [(1, 0), (1, 1), (0, 1), (1, x), (1, x*x)]
        a, b, c, d = [lines[i] for i in ids]
        return F(det(a, c)*det(b, d), det(a, d)*det(b, c))
    check(cr(2) != cr(3), "constant cross ratio")


def generic_checks():
    for ids in combinations(range(5), 4):
        cross_ratios(ids)
    print("PASS 0, 1, infinity, pi, pi^2   5 nonconstant cross-ratio functions")
    # Grid identities here are polynomial certificates. Each variable has
    # degree at most two in the difference, so three values suffice.
    grid = (F(-3, 5), F(0), F(7, 3))
    for n, v, alpha in product(grid, repeat=3):
        lhs = alpha*n*n+2*n*(v+alpha)
        rhs = -alpha-2*v+alpha*(n+1)**2+2*(n+1)*v
        check(lhs == rhs, "chirp reindexing")
    for alpha, xi, eta, x, y in product(grid, repeat=5):
        b = xi - alpha*eta
        left = -x*(y-eta) + alpha*(y-eta)**2/2 + xi*(y-eta/2)
        right = eta*(x-b/2) - (x-b)*y + alpha*y**2/2
        check(left == right, "conjugation phase")
    print("PASS chirp reindexing and 243 exact Weyl conjugation phase checks")
    # Exhaustive support test for the highest-frequency argument of section 7.
    grid = (F(-2), F(1, 3), F(5))
    masks = []
    for mask in range(1, 1 << 9):
        support = {(j, k) for j in range(3) for k in range(3)
                   if mask & (1 << (3*j+k))}
        occupied = (frozenset(j for j, k in support), frozenset(k for j, k in support))
        top = tuple(max(grid[j] for j, k in support if k == col)
                    for col in sorted(occupied[1]))
        masks.append((occupied, top))
    passed = 0
    for occ1, a in masks:
        for occ2, b in masks:
            if occ1 != occ2:
                continue
            if len({x-y for x, y in zip(a, b)}) == 1:
                check(a == b, "top cancellation")
                passed += 1
    check(passed > len(masks), "support enumeration")
    print("PASS 3 by 3 supports   %d ordered pairs satisfy row, column and leading tests"
          % passed)


def main():
    example()
    many()
    angle_bound()
    vs = [(1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (1, 2)]
    lattice(2, [(1, 0), (1, 1)], (0, 1))
    lattice(7, vs, (1, 3))
    explicit_basis(7, vs, (1, 3))
    reject("missing line replaced by (1,2)", lambda: lattice(7, vs, (1, 2)),
           "chosen line is measured")
    generic_checks()
    print("All exact finite checks passed. Infinite-dimensional steps are proved in proof.md.")


if __name__ == "__main__":
    main()
