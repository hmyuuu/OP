#!/usr/bin/env python3
"""Finite exact checks for PC-141 / YM-E1. No dependencies or external data."""
import sys

if not __debug__ or sys.flags.optimize:
    raise SystemExit("REFUSED: run without -O or -OO")

import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS",
             "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod


class Failure(Exception):
    pass


def check(test, label):
    if not test:
        raise Failure(label)


rejections = []


def reject(name, label, operation):
    try:
        operation()
    except Failure as error:
        if str(error) != label:
            raise
        rejections.append(name)
        print("  REJECTED", name, "->", label)
        return
    raise Failure("mutation survived: " + name)


def interval(x, places=8):
    scale = 10**places
    k = (x.numerator*scale)//x.denominator
    def render(v):
        return str(v//scale) + "." + str(v % scale).zfill(places)
    return "[" + render(k) + ", " + render(k+1) + "]"


def log_pair(z, count):
    # Bounds on log((1+z)/(1-z)), by (16).
    check(isinstance(z, Q) and 0 <= z < 1, "log domain")
    acc = Q(0)
    term = z
    for k in range(count):
        acc += 2*term/(2*k+1)
        term *= z*z
    return acc, acc + 2*term/((2*count+1)*(1-z*z))


def log_bounds(x):
    x = Q(x)
    check(x >= 1, "log argument")
    return log_pair((x-1)/(x+1), 64)


def block_certificate(b=Q(151, 100), r=Q(1, 125),
                      cs=(Q(5, 3), Q(14, 5), Q(5)),
                      roots=(Q(29, 250), Q(3, 20), Q(1, 5)),
                      keep_first=False, report=False):
    lower = (Q(1, 100), Q(1, 100), Q(7, 100))
    a = b
    if keep_first:
        # An uncancelled old R_s at the first move, bounded by r^(3/2).
        a += b*Q(2, 3)*Q(9, 100)
    for i, (c, u, floor) in enumerate(zip(cs, roots, lower), 1):
        check(c*r <= 1 and a*r < Q(1, 5), "inversion branch")
        check(u*u >= c*r, "root enclosure")
        gap = c-c*c*r/2-Q(2, 3)*c*u-a
        check(gap > floor, "move margin")
        if report:
            print("  move", i, "A =", a, "margin =", gap, ">", floor)
        a = b*(a+Q(2, 3)*c*u)
    # (C*r)^(3/2) <= r, checked without a floating-point root.
    check((cs[-1]*r)**3 <= r**2, "iteration closure")


def check_blocks():
    check(log_bounds(2)[0] > Q(3, 5), "small branch")
    block_certificate(report=True)
    reject("understate the second root", "root enclosure",
           lambda: block_certificate(roots=(Q(29,250), Q(149,1000), Q(1,5))))
    reject("use a dilation cap of 1.54", "move margin",
           lambda: block_certificate(b=Q(154,100)))
    reject("retain the first cost twice", "move margin",
           lambda: block_certificate(keep_first=True))
    reject("relax closure to 1/124", "iteration closure",
           lambda: check(Q(5,124)**3 <= Q(1,124)**2, "iteration closure"))
    # The basic derivative identity, with x=t^2 and denominator cleared.
    for t in (Q(0), Q(1, 4), Q(3, 4), Q(1), Q(9, 8)):
        check(1+t**3-t*(1+t*t) == 1-t, "phi derivative")


def rates():
    lo5, hi5 = log_bounds(5)
    cases = [
        (Q(19,20), Q(94868329,10**8), Q(599,450), Q(1,128)),
        (Q(19,20), Q(94868329,10**8), Q(4,3), Q(1,64)),
        (Q(97,100), Q(96953597,10**8), Q(98,75), Q(9,20)),
        (Q(9,16), Q(35355339,10**8), Q(10), Q(1,4)),
    ]
    for purity, root, hratio, target in cases:
        check(root**2 <= 2*purity-1 < (root+Q(1,10**8))**2, "purity root")
        gl, _ = log_pair(root, 256)
        lb = gl - 3*hi5/hratio
        check(lb > target, "certified rate")
        print("  P >=", purity, "h/n >=", hratio, "lower certificate",
              interval(lb), ">", target)
    # At n=25 the stronger 0.95 conclusion is outside this formula.
    _, upper = log_pair(Q(94868330,10**8), 256)
    reject("apply 0.95 rate at n=25", "cutoff rounding",
           lambda: check(upper-3*lo5/Q(33,25) > Q(1,128), "cutoff rounding"))
    reject("round 0.95 coefficient up to 1/63", "certified rate",
           lambda: check(upper-3*lo5/Q(4,3) >= Q(1,63), "certified rate"))
    reject("round the purity radical upward", "purity root",
           lambda: check(Q(94868330,10**8)**2 <= Q(9,10), "purity root"))
    for k in range(3):
        # Minimum h/n in each congruence class occurs at its smallest n.
        for n0, bound in ((300, Q(599,450)), (25, Q(98,75))):
            n = n0+(k-n0) % 3
            check(Q(4*n//3, n) >= bound, "rounding by residue")
            check(4*(n+3)//3 == 4*n//3+4, "residue increment")


def geometry(start, targets, small=False, bad_rounding=False):
    s = start
    h = 2*s//3
    sides = [min(t, s) if small else s for t in targets]
    steps = 0
    while True:
        check(s >= 50 and 3*h <= 2*s, "time-scale ratio")
        check(all(v == min(t, s) for v, t in zip(sides, targets)), "target clipping")
        if tuple(sides) == targets:
            return steps
        nxt = (3*s+(0 if bad_rounding else 1))//2
        check(100*nxt <= 151*s, "dilation cap")
        v0 = prod(sides)
        for i in range(3):
            if sides[i] == targets[i]:
                continue
            check(sides[i] == s, "active equality")
            # The transverse sizes for the moving axis are a permutation
            # of those for the time axis, which is held at s until the end.
            check(sorted(sides[:i]+[s]+sides[i+1:]) == sorted(sides),
                  "transverse permutation")
            old = prod(sides)
            sides[i] = min(targets[i], nxt)
            check(100*prod(sides) <= 151*old, "transverse increment")
        check(100**3*prod(sides) <= 151**3*v0, "volume product")
        steps += 1
        h, s = s, nxt
        check(steps < 100, "termination")


def check_geometry():
    seen = 0
    longest = 0
    for start in (50, 51, 52, 53, 75, 101, 600, 601, 1001):
        half = (start+1)//2
        values = (half, start-1, start, start+1, 3*start//2,
                  (3*start+1)//2, 2*start, 5*start+3, 15*start+7)
        for targets in product(values, repeat=3):
            small = min(targets) < start
            longest = max(longest, geometry(start, targets, small))
            seen += 1
            if small:
                v = prod(min(start,t) for t in targets)
                check(v <= start**3, "total-ratio initialization")
    for length in range(50, 2501):
        nxt = (3*length+1)//2
        check(3*length <= 2*nxt and 100*nxt <= 151*length, "integer cap")
    print("  target triples", seen, "max enlargement steps", longest)
    reject("round growth down at odd length", "time-scale ratio",
           lambda: geometry(51, (95, 51, 60), bad_rounding=True))
    reject("apply the large-side initialization below L", "target clipping",
           lambda: geometry(50, (43, 58, 61)))
    reject("omit the odd-length allowance", "dilation cap",
           lambda: check(2*((3*51+1)//2) <= 3*51, "dilation cap"))


def spectral_checks():
    tested = 0
    for length in range(1, 5):
        for entries in combinations_with_replacement(range(1, 7), length):
            ratios = [Q(x, 7) for x in entries]
            for h, s in ((2, 3), (3, 5), (4, 6), (6, 11)):
                rh = sum(x**h for x in ratios)
                rs = sum(x**s for x in ratios)
                check(rs <= rh and rs**h <= rh**s, "power comparison")
                purity = (1+sum(x**(2*h) for x in ratios))/(1+rh)**2
                if purity > Q(1,2):
                    check(rh < 1 and (1-rh)**2 >= (2*purity-1)*(1+rh)**2,
                          "purity inversion")
                    if length == 1:
                        check((1-rh)**2 == (2*purity-1)*(1+rh)**2,
                              "two-level equality")
                # (9) after multiplying out the logs and bounding
                # (1+R_s)^(3h) by (1+R_h^(3/2))^(2s).
                a = (1+rs)**(3*h)
                # Use an exact quadratic extension for the RHS.
                x, y = Q(1), Q(0)
                for _ in range(2*s):
                    x, y = x+y*rh**3, y+x
                check(a <= x or (a-x)**2 <= y*y*rh**3, "fractional exponent")
                tested += 1
    print("  finite spectral comparisons", tested)
    reject("drop the multiplicity of an excited level", "power comparison",
           lambda: check((2*Q(1,2)**3)**2 <= (Q(1,2)**2)**3, "power comparison"))
    reject("use purity itself as the vacuum weight at equality", "vacuum weight",
           lambda: check(Q(5,9) == Q(2,3), "vacuum weight"))


def countermodels():
    # Two levels with exp(-c n^4)=1/2. Equality in the purity root.
    r = Q(1, 256)
    p = (1+r*r)/(1+r)**2
    q = (1+r*r)/Q(3, 2)**16
    check(p > Q(97,100) and q < Q(1,500), "different scalar inputs")
    check((1-r)**2 == (2*p-1)*(1+r)**2, "two-level inversion")
    print("  example directional P =", p, "total Q =", q)
    reject("identify total with directional purity", "different scalar inputs",
           lambda: check(p == q, "different scalar inputs"))

    # The second example is permutation symmetric even on unequal sides.
    def full(x, u):
        v = prod(x)
        return 1+prod((1+u**a)**(v//a) for a in x)

    def trace(x, t_axis, u, missing=False):
        t = x[t_axis]
        y = x[:t_axis]+x[t_axis+1:]
        v = prod(y)
        a = prod((1+u**b)**(v//b) for b in y)
        return 1+sum((1 if missing else comb(v,j))*(a*u**j)**t
                     for j in range(v+1))

    count = 0
    for x in ((2, 2, 2, 3), (3, 2, 4, 2), (2, 3, 4, 5), (3, 3, 3, 3)):
        for u in (Q(1, 2), Q(2, 3), Q(1, 5)):
            for i in range(4):
                check(trace(x,i,u) == full(x,u), "binomial trace")
                count += 1
    reject("erase binomial multiplicity", "binomial trace",
           lambda: check(trace(x,0,u,True) == full(x,u), "binomial trace"))
    print("  exact permutation-symmetric traces", count)

    # Verify the nested positive transfer realization by multiplying by
    # an explicit orthogonal eigenbasis with zero-sum contrast vectors.
    levels = [Q(7,6), Q(1), Q(7,12), Q(7,12), Q(7,24)]
    d = len(levels)
    mat = [[levels[-1]*int(i == j) for i in range(d)] for j in range(d)]
    for size in range(1, d):
        delta = levels[size-1]-levels[size]
        for i, j in product(range(d), repeat=2):
            if i >= size-1 and j >= size-1:
                mat[i][j] += delta/(d-size+1)
            elif i == j:
                mat[i][j] += delta
    check(min(min(row) for row in mat) > 0, "strict kernel")
    vectors = [[1]*d]+[[0]*k+[d-k-1]+[-1]*(d-k-1) for k in range(d-1)]
    for x, a in zip(vectors, levels):
        check([sum(w*v for w, v in zip(row,x)) for row in mat] ==
              [a*v for v in x], "nested projections")
    for n in (32, 64, 128):
        # u=1/2 and L=n^2. For t=n,2n, both logs of the product
        # in (19) are <= 6*n^5/2^(n^2)+n^6/2^n. Use exp(x)<=1/(1-x).
        err = Q(6*n**5, 2**(n*n))+Q(n**6, 2**n)
        check(err < 1, "sector error")
        zmax = 1 + 1/(1-err)
        left, right = 2/zmax**2, zmax/4
        check(left < Q(1,2) < right, "threshold enclosure")
        if n >= 64:
            check(right-left < Q(1,10**7), "threshold convergence")
    print("  nested positive realization and near-half enclosures checked")


def integral_tail():
    b, n, length = 20, 300, 600
    m = 12*n*length**3
    x = 2*b

    def error(d):
        check(d+2 > x, "tail domain")
        partial = sum(Q(x**j, factorial(j)) for j in range(d+1))
        return m*Q(x**(d+1), factorial(d+1))/partial*Q(d+2, d+2-x)

    budget = Q(1, 10**4)
    errors = [error(d) for d in range(x-1, 103)]
    check(all(e > budget for e in errors[:-1]) and errors[-1] <= budget, "first degree")
    print("  shifted Taylor face count", m, "first degree", 102)
    print("  M*rho_101", interval(errors[-2],10), "M*rho_102", interval(errors[-1],10))
    reject("stop one degree early", "first degree",
           lambda: check(error(101) <= budget, "first degree"))
    reject("allow a nonconvergent geometric bound", "tail domain", lambda: error(x-2))
    # Alternate recurrence for degree 102 using ratios of terms of S_d.
    last = Q(1)
    for j in range(1, 103):
        last = x*last/(j+x*last)
    check(m*last*Q(x,103)*Q(104,104-x) == errors[-1], "independent tail")

    def rising(t, k):
        return prod(t+j for j in range(k))

    def sphere(a):
        return prod(rising(Q(1,2), j) for j in a)/Q(rising(2,sum(a)))

    def unit_moment(a, multiplier=1):
        total = sum(sphere(tuple(v+int(j==i) for i, v in enumerate(a)))
                    for j in range(4))
        check(total == multiplier*sphere(a), "sphere constraint")
    for a in product(range(4), repeat=4):
        unit_moment(a)
    reject("use radius squared two", "sphere constraint",
           lambda: unit_moment((0,0,0,0), 2))
    # A separate Catalan-number check for a defining SU(2) character.
    for j in range(24):
        check(4**j*sphere((j,0,0,0)) == Q(comb(2*j,j), j+1), "character moment")
    print("  quaternion moments: 256 sphere identities and 24 character moments")


def main():
    print("PC-141 YM-E1 | exact rational and integer checks | one thread")
    check_blocks()
    rates()
    check_geometry()
    spectral_checks()
    countermodels()
    integral_tail()
    check(len(rejections) == len(set(rejections)) == 17, "negative control count")
    print("PASS finite checks and", len(rejections), "failing negative controls")
    print("The physical Wilson purity input has not been evaluated.")


if __name__ == "__main__":
    main()
