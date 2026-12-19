#!/usr/bin/env python3
"""Exact subsidiary checks for PC-90207. Python 3 standard library only.

Run: python3 verify_all.py
These checks do not certify the continuum path-integral estimates.
"""
import os
import sys
from fractions import Fraction as Q
from itertools import product
from math import factorial

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"


class Rejected(Exception):
    """An exact identity or inequality failed."""


def require(condition, label):
    if not condition:
        raise Rejected(label)


def negative_control(label, test):
    try:
        test()
    except Rejected as exc:
        print("PASS negative control:", label, "-> rejected:", exc)
    else:
        raise Rejected("accepted corrupted input: " + label)


class Poly:
    """Sparse rational polynomials. Monomials are sorted tuples of letters."""
    def __init__(self, a):
        if isinstance(a, dict):
            self.c = {k: v for k, v in a.items() if v}
        elif isinstance(a, str):
            self.c = {(a,): Q(1)}
        elif isinstance(a, (int, Q)):
            self.c = {(): Q(a)} if a else {}
        else:
            raise TypeError(a)

    @staticmethod
    def coerce(a):
        return a if isinstance(a, Poly) else Poly(a)

    def __add__(self, other):
        d = self.c.copy()
        for k, v in self.coerce(other).c.items():
            d[k] = d.get(k, 0) + v
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.c.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        d = {}
        for a, v in self.c.items():
            for b, w in self.coerce(other).c.items():
                k = tuple(sorted(a + b))
                d[k] = d.get(k, 0) + v*w
        return Poly(d)

    __rmul__ = __mul__

    def sq(self):
        return self*self

    def zero(self, name):
        require(not self.c, name)

    def nonnegative(self, name):
        # Sufficient for nonnegative values of all the indeterminates.
        require(all(v >= 0 for v in self.c.values()), name)


def gaussian_checks(rate=2):
    h, w, m, t, s, y, b, e = map(Poly, "hwmtsybe")
    # Section 2. After differentiating erfc, the coefficient of G_{2t}
    # is 2 h w/(w+h) before the radial Jacobian (w+h)^2/w^2.
    radius = w+h
    (2*h*w*radius.sq() - rate*h*(w+h)*radius*w).zero("radial hit rate")
    # At first hit V-U=e-q. With the center removed the two arguments
    # are (q+e)/2 and (e-q)/2. Here q=w+h is a symbolic coordinate.
    centerless_u = (radius-e)*Q(1, 2)
    (2*(radius-centerless_u) - radius-e).zero("self connector")
    (2*(centerless_u + e-radius) - (e-radius)).zero("bath connector")
    # The outside connectors at a general final displacement in (26).
    U, V, d, k, x, r = map(Poly, "UVdkxr")
    (U+(radius-U)+V+(x-radius-V)-x).zero("two-slot pinned displacement")
    (d-Q(1, 2)+k-d-Q(1, 2)+1-k).zero("two-slot elapsed time")
    # The exponent substitution in (27), multiplied by s.
    ((s-r).sq() + 2*r*s - s.sq() - r.sq()).zero("bulk Green integral")
    # Tilted heat kernel in (28), after absorbing pi into the tilt
    # parameter and multiplying the exponent by four times the time.
    (4*(-x.sq()+s*t*x) + (2*x-s*t).sq()-s.sq()*t.sq()).zero("tilted Gaussian")
    connector = (m-t) + t*Q(1, 2)
    (connector + 2*t*Q(1, 4) - m).zero("Gaussian convolution time")
    # Section 4, eq. (8). Multiply the square completion by st(4s-3t).
    a = 4*s-3*t
    ((4*s*(y-b).sq() - 3*t*y.sq())*a
     - (a*y - 4*s*b).sq() + 12*s*t*b.sq()).zero("Holder shift")
    # Both times range from (K-4)m to (K+4)m. K >= 64 suffices
    # for this algebraic inequality, irrespective of later tail constants.
    K = Poly("k") + 64
    (4*(K-4)*m - 3*(K+4)*m - K*m*Q(1, 2)).nonnegative("Holder denominator")


def determinant_checks():
    # Common length a and lengths b,c unique to the intervals, b>=c.
    a, c, d, x, y, u = map(Poly, "acdxyu")
    b = c+d
    m, n = a+b, a+c
    det = m*n-a.sq()
    (det - (a*(b+c)+b*c)).zero("offset covariance")
    # det >= m min(n,b+c)/2. Split at a=b.
    # For a<=b subtract the nonnegative term a(b-a).
    (2*det - m*n - a*(b-a)).nonnegative("determinant when a<=b")
    # For a>=b put a=b+x.
    common = b+x
    (2*((common+b)*(common+c)-common.sq())
     - (common+b)*(b+c)).nonnegative("determinant when a>=b")
    # Removing slots deletes nonnegative lengths x,y,u respectively
    # from the common, first-only, second-only parts a+x,b+y,c+u.
    def cov_det(A, B, C):
        return A*(B+C)+B*C
    delta = cov_det(a+x, b+y, c+u)-cov_det(a, b, c)
    top = (a+x+b+y)+(a+x+c+u)
    (top*(x+y+u)-delta).nonnegative("slot deletion")
    # Remaining arcs c and c+d in a normalized loop.
    (2*c*(c+d) - c*(2*c+d)).nonnegative("loop conditional variance")
    # With min phase distance >=w/2, deletion <=4w/1024.
    require(Q(2*4, 1024) < Q(1, 2)*Q(1, 2), "dyadic slot margin")
    # A shell has area O(w^2), and the covariance density costs w^-3/2.
    require(2-Q(3, 2) == Q(1, 2) > 0, "phase corner integrability")


def cycle_identities(max_n=12):
    # Enumerate all possible cycle types and check their normalized counts.
    def types(n, first=1):
        if not n:
            yield ()
        for m in range(first, n+1):
            for rest in types(n-m, m):
                yield (m,) + rest
    total_types = 0
    for n in range(1, max_n+1):
        total = Q(0)
        for lengths in types(n):
            total_types += 1
            multiplicities = {m: lengths.count(m) for m in set(lengths)}
            weight = Q(1)
            for m, a in multiplicities.items():
                weight /= m**a * factorial(a)
            total += weight
            require((weight*factorial(n)).denominator == 1, "cycle count")
            require(sum(weight*m*a for m, a in multiplicities.items()) ==
                    n*weight, "one marked leg")
            ordered = sum(a*m*(c-(m == l))*l
                          for m, a in multiplicities.items()
                          for l, c in multiplicities.items())
            same = sum(a*m*(m-1) for m, a in multiplicities.items())
            require(ordered+same == n*(n-1), "two marked legs")
        require(total == 1, "permutation normalization")
    return total_types


def bath_test(omit_m=False):
    # Five distinguishable loops with given conflicts. Repeat under
    # every subset of external bans. Integers count marks on each loop.
    lengths = (1, 2, 3, 4, 3)
    masks = range(1 << len(lengths))
    conflict = ((0, 1), (1, 2), (2, 3), (0, 4), (2, 4))
    z = Q(17, 16)
    activities = [z**m * Q(i+1, 7*m) for i, m in enumerate(lengths)]
    members = {s: tuple(i for i in range(len(lengths)) if s >> i & 1)
               for s in masks}
    weights = {}
    for s in masks:
        if any(i in members[s] and j in members[s] for i, j in conflict):
            continue
        weight = Q(1)
        for i in members[s]:
            weight *= activities[i]
        weights[s] = weight
    for ban in masks:
        law = {s: w for s, w in weights.items() if not s & ban}
        lhs = sum(w*sum(lengths[i]*z**(-lengths[i]) for i in members[s])
                  for s, w in law.items())
        rhs = Q(0)
        for s, w in law.items():
            for i, m in enumerate(lengths):
                bit = 1 << i
                if not (s & bit) and (s | bit) in law:
                    rhs += w*activities[i]*(1 if omit_m else m)*z**(-m)
        require(lhs == rhs, "marked loop insertion with prefix bans")
        for hit in masks:
            # Conditional void bound with product(1+activity) in place
            # of its exponential upper bound.
            avoid = sum(w for s, w in law.items() if not s & hit)
            factor = Q(1)
            for i in members[hit]:
                factor *= 1+activities[i]
            require(sum(law.values()) <= avoid*factor, "short-loop void")
    return len(masks)


def windows_and_cuts():
    # (10) with arbitrary window length in place of Km.
    cases = 0
    for b in range(1, 49):
        for gap in range(1, b):
            for fail in range(b+1):  # b denotes survival of every leg
                hits = sum(i-gap <= fail <= i for i in range(gap, b))
                require(hits <= gap+1, "first-failure windows")
                cases += 1
    # (20) and (24), including tied antipodal distances.
    for B in (2, 3, 4, 7, 11, 16, 31, 64, 127):
        for k in range(2, 129):
            blocks = max(2, (k+B-1)//B)
            q, r = divmod(k, blocks)
            sizes = [q + (i < r) for i in range(blocks)]
            require(max(sizes) <= B and min(sizes) >= 1, "balanced blocks")
            require(3*(k-max(sizes)) >= k, "closure remainder")
            block_of = [i for i, n in enumerate(sizes) for _ in range(n)]
            for d in range(1, k//2+1):
                count = sum(block_of[i] != block_of[(i+d) % k]
                            for i in range(k))
                require(count <= min(k, blocks*d), "cross-block pairs")
                require(4*(2*k-2*d-1) >= 2*k, "half-slot closure")
            a = k
            while a > 1:
                b = min(B, a//2)
                s, j = a-b, k-a
                require(s >= b and 2*(s+j) >= k, "Gaussian test scale")
                require(4*max(s, j) >= k, "mass or density alternative")
                if b < B:
                    require(3*s <= 2*a, "geometric remainder")
                a = s
    return cases


def exponent_checks(cutoff=Q(3, 2)):
    # If a term is h^u b^v, b=h^-t with 0<=t<=1, its power
    # relative to h sqrt(b) is affine in t. Test both endpoints.
    half = Q(1, 2)
    alpha = Q(3, 4)
    # Sum m^(alpha-3/2) costs b^(alpha-1/2).
    power = alpha - 3*half
    require(-1 < power < 0, "summable obstacle cost at the lower end")
    block = {
        "survival windows": (1, 1-alpha + 1+power),
        "internal insertion failures": (1+alpha, 1 + 1+power),
        "double hits": (2, 1+half),
        "missing spans": (1, half),
        "Taylor and terminal smoothing": (1, 1-half),
        "one-leg remainders": (2, 1),
        "short fugacity expansion": (1+half, 1),
    }
    for name, (u, v) in block.items():
        for t in (0, 1):
            require(u-t*v >= 1-t*half, name)
    # h sqrt(B) per block of B~h^-1 gives h^1.5 per leg.
    per_leg = 1-half + 1
    require(per_leg == 1+half, "long-loop tail and row loss balance")
    # Density errors after summing to M~h^-cutoff.
    tail = cutoff*half
    long_windings = per_leg - cutoff*half
    require(min(tail, long_windings) >= Q(3, 4), "density cutoff exponent")
    require(tail == long_windings < 1, "balanced cutoff with logarithmic slack")
    # (22), delta=h^t, t in [1,3/2]. The ratio to sqrt(delta)
    # has exponents 1-t/2 (with log) and 3/2-t.
    for t in (1, per_leg):
        require(1-t*half > 0 and per_leg-t >= 0, "normal-region remainder")
    # The Markov bound on the binomial lower tail has base
    # 2^(1/4)*(3/4), hence a fourth power strictly below one.
    require(2*Q(3, 4)**4 < 1, "Gaussian mixture tail")
    return len(block)


def main():
    if not __debug__:
        raise SystemExit("Refusing optimized mode. Use python3 verify_all.py")
    print("PC-90207 | exact subsidiary checks | single-threaded")
    gaussian_checks()
    determinant_checks()
    print("PASS polynomial checks: radial rate 2, connector times, shifted Gaussian, covariance and slot bounds")
    print("PASS bulk displacement, Green integral substitution and exponential tilt algebra")
    print("PASS cycle normalization and ordered leg counts:", cycle_identities(), "cycle types")
    print("PASS marked insertion and conditional avoidance:", bath_test(), "external ban sets")
    print("PASS first-failure counts:", windows_and_cuts(), "windows and failure positions")
    print("PASS closure, cross-block counts and endpoint partitions: k=2..128, 9 block caps")
    print("PASS power arithmetic:", exponent_checks(), "block errors, per-leg power 3/2, density power 3/4")
    negative_control("replace rate 2 by 1", lambda: gaussian_checks(1))
    negative_control("omit marked-leg multiplicity", lambda: bath_test(True))
    negative_control("use winding cutoff h^-1", lambda: exponent_checks(Q(1)))
    print("PASS all subsidiary checks. Continuum estimates require mathematical review.")


if __name__ == "__main__":
    main()
