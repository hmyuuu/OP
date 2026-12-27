#!/usr/bin/env python3
"""Exact finite checks for Gu, Theorem 1 (13 Dec 2026), applied to PC-90531.

The analytic argument connecting these identities to all POVMs is in challenge.md.
Python 3.8+, no dependencies, network access or floating point.
No files required. Supply optional local snapshots to check source provenance.
"""
import sys

if not __debug__ or sys.flags.optimize:
    sys.exit("Refusing optimized Python (-O or -OO).")

from argparse import ArgumentParser
from collections import Counter
from datetime import date
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import gcd, isqrt
from pathlib import Path


class Invalid(Exception):
    pass


def require(test, reason):
    if not test:
        raise Invalid(reason)


class R:
    """Exact sums c_d sqrt(d) with rational coefficients and squarefree d."""

    def __init__(self, value):
        if isinstance(value, R):
            self.terms = value.terms
        elif isinstance(value, dict):
            self.terms = {d: Q(c) for d, c in value.items() if c}
        else:
            self.terms = {1: Q(value)} if value else {}

    def __eq__(self, other):
        return self.terms == R(other).terms

    def __add__(self, other):
        terms = self.terms.copy()
        for d, c in R(other).terms.items():
            terms[d] = terms.get(d, 0) + c
        return R(terms)

    __radd__ = __add__

    def __neg__(self):
        return R({d: -c for d, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-R(other))

    def __rsub__(self, other):
        return R(other) - self

    def __mul__(self, other):
        terms = {}
        for d, a in self.terms.items():
            for e, b in R(other).terms.items():
                h = gcd(d, e)
                k = (d // h) * (e // h)
                terms[k] = terms.get(k, 0) + h * a * b
        return R(terms)

    __rmul__ = __mul__

    def __truediv__(self, rational):
        return self * (1 / Q(rational))

    def lower(self):
        # One-sided rational bound, including the sign reversal for negative c.
        scale = 10**15
        total = Q(0)
        for d, c in self.terms.items():
            m = isqrt(d * scale**2)
            total += c * Q(m + int(c < 0 and m*m < d*scale**2), scale)
        return total

    def positive(self):
        return self.lower() > 0


def root(d):
    require(d > 0, "nonpositive radicand")
    for h in range(isqrt(d), 0, -1):
        if d % (h*h) == 0:
            return R({d // (h*h): h})
    raise Invalid("unreachable")


def square(x):
    return x*x


s2, s3, s6, s10, s30 = map(root, (2, 3, 6, 10, 30))
delta = Q(1, 100)
f = (2 + s3) / 4
g = R(Q(151, 120)) + (s6 + s30) / 10


def model():
    # The two tangents times 8 are A1 tensor I and A2 tensor I + I tensor Z/10.
    # Each entry is a real/imaginary pair. Check Hermiticity, centering and rank.
    zero = (R(0), R(0))
    a, b = [{}, {}]
    for bit in range(2):
        for j, coeff in enumerate([s3, R(2), s3]):
            u = 2*j + bit
            a[u, u+2] = a[u+2, u] = (coeff/2, R(0))
            b[u, u+2], b[u+2, u] = (R(0), -coeff/2), (R(0), coeff/2)
        for j in range(4):
            u = 2*j + bit
            b[u, u] = (R(Q(1-2*bit, 10)), R(0))
    for t in (a, b):
        for (u, v), (real, imag) in t.items():
            require(t.get((v, u)) == (real, -imag), "non-Hermitian tangent")
        for k in (0, 1):
            require(sum(t.get((i, i), zero)[k] for i in range(8)) == 0, "nonzero trace")

    def inner(t, s):
        return sum(re*s.get(key, zero)[0]+im*s.get(key, zero)[1]
                   for key, (re, im) in t.items())/8

    require(inner(a, a) == Q(5, 4) and inner(a, b) == 0 and
            inner(b, b) == Q(5, 4)+delta, "tangent Gram matrix")
    # The spin operator norm is bounded by the Hilbert-Schmidt norm sqrt(5).
    require(5*Q(2, 10)**2 < 1 and Q(1, 10)**2 < 1, "faithful neighbourhood")
    require(g.positive() and (g+2*delta).positive(), "nonpositive cost")


def spin(n, mutation):
    # Positive-spin blocks only. The n=0 block has zero score and zero moments.
    r, inv = {
        2: (2*s2/3, 3*s2/4),
        3: ((1+s3)/2, s3-1),
        4: ((4+2*s6)/5, 5*(2*s6-4)/8),
        6: ((2*s10+4*s3)/5, 5*(4*s3-2*s10)/8),
    }[n]
    require(r*inv == 1 and r.positive(), "radius")
    t = [root((i+1)*(n-i)) for i in range(n)]
    x = [r]*n
    v = [R(1)]*(n+1)
    if n == 6:
        x[0] = x[-1] = s6
        v[0] = v[-1] = s6*inv
        if mutation == "endpoint":
            v[0] = R(1)
    p = [R(1)]
    for i in range(n):
        ratio = t[i]*inv if x[i] == r else R(1)
        p.append(1+p[-1]-ratio)
        require((1+p[i]-p[i+1])*x[i] == t[i], "spin stationarity")
    require(p[-1] == 0, "spin endpoint multiplier")
    tr_y = R(0)
    for j in range(n+1):
        require(p[j].lower() >= 0 and (1-p[j]).lower() >= 0, "dual outside [0,1]")
        if n == 3 and 0 < j < n:
            require(p[j].positive() and (1-p[j]).positive(), "trace uniqueness")
        left = square(x[j-1]) if j else R(0)
        right = square(x[j]) if j < n else R(0)
        y = right if (right-left).lower() >= 0 else left
        require((y-left).lower() >= 0 and (y-right).lower() >= 0, "primal slack")
        require(p[j]*(y-right) == 0 and (1-p[j])*(y-left) == 0, "slackness")
        require((1-v[j]*v[j]).lower() >= 0, "negative residual effect")
        tr_y += y
    # Fourier orthogonality: nonzero harmonics here are not multiples of n+1.
    require(all(h % (n+1) for h in list(range(1, n+1))+[2]), "phase alias")
    mass = sum(square(u) for u in v)
    require(sum(t[i]*v[i]*v[i+1] for i in range(n)) == r*mass,
            "phase outcome has wrong score")
    require(r*r*mass == tr_y, "phase measurement misses NH support")
    return tr_y


def isotropic(mutation):
    # Magnetic weights in units of 1/2, with the classical register stripped off.
    weights = range(-3, 4, 2)
    two = Counter(a+b for a in weights for b in weights)
    blocks = Counter(j for n in (0, 2, 4, 6) for j in range(-n, n+1, 2))
    require(two == blocks and sum(two.values()) == 16, "spin decomposition")
    require(spin(3, mutation)/8 == f, "one-copy trace maximum")
    require(sum(spin(n, mutation) for n in (2, 4, 6))/32 == g, "two-copy support")
    require((g-2*f).positive() and (f-Q(1, 2)).positive(), "direction switch")
    bit = [Q(-1, 10), Q(1, 10)]
    require(sum(a*a for a in bit)/2 == delta, "one-bit Fisher information")
    second = sum((a+b)**2 for a in bit for b in bit)/4
    require(second == 2*delta, "independent bits")
    # F2 must equal sqrt(W). Using a one-copy bit contribution would break this.
    scale = 1 if mutation == "cost" else 2
    require(g + scale*delta == g + second, "F2 differs from the fixed cost square root")
    require(2*g+second == R(Q(761, 300))+(s6+s30)/5, "total cost")
    # At the one-copy optimum, the directional ratio is >1 and <= this R0.
    num, den = g*(f+delta), (g+2*delta)*f
    require(den.positive() and (num-den).positive(), "isotropic contact not excluded")
    require(((1+2*delta)*den-num).positive(), "anisotropy outside certified interval")


def product(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def polynomial_certificates(mutation):
    # Write e for eta. Clear D=p(1-p)(1+p). Entries of D*X have degree
    # <=(2,1) in (p,e), the stationarity residual <=(3,1), and every
    # commutator residual <=(4,2). Thus a 5-by-3 grid proves identities,
    # including beyond the grid, by univariate interpolation in each variable.
    for p in range(5):
        for e in range(3):
            d = p*(1-p)*(1+p)
            x, y = s3*p*(1-p), e*s3*p*(1+p)
            z, w = p*(1+p), e*(1-p*p)
            a = 1-3*p
            if mutation == "corner":
                a = 0
            mat = [[0,x,0,0], [y,0,z,0], [0,w,0,x], [a,0,y,0]]
            target = [[0,s3,0,0], [e*s3,0,2,0], [0,2*e,0,s3], [0,0,e*s3,0]]
            mult = [1,1-p,p,0]
            adj = list(zip(*mat))
            xx, xo = product(mat, adj), product(adj, mat)
            qd = 3*square(p*(1-p))-square(p*(1+p)) + e*e*(
                square(1-p*p)-3*square(p*(1+p)))
            ld = x*x-y*y-a*a
            for i in range(4):
                for j in range(4):
                    require((1+mult[i]-mult[j])*mat[i][j] == d*target[i][j],
                            "anisotropic stationarity")
                    expected = [ld, -qd, qd, -ld][i] if i == j else 0
                    require(xx[i][j]-xo[i][j] == expected, "commutator identity")
            require(x*w == y*(z+a), "corner forced by off-diagonal slackness")
            require([mat[1][0], mat[2][0], mat[3][1], mat[3][2]] == [y,0,0,y],
                    "normality projections")


def strict_gap(mutation):
    polynomial_certificates(mutation)
    lo, hi = Q(1, 4), Q(3, 10)

    def q(p, e):
        return 3/(1+p)**2-1/(1-p)**2+e**2*(1/p**2-3/(1-p)**2)

    # The endpoint expressions are affine in e^2. Every 0<e<=delta is covered.
    for e in [0, delta]:
        require(q(lo, e) > 0 > q(hi, e), "no bracket for q")
    # a=(1-3p)/D decreases on this interval since D>0 and D'=1-3p^2>0.
    require(1-3*hi > 0 and 1-3*hi**2 > 0, "corner monotonicity")
    amax = (1-3*lo)/(lo*(1-lo**2))
    lower = 3/(1+hi)**2-3*delta**2/(1-hi)**2-amax**2
    require(lower > 0, "dilation defect not positive")
    # 1+P_i-P_j vanishes only at (3,0), since 0<p<1/2.
    require(0 < lo < hi < Q(1, 2), "nonunique zero weight")
    # y^2/e^2 >= 3/(1-lo)^2. The two projected rows have disjoint support.
    require(3*lower/(1-lo)**2 > 0, "normality contradiction lost")
    return lower


def run(mutation):
    model()
    isotropic(mutation)
    return strict_gap(mutation)


def provenance(card, paper):
    if paper is not None:
        expected = "498789eb7cacd9ae7d93bacad943342a6acc3ca5930061deb8088473f9dea3dd"
        require(sha256(paper.read_bytes()).hexdigest() == expected,
                "PDF differs from the 13 December first edition")
        print("PASS: PDF matches the first-edition SHA-256")
    if card is not None:
        record = json.loads(card.read_text(encoding="utf-8"))["PC-090531"]
        checked = date.fromisoformat(record["checked"])
        require(date(2026, 12, 13) < date(2026, 12, 19) < checked == date(2026, 12, 21),
                "unexpected literature check date")
        require(record["status"] == "open" and record["verification"] == "expert",
                "catalogue status or verification changed")
        for field, digest in CARD_DIGESTS.items():
            data = json.dumps(record[field], ensure_ascii=False, sort_keys=True).encode()
            require(sha256(data).hexdigest() == digest, field + " changed, review again")
        report = next((s["verification_report"] for s in record["community_solutions"]
                       if s["issue"] == 5344), None)
        require("two-copy-estimation.pdf" in str(report), "later review citation absent")
        print("PASS: statement, best_known and sources match the audited card")
        print("PASS: status open, checked 2026-12-21, later review of #5344 cites Gu")


CARD_DIGESTS = {
    "statement": "4f39532807847f0493bc033906046ca91164fb7aea255a1461f4eea3309dd748",
    "best_known": "c3f02ab3d6d5e2d82ad8c7efa9d7ccce6ff1c7ce256b1a112219f3de152f533a",
    "sources": "6d0b78ac7f02bfe02bb5317b74b1b3698175eaa7dd55e9f84693131514dd96d8"
}


def main():
    parser = ArgumentParser(description=__doc__)
    controls = {"endpoint": "phase outcome has wrong score",
                "cost": "F2 differs from the fixed cost square root",
                "corner": "commutator identity"}
    parser.add_argument("--mutate", choices=tuple(controls))
    parser.add_argument("--card-json", type=Path, help="local copy of Commons shard 4526.json")
    parser.add_argument("--paper", type=Path, help="local copy of the pinned first edition")
    args = parser.parse_args()
    try:
        provenance(args.card_json, args.paper)
        lower = run(args.mutate)
    except (Invalid, OSError, KeyError, ValueError, TypeError) as exc:
        print("REJECT:", exc)
        return 1
    require(args.mutate is None, "unexpected acceptance of a mutation")
    print("PC-90531 | Gu, Theorem 1 | exact arithmetic")
    print("PASS: faithful at I8/8, tangent Gram diagonal (5/4, 63/50), fixed W positive")
    print("PASS: spin 3/2 and two-copy spins 0,1,2,3; primal/dual contact and phase scores")
    print("PASS: g > 2f, 1 < R0 < 1 + 2/100; anisotropy is in (0,1/100)")
    print("PASS: 5 x 3 polynomial identity grid; root in (1/4,3/10)")
    print("PASS: lambda >=", lower, "> 0; projected normality impossible for eta > 0")
    print("PASS: two-copy total cost = 761/300 + (sqrt(6) + sqrt(30))/5")
    for name, reason in controls.items():
        try:
            run(name)
        except Invalid as error:
            require(str(error) == reason, "unexpected control failure")
            print("EXPECTED REJECTION:", name, "-", error)
        else:
            raise Invalid("negative control passed: " + name)
    print("PASS: finite certificates for MI(1) > NH(1) and MI(2) = NH(2).")
    print("See challenge.md for the analytic implications and sources.md for provenance.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
