#!/usr/bin/env python3
"""Check the eight-ring baseline and nine-cylinder witnesses without floating point."""

import argparse
import json
import sys
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import isqrt

if not __debug__:
    raise RuntimeError("Run without -O or -OO to keep every self-test enabled.")


@dataclass(frozen=True)
class Z2:
    """a + b sqrt(2). All denominators in the geometry are cleared."""

    a: int
    b: int = 0

    def __add__(self, other):
        return Z2(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        return Z2(self.a - other.a, self.b - other.b)

    def __mul__(self, other):
        a, b, c, d = self.a, self.b, other.a, other.b
        return Z2(a*c + 2*b*d, a*d + b*c)

    def sign(self):
        a, b = self.a, self.b
        if a*b >= 0:
            return (a+b > 0) - (a+b < 0)
        return 1 if (a > 0) == (a*a > 2*b*b) else -1


ZERO, TWO, TARGET = Z2(0), Z2(2), Z2(2, -1)
RING = [
    [1, 0, 0, 0], [1, 0, 0, [-1, 1]], [1, 0, 0, 1], [1, 0, 0, [1, 1]],
    [0, 0, 0, 1], [1, 0, 0, [-1, -1]], [1, 0, 0, -1], [1, 0, 0, [1, -1]],
]
# Integer quaternions produced here by rounding a numerical search.
# This is a certificate at 0.611963 and a negative control at the requested radius.
NINE = [
    [1, 0, 0, 0],
    [825618589, 191334220, -354938800, 394668987],
    [605601874, 51454576, -419878737, 674018281],
    [380625090, -588103341, -287680653, 653068789],
    [321366531, -721905253, 367780451, 490218215],
    [119551727, -516833081, 606676841, 592059255],
    [-18518002, 0, 549146924, 835520640],
    [-628755110, -476412473, 453584865, 414679318],
    [-607201151, -160081852, 734931904, 256038395],
]


def scalar(x):
    if type(x) is int:
        return Z2(x)
    if type(x) is list and len(x) == 2 and all(type(a) is int for a in x):
        return Z2(*x)
    raise ValueError("expected integer or [integer, integer]")


def dot(a, b):
    return sum((x*y for x, y in zip(a, b)), ZERO)


def cross(a, b):
    x, y, z = a
    r, s, t = b
    return y*t - z*s, z*r - x*t, x*s - y*r


def axis(row):
    if type(row) is not list or len(row) != 4:
        raise ValueError("each row must be [w,x,y,z]")
    w, x, y, z = map(scalar, row)
    s = w*w + x*x + y*y + z*z
    if s.sign() <= 0:
        raise ValueError("zero quaternion")
    # First and third columns of the quaternion rotation, times s.
    p = (s - TWO*(y*y + z*z), TWO*(x*y + w*z), TWO*(x*z - w*y))
    v = (TWO*(x*z + w*y), TWO*(y*z - w*x), s - TWO*(x*x + y*y))
    assert dot(p, p) == s*s == dot(v, v) and dot(p, v) == ZERO
    return p, v, s


def distance2(left, right):
    """Squared line distance as numerator and positive denominator."""
    p, u, s = left
    q, v, t = right
    diff = tuple(y*s - x*t for x, y in zip(p, q))
    n = cross(u, v)
    norm = dot(n, n)
    denom = (s*t)*(s*t)
    if norm == ZERO:
        # Both feet are perpendicular to the common direction.
        return dot(diff, diff), denom, True
    assert norm.sign() > 0
    triple = dot(diff, n)
    return triple*triple, denom*norm, False


def pairs(rows, size):
    if type(rows) is not list or len(rows) != size:
        raise ValueError(f"expected exactly {size} rows")
    axes = list(map(axis, rows))
    return {(i+1, j+1): distance2(axes[i], axes[j])
            for i, j in combinations(range(size), 2)}


def signs(data, num=TARGET, den=Z2(1)):
    return {ij: (a*den - b*num).sign() for ij, (a, b, _) in data.items()}


def radius2(millionths):
    """Squared normalized separation for physical radius millionths/10^6."""
    return Z2((2*millionths)**2), Z2((10**6 + millionths)**2)


def decode(raw):
    def integer(token):
        if len(token.lstrip("-")) > 128:
            raise ValueError("integer exceeds 128 digits")
        return int(token)

    def invalid_number(token):
        raise ValueError("only JSON integers allowed")

    if len(raw) > 131072:
        raise ValueError("file exceeds 128 KiB")
    return json.loads(raw.decode("utf-8"), parse_int=integer, parse_float=invalid_number,
                      parse_constant=invalid_number)


def check(raw):
    gaps = signs(pairs(decode(raw), 9))
    bad = [ij for ij, gap in gaps.items() if gap < 0]
    if bad:
        raise ValueError(f"{len(bad)} of 36 pairs too close, first pair {bad[0]}")
    return sum(gap == 0 for gap in gaps.values())


def relative_distance2(left, right):
    """Independent check on the all-skew integer example via conjugate(q_i) q_j."""
    w, x, y, z = left
    a, b, c, d = right
    e = w*a + x*b + y*c + z*d
    f = w*b - x*a - y*d + z*c
    g = w*c + x*d - y*a - z*b
    h = w*d - x*c + y*b - z*a
    return Fraction(4*g*g*h*h, (e*e + h*h)*(f*f + g*g))


def margin_interval():
    """Only the scalar area test in Glazyrin, Table 2, row N=9."""
    scale = 10**8
    u, v, delta = 47034729, 151585524, Fraction(2416033, scale)
    k = 10**12
    r = isqrt((scale**2 + u**2 + v**2)*k**2)
    low = Fraction(u*v*k, scale*(r+1))
    high = Fraction(u*v*k, scale*r)

    def atan(x, terms):
        assert 0 < x < 1
        return sum((-1)**i * x**(2*i+1)/(2*i+1) for i in range(terms))

    def quarter_pi(terms):
        return atan(Fraction(1, 2), terms) + atan(Fraction(1, 3), terms)

    return (36*atan(low, 20) - 21*delta - 16*quarter_pi(21),
            36*atan(high, 21) - 21*delta - 16*quarter_pi(20))


def self_test():
    print("Scope: exact finite packings, witness format and scalar area margin only.")
    print("No global exclusion and no replay of external geometric certificates.")
    for m, expected in [(619914, -1), (619915, 1)]:
        a, b = radius2(m)
        assert (a - TARGET*b).sign() == expected
    print("Target: squared separation 2-sqrt(2), 0.619914 < radius < 0.619915")

    ring = pairs(RING, 8)
    expected = [ZERO, TARGET, TWO, Z2(2, 1), Z2(4)]
    for (i, j), (num, den, parallel) in ring.items():
        assert parallel and num == den*expected[min(j-i, 8-j+i)]
    assert Counter(signs(ring).values()) == {0: 8, 1: 20}
    print("Ring: 8 axes, 28 parallel pairs, 8 contacts, 20 strict gaps")

    data = pairs(decode(json.dumps(NINE).encode()), 9)
    assert len(data) == 36
    for (i, j), (num, den, parallel) in data.items():
        assert not parallel and num.b == den.b == 0
        assert Fraction(num.a, den.a) == relative_distance2(NINE[i-1], NINE[j-1])
    small = signs(data, *radius2(611963))
    large = signs(data, *radius2(611964))
    assert set(small.values()) == {1}
    assert Counter(large.values()) == {-1: 21, 1: 15}
    assert Counter(signs(data).values()) == {-1: 21, 1: 15}
    print("Nine-axis example: all 36 skew distances agree by two exact formulas")
    print("r=0.611963: 36 strict gaps. r=0.611964: 21 violations.")

    lo, hi = margin_interval()
    assert 1769334517 < lo*10**12 < hi*10**12 < 1769334518
    print("Table 2, N=9: 0.001769334517 < area margin < 0.001769334518")

    # An antiparallel pair at distance two, then almost parallel intersecting axes.
    base = axis(RING[0])
    a, b, parallel = distance2(base, axis([0, 0, 1, 0]))
    assert parallel and a == Z2(4)*b
    a, b, parallel = distance2(base, axis([1, 0, 10**40, 0]))
    assert not parallel and a == ZERO and b.sign() == 1
    print("Degeneracies: antiparallel distance 2, nearly parallel intersection 0")

    def rejected(label, rows, reason):
        try:
            check(json.dumps(rows).encode())
        except ValueError as exc:
            assert reason in str(exc), (label, exc)
            print(f"Rejected {label}: {exc}")
        else:
            raise AssertionError(f"unexpected acceptance of {label}")

    rejected("nine-axis example at target", NINE, "21 of 36")
    rejected("eight rows", RING, "exactly 9")
    rejected("coincident line", RING + [[-2, 0, 0, 0]], "1 of 36")
    rejected("tilted line through ring", RING + [[1, 0, 1, 0]], "too close")
    rejected("zero quaternion", RING + [[0]*4], "zero quaternion")
    rejected("missing component", RING + [[1, 0, 0]], "each row")
    rejected("boolean", RING + [[True, 0, 0, 0]], "expected integer")
    rejected("decimal", RING + [[1.0, 0, 0, 0]], "only JSON integers")
    rejected("malformed surd", RING + [[[1, 2, 3], 0, 0, 0]], "expected integer")
    print("PASS: baseline and controls only. The ninth-cylinder question remains undecided.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", metavar="FILE", help="check 9 quaternion rows at the exact target")
    mode.add_argument("--near", action="store_true", help="print the sub-threshold example as JSON")
    args = parser.parse_args()
    if args.near:
        print(json.dumps(NINE))
    elif args.check is not None:
        try:
            with open(args.check, "rb") as src:
                contacts = check(src.read(131073))
        except (OSError, ValueError, RecursionError) as exc:
            print(f"REJECT: {exc}", file=sys.stderr)
            return 1
        print(f"ACCEPT: 9 tangent axes, 36 pairs at or above target, {contacts} contacts")
    else:
        self_test()
    return 0


if __name__ == "__main__":
    sys.exit(main())
