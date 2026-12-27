#!/usr/bin/env python3
"""Check the seven-axis witness, or test integer vectors read as JSON from stdin.

Default mode checks a fixed example, not the universal inequality. In optional
--counterexample mode a successful exit certifies a strict violation. Common
denominators can be cleared because the inequality is homogeneous.
"""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import isqrt
import json
import sys


@dataclass(frozen=True)
class Q3:
    """Exact a + b sqrt(3), using only rational coefficients."""
    a: F = F(0)
    b: F = F(0)

    def __add__(self, other):
        if not isinstance(other, Q3):
            other = Q3(F(other))
        return Q3(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __mul__(self, other):
        if not isinstance(other, Q3):
            other = Q3(F(other))
        return Q3(self.a * other.a + 3 * self.b * other.b,
                  self.a * other.b + self.b * other.a)

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + other * (-1)

    def positive(self):
        if self.a >= 0 and self.b >= 0:
            return self.a > 0 or self.b > 0
        if self.a <= 0 and self.b <= 0:
            return False
        delta = self.a * self.a - 3 * self.b * self.b
        return delta > 0 if self.a > 0 else delta < 0


ZERO, ONE, ROOT = Q3(), Q3(F(1)), Q3(F(0), F(1))
SIGNS = tuple(product((-1, 1), repeat=7))
CUBE = ((1, 0, 0), (0, 1, 0), (0, 0, 1),
        (1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
ETA = Q3(F(12, 13), F(-3, 13))  # 3/(4+sqrt(3))
M = 3 * ROOT
L = 3 + 4 * ROOT


def require(truth, message):
    if not truth:
        raise ValueError(message)


def square(v):
    return sum(x * x for x in v)


def signed_sum(vectors, signs):
    return tuple(sum(s * v[j] for s, v in zip(signs, vectors)) for j in range(3))


def totals(rows):
    return tuple(sum(column, ZERO) for column in zip(*rows))


def check_parent(sums, p):
    """G_s = a_s I + b_s . sigma, with b_s = a_s Xs / sqrt(27) on contacts."""
    require(p.positive() and (ONE - p).positive(), "invalid orbit weights")
    effects = {}
    for signs, v in sums.items():
        if square(v) < 27:
            a = ZERO
        elif sorted(map(abs, v)) == [1, 1, 5]:
            a = (ONE - p) * F(1, 24)
        else:
            require(sorted(map(abs, v)) == [3, 3, 3], "unknown contact")
            a = p * F(1, 8)
        b = tuple(a * x * ROOT * F(1, 9) for x in v)
        require(not (ZERO - a).positive() and not (square(b) - a * a).positive(),
                "effect fails the PSD test")
        effects[signs] = (a, *b)
    require(totals(effects.values()) == (ONE, ZERO, ZERO, ZERO), "normalization")
    for i, x in enumerate(CUBE):
        inv_norm = ONE if i < 3 else ROOT * F(1, 3)
        u = tuple(inv_norm * z for z in x)
        require(square(u) == ONE, "unit axis")
        for outcome in (-1, 1):
            got = totals(g for s, g in effects.items() if s[i] == outcome)
            want = (Q3(F(1, 2)), *(outcome * ETA * z * F(1, 2) for z in u))
            require(got == want, "wrong marginal")
    return sum(g[0].positive() for g in effects.values())


def strict_gap(vectors, digits=60):
    """Lower bound on 10^digits times 3L - (4+sqrt(3))M, via integers."""
    require(isinstance(vectors, (list, tuple)) and len(vectors) == 7
            and all(isinstance(v, (list, tuple)) and len(v) == 3
                    and all(type(n) is int for n in v) for v in vectors),
            "expected seven triples of integers")
    m2 = max(square(signed_sum(vectors, s)) for s in SIGNS)
    scale2 = 10 ** (2 * digits)

    def upper(n):
        y = isqrt(n * scale2)
        return y + int(y * y < n * scale2)

    lower = sum(isqrt(square(v) * scale2) for v in vectors)
    return 3 * lower - 4 * upper(m2) - upper(3 * m2)


def benchmark():
    sums = {s: signed_sum(CUBE, s) for s in SIGNS}
    spectrum = Counter(map(square, sums.values()))
    require(spectrum == {3: 24, 11: 48, 19: 24, 27: 32}, "wrong spectrum")
    require([square(x) for x in CUBE] == [1] * 3 + [3] * 4, "wrong lengths")
    require(M * M == Q3(F(max(spectrum))) and ETA * L == M, "dual equality")
    require(ETA * (4 + ROOT) == Q3(F(3)), "threshold identity")
    print("PASS  128 sign strings, squared norms and counts", dict(sorted(spectrum.items())))
    print("PASS  M^2 = 27, L = 3 + 4 sqrt(3), eta L = M")
    # The (3,3,3) orbit has total mass p. Coordinate marginal gives
    # (1-p)*7/3 + 3*p = eta*M. Each sign gets half the antipodal pair mass.
    p = (3 * ETA * M - 7) * F(1, 2)
    require(check_parent(sums, p) == 32, "support")
    print("PASS  128 PSD effects, 32 nonzero, sum I, all 14 marginals")
    print("PASS  exact visibility for the cube = 3/(4 + sqrt(3))")
    require((ETA * ETA - F(2131, 7875)).positive(), "bound ordering")
    print("PASS  cube visibility exceeds sqrt(2131/7875) (ordering only)")
    try:
        check_parent(sums, p + F(1, 1000))
    except ValueError as error:
        if str(error) != "wrong marginal":
            raise
        print("PASS  negative control rejected perturbation p + 1/1000 (wrong marginal)")
    else:
        raise ValueError("bad parent accepted")
    require(((ETA + F(1, 10**8)) * L - M).positive(), "upper test")
    print("PASS  negative control rejected eta + 1/10^8 by the signed-sum bound")
    require(strict_gap(CUBE) <= 0, "equality misclassified")
    print("PASS  cube equality rejected as a strict counterexample")
    print("Scope: one seven-axis tuple. Global optimality remains unverified.")


if __name__ == "__main__":
    try:
        if len(sys.argv) == 1:
            benchmark()
        elif sys.argv[1:] == ["--counterexample"]:
            gap = strict_gap(json.load(sys.stdin))
            require(gap > 0, "no strict violation certified at 60 decimal places")
            print("CERTIFIED strict violation, scaled lower bound =", gap)
        else:
            raise ValueError("usage: python3 verify_proposal.py [--counterexample]")
    except ValueError as error:
        sys.exit("REJECTED: " + str(error))
