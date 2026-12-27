"""Offline certificates for PC-90307. Only the display of logs uses floats."""

import os

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[var] = "1"

from fractions import Fraction as F
from math import log
from typing import NamedTuple


def check(condition, message):
    if not condition:
        raise ValueError(message)


class Sym(NamedTuple):
    """Real symmetric matrix [[a, b*sqrt(3)], [b*sqrt(3), c]]."""

    a: F
    b: F
    c: F

    def __add__(self, other):
        return Sym(*(x + y for x, y in zip(self, other)))

    def __sub__(self, other):
        return Sym(*(x - y for x, y in zip(self, other)))

    def times(self, factor):
        return Sym(*(x * factor for x in self))

    def trace(self):
        return self.a + self.c

    def det(self):
        return self.a * self.c - 3 * self.b**2

    def psd(self):
        return self.a >= 0 and self.c >= 0 and self.det() >= 0

    def overlap(self, other):
        return self.a * other.a + self.c * other.c + 6 * self.b * other.b


I = Sym(F(1), F(0), F(1))
ZERO = I.times(0)


def noisy_trine():
    projectors = [Sym(1, 0, 0), Sym(1, 1, 3).times(F(1, 4)),
                  Sym(1, -1, 3).times(F(1, 4))]
    eps = F(1, 20)
    low, high = eps / 2, 1 - eps / 2
    y = I.times(low)
    states = [p.times(1 - eps) + y for p in projectors]
    tests = [(I - p).times(F(2, 3)) for p in projectors]
    check(sum(tests, ZERO) == I, "dual effects must sum to identity")
    check(sum(states, ZERO).times(F(1, 3)) == I.times(F(1, 2)), "trine mean")
    for j, (p, rho, test) in enumerate(zip(projectors, states, tests)):
        check(p.trace() == 1 and p.det() == 0, "rank-one projection")
        for q in projectors[:j]:
            check(p.overlap(q) == F(1, 4), "distinct noncommuting rays")
        check(rho.trace() == 1 and rho.det() == low * high > 0, "spectrum")
        check((rho - y).psd() and (rho + y).psd(), "SDP feasibility")
        check(test.psd(), "dual positivity")

    # For arbitrary feasible Hermitian Y, tr(Y) <= sum_j tr(test_j rho_j).
    dual = sum(test.overlap(rho) for test, rho in zip(tests, states))
    check(y.trace() == dual == F(1, 20), "matching SDP certificates")
    radius = 1 / dual
    ratio = high / low
    for rho in states:
        # At the mean I/2 the maximal ratio is attained on the low eigenvector.
        slack = rho.times(radius) - I.times(F(1, 2))
        check(slack.psd() and slack.det() == 0, "tight ratio at trine mean")
        for trial in states:
            factor = 1 if trial == rho else ratio
            check((rho.times(factor) - trial).psd(), "Dmax trial bound")

    # For every s choose trial rho_i with s_i >= 1/3. The other two
    # weights sum to at most 2/3. Cube the exponentials to compare exactly.
    check(ratio**2 < radius**3, "strict minimax gap")
    print("PC-90307 | noisy trine, epsilon = 1/20")
    print(f"Full-rank spectra: {low}, {high} | pairwise ray overlap squared: 1/4")
    print(f"SDP primal trace = dual bound = kappa = {dual}")
    print(f"R = ln({radius}) = {log(radius):.9f} nats")
    print(f"W <= (2/3) ln({ratio}) = {2*log(ratio)/3:.9f} nats")
    print(f"Exact comparison: {ratio}^2 = {ratio**2} < {radius**3} = {radius}^3")
    print("Uniform weights: the objective at the mean exceeds all three trial values.")


def second_example():
    # First two states have diagonals (a,b) and (b,a). The third has
    # diagonal (1/2,1/2) and off-diagonal 1/5 in the same basis.
    a, b = F(9, 10), F(1, 10)
    diagonals = [(a, b), (b, a)]
    third_min = F(1, 2) - F(1, 5)
    check(a + b == 1 and third_min >= b > 0 and a > b, "b I feasible")
    # Coordinate tests on the first two constraints give a matching upper bound.
    kappa = sum(min(entries) for entries in zip(*diagonals))
    check(kappa == 2 * b, "second SDP bound")
    trials = [tuple(max(x/y for x, y in zip(p, q)) for q in diagonals)
              for p in diagonals]
    factor = 3
    check(trials == [(1, factor**2), (factor**2, 1)], "diagonal ratios")
    check(factor * third_min >= a, "both trials dominated by 3 rho_3")
    # For uniform weights on states 1 and 2, let x = omega[0,0].
    # Outside [b,a] one ratio is >= a/b and the other >= 1 by trace.
    # Inside, x(1-x) - ab = (x-b)(a-x) >= 0, so the product is >= a/b.
    # On [b,a] the concave product of diagonal lower bounds is minimized
    # at an endpoint. On both outer rays the bound is a/b or larger.
    endpoint_min = min(x * (1 - x) / b**2 for x in (a, b))
    check(min(endpoint_min, a / b) == factor**2, "lower bound on product")
    check(factor < 1 / kappa, "second strict gap")
    print("\nIndependent three-state example from README.md")
    print(f"kappa = {kappa} | R = ln({1/kappa}) | W = ln({factor})")
    print("PASS | both counterexamples use exact rational comparisons.")


if __name__ == "__main__":
    noisy_trine()
    second_example()
