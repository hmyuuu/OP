#!/usr/bin/env python3
"""PC-11821. Exact, offline certificates for stopped measurement records.

Run without arguments for the audit. Each --negative-control NAME instead
tests a false claim in isolation and must return exit status 1.
"""

import argparse
import sys
from fractions import Fraction as F


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def equal(actual, expected, name):
    require(actual == expected, f"{name}: got {actual}, expected {expected}")


def dot(x, y):
    equal(len(x), len(y), "vector dimensions")
    return sum(a * b for a, b in zip(x, y))


def row_times(row, matrix):
    return tuple(dot(row, col) for col in zip(*matrix))


def times_col(matrix, col):
    return tuple(dot(row, col) for row in matrix)


def scale(c, x):
    return tuple(c * a for a in x)


def mix(w, x, y):
    return tuple(w * a + (1 - w) * b for a, b in zip(x, y))


def stochastic(P, pi):
    equal(len(P), len(pi), "kernel dimension")
    for row in (pi,) + P:
        equal(len(row), len(pi), "row length")
        require(all(0 <= p <= 1 for p in row), "invalid probability")
        equal(sum(row), 1, "row sum")
    equal(row_times(pi, P), pi, "stationary law")


# Successful round = X+ then Z+, starting in Z+. Use exact projectors.
Z = ((1, 0), (0, -1))
X = ((0, 1), (1, 0))
PLUS_X = ((F(1, 2), F(1, 2)),) * 2
PLUS_Z = ((1, 0), (0, 0))
START = (1, 0)
PAIRS = ((1, 1), (1, -1), (-1, 1), (-1, -1))
PI = (F(1, 4),) * 4
DT_OVER_THERMAL = F(1, 100000)
RHO = 1 - DT_OVER_THERMAL


def born(first):
    intermediate = times_col(first, START)
    final = times_col(PLUS_Z, intermediate)
    equal(final[1], 0, "return to Z+ ray")
    return dot(intermediate, intermediate), dot(final, final)


def readout(pi, labels):
    return tuple(sum(p for p, s in zip(pi, labels) if s == pair) for pair in PAIRS)


def corr(pi, f, g):
    return dot(pi, tuple(a * b for a, b in zip(f, g)))


def fair_signs(pi, labels):
    equal(readout(pi, labels), PI, "single-round law")
    for f in zip(*labels):
        equal(dot(pi, f), 0, "zero sign mean")
        equal(corr(pi, f, f), 1, "unit sign variance")
        yield f


def stopped_record(P, pi, labels):
    # A failure combines -- and -+. B failure is +-. A pass and B pass
    # selects ++. The identity below propagates to all m by induction.
    q, fail_b, mp, mm = readout(pi, labels)
    equal((q, mp + mm, fail_b), (F(1, 4), F(1, 2), F(1, 4)), "pass, A exit, B exit")
    kept = tuple(p if s == PAIRS[0] else 0 for p, s in zip(pi, labels))
    equal(row_times(kept, P), scale(q, pi), "post-pass renewal of observed law")


def qutrit_born():
    # Rows are A eigenvectors expressed in B coordinates (0,+1,-1).
    O = tuple(scale(F(1, 99), v) for v in
              ((1, 70, 70), (70, 49, -50), (70, -50, 49)))
    values = (0, 1, -1)
    for i, row in enumerate(O):
        for j, other in enumerate(O):
            equal(dot(row, other), int(i == j), "orthonormal A basis")
    # B is nondegenerate. A's (0,+1) entry must be nonzero.
    a01 = sum(x * row[0] * row[1] for x, row in zip(values, O))
    equal(a01 * (values[1] - values[0]), F(70, 99), "commutator entry")
    # Starting in B=0, the final B=0 projection restores the input ray.
    pi = tuple((row[0] * entry) ** 2 for row in O for entry in row)
    labels = tuple((a, b) for a in values for b in values)
    equal(pi[0], F(1, 99**4), "00 pass probability")
    equal(sum(pi[:3]), F(1, 99**2), "A=0 probability")
    require(min(pi) > 0, "missing single-round outcome")
    return pi, labels


def kernel(pi, r):
    s = pi[0]
    return (pi,) + tuple(
        (s,) + tuple(r * int(i == j) + (1 - s - r) * pi[j] / (1 - s)
                     for j in range(1, len(pi)))
        for i in range(1, len(pi)))


def exponential(pi, labels, r):
    P = kernel(pi, r)
    stochastic(P, pi)
    equal(P[0], pi, "full pair distribution after success")
    equal(tuple(row[0] for row in P), (pi[0],) * len(pi), "constant pass probability")
    # Poisson extension. Time is measured in units of thermal time.
    rate = 1 / DT_OVER_THERMAL
    G = tuple(tuple(rate * (x - int(i == j)) for j, x in enumerate(row))
              for i, row in enumerate(P))
    equal(row_times(pi, G), (0,) * len(pi), "stationary generator")
    diff = tuple(int(i == 0) - p for i, p in enumerate(pi))
    equal(row_times(diff, G), scale(-rate, diff), "common post-pass generator mode")
    for f in zip(*labels):
        equal(dot(pi, f), 0, "zero outcome mean")
        require(corr(pi, f, f) > 0, "zero outcome variance")
        equal(times_col(P, f), scale(r, f), "all-lag exponential mode")
        equal(times_col(G, f), scale(rate * (r - 1), f), "continuous exponential mode")
    return 1 / (rate * (1 - r))


def marked(rho):
    # A fresh gate succeeds with probability 1/4. An independent mark
    # among the three failure pairs is retained or uniformly redrawn.
    states = tuple((ok, j) for ok in (True, False) for j in range(3))
    weights = {True: F(1, 4), False: F(3, 4)}
    pi = tuple(weights[ok] / 3 for ok, _ in states)
    labels = tuple(PAIRS[0 if ok else j + 1] for ok, j in states)
    P = tuple(tuple(weights[ok] * (rho * (i == j) + (1 - rho) / 3)
                    for ok, j in states) for _, i in states)
    return P, pi, labels


def marked_modes(rho):
    P, pi, labels = marked(rho)
    stochastic(P, pi)
    stopped_record(P, pi, labels)
    for f in fair_signs(pi, labels):
        # g is E[sign | mark] in both gate sectors.
        g = mix(F(1, 4), f[:3], f[3:]) * 2
        equal(dot(pi, g), 0, "centered mark mode")
        equal(times_col(P, f), scale(rho, g), "one step to mark mode")
        equal(times_col(P, g), scale(rho, g), "mark eigenvector")
        equal(corr(pi, f, g), F(1, 2), "amplitude for all positive lags")
    return corr(pi, f, times_col(P, f))


def audit():
    print("PC-11821 | exact rational certificates, no input files")
    pi, labels = qutrit_born()
    print(f"Qutrit | orthogonal basis, nonzero commutator, pass s = {pi[0]}, exact return")
    equal(kernel(pi, 0), (pi,) * len(pi), "independent reference")
    # Every kernel identity is affine in r. The endpoints certify the
    # whole interval, including the transcendental target exp(-x).
    x = DT_OVER_THERMAL
    a0 = exponential(pi, labels, F(0))
    exponential(pi, labels, 1 - pi[0])
    a1 = exponential(pi, labels, RHO)
    equal((a0, a1), (x, 1), "continuous-time alpha values")
    require(0 < x and 0 < 1 - x < 1 / (1 + x) < 1 - pi[0], "exponential bracket")
    print("Discrete | P f = r f for both outcomes; row 00 = pi; S_m = s^m before mirror loss")
    print(f"1-x = {1-x} < exp(-x) < {1/(1+x)} < 1-s = {1-pi[0]}")
    print("Same first-exit records at fixed spacing: alpha = 0 vs 1")
    print(f"Poisson extension | same first-exit records at every spacing: alpha = {a0} vs {a1}")
    require(times_col(X, times_col(Z, START)) != times_col(Z, times_col(X, START)),
            "commuting analyzers")
    equal(born(PLUS_X), (F(1, 2), F(1, 4)), "Born sequential probabilities")
    print("X then Z on Z+ | pass 1/4, exit at A 1/2, exit at B 1/4, state restored on pass")

    # All kernel equalities used in marked_modes are affine in rho.
    # The endpoint certificates cover [0,1] by convexity/interpolation.
    for rho in (F(0), F(1), RHO):
        equal(marked_modes(rho), rho / 2, "lag one")
    print("Marked process | identical stopped law for all rho; C(k) = rho^k/2 for k >= 1")
    # Integrate 1/x on [rho,1]: 1-rho < -ln(rho) < (1-rho)/rho.
    # This yields strict rational lower and upper bounds on the tail time.
    require(0 < RHO < 1, "log interval domain")
    upper = DT_OVER_THERMAL / (1 - RHO)
    lower = upper * RHO
    equal((lower, upper), (F(99999, 100000), 1), "tail interval")
    print(f"rho = {RHO} | {lower} < alpha_tail < {upper}")
    # At rho = L/(L+1), alpha_int = L*dt/(2*thermal), unbounded.
    L = 200000
    rho = F(L, L + 1)
    equal(DT_OVER_THERMAL * marked_modes(rho) / (1 - rho), 1, "integrated time")
    print(f"rho = {rho} | alpha_int = 1 (positive-lag sum times dt/thermal)")
    print("Both alpha_int and alpha_tail are unbounded as rho -> 1")


class ControlRejected(AssertionError):
    """Only the designated false claim may fail in each negative control."""


def false_claim(actual, expected, name):
    if actual != expected:
        raise ControlRejected(f"{name}: got {actual}, expected {expected}")


def negative(name):
    if name == "commuting":
        false_claim(born(PLUS_Z)[1], F(1, 4), "commuting Z,Z has X,Z pass probability")
    elif name == "equal-correlation":
        pi, labels = qutrit_born()
        f = tuple(a for a, _ in labels)
        false_claim(corr(pi, f, times_col(kernel(pi, RHO), f)) / corr(pi, f, f),
                    0, "geometric survival implies zero lag-one correlation")
    elif name == "unit-amplitude":
        false_claim(marked_modes(RHO), RHO, "marked tail has unit amplitude")
    elif name == "sticky-pass":
        pi, labels = qutrit_born()
        # Copying the whole outcome pair also preserves the ACF. Unlike
        # the witness, this process makes the pass itself persistent.
        sticky = tuple(mix(RHO, tuple(int(i == j) for j in range(len(pi))), pi)
                       for i in range(len(pi)))
        stochastic(sticky, pi)
        for f in zip(*labels):
            equal(times_col(sticky, f), scale(RHO, f), "control correlation")
        false_claim(sticky[0][0], pi[0], "same autocorrelation forces same survival")
    else:
        raise ValueError(name)


def main():
    names = ("commuting", "equal-correlation", "unit-amplitude", "sticky-pass")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--negative-control", choices=names)
    args = parser.parse_args()
    if args.negative_control:
        negative(args.negative_control)
        return 0
    audit()
    for name in names:
        try:
            negative(name)
        except ControlRejected as failure:
            print(f"REJECTED [{name}] {failure}")
        else:
            raise AssertionError(f"negative control passed: {name}")
    print("RESULT: CHALLENGE CONFIRMED")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AssertionError as error:
        print(f"FAIL: {error}", file=sys.stderr)
        sys.exit(1)
