"""Offline reproduction of the two-pixel PC-6810 resource comparison."""

import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

from cmath import exp
from fractions import Fraction as F
from math import isclose, sqrt


ETA = F(9, 10)
M = 15
D = 1 - ETA**M
Q = D / (1 - ETA)


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def close(actual, expected, tol=2e-12):
    require(isclose(actual, float(expected), abs_tol=tol, rel_tol=tol),
            f"{actual} differs from {float(expected)}")


def exact_check():
    # For k >= K, eta*(2/k+1/k^2)*(1-eta^k) < 1-eta proves R(k+1)<R(k).
    K = 19
    tail = ETA * (F(2, K) + F(1, K**2))
    require(tail < 1 - ETA, "tail comparison failed")
    ratios = {k: k**2 * ETA**k / (1 - ETA**k) for k in range(1, K + 1)}
    winners = [k for k in ratios if ratios[k] == max(ratios.values())]
    require(winners == [M], "wrong optimum")
    bound = D * ratios[M]
    require(bound == M**2 * ETA**M, "uniform pass count does not attain bound")

    # Per electron, incoming symmetric amplitude squared is u_j.
    # Factor i*r/(2*sqrt(2)) out of the final antisymmetric derivative.
    # Each injection contributes a rational term to what remains.
    norm2 = F(1)
    derivative_terms = []
    for j in range(1, M + 1):
        u = ETA**(M - j) / 2
        require(0 < u < norm2, "infeasible rotation")
        # At exit this term has r^(M-j) from injection and r^(M-j)
        # from the remaining passes, after the common factor is removed.
        derivative_terms.append(ETA**(M - j))
        norm2 -= (1 - ETA) * u
    require(2 * (1 - norm2) == D, "total damage changed")
    require(sum(derivative_terms) == Q, "incorrect derivative sum")
    p = ETA / 4
    dp = ETA * Q / 4
    achieved = 2 * (2 * dp**2 / p)
    require(achieved == ETA * Q**2 and achieved > bound, "no strict gap")
    require(46 < bound < 47 and 56 < achieved < 57, "separation failed")
    print("PC-6810 | local phase difference | equal transmission 9/10")
    print(f"Budget per pixel = {D / 2} = {float(D / 2):.16f}")
    print(f"Tail k >= {K}: {tail} < {1 - ETA}. R decreases strictly.")
    print(f"Unique maximum over k = 1,...,{K}: k = {winners[0]}")
    print(f"All paths through specimen, optimum FI = {bound} = {float(bound):.12f}")
    print(f"One bypass mode, achieved FI = {achieved} = {float(achieved):.12f}")
    print(f"Relative gain over restricted optimum = {float(achieved/bound-1):.8%}")
    print(f"Local MSE: restricted optimum {float(1/bound):.12f}, "
          f"bypass example {float(1/achieved):.12f}")
    return bound, achieved


def fixed_rotations():
    """Design real rotations on symmetric and bypass modes at zero phase."""
    r = sqrt(ETA)
    s, b = 0.0, 1.0
    rotations = []
    for j in range(1, M + 1):
        power = s*s + b*b
        target = r**(M-j) / sqrt(2)
        other = sqrt(power - target**2)
        cosine = (s*target + b*other) / power
        sine = (b*target - s*other) / power
        close(cosine**2 + sine**2, 1)
        rotations.append((cosine, sine))
        s, b = r * target, other
    return rotations


def propagate(rotations, delta, mean):
    """Propagate unnormalized surviving amplitudes. Never retune at offsets."""
    r, h = sqrt(ETA), 1 / sqrt(2)
    s, a, b = (0j, 0j, 1+0j) if rotations else (1+0j, 0j, 0j)
    damage = [0.0, 0.0]
    for co, si in rotations or [(1, 0)] * M:
        s, b = co*s + si*b, -si*s + co*b
        left, right = h*(s+a), h*(s-a)
        damage[0] += (1 - r*r)*abs(left)**2
        damage[1] += (1 - r*r)*abs(right)**2
        left *= r*exp(1j*(mean + delta/2))
        right *= r*exp(1j*(mean - delta/2))
        s, a = h*(left+right), h*(left-right)
    p = [abs(s-1j*a)**2/2, abs(s+1j*a)**2/2, abs(b)**2, sum(damage)]
    close(sum(p), 1)
    return p, damage


def simulate(rotations, count, target, score):
    p, damage = propagate(rotations, 0, 0)
    for per_pixel in damage:
        close(count * per_pixel, D / 2)
    for step in (1e-5, 1e-6):
        def derivative(x, y):
            plus = propagate(rotations, x, y)[0]
            minus = propagate(rotations, -x, -y)[0]
            return [(u-v)/(2*step) for u, v in zip(plus, minus)]

        slopes = derivative(step, 0)
        common = derivative(0, step)
        for value in common:
            close(value, 0, 1e-8)
        fi = count * sum(v*v/prob for v, prob in zip(slopes, p) if prob > 0)
        close(fi, target, 2e-8)
        close(slopes[0] / p[0], score, 2e-8)
        close(slopes[1] / p[1], -score, 2e-8)
    label = "bypass" if rotations else "uniform"
    print(f"Fixed-control simulation, {label}: FI {fi:.7f}, "
          f"damage ({count*damage[0]:.9f}, {count*damage[1]:.9f})")


if __name__ == "__main__":
    restricted, example = exact_check()
    simulate([], 1, restricted, M)
    simulate(fixed_rotations(), 2, example, Q)
    print("PASS | exact separation, equal pixel budgets and numerical replay")
