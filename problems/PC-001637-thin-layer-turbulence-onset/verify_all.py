#!/usr/bin/env python3
"""Exact finite checks for proof.md. No simulation, filesystem or network access."""
import os
import sys

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"
if not __debug__:
    raise SystemExit("Refusing optimized Python: rerun without -O or -OO.")

from fractions import Fraction as F
from itertools import product
from math import factorial


class CheckFailed(Exception):
    pass


def check(value, message):
    if not value:
        raise CheckFailed(message)


def negative_control(label, operation):
    try:
        operation()
    except CheckFailed as failure:
        print(f"PASS negative control: {label} rejected ({failure})")
    else:
        raise CheckFailed(f"negative control unexpectedly accepted: {label}")


# Complex numbers are pairs of rationals. Frequencies are real rational triples.
ZERO = (F(0), F(0))
I = (F(0), F(1))
ORIGIN = (F(0),)*3
VZERO = (ZERO,)*3


def plus(a, b):
    return (a[0]+b[0], a[1]+b[1])


def times(a, b):
    return (a[0]*b[0]-a[1]*b[1], a[1]*b[0]+a[0]*b[1])


def scale(a, factor):
    return (a[0]*factor, a[1]*factor)


def dot(a, b):
    result = ZERO
    for x, y in zip(a, b):
        result = plus(result, times(x, y))
    return result


def kdot(k, v):
    return tuple(sum(x*y[part] for x, y in zip(k, v)) for part in (0, 1))


def ksum(k, r):
    return tuple(x+y for x, y in zip(k, r))


def neg(k):
    return tuple(-x for x in k)


def sq(k):
    return sum(x*x for x in k)


def add_mode(field, k, v):
    new_value = tuple(plus(x, y) for x, y in zip(field.get(k, VZERO), v))
    if new_value == VZERO:
        field.pop(k, None)
    else:
        field[k] = new_value


def wave(field, k, v, sine=False):
    k = tuple(map(F, k))
    v = tuple(map(F, v))
    for sign in (-1, 1):
        phase = (F(0), F(-sign, 2)) if sine else (F(1, 2), F(0))
        add_mode(field, tuple(sign*x for x in k), tuple(scale(phase, y) for y in v))


def validate(field):
    for k, v in field.items():
        check(k != ORIGIN and kdot(k, v) == ZERO, "mean or divergence")
        check(field[neg(k)] == tuple((x, -y) for x, y in v), "reality")
        check(all(isinstance(z, F) for pair in v for z in pair), "inexact mode")


def advect(u, v):
    # Direct convolution followed by the Leray projection at each output.
    result = {}
    for p, a in u.items():
        for q, b in v.items():
            k = ksum(p, q)
            amp = times(I, kdot(q, a))
            c = tuple(times(amp, y) for y in b)
            if k == ORIGIN:
                check(c == VZERO, "mean advection")
                continue
            normal = kdot(k, c)
            projected = tuple(plus(y, scale(normal, -x/sq(k))) for x, y in zip(k, c))
            add_mode(result, k, projected)
    validate(result)
    return result


def energy(field):
    return sum(sum(sq(z) for z in v) for v in field.values())


def work(field, nonlinear, predicate):
    total = ZERO
    for k, v in field.items():
        if predicate(k):
            total = plus(total, dot(v, nonlinear.get(neg(k), VZERO)))
    check(total[1] == 0, "nonreal work")
    return -total[0]


def check_two_point(field, nonlinearity, factor=-2):
    # Compare every Fourier coefficient in displacement, using the eight
    # terms of the cubic increment independently of the advection code.
    lhs, rhs = {}, {}
    for p, a in field.items():
        for q, b in field.items():
            r = neg(ksum(p, q))
            if r not in field:
                continue
            bc = dot(b, field[r])
            for mask in product((0, 1), repeat=3):
                k = tuple(sum(s*x for s, x in zip(mask, coords))
                          for coords in zip(p, q, r))
                sign = (-1)**(3-sum(mask))
                term = times(I, times(kdot(k, a), bc))
                lhs[k] = plus(lhs.get(k, ZERO), scale(term, sign))
    for k, a in field.items():
        term = scale(dot(a, nonlinearity.get(neg(k), VZERO)), factor)
        for r in (k, neg(k)):
            rhs[r] = plus(rhs.get(r, ZERO), term)
    for k in lhs.keys() | rhs.keys():
        check(lhs.get(k, ZERO) == rhs.get(k, ZERO), "two-point divergence coefficient")
    check(any(k[2] == 0 and z != ZERO for k, z in lhs.items()), "vacuous mean-mode check")


def l1(field, weight=lambda k: F(1)):
    return sum(weight(k)*sum(abs(x)+abs(y) for x, y in v) for k, v in field.items())


def constants(phi, psi, theta, example):
    # Assume 0 <= nu <= 1 and scalar drag in [0,1] in these examples.
    # Here the cosines alone are the two independent forcing directions.
    M = F(128)
    d2 = theta**2/2
    grad = lambda k: sum(map(abs, k))
    lin = lambda k: 1+sq(k)
    check(max(energy(phi)/2, 2, l1(phi, grad)+l1(psi, grad)/3,
              l1(phi, lin)+l1(psi, lin)/3,
              (l1(advect(phi, psi))+l1(advect(psi, phi)))/3
              +l1(advect(psi, psi))/9) <= M, "M bound (1)")
    # Directly check (5) at two rational times.
    for s in (F(1, 11), F(2, 3)):
        v = {}
        for u, coefficient in ((phi, s), (psi, -s**3/3)):
            for k, a in u.items():
                add_mode(v, k, tuple(scale(x, coefficient) for x in a))
        residual = advect(v, v)
        for u, coefficient in ((psi, -s*s), (advect(phi, psi), s**4/3),
                               (advect(psi, phi), s**4/3), (advect(psi, psi), -s**6/9)):
            for k, a in u.items():
                add_mode(residual, k, tuple(scale(x, coefficient) for x in a))
        check(not residual, "reference residual (5)")
    t, K = F(1), F(1)
    while (2*M+1)*t > 1 or t**3 > d2/(144*M*M):
        t /= 2
    while 3*(1+2*M*t+2*M*M*t**3/3) > K*K*d2*t**6/144:
        K *= 2
    # Check (6) <= d² t^6/72 for all R >= 0 coefficient by coefficient
    # after multiplication by (1+R)^3. Use exp((2M+1)t) <= e < 3.
    margin = d2*t**6/72 - 3*2*M*M*t**9/9
    coeffs = [margin*x for x in (1, 3, 3, 1)]
    coeffs[0] -= 6*M*t/K**3
    for i in (0, 1):
        coeffs[i] -= 2*M*M*t**3/K**2
        coeffs[i+2] -= 3/K**2
    check(min(coeffs) >= 0, "relative energy certificate")
    check((d2*t**6/72)/(d2*t**6/36) == F(1, 2), "Markov factor")
    check((F(1, 2)**2)/36 == F(1, 144), "probability to power")
    if example:
        print(f"  sample certificate: M={M}, d^2={d2}, t={t}, K={K}")


def coupling(field, low, bound):
    check(sum(sq(v[0]) for k, v in field.items() if k in (low, neg(low))) >= bound,
          "insufficient transverse beat power")


def forcing_checks():
    last = None
    for theta, m in product((F(1, 5), F(1, 8), F(1, 25)), (F(1, 2), F(1), F(3))):
        p, q = (1, theta, m), (1, -theta, m)
        b, c = (0, 1, -theta/m), (1, 0, -1/m)
        phi = {}
        wave(phi, p, b)
        wave(phi, q, c)
        validate(phi)
        check(sq(p) == sq(q), "forcing radii")
        psi = advect(phi, phi)
        low = ksum(q, neg(p))
        expected = {}
        for k in (ksum(p, q), low):
            wave(expected, k, tuple(theta*x for x in c), True)
        check(psi == expected, "complete projected interaction")
        coupling(psi, low, theta**2/2)
        constants(phi, psi, theta, theta == F(1, 8) and m == 1)
        u = dict(phi)
        wave(u, low, (-1, 0, 0), True)
        nonlinear = advect(u, u)
        check(work(u, nonlinear, lambda k: k[2] == 0) == theta/2, "mean transfer")
        check(work(u, nonlinear, lambda k: True) == 0, "energy conservation")
        check_two_point(u, nonlinear)
        last = (u, nonlinear)
    print("PASS 9 same-shell 3D pairs, exact residuals, (1)-(6), full displacement identities")
    for theta in (F(1, 5), F(1, 8), F(1, 25)):
        narrow = {}
        wave(narrow, (1, 0, 0), (0, 1, 0))
        wave(narrow, (1, -theta, 0), (theta, 1, 0))
        validate(narrow)
        beat = advect(narrow, narrow)
        check(beat[0, -theta, 0][0] == (0, -theta**2/4), "narrow band amplitude")
    print("PASS 3 purely horizontal narrow-band interactions")
    null = {}
    wave(null, (1, theta, 0), (-theta, 1, 0))
    wave(null, (1, -theta, 0), (theta, 1, 0))
    validate(null)
    velocity = advect(null, null)
    check(not velocity, "same-circle horizontal cancellation")
    negative_control("purely 2D monochromatic pair",
                     lambda: coupling(velocity, (0, 2*theta, 0), theta**2/2))
    negative_control("reversed two-point sign", lambda: check_two_point(*last, factor=2))


def spectral_checks():
    for k, ratio in product((F(1, 128), F(1, 1024)), (4, 5, 8, 16)):
        a = k*ratio
        u = {}
        wave(u, (0, k, 0), (k, 0, 0))
        wave(u, (a, a, 0), (-a, a, 0), True)
        wave(u, (a, a-k, 0), (k-a, a, 0))
        validate(u)
        nonlinear = advect(u, u)
        check(work(u, nonlinear, lambda p: sq(p) <= k*k) == k*k*a*a*(2-k/a)/4,
              "thermal transfer identity")
        check(work(u, nonlinear, lambda p: True) == 0, "triad energy conservation")
        check_two_point(u, nonlinear)
    def exponent(m):
        return (m+3)/2 + min(F(0), m+1)
    check(exponent(F(-5, 3)) == 0 and exponent(F(0)) == F(3, 2)
          and exponent(F(1)) == 2, "spectral powers")
    print("PASS 8 sharpness triads, energy conservation, threshold and thermal exponents")


# Outward enclosures by exact rational endpoints; no floating point.
def fixed(x):
    return (F(x), F(x))


def add(x, y):
    return (x[0]+y[0], x[1]+y[1])


def sub(x, y):
    return (x[0]-y[1], x[1]-y[0])


def mul(x, y):
    candidates = [a*b for a in x for b in y]
    return (min(candidates), max(candidates))


def divide(x, y):
    check(y[0] > 0, "nonpositive denominator")
    return mul(x, (1/y[1], 1/y[0]))


def disk(x):
    check(0 <= x <= 4, "disk alternating series range")
    term = total = F(1)
    for j in range(1, 15):
        term *= -F(x)/(4*j*(j+1))
        total += term
    # Even partial sum is above, previous odd partial sum below.
    return (total-term, total)


def lag_check(a):
    x = a*a
    b1, b2 = disk(x), disk(4*x)
    den = sub(b1, b2)
    check(x/4 <= den[0] <= den[1] <= 3*x/8, "denominator (11)")

    def eliminate(u, v):
        return divide(sub(mul(b1, v), mul(b2, u)), den)

    def kernel(z):
        return eliminate(disk(z*x), disk(4*z*x))

    points = [F(j, 8) for j in range(9)]
    bounds = [kernel(z) for z in points]
    for j in range(8):
        check(bounds[j][0]-bounds[j+1][1] >= F(4, 9*8), "kernel slope")
    check(bounds[0][0] <= 1 <= bounds[0][1] and bounds[-1][0] <= 0 <= bounds[-1][1],
          "kernel endpoints")
    # Synthetic exact two-atom drag and unknown mean-shell work.
    atoms = ((F(1, 8), F(1, 7)), (F(1, 2), F(1, 11)))
    mass = sum(w for _, w in atoms)
    predicted = fixed(0)
    for z, weight in atoms:
        predicted = add(predicted, mul(fixed(weight), kernel(z)))
    for b in (F(-2), F(0), F(3, 4)):
        def observed(t):
            y = fixed(0)
            for z, weight in atoms:
                y = add(y, mul(fixed(weight), disk(t*z)))
            return sub(y, mul(fixed(b), disk(t)))
        y1, y2 = observed(x), observed(4*x)
        solved = eliminate(y1, y2)
        check(max(predicted[0], solved[0]) <= min(predicted[1], solved[1]),
              "forcing elimination")
        check(solved[1]-solved[0] < F(1, 10**19), "loose series enclosure")
        check(kernel(F(1, 2))[1]*mass < solved[0] <= solved[1] < mass, "sharp band bounds")
        if a == 1 and b == F(3, 4):
            negative_control("interchanged lag observations",
                             lambda: check(eliminate(y2, y1)[1] >= 0, "negative X_a"))


def octave_checks():
    # In powers of x=2^(-2/3), G^2 coefficient uses s_i^(-4/3)
    # times 4 s_j^2 / s_j^(2/3); H^2 uses s_i^(2/3) / s_j^(2/3).
    # x^3 = 1/4. Bound every nonnegative geometric tail using r > x.
    r = F(2, 3)
    check(r**3 > F(1, 4), "geometric majorant")
    bound = 4/(1-r*r) + 1/(1-r)
    check(bound == F(51, 5), "geometric column bound")
    for n in (2, 3, 5, 12, 32, 64):
        check(sum(r**i for i in range(2, n+1)) <= bound, "unshelled energy column")
        for j in range(1, n+12):
            tail_exp = 2*max(0, j-n)
            column = F(0)
            for i in range(2, n+1):
                if j >= i:
                    power = -2*i + 3*j - j
                    check(power-tail_exp >= 0 and power == 2*(j-i), "gradient exponent")
                    column += 4*r**(power-tail_exp)
                if j <= i:
                    power = i-j
                    check(tail_exp == 0, "complementary filter support")
                    column += r**power
            check(column <= bound, "geometric column including low-frequency tail")
    check(F(3, 2)*(1-F(1, 3)) == 1 and (1-F(2, 3))/2 == F(1, 6),
          "linear-response moment powers")
    print("PASS octave estimate (8a), geometric columns through N=64, powers in (8b)")


def kernel_checks():
    # Algebra for the global estimates, using x <= 4 and a^2 <= 1.
    check(F(1, 8)-F(4, 96) == F(1, 12), "derivative minimum")
    check((4*F(7, 8)*F(1, 12)-F(1, 8))/F(3, 8) == F(4, 9), "slope bound")
    # Independent disk coefficient using binomial angular moments.
    for j in range(16):
        from_angle = F(factorial(2*j), 4**j*factorial(j)**2)
        from_disk = from_angle/(j+1)/factorial(2*j)
        check(from_disk == F(1, 4**j*factorial(j)*factorial(j+1)), "disk coefficient")
    for a in (F(1), F(7, 8), F(1, 2), F(1, 8), F(1, 32)):
        lag_check(a)
    print("PASS disk constants, 5 lag pairs and 15 two-atom inversions by rational enclosure")


if __name__ == "__main__":
    forcing_checks()
    spectral_checks()
    octave_checks()
    kernel_checks()
    print("PASS all finite checks. No turbulence statistics or limiting hypotheses assumed verified.")
