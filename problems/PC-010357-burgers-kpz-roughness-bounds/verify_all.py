#!/usr/bin/env python3
"""Exact checks for PC-10357. The stochastic estimates still need human review."""
from fractions import Fraction as F
from itertools import product
import sys


class CheckFailure(Exception):
    pass


def require(condition, message):
    if not condition:
        raise CheckFailure(message)


def reject(label, test, expected):
    try:
        test()
    except CheckFailure as error:
        require(str(error) == expected, "Unexpected negative-control failure")
        print(f"PASS negative control — {label} rejected ({error})")
    else:
        raise CheckFailure(f"Negative control accepted — {label}")


def polynomial(d, j, x):
    return x * (d / 2 + F(2, 3) + j / 6 - x) - d / 4


def powers(d, j, x, a, b, p):
    """Assemble (21) starting from the volume, scale and moment factors."""
    noise = (1 + F(3, 4) * d - d) / 2
    tilt = 1 + 2 * (F(2, 3) - 1)
    curvature = 2 * a + F(2, 3) - 2
    fine = b * F(2, 3) + (a - b) * d / p
    # (r/m)^(d/2) times m^x times (m/U)^(j/2), U=m^(4/3)
    middle = (a - b) * d / 2 + b * x + (b - b * F(4, 3)) * j / 2
    coarse = a * x
    return noise, tilt, curvature, fine, middle, coarse


def identities():
    # Each residual has degree at most two in each independent variable.
    # A product of three distinct nodes per variable is unisolvent.
    nodes = (F(-2), F(1, 3), F(7, 4))
    for d, j, x in product(nodes, repeat=3):
        a, b = F(3, 4), 3*x/2
        gap = x - powers(d, j, x, a, b, F(100))[4]
        require(gap == F(3, 2)*polynomial(d, j, x), "quadratic gap")
        require(polynomial(d, j, F(1, 3)) == (4+2*j-3*d)/36, "left endpoint")
        require(polynomial(d, j, F(1, 2)) == (1+j)/12, "right endpoint")
        # Project for time T and in case A multiply by T/R.
        shell_square = F(4, 3) + j*(F(4, 3)-1) - d
        require(shell_square/2 == (4+j)/6-d/2, "lower exponent")
    # d=2, j=0. P(x)=0 is (6x-5)^2=7.
    for x in nodes:
        require((6*x-5)**2-7 == -36*polynomial(F(2), F(0), x), "2D root")
    require(polynomial(F(2), F(1), F(1, 3)) == 0, "2D time-average root")
    print("PASS polynomial identities by rational interpolation, including both 2D roots")


def root_interval(d, j):
    lo, hi = F(1, 3), F(1, 2)
    require(polynomial(d, j, lo) <= 0 < polynomial(d, j, hi), "root bracket")
    for _ in range(56):
        mid = (lo + hi)/2
        if polynomial(d, j, mid) > 0:
            hi = mid
        else:
            lo = mid
    return lo, hi


def check_induction(d, j, x, a, b, p):
    require(F(3, 4) < a < 1 and 0 < b < a, "scale ordering")
    require(x+j/2-d/2 < 0, "dyadic sum")
    require(p > 3*d/2, "moment choice")
    labels = ("fresh noise", "local slope", "curvature", "fine scales",
              "middle scales", "coarse scales")
    for label, power in zip(labels, powers(d, j, x, a, b, p)):
        require(power < x, label)


def certificate(d, j, x):
    gap = F(3, 2)*polynomial(d, j, x)
    require(gap > 0, "nonpositive gap")
    eta = min(F(1, 100), gap/(4*(d+1)))
    a, b = F(3, 4)+eta, 3*x/2-eta
    p = 2
    while (a-b)*d/p >= x-2*b/3 or p <= 3*d/2:
        p *= 2
    check_induction(d, j, x, a, b, p)


def decimal_floor(x, places):
    scale = 10**places
    n = x.numerator * scale // x.denominator
    return f"{n // scale}.{n % scale:0{places}d}"


def test_induction():
    count = 0
    for dimension in list(range(2, 65)) + [100, 512, 1000, 10**6]:
        for branch in [0, 1]:
            d, j = F(dimension), F(branch)
            lo, hi = root_interval(d, j)
            require(hi-lo < F(1, 10**16), "root precision")
            for weight in [F(1, 2), F(1, 100), F(1, 10**6), F(1, 10**9)]:
                x = hi + weight*(F(1, 2)-hi)
                certificate(d, j, x)
                count += 1
            if dimension == 2:
                require(decimal_floor(lo, 10) == decimal_floor(hi, 10), "digits")
                print(f"PASS d=2 j={branch} lower {(4+j)/6-d/2}, "
                      f"upper {decimal_floor(lo, 10)}... (truncated)")
    print(f"PASS {count} strict rational induction certificates for all six terms of (21)")
    reject("induction certificate targeting 0.39 under D in 2D",
           lambda: check_induction(F(2), F(0), F(39, 100),
                                   F(751, 1000), F(584, 1000), 10**5),
           "middle scales")


def shells():
    # Rational surrogate for the cutoff, with the same support and plateau.
    def cutoff(z):
        return min(F(1), max(F(0), 2-z))

    tests = 0
    for R in (8, 16, 32, 64, 128):
        for m in (1, 2):
            for n in range(0, 8*R+1):
                k = F(n, 4*R)
                total = 0
                s = m
                while s <= R//4:
                    coeff = cutoff(s*k)-cutoff(2*s*k)
                    if coeff:
                        require((1 <= s*k < 2) or (1 <= 2*s*k < 2), "band support")
                        require(2*s < R and k >= F(2, R), "uses current shell")
                    total += coeff
                    s *= 2
                require(total == cutoff(m*k)-cutoff(R*k/2), "telescoping cutoff")
                tests += 1
    print(f"PASS {tests} exact filter decompositions including shell boundaries")


def tilt_and_differences():
    # Rational square-completion identity for the unwrapped heat kernel.
    for nu, t, v, y in product([F(1, 13), F(1)], [F(7, 2), F(1, 3)],
                               [F(-3), F(0), F(4, 5)], [F(-1), F(2, 3)]):
        beta = 1/(2*nu)
        tilted = -y*y/(4*nu*t) + beta*v*y
        require(tilted == -(y-t*v)**2/(4*nu*t)+beta*t*v*v/2, "tilt shift")
    # Exhaust all profiles on the 4-cycle for a small integer alphabet.
    # Stop at scale 4, where the first difference vanishes exactly.
    for z in product(range(-2, 3), repeat=4):
        for start in range(4):
            for direction in (-1, 1):
                def value(n):
                    return z[(start+direction*n) % 4]
                error = F(0)
                for step in (1, 2):
                    second = value(2*step) + value(0) - 2*value(step)
                    error += F(max(-second, 0), 2*step)
                require(max(value(1)-value(0), 0) <= error, "one-sided telescoping")
    print("PASS heat kernel tilt and 5000 signed one-sided difference estimates")


def projection(t, q, volume, response):
    # Midpoints of equally long lag cells. The triangle weight integrates
    # the correlation with W(T) of the time average exactly for a step response.
    n = len(response)
    dt = t/n
    noise_var = q*t/volume
    cov_end = q/volume * sum(response)*dt
    cov_mean = q/volume * sum(
        g*(t-(i+F(1, 2))*dt)*dt/t for i, g in enumerate(response))
    require(volume*cov_end**2/noise_var >= q*t/4, "terminal projection")
    require(volume*cov_mean**2/noise_var >= q*t/16, "averaged projection")
    return volume*cov_end**2/noise_var, volume*cov_mean**2/noise_var


def test_projection():
    t, q, volume = F(13, 7), F(5, 11), F(17)
    half = F(1, 2)
    pair = projection(t, q, volume, [half]*7)
    require(pair == (q*t/4, q*t/16), "sharp projection constants")
    for response in product([half, F(3, 4), F(1)], repeat=6):
        projection(t, q, volume, response)
    print("PASS 729 step responses and sharp projection factors 1/4 and 1/16")
    reject("late-only response of the same integral",
           lambda: projection(t, q, volume, [F(0), F(1)]), "averaged projection")


def main():
    if sys.flags.optimize:
        raise SystemExit("Run without -O or -OO")
    identities()
    test_induction()
    shells()
    tilt_and_differences()
    test_projection()
    print("All exact checks passed. Analytic KPZ estimates require expert review.")


if __name__ == "__main__":
    main()

