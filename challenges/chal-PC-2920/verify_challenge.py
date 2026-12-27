"""Check the PC-2920 counterexample offline with integer and rational arithmetic.

Run with python3 -I -B -S verify_challenge.py. No sampling or worker threads.
The continuum argument is in challenge.md. The Fock test independently expands
each input sector at equal half transmission and one nonzero delay.
"""

import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

from fractions import Fraction as Q
from math import comb, factorial, prod


def require(condition, what):
    if not condition:
        raise ArithmeticError(what)


def phase(n):
    return (-1) ** (n * (n - 1) // 2)


def times(z, w):
    """Multiply Gaussian integers."""
    a, b = z
    c, d = w
    return a * c - b * d, a * d + b * c


def times_i_power(z, k):
    return times(z, [(1, 0), (0, 1), (-1, 0), (0, -1)][k % 4])


def norm_sq(z):
    return z[0] ** 2 + z[1] ** 2


def det2(a):
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def check_entanglement():
    # One photon in each arm, rows and columns indexed by frequency.
    # Equal launch amplitudes leave just the bin-1 phase, up to a common factor.
    amplitudes = [[phase((j == 1) + (k == 1)) for k in (1, 2)] for j in (1, 2)]
    det = det2(amplitudes)
    require(det == -2 and det2([[1, 1], [1, 1]]) == 0, "entanglement minor")
    print(f"Local one-photon sectors, Kerr coefficient matrix {amplitudes}")
    print(f"Determinants after removing the common scalar: Kerr {det}, coherent 0")


def count_law(n, w, den, kerr):
    """Resolve all loss modes, then trace them out, conditional on n input photons.

    w/den = exp(i*j*x). At equal half transmission, multiply the normalized
    single-photon creation polynomial by sqrt(8)*den. Its signal term is
    w*(plus+minus)+sqrt(2)*den*lost_s, and its reference term is
    i*den*(plus-minus)+sqrt(2)*den*lost_r. Loss precedes the signal phase.
    Expand the nth power by paths through the two arms. Keep the sqrt(2)
    factors for loss outside the amplitude sum. Input normalization is 1/sqrt(n!).
    """
    law = {}
    for ls in range(n + 1):
        for lr in range(n - ls + 1):
            m = n - ls - lr
            for p in range(m + 1):
                q = m - p
                re = im = 0
                # a and b are signal contributions to the plus and minus ports.
                for a in range(p + 1):
                    for b in range(q + 1):
                        s = a + b + ls
                        paths = (comb(n, s) * comb(s, ls) * comb(n - s, lr)
                                 * comb(a + b, a) * comb(m - a - b, p - a))
                        factor = paths * (-1) ** (q - b) * den ** (n - a - b)
                        if kerr:
                            factor *= phase(n)
                        z = times_i_power((factor, 0), m - a - b)
                        for _ in range(a + b):
                            z = times(z, w)
                        re += z[0]
                        im += z[1]
                # Convert creation monomials to normalized Fock vectors.
                mult = prod(factorial(k) for k in (p, q, ls, lr))
                prob = Q(norm_sq((re, im)) * 2 ** (ls + lr) * mult,
                         factorial(n) * (8 * den**2) ** n)
                law[p, q] = law.get((p, q), Q(0)) + prob
    return law


def check_fock():
    # x = 2 atan(1/10) < 1/4. This gives exact rational phases in both bins.
    unit = (99, 20)
    for j, w in [(1, unit), (2, times(unit, unit))]:
        den = 101**j
        require(norm_sq(w) == den**2, "unit phase")
        y = Q(w[1], den)
        total = 0
        for n in range(11):
            original = count_law(n, w, den, False)
            changed = count_law(n, w, den, j == 1)
            require(original == changed, "count laws disagree")
            require(sum(original.values()) == 1, "normalization")
            for (p, q), prob in original.items():
                # Coherent thinning probabilities conditional on the input total.
                pred = (comb(n, p) * comb(n - p, q)
                        * ((1 + y) / 4) ** p * ((1 - y) / 4) ** q
                        * Q(1, 2) ** (n - p - q))
                require(prob == pred, "multinomial formula")
                total += 1
        print(f"Bin {j}, sin(j*x) = {y}, input n = 0..10: {total} probabilities agree exactly")
    print("These finite checks include zero detections. The proof covers every photon number.")


def check_risk():
    # E[D_j]/s = sin(j*x) and Var(D_j) = v. The two D_j are independent.
    weights = ((Q(1, 3), Q(1, 3)), (Q(1, 5), Q(2, 5)))
    slopes = [sum(j * a for j, a in enumerate(row, 1)) for row in weights]
    coeff = [sum(a*a for a in row) for row in weights]
    require(slopes == [1, 1], "unit slopes")
    require(coeff == [Q(2, 9), Q(1, 5)], "variances")
    # At x = 0, eta = 1/2, the four output means are 1/2 each.
    # Add the Poisson score contributions before and after pooling by port.
    slopes_by_bin = [Q(1, 2), Q(2, 2)]
    resolved = 2 * sum(b*b / Q(1, 2) for b in slopes_by_bin)
    pooled = 2 * sum(slopes_by_bin)**2 / (2 * Q(1, 2))
    require(pooled * coeff[0] == resolved * coeff[1] == 1, "local efficiency")
    print(f"Poisson information at zero and half loss: pooled {pooled}, resolved {resolved}")
    print(f"Slopes at zero: A {slopes[0]}, B {slopes[1]}")
    print(f"MSE at x = 0, eta = 1/2, either source: A {coeff[0]}, B {coeff[1]}")
    # v/s^2 = 1/2 + 1/(4*eta) decreases with positive eta.
    eta_max = Q(3, 4)
    floor = Q(1, 2) + 1 / (4 * eta_max)
    gap = (coeff[0] - coeff[1]) * floor
    # |sin(j*x)-j*x| <= |j*x|^3/6. Discard A's nonnegative squared bias.
    radius = Q(1, 4)
    bias = sum(abs(a) * j**3 for j, a in enumerate(weights[1], 1)) * radius**3 / 6
    lower = gap - bias**2
    require(gap == Q(1, 54) and bias == Q(17, 1920), "uniform bounds")
    require(lower > Q(1, 60), "strict margin")
    print("Uniform domain: |x| <= 1/4, signal eta in [1/4, 3/4], reference eta = 1/2")
    print(f"Variance gap >= {gap}, absolute bias of B <= {bias}")
    print(f"Normalized MSE(A) - MSE(B) >= {lower} > 1/60")
    print("Same B on both count records: MSE difference = 0 for every x and eta")
    print("PASS")


if __name__ == "__main__":
    check_entanglement()
    check_fock()
    check_risk()
