"""Offline verification for PC-90930. Uses only the Python standard library."""
from fractions import Fraction as Q
from math import factorial


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def check_drift():
    # The tiny complex matrix calculation uses only exactly representable
    # dyadic values. Work with Gamma^* Gamma to avoid introducing sqrt(3).
    h = ((2, 0.5), (0.5, 2))
    damping = ((1, 0), (0, 3))
    r = range(2)
    require(h[0][1] == h[1][0] and h[0][0] > 0
            and h[0][0] * h[1][1] > h[0][1] ** 2, "h must be positive")
    require(damping[0][1] == damping[1][0] == 0
            and min(damping[0][0], damping[1][1]) > 0, "invalid damping")
    # K = Gamma^* Gamma / 2 + i h. The vacuum correlation for g=e1
    # is entry (1,1) of exp(-K t). K = z I + B.
    z = 1 + 2j
    B = [[damping[i][j] / 2 + 1j * h[i][j] - z * (i == j)
          for j in r] for i in r]
    require(all(sum(B[i][k] * B[k][j] for k in r) == 0
                for i in r for j in r), "B^2 is nonzero")
    weight = -B[0][0]
    require(weight == 0.5, "double pole vanished or changed")
    c = Q(weight.real)
    # Fourier transform with x = omega - 2. Twice the real part of
    # 1/(1-ix) + c/(1-ix)^2 has numerator 2(1+x^2)+2c(1-x^2).
    numerator = (2 + 2*c, 2 - 2*c)
    require(numerator == (3, 1), "spectral numerator mismatch")
    print("PC-90930 | two vacuum Lindblad modes | S = Z/2")
    print("h eigenvalues 3/2 and 5/2, Gamma^* Gamma = diag(1,3)")
    print("K = (1+2i) I + B, B^2 = 0, g^* B g = -1/2")
    print("alpha(t) = (1+t/2) exp(-(1+2i)t) for t >= 0")
    print("J(omega) = (3+x^2)/(1+x^2)^2 > 0, x = omega-2")
    print("Laplace pole -1-2i has order 2 and leading coefficient 1/2")
    return int(z.real), int(z.imag), c


def integrated_series(t, degree, a, b, c):
    """Integrate (t-u)(1+cu) Re exp(-(a+ib)u) through degree terms."""
    real, imag = 1, 0  # (-(a+ib))^k
    total = Q(0)
    for k in range(degree + 1):
        # Integral of (t-u)u^k from 0 to t is t^(k+2)/((k+1)(k+2)).
        total += Q(real * t**(k+2), factorial(k+2)) * (1 + c*t*(k+1)/(k+3))
        real, imag = -a*real + b*imag, -b*real - a*imag
    return total


def hankel_det(values):
    a, b, c, d, e = values
    return a*c*e + 2*b*c*d - a*d*d - b*b*e - c**3


def check_mode_count(a, b, c):
    # F = -log |coherence multiplier|. At H_sys=0 the Gaussian formula
    # in README.md gives F(t)=int_0^t (t-u) Re alpha(u) du.
    T, degree = 6, 96
    eps = Q(1, 10**8)
    tolerance = 2 * eps
    f = [integrated_series(t, degree, a, b, c) for t in range(T+1)]
    # Integral Taylor remainder on the real segment: |exp(-z u)| <= 1,
    # |z| <= a+b. The integrated positive weight is at most (1+cT)T^2/2.
    err = (1+c*T) * Q(T*T, 2) * Q(((a+b)*T)**(degree+1), factorial(degree+1))
    require(err < Q(1, 10**25), "coarse Taylor enclosure")
    require(max(f) + err < 2, "coherence lower bound failed")
    d = [f[i+2] - 2*f[i+1] + f[i] for i in range(5)]
    require(max(map(abs, d)) + 4*err < Q(1, 5), "large second difference")
    # With entries of modulus <= 1, each of the 6 determinant monomials
    # changes by at most 3 times the maximum entry error, by telescoping.
    det = hankel_det(d)
    det_err = 18 * 4 * err
    lo, hi = Q(-6350510, 10**11), Q(-6350509, 10**11)
    require(lo < det - det_err and det + det_err < hi, "determinant enclosure")
    print("Certified F(j) < 2 for j = 0,...,6, Taylor error < 1e-25")
    print("Second differences (display only):")
    print("  " + "  ".join(f"{float(x):.10f}" for x in d))
    print("-0.00006350510 < det Hankel < -0.00006350509")
    # The input |+> bounds the change of coherence magnitude by the full
    # diamond error. The log is 10-Lipschitz here since exp(-2) > 1/9.
    require(Q(1, 9) - tolerance > Q(1, 10), "log bound failed")
    entry_change = 4 * 10 * tolerance
    require(Q(1, 5) + entry_change < 1, "determinant sensitivity inapplicable")
    det_change = 18 * entry_change
    require(det_change == Q(144, 10**7) and det_change < -hi, "no rank gap")
    print("Maximum determinant change at diamond error 2e-8: 0.0000144")
    print("Zero or one mode would force determinant zero.")
    print("N_PM(2e-8) = 2 at T = 6 for this bath.")
    print("PASS | an admissible optimal realization lies outside the stated exponential form")


if __name__ == "__main__":
    check_mode_count(*check_drift())
