#!/usr/bin/env python3
"""Exact checks for the PC-12691 challenge. Standard library only, one thread, offline.

Every assertion compares rational enclosures [lo, hi]. Floats are used only for display.

Notation: k = target reflectivity, S = N_S, B = N_B, M = number of mode pairs.
  E_cl = k S / (4 B)   coherent-state exponent, bright-noise limit used by the card
  E_pair = 2 E_cl      the card's 3 dB ceiling
  E_max  = 4 E_cl      the card's 6 dB target
  raw(P, M) = -ln(P) / M   the card's measured quantity
"""
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise SystemExit("Run without -O: the checks are assertions.")

SCALE = 10 ** 60
TINY = F(1, 10 ** 45)


def down(x):
    return F(x.numerator * SCALE // x.denominator, SCALE)


def up(x):
    return -down(-x)


def exp_box(x):
    """Enclosure of e**x for rational 0 <= x < 200. Lower and upper sums are rounded apart."""
    x = F(x)
    assert 0 <= x < 200
    t_lo, t_hi, lo, hi, n = F(1), F(1), F(1), F(1), 0
    while n < 2 * x + 2 or t_hi > TINY:
        n += 1
        t_lo, t_hi = down(t_lo * x / n), up(t_hi * x / n)
        lo, hi = lo + t_lo, hi + t_hi
    return lo, hi + 2 * t_hi               # later terms at least halve each time


def ln_box(x):
    """Enclosure of ln(x) for rational x >= 1, by halving and the atanh series."""
    x = F(x)
    assert x >= 1
    halvings = 0
    while x > 2:
        x, halvings = x / 2, halvings + 1

    def small(v):                          # ln v = 2 sum z^(2n+1)/(2n+1), 0 <= z <= 1/3
        z_lo, z_hi = down((v - 1) / (v + 1)), up((v - 1) / (v + 1))
        p_lo, p_hi, lo, hi, n = z_lo, z_hi, F(0), F(0), 0
        while p_hi > TINY:
            lo, hi = lo + down(2 * p_lo / (2 * n + 1)), hi + up(2 * p_hi / (2 * n + 1))
            p_lo, p_hi, n = down(p_lo * z_lo ** 2), up(p_hi * z_hi ** 2), n + 1
        return lo, hi + 4 * p_hi           # geometric tail with ratio <= 1/9 + rounding

    a, b = small(x), small(F(2))
    return a[0] + halvings * b[0], a[1] + halvings * b[1]


def sqrt_box(x):
    n = x.numerator * SCALE * SCALE // x.denominator
    r = isqrt(n)
    return F(r, SCALE), F(r + 1, SCALE)


def pi_box():
    """Machin: pi = 16 atan(1/5) - 4 atan(1/239)."""
    def atan_inv(q):
        total, n, sign = F(0), 0, 1
        while F(1, q ** (2 * n + 1)) > TINY:
            total += F(sign, (2 * n + 1) * q ** (2 * n + 1))
            n, sign = n + 1, -sign
        e = F(1, q ** (2 * n + 1))
        return total - e, total + e
    a, b = atan_inv(5), atan_inv(239)
    return 16 * a[0] - 4 * b[1], 16 * a[1] - 4 * b[0]


PI = pi_box()


def homodyne_error(y):
    """Enclosure of erfc(sqrt(y))/2, from erf(sqrt y) = 2 sqrt(y/pi) sum (-y)^n/(n!(2n+1))."""
    y = F(y)
    total, term, n = F(0), F(1), 0
    while n <= y or abs(term) > TINY:
        total += term / (2 * n + 1)
        n += 1
        term = term * -y / n
    tail = abs(term)                       # alternating with decreasing terms
    lo, hi = total - tail, total + tail
    assert lo > 0
    r_lo, r_hi = sqrt_box(4 * y / PI[1])[0], sqrt_box(4 * y / PI[0])[1]
    return (1 - r_hi * hi) / 2, (1 - r_lo * lo) / 2


def raw(p_box, M):
    """Enclosure of -ln(P)/M."""
    return ln_box(1 / p_box[1])[0] / M, ln_box(1 / p_box[0])[1] / M


def show(box, digits=6):
    return f"{float((box[0] + box[1]) / 2):.{digits}g}"


def self_test():
    lo, hi = ln_box(2)
    assert lo < F("0.6931471805599453094172321214581765680755001343602552") < hi
    lo, hi = exp_box(1)
    assert lo < F("2.7182818284590452353602874713526624977572470936999596") < hi
    lo, hi = homodyne_error(1)             # reference value truncated to 36 decimals
    ref = F("0.157299207050285130658779364917390740") / 2
    assert ref < hi and lo < ref + F(1, 10 ** 36) and hi - lo < F(1, 10 ** 40)
    print("[self-test] ln 2, e and erfc(1) lie in their enclosures")


HALF = (F(1, 2), F(1, 2))


class Radar:
    def __init__(self, name, k, S, B):
        self.name, self.k, self.S, self.B = name, F(k), F(S), F(B)
        self.E_cl = self.k * self.S / (4 * self.B)
        self.E_pair, self.E_max = 2 * self.E_cl, 4 * self.E_cl
        # M coherent pulses, homodyne: means 0 and sqrt(M k S), quadrature variance
        # (2B+1)/4 (Tan et al. 2008, p. 3). Midpoint threshold: P = erfc(sqrt(y))/2.
        self.E_hom = self.k * self.S / (4 * self.B + 2)     # y = M * E_hom


def check_blind(radar, M_max, M_pair):
    """The receiver ignores all data and guesses: P = 1/2 at every M."""
    ln2 = ln_box(2)
    for M, bar, label in ((M_max, radar.E_max, "6 dB target"),
                          (M_pair, radar.E_pair, "3 dB ceiling")):
        assert raw(HALF, M)[0] > bar                        # passes
        assert raw(HALF, M + 1)[1] < bar                    # negative control: next M fails
        ratio = (raw(HALF, M)[0] / radar.E_cl, raw(HALF, M)[1] / radar.E_cl)
        print(f"  blind guess, M = {M}: raw/E_cl = {show(ratio)}  exceeds the {label};"
              f" M = {M + 1} does not")
    assert ln2[0] / radar.E_max < M_max + 1 and M_max < ln2[1] / radar.E_max


def check_coherent(radar, M, M_fail):
    y = M * radar.E_hom
    P = homodyne_error(y)
    r = raw(P, M)
    assert r[0] > radar.E_pair                              # classical radar passes 3 dB
    # It respects Tan et al. Eq. (13): 4P(1-P) >= exp(-2 M E_exact), and E_exact > E_hom.
    assert 4 * P[0] * (1 - P[0]) >= 1 / exp_box(2 * y)[0]
    # Its true asymptotic exponent is below even the coherent-state optimum.
    assert radar.E_hom < radar.E_cl < radar.E_pair
    print(f"  coherent radar + homodyne, M = {M}: P = {show(P)}, raw/E_cl = "
          f"{show((r[0] / radar.E_cl, r[1] / radar.E_cl))}  exceeds the 3 dB ceiling")
    print(f"    its asymptotic exponent is {float(radar.E_hom / radar.E_cl):.6f} E_cl")
    r2 = raw(homodyne_error(M_fail * radar.E_hom), M_fail)
    assert r2[1] < radar.E_pair                             # negative control
    print(f"    negative control, M = {M_fail}: raw/E_cl = "
          f"{show((r2[0] / radar.E_cl, r2[1] / radar.E_cl))}, no longer passes")


def check_crossover():
    """Bright-noise limit: raw > 2 E_cl iff P(y) < exp(-2y), with y = M E_cl.

    -ln P(y) - 2y is concave and positive at 0, so it has a single zero.
    """
    a, b = F("1.7297"), F("1.7299")
    Pa, Pb = homodyne_error(a), homodyne_error(b)
    assert Pa[1] < 1 / exp_box(2 * a)[1]
    assert Pb[0] > 1 / exp_box(2 * b)[0]
    assert F("0.0314") < Pb[0] and Pa[1] < F("0.0315")
    print(f"[bright-noise limit] coherent radar passes the 3 dB test until M E_cl = "
          f"{float(a)}..{float(b)}, where P = {show(Pb, 4)}..{show(Pa, 4)}")


def check_repair(radar, M):
    """Block Chernoff information per pair, (1/M) max_s -ln sum_y p0^s p1^(1-s)."""
    # Blind guess: p0 = p1 = (1/2, 1/2). The overlap is 1 for each s, so the exponent is 0.
    p0 = p1 = (F(1, 2), F(1, 2))
    assert p0 == p1 and sum(p0) == 1
    # Coherent homodyne record: equal-variance Gaussians. d^2/(8 var) equals y exactly.
    d2, var = M * radar.k * radar.S, (2 * radar.B + 1) / 4
    assert d2 / (8 * var) / M == radar.E_hom < radar.E_pair
    # Positive control (toy record): no click with probability 1 or exp(-n), n = 3 M E_cl.
    # At s = 1/100 the overlap is exp(-(99/100) n), so the exponent is at least 2.97 E_cl.
    n = 3 * M * radar.E_cl
    assert F(99, 100) * n / M > radar.E_pair
    print(f"[repaired test] blind guess -> 0; coherent homodyne -> "
          f"{float(radar.E_hom / radar.E_cl):.6f} E_cl; both fail the 3 dB test")
    print("  positive control: a toy record with true exponent 3 E_cl passes")


def main():
    self_test()
    assouly = Radar("Assouly et al. 2023", "0.0302", "0.0353", "10.8")
    print(f"[{assouly.name}] k=0.0302 N_S=0.0353 N_B=10.8  E_cl={float(assouly.E_cl):.6e}")
    check_blind(assouly, 7022, 14044)
    r = raw(HALF, 7000)
    assert r[0] > 4 * assouly.E_cl
    print(f"  quoted example, M = 7000: raw/E_cl = "
          f"{show((r[0] / assouly.E_cl, r[1] / assouly.E_cl))}")
    check_coherent(assouly, 50_000, 70_000)
    tan = Radar("Tan et al. 2008, Fig. 1", "0.01", "0.01", "20")
    print(f"[{tan.name}] k=0.01 N_S=0.01 N_B=20  E_cl={float(tan.E_cl):.6e}")
    check_blind(tan, 138_629, 277_258)
    check_crossover()
    check_repair(assouly, 50_000)
    print("PASS")


if __name__ == "__main__":
    main()
