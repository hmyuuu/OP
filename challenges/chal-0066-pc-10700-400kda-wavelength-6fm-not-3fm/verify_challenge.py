#!/usr/bin/env python3
"""Verifier for the PC-10700 challenge (Python 3 standard library only).

Every inequality is decided with exact rationals or outward-rounded rational
intervals. Floats are used only for printing.

Model: Pedalino et al., Nature (2026), doi:10.1038/s41586-025-09917-9, Methods,
Eqs. (2)-(9) (same equations in arXiv:2507.21211v1). V = 2|S1|/S0, with
  quantum    z_coh = phi0 sin(pi xi),  z_ion = (n0/2) cos(pi xi)
  classical  z_coh = phi0 pi xi,       z_ion = n0/2,       xi = L lambda / d^2.
"""
import sys
from fractions import Fraction as Q
from math import factorial, isqrt

BITS = 160
ONE = 1 << BITS


def down(x):
    return Q((x.numerator * ONE) // x.denominator, ONE)


def up(x):
    return -down(-x)


class I:
    """Closed interval with rational ends, rounded outward to 2^-160."""

    def __init__(self, lo, hi=None):
        hi = lo if hi is None else hi
        self.lo, self.hi = down(Q(lo)), up(Q(hi))
        assert self.lo <= self.hi

    def __add__(s, o):
        o = iv(o)
        return I(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__

    def __neg__(s):
        return I(-s.hi, -s.lo)

    def __sub__(s, o):
        return s + (-iv(o))

    def __rsub__(s, o):
        return iv(o) - s

    def __mul__(s, o):
        if not isinstance(o, I):           # exact scalar: do not round it first
            return I(min(s.lo * o, s.hi * o), max(s.lo * o, s.hi * o))
        p = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]
        return I(min(p), max(p))
    __rmul__ = __mul__

    def __truediv__(s, o):
        o = iv(o)
        assert o.lo > 0 or o.hi < 0, "division by an interval containing 0"
        p = [s.lo / o.lo, s.lo / o.hi, s.hi / o.lo, s.hi / o.hi]
        return I(min(p), max(p))

    def __abs__(s):
        if s.lo >= 0:
            return s
        if s.hi <= 0:
            return -s
        return I(0, max(-s.lo, s.hi))

    def mag(s):
        return max(abs(s.lo), abs(s.hi))


def iv(x):
    return x if isinstance(x, I) else I(x)


def series(x, coef, nmax=140):
    """sum_k coef(k) x^k; coef(k) must fall at least as fast as 1/k!."""
    s, t, m = I(0), I(1), x.mag()
    for k in range(nmax):
        s, t = s + t * coef(k), t * x
    tail = 2 * m ** nmax / factorial(nmax)
    assert 2 * m < nmax
    return s + I(-tail, tail)


def sin_iv(x):
    return x * series(x * x, lambda k: Q((-1) ** k, factorial(2 * k + 1)))


def cos_iv(x):
    return series(x * x, lambda k: Q((-1) ** k, factorial(2 * k)))


def exp_iv(x):
    return series(x, lambda k: Q(1, factorial(k)))


def sqrt_iv(x):
    k = 1 << 100
    f = lambda q: isqrt(q.numerator * k * k // q.denominator)
    return I(Q(f(x.lo), k), Q(f(x.hi) + 1, k))


def atan_inv(n):
    s = sum(Q((-1) ** k, (2 * k + 1) * n ** (2 * k + 1)) for k in range(90))
    e = Q(1, n ** 181)
    return I(s - e, s + e)


PI = 16 * atan_inv(5) - 4 * atan_inv(239)
S2PI, S8PI = sqrt_iv(2 * PI), sqrt_iv(iv(8) / PI)

# Constants: h, c exact (SI); u, eps0 CODATA 2018 (their errors are < 1e-9).
h, c = Q("6.62607015e-34"), Q(299792458)
u, eps0 = Q("1.66053906892e-27"), Q("8.8541878128e-12")
# Source data.
L, d, LAM, WY = Q("0.983"), Q("133e-9"), Q("266e-9"), Q("575e-6")
M_NA = Q("22.98976928")
FM = Q(1, 10 ** 15)
P13 = Q("0.060")                       # G1, G3 power for the 0.4-1 MDa data
V_CARD = (Q(120), Q(170))              # card: "roughly 120-170 m/s"
ERR = Q("0.09")                        # reported visibility error at 0.4-1 MDa


def lam_dB(kda, v):
    return h / (Q(kda) * 1000 * u * Q(v))


def grating(kda, P, v, alpha):
    sigma = (Q("0.537") * kda - Q("1.5")) * Q(1, 10 ** 20)
    n0 = iv(8 * sigma * P * LAM / (h * c * WY * v)) / S2PI
    a_vol = Q(alpha) * Q(1, 10 ** 30) * kda * 1000 / M_NA  # |alpha|/(4 pi eps0)
    # phi0 = sqrt(8/pi) alpha P/(hbar c eps0 w v), alpha = -4 pi eps0 a_vol
    phi0 = -(S8PI * 8 * PI * PI * (a_vol * P / (h * c * WY * v)))
    return n0, phi0


def B(n, coh, ion, n0):
    x = (coh * coh - ion * ion) * Q(1, 4)
    out = exp_iv(n0 * Q(-1, 2)) * series(
        x, lambda k: Q((-1) ** k, factorial(k) * factorial(k + n)))
    for _ in range(n):
        out = out * (coh - ion) * Q(1, 2)
    return out


def fourier(kda, P2, v, alpha, model, lam=None):
    """(S0, S1) for one mass and one velocity."""
    kda, P2, v = Q(kda), Q(P2), Q(v)
    lam = lam_dB(kda, v) if lam is None else lam
    pixi = PI * (L * lam / d ** 2)
    n1, _ = grating(kda, P13, v, alpha)
    n2, phi = grating(kda, P2, v, alpha)
    g0, g1 = B(0, iv(0), n1 * Q(1, 2), n1), B(1, iv(0), n1 * Q(1, 2), n1)
    if model == "quantum":
        coh, ion = phi * sin_iv(pixi), n2 * Q(1, 2) * cos_iv(pixi)
    else:
        coh, ion = phi * pixi, n2 * Q(1, 2)
    return g0 * g0 * B(0, iv(0), n2 * Q(1, 2), n2), g1 * g1 * B(2, coh, ion, n2)


def vis(ens, P2, alpha, model, lam=None):
    s0 = s1 = I(0)
    for w, m, v in ens:
        a, b = fourier(m, P2, v, alpha, model, lam)
        s0, s1 = s0 + a * w, s1 + b * w
    return 2 * abs(s1) / s0


def gap(ens, P2, alpha="4.5", lam=None):
    q, k = (vis(ens, P2, alpha, z, lam) for z in ("quantum", "classical"))
    return q, k, abs(q - k)


def distinguishable(g):
    """Certified: the models differ by more than three reported error bars."""
    return g.lo > 3 * ERR


def f(x, n=3):
    if isinstance(x, I):
        assert x.hi - x.lo < Q(1, 10 ** 12)
        x = x.lo
    return f"{float(x):.{n}f}"


FAILED = []


def check(name, ok):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    if not ok:
        FAILED.append(name)


def main():
    one = lambda m, v=160: [(Q(1), Q(m), Q(v))]
    powers = [Q(k, 2000) for k in range(2, 41, 2)]          # 1..20 mW, 1 mW step

    print("PC-10700: 'at most about 3 fm' for 0.4-1 MDa sodium clusters\n")
    print("1. De Broglie wavelength h/(m v), exact rationals (fm)")
    print("     mass      120 m/s  160 m/s  170 m/s")
    for m in (172, 400, 600, 800, 1000):
        print(f"  {m:5d} kDa  " + "  ".join(f"{float(lam_dB(m, v)/FM):7.2f}" for v in (120, 160, 170)))
    check("400 kDa: 5.8 fm < lambda < 8.4 fm at every speed in 120-170 m/s",
          lam_dB(400, 170) > Q("5.8") * FM and lam_dB(400, 120) < Q("8.4") * FM)
    check("400 kDa at the measured mean speed 160 m/s: lambda > 2 x 3 fm",
          lam_dB(400, 160) > 6 * FM)
    mmin = {v: h / (3 * FM * v * u * 1000) for v in (120, 160, 170)}
    print("  lightest mass with lambda <= 3 fm: " +
          ", ".join(f"{float(mmin[v]):.0f} kDa at {v} m/s" for v in mmin))
    check("at 160 m/s, lambda <= 3 fm needs more than 830 kDa", mmin[160] > 830)
    check("at 120 m/s, no mass in 0.4-1 MDa has lambda <= 3 fm", mmin[120] > 1000)
    vneed = h / (3 * FM * 400 * 1000 * u)
    check(f"400 kDa needs v = {float(vneed):.0f} m/s for 3 fm, above the 170 m/s maximum",
          vneed > V_CARD[1])

    print("\n2. The formulas reproduce the source")
    check("143-197 kDa at 160 m/s lies inside the quoted 10-22 fm",
          10 * FM < lam_dB(197, 160) and lam_dB(143, 160) < 22 * FM)
    mt = lambda v: h * L / (d ** 2 * v * u * 1000)
    print(f"  mass with L_T = L: {float(mt(160)):.0f} kDa at 160 m/s, {float(mt(25)):.0f} kDa at 25 m/s")
    check("these match the solid lines of Fig. 3a (100-200 kDa) and Fig. 3c (0.8-1 MDa)",
          100 < mt(160) < 200 and 800 < mt(25) < 1000)

    print("\n3. Quantum and classical visibility at 400 kDa, 160 m/s")
    xi = L * lam_dB(400, 160) / d ** 2
    s, k = sin_iv(PI * xi) / (PI * xi), cos_iv(PI * xi)
    print(f"  L/L_T = {f(xi)};  sin(pi xi)/(pi xi) = {f(s)};  cos(pi xi) = {f(k)}  (classical limit: 1, 1)")
    print("  P2 (mW)   quantum  classical")
    for p in ("4", "6", "8", "8.75", "10", "12"):
        q, k, _ = gap(one(400), Q(p) / 1000)
        print(f"  {p:>6}    {f(q)}    {f(k)}")
    q, k, g = gap(one(400), Q("0.00875"))
    check("at P2 = 8.75 mW: quantum > 0.43 and classical < 0.01", q.lo > Q("0.43") and k.hi < Q("0.01"))
    check("the gap exceeds 3 x 0.09 (three reported error bars)", distinguishable(g))
    for a, p in (("4.0", "9.875"), ("5.0", "7.875")):
        check(f"same for polarizability {a} A^3 per atom, P2 = {p} mW",
              distinguishable(gap(one(400), Q(p) / 1000, a)[2]))
    for v, p in ((120, "4.875"), (170, "9.875")):
        check(f"same for {v} m/s, P2 = {p} mW", distinguishable(gap(one(400, v), Q(p) / 1000)[2]))

    print("\n4. Finite resolution: mass window +-16% (dm/m = 0.32), speed 160 m/s, sigma 10 m/s")
    wv = [(Q(1, 6), -Q("17.32")), (Q(2, 3), Q(0)), (Q(1, 6), Q("17.32"))]  # 3-point Gauss-Hermite
    ens = [(w / 9, 400 * (1 + Q(4 * j, 100)), 160 + dv) for j in range(-4, 5) for w, dv in wv]
    q, k, g = gap(ens, Q("0.00875"))
    print(f"  P2 = 8.75 mW: quantum {f(q)}, classical {f(k)}")
    check("the averaged gap still exceeds 3 x 0.09", distinguishable(g))
    check("also after the source's global contrast factor 0.78", distinguishable(g * Q("0.78")))

    print("\n5. The visibility minimum moves with mass only in the quantum model (160 m/s)")

    def minimum(m, a, model, lo, hi):
        """S1 changes sign between the powers lo and hi (mW)."""
        x, y = (fourier(m, Q(p) / 1000, 160, a, model)[1] for p in (lo, hi))
        ok = (x.lo > 0 and y.hi < 0) or (x.hi < 0 and y.lo > 0)
        return ok, Q(lo), Q(hi)

    for a, br in (("4.0", ("12.0", "12.15", "10.3", "10.45", "9.8", "9.9", "10.05", "10.15")),
                  ("4.5", ("10.7", "10.8", "9.15", "9.25", "8.7", "8.8", "8.9", "9.0")),
                  ("5.0", ("9.6", "9.75", "8.2", "8.3", "7.8", "7.9", "7.95", "8.05"))):
        q4 = minimum(400, a, "quantum", br[0], br[1])
        q10 = minimum(1000, a, "quantum", br[2], br[3])
        k4 = minimum(400, a, "classical", br[4], br[5])
        k10 = minimum(1000, a, "classical", br[6], br[7])
        ok = all(t[0] for t in (q4, q10, k4, k10))
        ok = ok and q4[1] / q10[2] > Q("1.14") and k4[2] / k10[1] < 1
        print(f"  {a} A^3: quantum {br[0]}-{br[1]} mW (400 kDa), {br[2]}-{br[3]} mW (1 MDa);"
              f" classical {br[4]}-{br[5]}, {br[6]}-{br[7]} mW")
        check("P_min(400 kDa)/P_min(1 MDa) > 1.14 quantum, < 1 classical", ok)

    print("\n6. Negative controls (the same tests must NOT fire)")
    check("1 MDa at 160 m/s: lambda is really below 3 fm", lam_dB(1000, 160) < 3 * FM)
    gmax = max((gap(one(1000), p)[2] for p in powers), key=lambda t: t.hi)
    print(f"  1 MDa, 160 m/s, largest gap for P2 = 1..20 mW: {f(gmax)}")
    check("1 MDa: not distinguishable at any of the 20 powers", gmax.hi < 3 * ERR)
    gmax = max((gap(one(400), p, lam=3 * FM)[2] for p in powers), key=lambda t: t.hi)
    print(f"  400 kDa with lambda forced to 3 fm, largest gap: {f(gmax)}")
    check("a true 3 fm would make the card's sentence acceptable", gmax.hi < 3 * ERR)
    q, k, g = gap(one(400), Q("0.00875"), lam=Q(1, 10 ** 6) * FM)
    check("lambda -> 0: the quantum model becomes the classical model", g.hi < Q(1, 10 ** 6))
    check("172 kDa: the card's 'quantum' data point has lambda > 3 fm", lam_dB(172, 160) > 3 * FM)

    print("\n7. No upper mass is given for the 25 m/s target")
    m3 = h / (3 * FM * 25 * u * 1000)
    print(f"  lambda falls to 3 fm again at {float(m3)/1000:.2f} MDa")
    check("at 25 m/s the 3 fm limit returns between 5.3 and 5.4 MDa", 5300 < m3 < 5400)

    if FAILED:
        print("\nRESULT: NOT CONFIRMED")
        return 1
    print("\nRESULT: CHALLENGE CONFIRMED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
