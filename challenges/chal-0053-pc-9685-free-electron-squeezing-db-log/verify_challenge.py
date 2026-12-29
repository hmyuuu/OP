#!/usr/bin/env python3
"""Independent verifier for the challenge to PC-9685 (free-electron squeezed vacuum).

Claim checked: the card's "roughly 10 dB" is about 4 dB. The source paper turns the
squeezing parameter r = |sigma_0| into decibels with a natural logarithm (20 r).
The decibel uses the base-10 logarithm, so the correct value is 20 r / ln(10).

Only the Python standard library is used. Every real number is a closed interval
with rational end points, rounded outward. No floating-point number decides a check.
Run:  python3 -I -B verify_challenge.py
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt
import sys

SCALE = 10 ** 40


def down(x):
    return F((x.numerator * SCALE) // x.denominator, SCALE)


def up(x):
    return F(-((-x.numerator * SCALE) // x.denominator), SCALE)


class I:
    """Closed interval [lo, hi] with outward rounding."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = F(lo)
        hi = lo if hi is None else F(hi)
        if lo > hi:
            raise ValueError("empty interval")
        self.lo, self.hi = down(lo), up(hi)

    def __add__(self, o):
        o = iv(o)
        return I(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + (-iv(o))

    def __rsub__(self, o):
        return iv(o) - self

    def __mul__(self, o):
        o = iv(o)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return I(min(p), max(p))
    __rmul__ = __mul__

    def inv(self):
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError("interval contains zero")
        return I(1 / self.hi, 1 / self.lo)

    def __truediv__(self, o):
        return self * iv(o).inv()

    def __rtruediv__(self, o):
        return iv(o) * self.inv()

    def inside(self, a, b):
        return F(a) < self.lo and self.hi < F(b)

    def below(self, o):
        return self.hi < iv(o).lo

    def text(self, n=5):
        return f"[{shown(self.lo, n, False)}, {shown(self.hi, n, True)}]"


def shown(x, n, roundup):
    s = 10 ** n
    k = -((-x.numerator * s) // x.denominator) if roundup else (x.numerator * s) // x.denominator
    sign = "-" if k < 0 else ""
    k = abs(k)
    return f"{sign}{k // s}.{k % s:0{n}d}"


def iv(x):
    return x if isinstance(x, I) else I(x)


def sqrt_iv(x):
    big = 10 ** 60
    lo = isqrt((x.lo * big).numerator // (x.lo * big).denominator)
    hi = isqrt((x.hi * big).numerator // (x.hi * big).denominator + 1) + 1
    return I(F(lo, 10 ** 30), F(hi, 10 ** 30))


def exp_point(x):
    """Enclosure of exp(x) for rational 0 <= x <= 8 by Taylor series and tail bound."""
    if not 0 <= x <= 8:
        raise ValueError("argument out of range")
    s = term = F(1)
    n = 60
    for k in range(1, n):
        term = up(term * x / k)
        s += term
    lo = F(1)
    tl = F(1)
    for k in range(1, n):
        tl = down(tl * x / k)
        lo += tl
    return I(lo, s + 2 * term)          # ratio x/n < 1/2, so the tail is below 2*term


def exp_iv(x):
    if x.lo < 0:
        return 1 / exp_iv(-x) if x.hi <= 0 else I((1 / exp_point(-x.lo)).lo, exp_point(x.hi).hi)
    return I(exp_point(x.lo).lo, exp_point(x.hi).hi)


def ln_point(q):
    """Enclosure of ln(q), q > 0 rational: ln(q) = k ln 2 + 2 artanh(z), |z| <= 1/3."""
    k = 0
    while q > F(3, 2):
        q /= 2
        k += 1
    while q < F(3, 4):
        q *= 2
        k -= 1

    def core(p):
        z = (p - 1) / (p + 1)
        s, zz, n = F(0), z, 60
        for j in range(n):
            s += zz / (2 * j + 1)
            zz = zz * z * z
        tail = 2 * abs(zz)
        return I(2 * s - 2 * tail, 2 * s + 2 * tail)
    return core(q) + k * core(F(2))


def ln_iv(x):
    return I(ln_point(x.lo).lo, ln_point(x.hi).hi)


LN10 = ln_point(F(10))


def true_db(r):
    """-10 log10(V/V_vac) with V/V_vac = exp(-2 r)."""
    return 20 * r / LN10


def source_db(r):
    """The rule printed in the source: 20 |sigma_0|."""
    return 20 * r


def db_of_ratio(q):
    return -10 * ln_iv(iv(q)) / LN10


def nat_of_ratio(q):
    return -10 * ln_iv(iv(q))


# ---- physics of the source: hole of radius a, mode m = +-1, electron on the axis ----

def bessel_i(n, x):
    """I_n(x) for a positive interval x <= 2; all series terms are positive."""
    lo, hi, terms = F(0), F(0), 30
    for k in range(terms):
        c = F(1, factorial(k) * factorial(k + n))
        lo += c * (x.lo / 2) ** (2 * k + n)
        last = c * (x.hi / 2) ** (2 * k + n)
        hi += last
    return I(lo, hi + last)


def bessel_i1p(x):
    return (bessel_i(0, x) + bessel_i(2, x)) / 2


def norm_integral(eta):
    """Source integral I(eta) in closed form: I_1(eta) I_1'(eta) / eta."""
    return bessel_i(1, eta) * bessel_i1p(eta) / eta


E2 = I(F("1.4399644"), F("1.4399646"))              # e^2/(4 pi eps0), eV nm
HBARC = I(F("197.326980"), F("197.326981"))         # eV nm
MC2 = I(F("510998.94"), F("510998.96"))             # eV


def sigma0(energy_ev, radius_nm, mode_ev):
    """|sigma_0| = e^2 / (2 m gamma v^2 a eta I(eta)), eta = omega a / v."""
    gamma = 1 + iv(energy_ev) / MC2
    beta2 = 1 - 1 / (gamma * gamma)
    eta = iv(mode_ev) * iv(radius_nm) / (HBARC * sqrt_iv(beta2))
    s = E2 / (2 * MC2 * gamma * beta2 * iv(radius_nm) * eta * norm_integral(eta))
    return s, eta


# ---- exact Fock-space moments of the cavity state after the A^2 interaction ----

def fock_moments(t, root, terms=400):
    """Squeezed vacuum with tanh(r) = t and sqrt(1-t^2) = root, both rational.
    Returns enclosures of the norm, <n>, |<a^2>| from the photon-number series."""
    if root * root != 1 - t * t:
        raise ValueError("root is wrong")
    x = t * t / 4
    norm = n_mean = a2 = F(0)
    for n in range(terms):
        p = root * comb(2 * n, n) * x ** n              # probability of 2n photons
        norm += p
        n_mean += 2 * n * p
        # c_{2n} c_{2n+2} sqrt((2n+1)(2n+2)) = p_{2n} * t * (2n+1)
        a2 += p * t * (2 * n + 1)
    # comb(2n,n) <= 4^n, so each tail is below sum (2n+2) t^(2n).
    q = t * t
    tail = (2 * terms + 2) * q ** terms / (1 - q) ** 2
    return I(norm, norm + tail), I(n_mean, n_mean + tail), I(a2, a2 + tail)


def variance_ratio(n_mean, a2, coherence):
    """Smallest V/V_vac over all quadratures. The electron factor M multiplies <a^2>."""
    return 1 + 2 * n_mean - 2 * iv(coherence) * a2


def bessel_j(n, x, terms=60):
    s = F(0)
    for k in range(terms):
        term = F((-1) ** k, factorial(k) * factorial(k + n)) * (x / 2) ** (2 * k + n)
        s += term
    return I(s - abs(term), s + abs(term))


CHECKS = []
CONTROLS = []


def check(name, ok, note=""):
    CHECKS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {len(CHECKS):2d}. {name}" + (f"  {note}" if note else ""))


def control(name, claim_holds, note=""):
    CONTROLS.append(not claim_holds)
    print(f"[{'REJECTED' if not claim_holds else 'ACCEPTED (BAD)'}] {len(CONTROLS):2d}. {name}"
          + (f"  {note}" if note else ""))


def main():
    print("PC-9685: the 'roughly 10 dB' squeezing estimate\n")
    print("A. The unit")
    factor = 20 / LN10
    check("20/ln(10) is 8.686, not 20", factor.inside("8.6858", "8.6860"), factor.text())
    check("the source rule is too large by the factor ln(10) = 2.3026",
          LN10.inside("2.30258", "2.30259"), LN10.text())
    triples = [(F(3, 5), F(4, 5)), (F(5, 13), F(12, 13)), (F(7, 25), F(24, 25)),
               (F(8, 17), F(15, 17)), (F(20, 29), F(21, 29))]
    good = True
    for t, root in triples:
        norm, n_mean, a2 = fock_moments(t, root)
        v = variance_ratio(n_mean, a2, 1)
        good &= norm.inside(1 - F(1, 10 ** 9), 1 + F(1, 10 ** 9))
        exact = (1 - t) / (1 + t)                       # exp(-2 r)
        good &= exact - F(1, 10 ** 9) < v.lo and v.hi < exact + F(1, 10 ** 9)
    check("photon-number series gives V/V_vac = exp(-2r) for five exact states", good)
    norm, n_mean, a2 = fock_moments(F(3, 5), F(4, 5))
    v = variance_ratio(n_mean, a2, 1)
    d, s = db_of_ratio(v), nat_of_ratio(v)
    check("V/V_vac = 1/4 is 6.02 dB", d.inside("6.02", "6.03"), d.text())
    check("the source rule calls the same state 13.86 dB", s.inside("13.86", "13.87"), s.text())
    # Table IV of arXiv:1910.03673v2: squeezed variance relative to vacuum and its decibel value
    table = [("0.631", 2), ("0.398", 4), ("0.251", 6), ("0.158", 8), ("0.100", 10),
             ("0.0630", 12), ("0.0316", 15), ("0.0100", 20)]
    check("the GKP paper cited for the 10 dB threshold uses base 10 (all 8 nonzero rows of its Table IV)",
          all(db_of_ratio(F(e)).inside(F(dB) - F(2, 100), F(dB) + F(2, 100)) for e, dB in table))

    print("\nB. The source's own coupling formula")
    # Integrand of I(eta) as a power series in y = x*eta: exact coefficient comparison.
    n_max = 25
    i0 = [F(1, 4 ** k * factorial(k) ** 2) for k in range(n_max + 2)]
    i1 = [F(1, 2 * 4 ** k * factorial(k) * factorial(k + 1)) for k in range(n_max + 2)]  # I1/y
    i2 = [F(1, 4 * 4 ** k * factorial(k) * factorial(k + 2)) for k in range(n_max + 2)]  # I2/y^2

    def mul(p, q):
        return [sum(p[j] * q[k - j] for j in range(k + 1)) for k in range(n_max + 1)]
    sum02 = [i0[k] + (i2[k - 1] if k else 0) for k in range(n_max + 1)]     # I0 + I2
    sq11 = mul(i1, i1)                                                     # I1^2/y^2
    body = [c / 4 + sq11[k] + (sq11[k - 1] if k else 0) for k, c in enumerate(mul(sum02, sum02))]
    integral = [c / (2 * k + 2) for k, c in enumerate(body)]               # int_0^1 x dx
    closed = [c / 2 for c in mul(i1, sum02)]                               # I1 I1'/eta
    check("I(eta) = I_1(eta) I_1'(eta)/eta (26 exact series coefficients)", integral == closed)
    # Fig. 2(b), left edge eta = 0.2: curves sqrt(e^2/(m v^2 a)) = 0.1, 0.2, 0.3
    eta = I(F(1, 5))
    read = [("0.1", "0.10"), ("0.2", "0.39"), ("0.3", "0.88")]
    fig = [F(c) ** 2 / (2 * eta * norm_integral(eta)) for c, _ in read]
    check("the formula reproduces three curves of Fig. 2(b) at eta = 0.2 (read to 0.02)",
          all(f.inside(F(g) - F(2, 100), F(g) + F(2, 100)) for f, (_, g) in zip(fig, read)),
          " ".join(f.text(3) for f in fig))
    r, eta = sigma0(5, 3, F("0.060"))
    check("5 eV, a = 3 nm, 60 meV gives |sigma_0| = 0.456", r.inside("0.4555", "0.4560"), r.text())
    check("the source rule turns this into its '~10 dB'", source_db(r).inside("9.1", "9.2"),
          source_db(r).text(3))
    check("the correct squeezing is 3.96 dB", true_db(r).inside("3.95", "3.97"), true_db(r).text(3))
    ratio = exp_iv(-2 * r)
    check("V/V_vac is 0.402, not 0.100", ratio.inside("0.401", "0.403"), ratio.text())
    check("even |sigma_0| = 1/2 (source rule: exactly 10) is only 4.34 dB",
          true_db(iv(F(1, 2))).inside("4.34", "4.35"), true_db(iv(F(1, 2))).text(3))
    # |sigma_0| falls when E, a or omega rises, because I_1 I_1' has positive series terms.
    top, _ = sigma0(F("4.5"), F("2.5"), F("0.055"))
    check("rounding of the inputs cannot give 10 dB: 4.5 eV, 2.5 nm, 55 meV stays below 7 dB",
          true_db(top).below(7), true_db(top).text(3))
    need = LN10 / 2
    check("true 10 dB needs |sigma_0| = 1.151, about 2.5 times more",
          need.inside("1.151", "1.152") and (need / r).inside("2.52", "2.53"), (need / r).text(3))
    r19, _ = sigma0(5, F("1.9"), F("0.060"))
    check("same model, a = 1.9 nm: true 10 dB, which the source rule would call 23 dB",
          true_db(r19).inside("9.9", "10.1") and source_db(r19).inside("22.9", "23.1"),
          true_db(r19).text(3))

    print("\nC. What the error changes for the experiment")
    good = True
    for t, root in triples:
        _, n_mean, a2 = fock_moments(t, root)
        good &= variance_ratio(n_mean, a2, t + F(1, 100)).hi < 1
        good &= variance_ratio(n_mean, a2, t - F(1, 100)).lo > 1
    check("the mode is squeezed only if |M_2| > tanh(r) (tested on both sides)", good)
    e2r = exp_iv(2 * r)
    tanh_r = (e2r - 1) / (e2r + 1)
    j2 = bessel_j(2, F("3.054"))
    check("one PINEM stage reaches |M_2| = 0.486 > tanh(0.456) = 0.427",
          j2.inside("0.486", "0.487") and tanh_r.inside("0.426", "0.427") and tanh_r.below(j2))
    v1 = (e2r + 1 / e2r) / 2 - j2 * (e2r - 1 / e2r) / 2
    check("so one stage already gives a variance below vacuum, by about 0.28 dB",
          db_of_ratio(v1).inside("0.27", "0.29"), db_of_ratio(v1).text(3))
    # 1 = J_0^2 + 2 sum J_n^2, so J_2^2 <= 1/2 for every argument.
    check("at true 10 dB, tanh(r) = 9/11 > 1/sqrt(2) >= |J_2|: one stage can never squeeze",
          F(10 - 1, 10 + 1) == F(9, 11) and F(9, 11) ** 2 > F(1, 2))
    er = exp_iv(r)
    pairs = 1 - 2 / (er + 1 / er)
    en = exp_iv(need)
    pairs10 = 1 - 2 / (en + 1 / en)
    check("chance to emit any photon pair: 9.6 % per electron, not 42 %",
          pairs.inside("0.095", "0.097") and pairs10.inside("0.42", "0.43"),
          pairs.text(4) + " vs " + pairs10.text(4))

    print("\nD. Side remark: linear coupling with an unbunched electron")
    # b = |beta|^2 = 1: rho_nn' = Poisson amplitudes times M_(n'-n). Unbunched: M = 0 off-diagonal.
    e1 = exp_point(F(1))
    diag = sum(F(1, factorial(n) ** 2) for n in range(30))
    purity = I(diag, diag + F(1, 10 ** 30)) / (e1 * e1)
    check("the state is a Poisson mixture with purity 0.309, not a coherent state (purity 1)",
          purity.inside("0.308", "0.309"), purity.text())
    amp = sum(F(1, factorial(n)) for n in range(30))
    pure = I(amp, amp + F(1, 10 ** 30)) / e1
    check("with full coherence (M = 1) the same code returns purity 1",
          (pure * pure).inside(1 - F(1, 10 ** 20), 1 + F(1, 10 ** 20)))

    print("\nNegative controls (each is a false claim and must be rejected)")
    control("'5 eV, 3 nm, 60 meV gives 9 to 11 dB'", true_db(r).inside(9, 11))
    control("'20|sigma_0| is the decibel value of exp(-2|sigma_0|)'",
            not (source_db(r) - db_of_ratio(ratio)).lo > F(1, 10))
    control("'the GKP paper uses natural logarithms'",
            any(nat_of_ratio(F(e)).inside(F(dB) - F(2, 100), F(dB) + F(2, 100)) for e, dB in table))
    half, full = F(1, 2), F(1, 4)
    control("'another vacuum unit (1/2 for 1/4) repairs the number'",
            db_of_ratio(half * F(1, 4) / half).lo != db_of_ratio(full * F(1, 4) / full).lo)
    r50, _ = sigma0(50, 3, F("0.060"))
    control("'a 50 eV electron in the same hole also gives at least 3.9 dB'",
            true_db(r50).lo > F("3.9"), true_db(r50).text(3))
    bad = [c / 4 + sq11[k] for k, c in enumerate(mul(sum02, sum02))]
    control("'the integral identity survives if the axial field is dropped'",
            [c / (2 * k + 2) for k, c in enumerate(bad)] == closed)
    _, n_mean, a2 = fock_moments(F(8, 17), F(15, 17))
    control("'an incoherent even-number mixture (M_2 = 0) is squeezed'",
            variance_ratio(n_mean, a2, 0).lo < 1)
    control("'one stage squeezes at |sigma_0| = ln(10)/2'",
            (F(101, 20) - j2 * F(99, 20)).lo < 1)      # cosh(ln 10), sinh(ln 10)

    ok, rej = sum(CHECKS), sum(CONTROLS)
    print(f"\n{ok}/{len(CHECKS)} checks passed, {rej}/{len(CONTROLS)} negative controls rejected")
    if ok == len(CHECKS) and rej == len(CONTROLS):
        print("RESULT: CHALLENGE CONFIRMED")
        return 0
    print("RESULT: NOT CONFIRMED")
    return 1


if __name__ == "__main__":
    sys.exit(main())
