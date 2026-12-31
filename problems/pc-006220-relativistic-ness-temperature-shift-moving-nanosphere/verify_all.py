#!/usr/bin/env python3
"""Verifier for the PC-6220 partial result (see proof.md).

Python standard library only; no network, no files, one thread, no floating point.
All real numbers are enclosed by intervals [lo, hi] of integers scaled by 2**P with
outward rounding.  A check returns True (certified true), False (certified false) or
None (undecided).  A positive check must return True.  A negative control feeds a wrong
formula or a wrong constant to the SAME check and must return False (certified false).
"""
import sys
from fractions import Fraction as Q
from math import isqrt

P = 110
ONE = 1 << P


def cdiv(a, b):
    return -((-a) // b)


class I:
    """Closed interval with fixed-point integer end points (scale 2**P)."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if lo > hi:
            raise ValueError("empty interval")
        self.lo, self.hi = lo, hi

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
        return I(min(p) >> P, -((-max(p)) >> P))
    __rmul__ = __mul__

    def inv(self):
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError("interval contains 0")
        n = ONE * ONE
        return I(n // self.hi, cdiv(n, self.lo))

    def __truediv__(self, o):
        return self * iv(o).inv()

    def __rtruediv__(self, o):
        return iv(o) * self.inv()

    def pw(self, n):
        r = iv(1)
        for _ in range(n):
            r = r * self
        return r


def iv(x):
    if isinstance(x, I):
        return x
    x = Q(x)
    n = x.numerator << P
    return I(n // x.denominator, cdiv(n, x.denominator))


def hull(a, b):
    a, b = iv(a), iv(b)
    return I(min(a.lo, b.lo), max(a.hi, b.hi))


def lt(a, b):
    """a < b as True / False / None."""
    a, b = iv(a), iv(b)
    if a.hi < b.lo:
        return True
    if a.lo >= b.hi:
        return False
    return None


def inside(x, lo, hi):
    """lo < x < hi as True / False / None."""
    r = (lt(lo, x), lt(x, hi))
    if False in r:
        return False
    return None if None in r else True


def all3(rs):
    rs = list(rs)
    if False in rs:
        return False
    return None if None in rs else True


def sqrt_i(x):
    x = iv(x)
    lo, hi = isqrt(x.lo << P), isqrt(x.hi << P)
    return I(lo, hi + 1)


# ln 2 = 2*atanh(1/3).
def _atanh_int(z):
    """2*atanh(z) for |z| <= 0.35 (z scaled).  44 terms: truncation < 0.35**89 < 2**-134;
    rounding < 100 units in total, so the error is < 2**8 units."""
    z2, t, s, j = (z * z) >> P, z, 0, 1
    for _ in range(44):
        s += t // j
        t = (t * z2) >> P
        j += 2
    return 2 * s


_L2 = _atanh_int(ONE // 3)
LN2 = (_L2 - 256, _L2 + 256)


def exp_neg_pt(x):
    """Enclosure of exp(-x) for one scaled integer x >= 0."""
    if x < 0:
        raise ValueError
    k = x // LN2[1]
    r = x - k * _L2                     # true remainder within +-256*k of r
    pad = 256 * (k + 1)
    h = r >> 6                          # exp(-r) = exp(-r/64)**64
    t = s = ONE
    for j in range(1, 24):
        t = -((t * h) >> P) // j
        s += t
    for _ in range(6):
        s = (s * s) >> P
    # rounding: < 60 units before squaring, x64 plus 63 after; h floor error < 64
    pad += 8192
    lo, hi = (s - pad) >> k, ((s + pad) >> k) + 1
    return max(lo, 0), hi


def ln_pt(x):
    """Enclosure of ln(x) for one scaled integer x > 0."""
    k = x.bit_length() - P
    m = (x << -k) if k <= 0 else (x >> k)      # m in [1/2, 1)
    if m < (ONE * 45) // 64:
        m, k = 2 * m, k - 1                    # m in [0.70, 1.41)
    z = ((m - ONE) << P) // (m + ONE)
    v = _atanh_int(z)
    pad = 1024 + 256 * abs(k)
    return v + k * _L2 - pad, v + k * _L2 + pad


def exp_neg(x):
    x = iv(x)
    return I(exp_neg_pt(x.hi)[0], min(exp_neg_pt(x.lo)[1], ONE) if x.lo >= 0 else exp_neg_pt(x.lo)[1])


def ln_i(x):
    x = iv(x)
    return I(ln_pt(x.lo)[0], ln_pt(x.hi)[1])


def atan_inv(n):
    s, j, t = iv(0), 0, Q(1, n)
    while j < 90:
        s = s + iv(t / (2 * j + 1) * (-1) ** j)
        t /= n * n
        j += 1
    return s + I(-4, 4)


PI = 16 * atan_inv(5) - 4 * atan_inv(239)


def dec(x, d=6):
    """Outward-rounded decimal text of an interval."""
    x = iv(x)
    s = 10 ** d

    def f(n):
        sg = "-" if n < 0 else ""
        n = abs(n)
        return "%s%d.%0*d" % (sg, n // s, d, n % s)
    return "[%s, %s]" % (f((x.lo * s) >> P), f(-((-x.hi * s) >> P)))


# ------------------------------------------------------------------ kinematics
class Boost:
    def __init__(self, v):
        v = iv(v)
        self.v = v
        self.g = 1 / sqrt_i(1 - v * v)
        self.ym, self.yp = self.g * (1 - v), self.g * (1 + v)
        self.gv = self.g * v

    def low(self):                      # <1/y> = artanh(v)/(gamma v)
        return ln_i(self.yp) / self.gv


def bose(s):
    q = exp_neg(s)
    return q / (1 - q)


def bose_boost(lam, B):
    """<n(lam*y)> with y uniform on [y-, y+]."""
    a, b = 1 - exp_neg(lam * B.ym), 1 - exp_neg(lam * B.yp)
    return ln_i(b / a) / (2 * B.gv * lam)


def zones(rule, B):
    """(y_i, weight_i) of the Gauss-Legendre / Lobatto rules on [y-, y+]."""
    s = {"G1": [(0, 1, Q(1))],
         "G2": [(-1, Q(1, 3), Q(1, 2)), (1, Q(1, 3), Q(1, 2))],
         "G3": [(-1, Q(3, 5), Q(5, 18)), (0, 0, Q(8, 18)), (1, Q(3, 5), Q(5, 18))],
         "L2": [(-1, 1, Q(1, 2)), (1, 1, Q(1, 2))],
         "L3": [(-1, 1, Q(1, 6)), (0, 0, Q(4, 6)), (1, 1, Q(1, 6))],
         "L4": [(-1, 1, Q(1, 12)), (-1, Q(1, 5), Q(5, 12)),
                (1, Q(1, 5), Q(5, 12)), (1, 1, Q(1, 12))]}[rule]
    out = []
    for sg, x2, w in s:
        if sg == 0:
            out.append((B.g, w))
        elif x2 == 1:
            out.append((B.yp if sg > 0 else B.ym, w))
        else:
            out.append((B.g + sg * (B.gv * sqrt_i(x2)), w))
    return out


# ------------------------------------------------ one-resonance (Lorentz) sphere
class Sphere:
    """Im alpha ~ u*eps/((1-u^2)^2+eps^2 u^2), u = omega/omega_F; TF = hbar omega_F/k."""

    def __init__(self, eps, TF, M=260, U=40):
        self.eps, self.TF, self.U = iv(eps), iv(TF), U
        e = self.eps.hi
        core = []
        d = 0
        half = ONE // 2
        while d < half:
            core.append(d)
            d += max(e, d) // M + 1
        up = [ONE + d for d in core] + [ONE + half]
        dn = [ONE - d for d in core] + [half]
        x = ONE + half
        while x < U * ONE:
            x = min(x + x // M, U * ONE)
            up.append(x)
        x = half
        while x > ONE // 512:
            x -= x // M
            dn.append(x)
        self.u = sorted(set(up + dn))
        e2 = (self.eps * self.eps)
        self.w = []
        for a, b in zip(self.u, self.u[1:]):      # range of u^5 eps / (...) on [a,b]
            ua, ub = I(a, a), I(b, b)
            da, db = 1 - ua * ua, 1 - ub * ub
            sa, sb = da * da, db * db
            mn = 0 if a <= ONE <= b else min(sa.lo, sb.lo)
            mx = max(sa.hi, sb.hi)
            lo = ua.pw(5) * self.eps / (I(mx, mx) + e2 * ub * ub)
            hi = ub.pw(5) * self.eps / (I(max(mn, 0), max(mn, 0)) + e2 * ua * ua)
            self.w.append((b - a, lo.lo, hi.hi))

    def nodes(self, f, s):
        return [f(I(u, u) * s) for u in self.u]

    def integ(self, F):
        """Enclosure of int w F du over the grid; F given at nodes, decreasing."""
        lo = hi = 0
        for i, (h, wl, wh) in enumerate(self.w):
            a, b = F[i + 1].lo, F[i].hi
            lo += h * (wl * a if a >= 0 else wh * a)
            hi += h * (wh * b if b >= 0 else wl * b)
        return I(lo >> (2 * P), cdiv(hi, 1 << (2 * P)))

    def diff(self, A, B, tail):
        """Enclosure of int w (A-B) du; A and B given at nodes, both decreasing."""
        lo = hi = 0
        for i, (h, wl, wh) in enumerate(self.w):
            a, b = A[i + 1].lo - B[i].hi, A[i].hi - B[i + 1].lo
            lo += h * (wl * a if a >= 0 else wh * a)
            hi += h * (wh * b if b >= 0 else wl * b)
        return I((lo >> (2 * P)) - tail, cdiv(hi, 1 << (2 * P)) + tail)

    def tails(self, s, rate):
        """Bound of int w n(rate*s*u) du over [0,u0] and [U,inf)."""
        u0 = I(self.u[0], self.u[0])
        k = rate * s
        c0 = 1 - u0 * u0
        low = self.eps * u0.pw(5) / (5 * k * c0 * c0)
        c1 = 1 - iv(Q(1, self.U ** 2))
        ex = exp_neg(k * self.U)
        up = self.eps / (c1 * c1) * ex * (self.U / k + 1 / (k * k)) / (1 - ex)
        return (low + up).hi

    def bath(self, T, B=None, rule=None):
        s = self.TF / iv(T)
        if rule is None:
            return self.nodes(lambda x: bose_boost(x, B), s), B.ym, s
        z = zones(rule, B)
        ymin = min((y for y, _ in z), key=lambda q: q.lo)

        def f(x):
            r = iv(0)
            for y, w in z:
                r = r + iv(w) * bose(x * y)
            return r
        return self.nodes(f, s), ymin, s

    def power_sign(self, bath, r):
        """+1 if net heating at T' = r T, -1 if net cooling, 0 undecided."""
        A, ymin, s = bath
        rate = 1 / iv(r)
        B = self.nodes(bose, s * rate)
        t = max(self.tails(s, ymin), self.tails(s, rate))
        d = self.diff(A, B, t)
        return 1 if d.lo > 0 else (-1 if d.hi < 0 else 0)


def bracket(sph, bath, lo, hi):
    """Is lo < T~/T < hi ?  Uses strict monotonicity of the net power in T'."""
    a, b = sph.power_sign(bath, lo), sph.power_sign(bath, hi)
    if a == -1 or b == 1:
        return False
    return True if (a, b) == (1, -1) else None


# ------------------------------------------------------------ reporting harness
N = {"pos": 0, "neg": 0, "bad": 0}


def ok(name, r, note=""):
    N["pos"] += 1
    if r is not True:
        N["bad"] += 1
    print("[%s] %s%s" % ("PASS" if r is True else "FAIL", name, "  " + note if note else ""))


def control(name, r):
    N["neg"] += 1
    if r is not False:
        N["bad"] += 1
    print("[%s] %s" % ("REJECTED" if r is False else "NOT REJECTED -> FAIL", name))


# ------------------------------------------------------------------- constants
# CODATA 2022, physics.nist.gov/cuu/Constants/Table/allascii.txt
KB, HP, C, QE = Q("1.380649e-23"), Q("6.62607015e-34"), Q(299792458), Q("1.602176634e-19")
NAv, RE = Q("6.02214076e23"), Q("2.8179403205e-15")
# SiC Lorentz model: arXiv:2305.16987, Table SI (rad/s)
SIC = dict(einf=Q("6.7"), wL=Q("1.825e14"), wT=Q("1.494e14"), G=Q("8.966e11"))
# Gold Drude model of the problem source: arXiv:2204.10886, Sec. V A (eV)
AU_WP, AU_NU = Q(9), Q("0.0350")
# alpha-SiC, NIST WebBook Shomate coefficients 298-1000 K (Chase 1998); molar mass
SH = [Q("20.55859"), Q("64.57962"), Q("-52.98827"), Q("16.95813"), Q("-0.781847")]
MOL = Q("0.0400962")
RHO = Q(3160)          # kg/m^3, NIST Property Data Summary (Munro 1997), 20 C


def sic_model(p):
    """omega_F^2, coefficient K (Im[(eps-1)/(eps+2)] = K w G/((F^2-w^2)^2+w^2G^2))."""
    e, L, T = p["einf"], p["wL"] ** 2, p["wT"] ** 2
    F2 = (e * L + 2 * T) / (e + 2)
    K = ((e * L - T) - (e - 1) * F2) / (e + 2)
    return F2, K


def sic_sphere(p, M=260):
    F2, K = sic_model(p)
    eps = sqrt_i(p["G"] ** 2 / F2)
    TF = sqrt_i(F2 / Q(10) ** 28) * iv(HP * 10 ** 14 / KB) / (2 * PI)
    return Sphere(eps, TF, M)


def cp(T):
    t = Q(T) / 1000
    return SH[0] + SH[1] * t + SH[2] * t * t + SH[3] * t ** 3 + SH[4] / t ** 2


# =============================================================== checks (reused)
def chk_moments(m2=Q(1), m3=None, m4=None):
    """<y^-2>=1, <y^-3>=gamma, <y^-4>=(4 gamma^2-1)/3 as exact identities.
    Parametrise y+ = t, y- = 1/t.  Both sides are Laurent polynomials in t after
    division by (t-1/t); 40 rational samples exceed the degree (<= 12)."""
    good = True
    for i in range(2, 42):
        t = Q(i)
        g, gv = (t + 1 / t) / 2, (t - 1 / t) / 2
        mom = lambda k: (t ** (k - 1) - t ** (1 - k)) / ((k - 1) * 2 * gv)
        a3 = g if m3 is None else m3(g)
        a4 = (4 * g * g - 1) / 3 if m4 is None else m4(g)
        good &= mom(2) == m2 and mom(3) == a3 and mom(4) == a4
    return good


def chk_source_n3():
    """n=3 closed form printed in arXiv:2204.10886: <y^-8>=g^6(1+5v^2+3v^4+v^6/7)."""
    for i in range(2, 42):
        t = Q(i)
        g, gv = (t + 1 / t) / 2, (t - 1 / t) / 2
        v2 = (gv / g) ** 2
        if (t ** 7 - t ** -7) / (14 * gv) != g ** 6 * (1 + 5 * v2 + 3 * v2 ** 2 + v2 ** 3 / 7):
            return False
    return True


RULES = {"G1": 1, "G2": 3, "G3": 5, "L2": 1, "L3": 3, "L4": 5}
NODES = {"G1": [(Q(0), Q(1))], "G2": [(Q(1, 3), Q(1))], "G3": [(Q(0), Q(4, 9)), (Q(3, 5), Q(5, 9))],
         "L2": [(Q(1), Q(1))], "L3": [(Q(0), Q(2, 3)), (Q(1), Q(1, 3))],
         "L4": [(Q(1), Q(1, 6)), (Q(1, 5), Q(5, 6))]}


def chk_rules(nodes):
    """Even moments of (x^2, total weight) lists; first failing moment has the right sign."""
    for r, deg in RULES.items():
        for k in range(0, deg + 1, 2):
            if sum(w * x ** (k // 2) for x, w in nodes[r]) != Q(1, k + 1):
                return False
        k = deg + 1
        s = sum(w * x ** (k // 2) for x, w in nodes[r])
        if not (s < Q(1, k + 1) if r[0] == "G" else s > Q(1, k + 1)):
            return False
    return True


def chk_order(chain, vs=(Q(1, 10), Q(1, 2), Q(4, 5), Q(9, 10)), lams=(Q(1, 2), 1, 2, 4, 8)):
    """Strict increase of <n(lam y)> along the chain of rules ('E' = exact average)."""
    res = []
    for v in vs:
        B = Boost(v)
        for l in lams:
            vals = []
            for c in chain:
                if c == "E":
                    vals.append(bose_boost(iv(l), B))
                else:
                    s = iv(0)
                    for y, w in zones(c, B):
                        s = s + iv(w) * bose(y * l)
                    vals.append(s)
            res += [lt(a, b) for a, b in zip(vals, vals[1:])]
    return all3(res)


def theta(lam, B):
    """single-frequency ratio T(omega)/T with lam = hbar omega/kT."""
    A = bose_boost(iv(lam), B)
    return iv(lam) / ln_i(1 + 1 / A)


def chk_window(low, high, vs=(Q(1, 10), Q(1, 2), Q(4, 5), Q(9, 10))):
    """low < theta(lam) < high and theta increasing on a grid of lam."""
    res = []
    for v in vs:
        B = Boost(v)
        t = [theta(Q(2) ** j, B) for j in range(-6, 6)]
        res += [lt(low(B), x) for x in t] + [lt(x, high(B)) for x in t]
        res += [lt(a, b) for a, b in zip(t, t[1:])]
    return all3(res)


def chk_xstar0(lo, hi):
    """x coth x = 3/2 has its root in (lo, hi)  (x coth x is increasing)."""
    f = lambda x: iv(x) * (1 + exp_neg(iv(2 * x))) / (1 - exp_neg(iv(2 * x)))
    return all3([lt(f(lo), Q(3, 2)), lt(Q(3, 2), f(hi))])


def chk_xstar(v, lo, hi):
    """theta(2x) = 1 has its root in (lo, hi)."""
    B = Boost(v)
    return all3([lt(theta(2 * lo, B), 1), lt(1, theta(2 * hi, B))])


def hmax():
    """max of s^3/(e^s-1); the maximiser solves 3(1-e^-s)=s."""
    a, b = Q("2.8214393"), Q("2.8214394")
    g = lambda s: 3 * (1 - exp_neg(iv(s))) - s
    assert lt(0, g(a)) and lt(g(b), 0)
    h = lambda s, r: iv(s).pw(3) * bose(iv(r))
    return I(h(a, a).lo, h(b, a).hi)


def chk_budget(m3):
    """sup over lam of lam^3 <n(lam y)>  <  hmax * m3(gamma) on a grid that contains
    near-optimal lam; with the true m3 = gamma this is the photon-budget lemma."""
    hm = hmax()
    res = []
    for v in (Q(1, 10), Q(1, 2), Q(4, 5), Q(9, 10), Q(99, 100)):
        B = Boost(v)
        for j in range(1, 60):
            l = iv(Q(j, 5))
            res.append(lt(l.pw(3) * bose_boost(l, B), hm * m3(B)))
    return all3(res)


# ========================================================================= main
def main():
    print("PC-6220 verifier: interval arithmetic, P = %d bits, stdlib only" % P)
    print("\n== A. exact kinematic identities ==")
    ok("A1 <y^-2>=1, <y^-3>=gamma, <y^-4>=(4gamma^2-1)/3 (exact rational)", chk_moments())
    ok("A2 n=3 closed form of the source paper reproduced (exact rational)", chk_source_n3())
    ok("A3 Gauss/Lobatto exactness degrees and sign of first error (exact rational)", chk_rules(NODES))

    print("\n== B. Theorem 1: universal window artanh(v)/(gamma v) < T~/T < gamma(1+v) ==")
    ok("B1 single-frequency ratio inside the window and increasing (48 grid points)",
       chk_window(lambda B: B.low(), lambda B: B.yp))
    for v in (Q(1, 10), Q(1, 2), Q(4, 5), Q(9, 10)):
        B = Boost(v)
        ok("B2 v=%s: 1/gamma < artanh(v)/(gamma v) < 1 < gamma(1+v)" % v,
           all3([lt(1 / B.g, B.low()), lt(B.low(), 1), lt(1, B.yp)]),
           "1/gamma %s  window %s .. %s" % (dec(1 / B.g, 5), dec(B.low(), 5), dec(B.yp, 5)))
    ok("B3 sign threshold, v->0: root of x coth x = 3/2 in (1.28783, 1.28784)",
       chk_xstar0(Q("1.28783"), Q("1.28784")))
    XS = {Q(1, 2): ("1.29641", "1.29642"), Q(4, 5): ("1.33985", "1.33986"), Q(9, 10): ("1.40364", "1.40365")}
    for v, (a, b) in XS.items():
        ok("B4 sign threshold x*(v=%s) in (%s, %s)" % (v, a, b), chk_xstar(v, Q(a), Q(b)))

    print("\n== C. Theorem 2: finite-zone emulator hierarchy ==")
    ok("C1 G1 < G2 < G3 < exact < L4 < L3 < L2 for <n(lam y)> (20 (v,lam) pairs)",
       chk_order(["G1", "G2", "G3", "E", "L4", "L3", "L2"]))

    print("\n== D. SiC nanosphere (data-dependent; intervals enclose the MODEL) ==")
    F2, K = sic_model(SIC)
    sic = sic_sphere(SIC)
    wn = sqrt_i(F2 / Q(10) ** 28) * iv(Q(10) ** 14 / (100 * C)) / (2 * PI)
    print("     Froehlich wavenumber %s cm^-1, T_F %s K, Gamma/omega_F %s"
          % (dec(wn, 3), dec(sic.TF, 3), dec(sic.eps, 7)))
    H = Boost(Q(1, 2))
    E8 = Boost(Q(4, 5))
    baths = {}
    TAB = [(60, H, "v=1/2", "1.362", "1.370"), (150, H, "v=1/2", "1.190", "1.195"),
           (300, H, "v=1/2", "1.0620", "1.0650"), (500, H, "v=1/2", "1.0010", "1.0050"),
           (540, H, "v=1/2", "0.9950", "0.9990"), (1000, H, "v=1/2", "0.9650", "0.9682"),
           (40, E8, "v=4/5", "2.095", "2.125"), (300, E8, "v=4/5", "1.1545", "1.1600"),
           (1000, E8, "v=4/5", "0.8820", "0.8870")]
    for T, B, s, a, b in TAB:
        baths[(T, s)] = sic.bath(T, B)
        ok("D1 T=%4d K, %s: T~/T in (%s, %s)" % (T, s, a, b), bracket(sic, baths[(T, s)], Q(a), Q(b)))
    ok("D2 sign reversal: T~>T at 510 K and T~<T at 530 K (v=1/2)",
       sic.power_sign(sic.bath(510, H), 1) == 1 and sic.power_sign(sic.bath(530, H), 1) == -1)
    print("     emulator, v=1/2: zone temperatures T/y_i")
    EM = [(150, "G2", "1.110", "1.115"), (150, "G3", "1.177", "1.182"), (150, "L4", "1.207", "1.212"),
          (150, "L3", "1.287", "1.293"), (300, "G2", "1.0370", "1.0400"), (300, "G3", "1.0600", "1.0630"),
          (300, "L4", "1.0647", "1.0677"), (1000, "L3", "0.9780", "0.9810")]
    for T, r, a, b in EM:
        z = ", ".join(dec(iv(T) / y, 1) for y, _ in zones(r, H))
        ok("D3 T=%4d K, rule %s: T_em/T in (%s, %s)" % (T, r, a, b),
           bracket(sic, sic.bath(T, H, r), Q(a), Q(b)), "zones(K) " + z)
    evT = iv(QE / KB)
    s3 = sqrt_i(3)
    gold = Sphere(AU_NU * s3 / AU_WP, evT * AU_WP / s3, 700)
    ok("D4 gold, source model, T=2650 K, v=1/2: T~/T in (1.357, 1.366) [source: 36% peak]",
       bracket(gold, gold.bath(2650, H), Q("1.357"), Q("1.366")))
    ok("D5 gold, source model, T=300 K, v=1/2: T~/T in (1.176, 1.183) [source: 1.18]",
       bracket(gold, gold.bath(300, H), Q("1.176"), Q("1.183")))

    print("\n== E. Theorem 3: photon budget, and SiC time and path length ==")
    hm = hmax()
    ok("E1 h = max s^3/(e^s-1) in (1.42143, 1.42145)", inside(hm, Q("1.42143"), Q("1.42145")), dec(hm, 7))
    ok("E2 lam^3 <n(lam y)> < h*gamma on 295 grid points", chk_budget(lambda B: B.g))
    # L_min = v * dU * (hbar c)^2 / (2 h r_e N_e (kT)^3); N_e = 20 per SiC unit
    hc2 = (HP * C) ** 2
    U = lambda T: 1000 * (SH[0] * (t := Q(T) / 1000) + SH[1] * t ** 2 / 2 + SH[2] * t ** 3 / 3
                          + SH[3] * t ** 4 / 4 - SH[4] / t)
    dU = (U(Q("318.6")) - U(300)) / NAv
    L = iv(Q(1, 2)) * iv(dU * hc2 / (2 * RE * 20 * (KB * 300) ** 3)) / (4 * PI * PI * hm)
    ok("E3 universal floor: SiC, 300 K, v=1/2, 300->318.6 K needs a path > 30 m", lt(30, L),
       "floor %s m" % dec(L, 2))
    tau_rows = [(300, H, Q(1, 2), Q("1.0635"), "0.36", "0.40", "6.2e7", "6.9e7"),
                (1000, H, Q(1, 2), Q("0.9666"), "0.19", "0.21", "3.3e7", "3.7e7")]
    P3 = PI * PI * PI
    for T, B, v, r, a, b, la, lb in tau_rows:
        Ts = T * r
        s = sic.TF / iv(Ts)

        def g(x):
            q = exp_neg(x)
            return x * q / ((1 - q) * (1 - q))
        J = sic.integ(sic.nodes(g, s))
        # tails: x e^x/(e^x-1)^2 <= 2 n(x/2), because x/(e^(x/2)-1) <= 2
        J = I(J.lo, J.hi + 2 * sic.tails(s, iv(Q(1, 2))))
        # dP/dT per volume = 3 hbar/(pi^2 c^3) * omega_F^3 * K * J / Ts
        wF3 = iv(F2 / Q(10) ** 28) * sqrt_i(F2 / Q(10) ** 28)       # (1e14 rad/s)^3
        G = iv(3 * HP * Q(10) ** 42 * K / C ** 3 / Ts / 2 / 10 ** 6) * wF3 * J / P3   # MW/m^3/K
        tau = iv(RHO / MOL * cp(Ts) / 10 ** 6) / G
        path = B.g * v * tau * C
        ok("E4 T=%4d K, v=%s: relaxation time in (%s, %s) s" % (T, v, a, b), inside(tau, Q(a), Q(b)),
           "tau %s s, path/1e6 m %s" % (dec(tau, 4), dec(path / 10 ** 6, 2)))
        ok("E5 T=%4d K, v=%s: flight path for one e-folding in (%s, %s) m" % (T, v, la, lb),
           inside(path, Q(la), Q(lb)))
        V = 4 * PI / 3 * iv(Q(125, 10 ** 6))         # (50 nm)^3 = 125e-24 m^3 -> 1e-18 units
        gr = G * V                                    # 1e6*1e-18 = 1e-12 W/K
        print("     radius 50 nm: radiative conductance %s fW/K; absorbed stray power that shifts T' by 1%%: %s fW"
              % (dec(gr * 1000, 3), dec(gr * 10 * iv(Ts), 2)))
        # ESTIMATE: free-molecular N2 (mass 28 u), full accommodation, 3k per molecule and kelvin
        flux = 1 / sqrt_i(2 * PI * iv(28 * Q("1.66053906892e-27") * KB * T * Q(10) ** 46))   # 1e23/(m^2 s Pa)
        gg = 4 * PI * iv(Q(25, 10 ** 4)) * 3 * iv(KB * 10 ** 23) * flux                      # 1e-12 W/K/Pa
        print("     estimate: N2 pressure where gas conduction is 1%% of radiative conductance: %s mPa" % dec(gr * 10 / gg, 2))

    # ESTIMATE: relativistic residual gas, minimum-ionising loss 1.664 MeV cm^2/g (PDG, Si)
    J0 = sic.integ(sic.nodes(bose, sic.TF / iv(300)))
    J0 = I(J0.lo, J0.hi + sic.tails(sic.TF / iv(300), iv(1)))
    wF3 = iv(F2 / Q(10) ** 28) * sqrt_i(F2 / Q(10) ** 28)
    pem = iv(3 * HP * Q(10) ** 42 * K / C ** 3 / 2 / 10 ** 8) * wF3 * J0 / P3       # 1e8 W/m^3
    S = Q("1.664") * 10 ** 6 * QE / 10 * RHO                                         # J/m
    ngas = pem * iv(Q(10) ** 8 / (Q(1, 2) * C * S) / 10 ** 10)
    print("     SiC emission at 300 K: %s 1e8 W/m^3" % dec(pem, 3))
    print("     estimate: H density that heats a v=1/2 particle as much as 300 K radiation: %s 1e10 m^-3" % dec(ngas, 2))

    print("\n== F. negative controls (same checks, wrong input; each must be certified false) ==")
    control("F1  'T~ >= T always' (lower bound 1)", chk_window(lambda B: iv(1), lambda B: B.yp))
    control("F2  upper bound gamma instead of gamma(1+v)", chk_window(lambda B: B.low(), lambda B: B.g))
    control("F3  Planck-Einstein value T~ = T/gamma as an upper bound", chk_window(lambda B: iv(0), lambda B: 1 / B.g))
    control("F4  inverted Doppler factor: <y^-4> replaced by <y^4>",
            chk_moments(m4=lambda g: (16 * g ** 4 - 12 * g * g + 1) / 5))
    control("F5  <y^-3> = 1 (photon budget without gamma)", chk_moments(m3=lambda g: Q(1)))
    control("F6  photon-budget lemma with 1/gamma instead of gamma", chk_budget(lambda B: 1 / B.g))
    bad = dict(NODES)
    bad["G2"] = [(Q(1, 2), Q(1))]
    control("F7  two-zone nodes at +-1/sqrt(2) instead of +-1/sqrt(3)", chk_rules(bad))
    control("F8  Gauss rule claimed to be an upper bound", chk_order(["E", "G2"]))
    control("F9  Lobatto rule claimed to be a lower bound", chk_order(["L3", "E"]))
    control("F10 sign threshold x* in (1.40, 1.50) at v->0", chk_xstar0(Q("1.40"), Q("1.50")))
    control("F11 SiC, 150 K, v=1/2: stationary value T~/T in (0.99, 1.01)",
            bracket(sic, baths[(150, "v=1/2")], Q("0.99"), Q("1.01")))
    mut = dict(SIC)
    mut["wT"], mut["wL"] = SIC["wT"] * Q(6, 5), SIC["wL"] * Q(6, 5)
    msp = sic_sphere(mut, 160)
    control("F12 SiC phonon frequencies raised by 20%: 300 K bracket (1.0620, 1.0650)",
            bracket(msp, msp.bath(300, H), Q("1.0620"), Q("1.0650")))
    control("F13 two-zone emulator claimed exact: G2 value in the exact 150 K bracket",
            bracket(sic, sic.bath(150, H, "G2"), Q("1.190"), Q("1.195")))
    print("\nSUMMARY: %d positive checks, %d negative controls, %d failures" % (N["pos"], N["neg"], N["bad"]))
    print("RESULT: %s" % ("ALL CHECKS PASSED" if N["bad"] == 0 else "FAILED"))
    return 0 if N["bad"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
