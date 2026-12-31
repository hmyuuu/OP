#!/usr/bin/env python3
"""verify_all.py -- Physics Commons PC-5961 (PC-005961), Partial Result verifier.

Counter-propagating 100 keV electron interferometer ("C2x/PxT figure-eight design").
Author: Huai-Ming Yu (Independent researcher, https://github.com/hmyuuu).

Properties:
  * Python standard library only (fractions, math, sys).
  * No network, no files read or written, no threads, no randomness except a
    fixed-seed integer LCG. The output is deterministic.
  * Exact arithmetic with fractions.Fraction for the closed central orbit (lines and
    circular arcs), its symmetries, the linear dispersion maps and all matrix identities.
    Path integrals are exact in the form r + a*angle_A + t*angle_T with rational r, a, t.
  * Outward-rounded dyadic interval arithmetic (precision 2^-200) for sqrt, ln,
    asinh, atan and pi. Each printed interval encloses the true value, given that the
    measured CODATA constants lie in their +/-3 sigma bands. Quantities that depend on the
    splitter angle use one rational angle inside the enclosure of asin(lambda/d_220).
  * Lines marked [NUMERICAL] (off-energy trace C20, whole-device Coulomb phases F6-F12) use
    binary64 arithmetic. They are tested against closed forms, not interval-enclosed.
  * Every main check must pass. Every negative-control mutation must be
    detected (the mutated check must FAIL). The exit code is 0 only if both hold.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
"""
from fractions import Fraction as F
from math import isqrt
import math
import sys

# ---------------------------------------------------------------------------
# 0. Outward-rounded dyadic interval arithmetic
# ---------------------------------------------------------------------------
PREC = 200
SC = 1 << PREC


def rdn(q):
    q = F(q)
    return F((q.numerator * SC) // q.denominator, SC)


def rup(q):
    q = F(q)
    return F(-((-q.numerator * SC) // q.denominator), SC)


def sqrt_lo(q):
    q = F(q)
    assert q >= 0
    n = (q.numerator * SC * SC) // q.denominator
    return F(isqrt(n), SC)


def sqrt_hi(q):
    q = F(q)
    assert q >= 0
    n = -((-q.numerator * SC * SC) // q.denominator)
    s = isqrt(n)
    if s * s < n:
        s += 1
    return F(s, SC)


def atanh_bounds(y):
    """Bounds on atanh(y) for rational 0 <= y <= 1/3 (series with tail bound)."""
    y = F(y)
    assert 0 <= y <= F(1, 3)
    if y == 0:
        return F(0), F(0)
    y2lo, y2hi = rdn(y * y), rup(y * y)
    plo, phi = rdn(y), rup(y)
    slo, shi = F(0), F(0)
    j = 0
    eps = F(1, SC >> 16)   # stop well above the 2^-200 rounding floor
    while True:
        slo += rdn(plo / (2 * j + 1))
        shi += rup(phi / (2 * j + 1))
        plo = rdn(plo * y2lo)
        phi = rup(phi * y2hi)
        j += 1
        if phi < eps:
            break
    # tail: sum_{k>=j} y^(2k+1)/(2k+1) <= y^(2j+1) / (1 - y^2) <= (9/8) y^(2j+1)
    shi += rup(phi * F(9, 8))
    return slo, shi


_L2 = None


def ln2_bounds():
    global _L2
    if _L2 is None:
        lo, hi = atanh_bounds(F(1, 3))
        _L2 = (2 * lo, 2 * hi)
    return _L2


def ln_bounds(q):
    q = F(q)
    assert q > 0
    k = 0
    m = q
    while m >= 2:
        m /= 2
        k += 1
    while m < 1:
        m *= 2
        k -= 1
    alo, ahi = atanh_bounds((m - 1) / (m + 1))
    l2lo, l2hi = ln2_bounds()
    if k >= 0:
        return 2 * alo + k * l2lo, 2 * ahi + k * l2hi
    return 2 * alo + k * l2hi, 2 * ahi + k * l2lo


def atan_small(x, nterms):
    """Exact partial sum of atan(x) and an error bound (alternating series)."""
    x = F(x)
    s = F(0)
    for j in range(nterms):
        s += (-1) ** j * x ** (2 * j + 1) / (2 * j + 1)
    err = x ** (2 * nterms + 1) / (2 * nterms + 1)
    return s, err


def pi_interval():
    a, ea = atan_small(F(1, 5), 95)
    b, eb = atan_small(F(1, 239), 30)
    mid = 16 * a - 4 * b
    err = 16 * ea + 4 * eb
    return Iv(rdn(mid - err), rup(mid + err))


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        self.lo = F(lo)
        self.hi = F(hi)
        assert self.lo <= self.hi, (lo, hi)

    @staticmethod
    def c(x):
        return x if isinstance(x, Iv) else Iv(x)

    def __add__(self, o):
        o = Iv.c(o)
        return Iv(rdn(self.lo + o.lo), rup(self.hi + o.hi))

    __radd__ = __add__

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + (-Iv.c(o))

    def __rsub__(self, o):
        return Iv.c(o) + (-self)

    def __mul__(self, o):
        o = Iv.c(o)
        p = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
        return Iv(rdn(min(p)), rup(max(p)))

    __rmul__ = __mul__

    def inv(self):
        assert self.lo > 0 or self.hi < 0, "division by interval containing 0"
        return Iv(rdn(1 / self.hi), rup(1 / self.lo))

    def __truediv__(self, o):
        return self * Iv.c(o).inv()

    def __rtruediv__(self, o):
        return Iv.c(o) * self.inv()

    def sqrt(self):
        assert self.lo >= 0
        return Iv(sqrt_lo(self.lo), sqrt_hi(self.hi))

    def ln(self):
        assert self.lo > 0
        return Iv(rdn(ln_bounds(self.lo)[0]), rup(ln_bounds(self.hi)[1]))

    def asinh(self):
        assert self.lo >= 0
        return (self + (self * self + 1).sqrt()).ln()

    def lt(self, o):
        return self.hi < Iv.c(o).lo

    def gt(self, o):
        return self.lo > Iv.c(o).hi

    def contains(self, x):
        x = F(x)
        return self.lo <= x <= self.hi

    def overlaps(self, o):
        o = Iv.c(o)
        return not (self.hi < o.lo or o.hi < self.lo)

    def within(self, a, b):
        return F(a) <= self.lo and self.hi <= F(b)


def dec(q, sig, toward_plus_inf):
    """Directed decimal rendering of a rational with `sig` significant digits."""
    q = F(q)
    if q == 0:
        return "0"
    neg = q < 0
    a = -q if neg else q
    e = len(str(a.numerator)) - len(str(a.denominator))
    while F(10) ** e > a:
        e -= 1
    while F(10) ** (e + 1) <= a:
        e += 1
    scaled = a / F(10) ** (e - sig + 1)
    away = (toward_plus_inf and not neg) or ((not toward_plus_inf) and neg)
    if away:
        m = -((-scaled.numerator) // scaled.denominator)
    else:
        m = scaled.numerator // scaled.denominator
    digs = str(m)
    mant = digs[0] + "." + digs[1:] if len(digs) > 1 else digs
    return ("-" if neg else "") + mant + "e" + "%+03d" % (e + len(digs) - sig)


def fmt(iv, sig=10):
    iv = Iv.c(iv)
    return "[%s, %s]" % (dec(iv.lo, sig, False), dec(iv.hi, sig, True))


# ---------------------------------------------------------------------------
# Check bookkeeping
# ---------------------------------------------------------------------------
RESULTS = []
NEG = []


def check(name, cond, detail=""):
    ok = bool(cond)
    RESULTS.append((name, ok))
    print("  [%s] %s%s" % ("PASS" if ok else "FAIL", name, ("  " + detail) if detail else ""))
    return ok


def negctl(name, fn):
    """fn() evaluates a mutated claim; the mutation is detected if fn() is False."""
    try:
        val = bool(fn())
    except AssertionError:
        val = False
    detected = not val
    NEG.append((name, detected))
    print("  [%s] NC: %s" % ("DETECTED" if detected else "MISSED", name))
    return detected


def section(t):
    print("")
    print("== " + t)


# ---------------------------------------------------------------------------
# Exact Gaussian-rational complex numbers and 2x2 matrices
# ---------------------------------------------------------------------------
def C(re, im=0):
    return (F(re), F(im))


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def csub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cconj(a):
    return (a[0], -a[1])


def cabs2(a):
    return a[0] * a[0] + a[1] * a[1]


def mmul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    out = []
    for i in range(n):
        row = []
        for j in range(m):
            s = C(0)
            for t in range(k):
                s = cadd(s, cmul(A[i][t], B[t][j]))
            row.append(s)
        out.append(row)
    return out


def madj(A):
    return [[cconj(A[j][i]) for j in range(len(A))] for i in range(len(A[0]))]


def madd(A, B):
    return [[cadd(A[i][j], B[i][j]) for j in range(len(A[0]))] for i in range(len(A))]


def mscale(s, A):
    s = C(s) if not isinstance(s, tuple) else s
    return [[cmul(s, A[i][j]) for j in range(len(A[0]))] for i in range(len(A))]


def meye(n):
    return [[C(1) if i == j else C(0) for j in range(n)] for i in range(n)]


def mtrace(A):
    s = C(0)
    for i in range(len(A)):
        s = cadd(s, A[i][i])
    return s


def frob2(A):
    return sum(cabs2(A[i][j]) for i in range(len(A)) for j in range(len(A[0])))


def det2(A):
    return csub(cmul(A[0][0], A[1][1]), cmul(A[0][1], A[1][0]))


def tracenorm_sq_parts(X):
    """For 2x2 X: ||X||_1^2 = ||X||_F^2 + 2|det X|. Returns (F2, |det|^2) exactly."""
    return frob2(X), cabs2(det2(X))


def tracenorm_le(Xa, Xb):
    """Decide ||Xa||_1 <= ||Xb||_1 for 2x2 matrices (exact when possible, else interval)."""
    fa, da = tracenorm_sq_parts(Xa)
    fb, db = tracenorm_sq_parts(Xb)
    if fa <= fb and da <= db:
        return True
    lhs = Iv(fa) + 2 * Iv(da).sqrt()
    rhs = Iv(fb) + 2 * Iv(db).sqrt()
    if lhs.hi <= rhs.lo:
        return True
    if lhs.lo > rhs.hi:
        return False
    raise AssertionError("undecided tracenorm comparison")


def is_psd2(M):
    """Exact PSD test of a 2x2 Hermitian matrix with Gaussian-rational entries."""
    a, d = M[0][0], M[1][1]
    assert a[1] == 0 and d[1] == 0 and M[0][1] == cconj(M[1][0])
    return a[0] >= 0 and d[0] >= 0 and a[0] * d[0] - cabs2(M[0][1]) >= 0


# ---------------------------------------------------------------------------
print("PC-5961 verifier: counter-propagating 100 keV electron interferometer")
print("Arithmetic: exact Fraction + outward-rounded dyadic intervals (2^-%d)." % PREC)

# ---------------------------------------------------------------------------
section("A. Constants (CODATA 2022, read from physics.nist.gov; measured ones taken as +/-3 sigma bands)")
c = F(299792458)                    # m/s, exact
h = F("6.62607015e-34")             # J s, exact
e = F("1.602176634e-19")            # C, exact
K3 = 3


def band(val, sd):
    return Iv(F(val) - K3 * F(sd), F(val) + K3 * F(sd))


mc2 = band("510998.95069", "0.00016")          # eV
me_kg = band("9.1093837139e-31", "0.0000000028e-31")
alpha = band("7.2973525643e-3", "0.0000000011e-3")
eps0 = band("8.8541878188e-12", "0.0000000014e-12")
a_si = band("5.431020511e-10", "0.000000089e-10")
PI = pi_interval()
hbar = Iv(h) / (2 * PI)
print("  pi            in", fmt(PI, 16))
print("  hbar [J s]    in", fmt(hbar, 12))
print("  m_e c^2 [eV]  in", fmt(mc2, 14))
check("A1 m_e c^2 from kg value agrees with eV value", (me_kg * c * c / e).overlaps(mc2),
      fmt(me_kg * c * c / e, 12))
check("A2 eps0 = e^2/(2 alpha h c) agrees with CODATA eps0", (Iv(e * e) / (2 * alpha * h * c)).overlaps(eps0),
      fmt(Iv(e * e) / (2 * alpha * h * c), 12))
check("A3 hbar = h/(2 pi) agrees with NIST 1.054571817...e-34", hbar.within(F("1.054571817e-34"), F("1.054571818e-34")))
check("A4 pi enclosure width < 1e-50", (PI.hi - PI.lo) < F(1, 10 ** 50))
negctl("alpha mutated to 1/137 still gives a CODATA-consistent eps0",
       lambda: (Iv(e * e) / (2 * Iv(F(1, 137)) * h * c)).overlaps(eps0))
check("A5 ln 2 enclosure lies in [0.69314718055994530941, 0.69314718055994530942]",
      Iv(*ln2_bounds()).within(F("0.69314718055994530941"), F("0.69314718055994530942")))

# ---------------------------------------------------------------------------
section("B. Exact relativistic kinematics at T = 100 keV")
T = F(100000)                                   # eV
gam = 1 + Iv(T) / mc2
pc2 = Iv(T) * (Iv(T) + 2 * mc2)                 # (pc)^2 in eV^2
pc = pc2.sqrt()                                 # eV
Etot = Iv(T) + mc2
beta = pc / Etot
v = beta * c
hc_over_e = F(h * c / e)                        # V m, exact
lam = Iv(hc_over_e) / pc                        # m
Brho = pc / c                                   # T m
Erho = pc * beta                                # V
for nm, iv in [("gamma", gam), ("beta", beta), ("pc [eV]", pc), ("E_tot [eV]", Etot),
               ("v [m/s]", v), ("lambda [m]", lam), ("B*rho [T m]", Brho), ("E*rho [V]", Erho)]:
    print("  %-14s in %s" % (nm, fmt(iv)))
check("B1 E_tot^2 - (pc)^2 - (mc^2)^2 encloses 0", (Etot * Etot - pc * pc - mc2 * mc2).contains(0))
check("B2 beta = sqrt(1 - 1/gamma^2) (interval agreement)", beta.overlaps((1 - 1 / (gam * gam)).sqrt()))
check("B3 lambda in (3.70, 3.71) pm", lam.within(F("3.70e-12"), F("3.71e-12")))
check("B4 v < c and beta in (0.548, 0.549)", beta.within(F("0.548"), F("0.549")))
negctl("non-relativistic momentum pc=sqrt(2 T mc^2) violates E^2=(pc)^2+(mc^2)^2",
       lambda: (Etot * Etot - (2 * Iv(T) * mc2) - mc2 * mc2).contains(0))

# splitter: Si(220) +/-g pair at symmetric (normal) incidence. Transverse momentum hbar*g, g = 2 pi/d220,
# so sin(theta) = lambda/d220. theta is the deflection of one beam (= 2 theta_Bragg).
d220 = a_si / Iv(8).sqrt()
sin_split = lam / d220
print("  d_220(Si) [m] in", fmt(d220))
print("  sin(theta) = lambda/d_220 in", fmt(sin_split))
check("B5 deflection sin(theta) in (0.0192, 0.0193) and theta = 2 theta_Bragg: lambda = 2 d sin(theta_B)",
      sin_split.within(F("0.0192"), F("0.0193")) and
      (2 * (sin_split / 2) * ((1 - sin_split * sin_split / 4).sqrt())).within(F("0.0192"), F("0.0193")))

# ---------------------------------------------------------------------------
section("C. Closed central orbit with circular bends (units: mm; plane y = 0)")


def rat_angle(band_iv):
    """Smallest-tolerance rational Pythagorean pair (sin, cos) with sin inside the interval band."""
    mid = (band_iv.lo + band_iv.hi) / 2
    c_mid = 1 - mid * mid / 2 - mid ** 4 / 8
    t0 = mid / (1 + c_mid)                     # tan(theta/2) to about 1e-11
    for n in range(3, 12):
        t = t0.limit_denominator(10 ** n)
        sn, cs = 2 * t / (1 + t * t), (1 - t * t) / (1 + t * t)
        if band_iv.contains(sn):
            return sn, cs
    raise AssertionError("no rational angle found")


s_th, c_th = rat_angle(sin_split)
s_ps, c_ps = F(3, 5), F(4, 5)                  # leg angle psi: 3-4-5
DR, Z0, RT, RA = F(50), F(8), F(2), F(10)      # drift S-A, half segment, radius of T and B, radius of A magnets


def solve_leg(sn, cs, drift=DR):
    """Closure equations: return (leg length A->T, X = distance S - z-axis)."""
    leg = (Z0 + RT * c_ps - drift * sn - RA * (cs - c_ps)) / s_ps
    x = RT * (1 + s_ps) + leg * c_ps + RA * (s_ps - sn) + drift * cs
    return leg, x


LEG, X = solve_leg(s_th, c_th)

# --- 3-vector helpers (used for the Lorentz force) and 2-vectors (x, z) as complex numbers
def cross3(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def turn_sense(direc, By):
    """+1: electron (q=-1) turns counter-clockwise in the (x,z) plane (x right, z up); -1: clockwise."""
    vxB = cross3((direc[0], F(0), direc[1]), (F(0), F(By), F(0)))
    Fx, Fz = -vxB[0], -vxB[2]
    ccw = (-direc[1], direc[0])
    d = Fx * ccw[0] + Fz * ccw[1]
    assert d != 0
    return 1 if d > 0 else -1


ROT = {"A": cmul((c_ps, s_ps), (c_th, -s_th)),       # psi - theta
       "T": cmul((F(0), F(1)), (c_ps, s_ps))}        # 90 deg + psi
RAD = {"A": RA, "T": RT}
# magnet: (kind, B_y sign).  UR = upper right, UL = upper left, LR/LL lower.
FIELDS = {"A_UR": +1, "A_UL": +1, "T": -1, "B": +1, "A_LR": -1, "A_LL": -1}
SEQ_U = ["A_UR", "T", "B", "A_LL"]
SEQ_D = ["A_LR", "B", "T", "A_UL"]


def kind(name):
    return "A" if name[0] == "A" and len(name) > 1 else "T"


def build(seq, start_dir, xs, drift, leg, fields=FIELDS, seglen=2 * Z0):
    """Integrate the central orbit forward from S. Elements:
       ('L', p0, dir, length) or ('A', centre, rho, e0, sense, kind, magnet)."""
    p, d = (xs, F(0)), start_dir
    els = []
    lens = [drift, leg, seglen, leg, drift]
    for i in range(5):
        els.append(("L", p, d, lens[i]))
        p = cadd(p, cmul(C(lens[i]), d))
        if i < 4:
            nm = seq[i]
            k = kind(nm)
            sg = turn_sense(d, fields[nm])
            rho = RAD[k]
            nrm = cmul(C(0, sg), d)                      # unit vector to the centre of curvature
            cen = cadd(p, cmul(C(rho), nrm))
            e0 = cmul(C(-1), nrm)
            els.append(("A", cen, rho, e0, sg, k, nm))
            rot = ROT[k] if sg > 0 else cconj(ROT[k])
            p = cadd(cen, cmul(C(rho), cmul(e0, rot)))
            d = cmul(d, rot)
    return els, p, d


U, endU, dirU = build(SEQ_U, (-c_th, s_th), X, DR, LEG)
D, endD, dirD = build(SEQ_D, (-c_th, -s_th), X, DR, LEG)

# angles (interval)


def atan_iv(x):
    """atan of a rational 0 < x <= 1 (two halvings, then alternating series)."""
    y = Iv(x)
    for _ in range(3):
        y = y / (1 + (1 + y * y).sqrt())
    lo = atan_small(y.lo, 60)
    hi = atan_small(y.hi, 60)
    return 8 * Iv(rdn(lo[0] - lo[1]), rup(hi[0] + hi[1]))


th_iv, ps_iv = atan_iv(s_th / c_th), atan_iv(s_ps / c_ps)
ANG = {"A": ps_iv - th_iv, "T": PI / 2 + ps_iv}


class Lin:
    """Exact number r + a*angle(A) + t*angle(T) with rational r, a, t."""
    def __init__(self, r=0, a=0, t=0):
        self.v = (F(r), F(a), F(t))

    def __add__(self, o):
        o = o if isinstance(o, Lin) else Lin(o)
        return Lin(*[x + y for x, y in zip(self.v, o.v)])

    def __sub__(self, o):
        return self + (o if isinstance(o, Lin) else Lin(o)).scale(-1)

    def scale(self, q):
        return Lin(*[F(q) * x for x in self.v])

    def __eq__(self, o):
        o = o if isinstance(o, Lin) else Lin(o)
        return self.v == o.v

    def iv(self):
        return Iv(self.v[0]) + self.v[1] * ANG["A"] + self.v[2] * ANG["T"]


def angc(k, coef):
    return Lin(0, coef, 0) if k == "A" else Lin(0, 0, coef)


def arc_ends(el):
    _, cen, rho, e0, sg, k, _n = el
    e1 = cmul(e0, ROT[k] if sg > 0 else cconj(ROT[k]))
    return e0, e1


def length(P):
    tot = Lin()
    for el in P:
        tot = tot + (Lin(el[3]) if el[0] == "L" else angc(el[5], el[2]))
    return tot


def integ(P, what):
    """Exact path integrals. what: 'x','z','xz' (weight ds) or 'area' (z dx - x dz)/2,
       'Mx' x^2/2 dz, 'Mz' -z^2/2 dx."""
    tot = Lin()
    for el in P:
        if el[0] == "L":
            (x1, z1), L = el[1], el[3]
            dx, dz = el[2][0] * L, el[2][1] * L
            x2, z2 = x1 + dx, z1 + dz
            if what == "x":
                tot = tot + L * (x1 + x2) / 2
            elif what == "z":
                tot = tot + L * (z1 + z2) / 2
            elif what == "xz":
                tot = tot + L * (x1 * z1 + (x1 * dz + z1 * dx) / 2 + dx * dz / 3)
            elif what == "area":
                tot = tot + (z1 * x2 - x1 * z2) / 2
            elif what == "Mx":
                tot = tot + dz * (x1 * x1 + x1 * x2 + x2 * x2) / 6
            elif what == "Mz":
                tot = tot + (-dx) * (z1 * z1 + z1 * z2 + z2 * z2) / 6
            continue
        _, (cx, cz), r, _e, sg, k, _n = el
        (c0, s0), (c1, s1) = arc_ends(el)
        dS, dC = s1 - s0, c1 - c0                     # brackets of sin and cos
        iC, iS = dS, -dC                              # int cos, int sin over the signed angle
        phi = angc(k, sg)
        dSC = s1 * c1 - s0 * c0
        iCC = (phi + dSC).scale(F(1, 2))
        iSS = (phi - dSC).scale(F(1, 2))
        iSC = (s1 * s1 - s0 * s0) / 2
        iC3 = dS - (s1 ** 3 - s0 ** 3) / 3
        iS3 = -dC + (c1 ** 3 - c0 ** 3) / 3
        if what == "x":
            tot = tot + (phi.scale(cx) + r * iC).scale(r * sg)
        elif what == "z":
            tot = tot + (phi.scale(cz) + r * iS).scale(r * sg)
        elif what == "xz":
            tot = tot + (phi.scale(cx * cz) + (cx * r * iS + cz * r * iC + r * r * iSC)).scale(r * sg)
        elif what == "area":
            tot = tot + (phi.scale(r) + (cz * iS + cx * iC)).scale(-r / 2)
        elif what == "Mx":
            tot = tot + (iCC.scale(2 * cx * r) + (cx * cx * iC + r * r * iC3)).scale(r / 2)
        elif what == "Mz":
            tot = tot + (iSS.scale(2 * cz * r) + (cz * cz * iS + r * r * iS3)).scale(r / 2)
    return tot


def samples(P, n=8):
    """Exact (position, direction) samples: each line and each arc is cut at rational points.
       Arc points use e0*(1+i u)^2/(1+u^2), u = k*tan(turn/2)/n, so they are exact."""
    out = []
    for el in P:
        for k_ in range(n + 1):
            if el[0] == "L":
                out.append((cadd(el[1], cmul(C(el[3] * F(k_, n)), el[2])), el[2]))
            else:
                _, cen, r, e0, sg, k, _n = el
                rc, rs = ROT[k]
                t = rs / (1 + rc) * F(k_, n) * sg
                rot = ((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t))
                ex = cmul(e0, rot)
                out.append((cadd(cen, cmul(C(r), ex)), cmul(C(0, sg), ex)))
    return out


print("  splitter deflection: rational representative sin(theta) = %s" % s_th)
print("    = %s, inside the enclosure of lambda/d_220" % dec(s_th, 10, False))
print("  chosen:  drift S-A 50 mm; rho_A = 10 mm; leg slope sin(psi) = 3/5; rho_T = 2 mm; common straight segment 16 mm")
print("  solved:  leg A-T [mm] in", fmt(LEG, 8), "; X = |x_S| = |x_R| [mm] in", fmt(X, 8))
print("  theta [mrad] in", fmt(1000 * th_iv, 7), "; psi [mrad] in", fmt(1000 * ps_iv, 7))
print("  bend A: turn psi - theta [rad] in", fmt(ANG["A"], 7), ", arc [mm] in", fmt(RA * ANG["A"], 7))
print("  bend T: turn pi/2 + psi [rad] in", fmt(ANG["T"], 7), ", arc [mm] in", fmt(RT * ANG["T"], 7))
print("  nodes along arm U (x, z) [mm], direction (dx, dz):")
names = ["S -> drift", "A_UR arc", "leg A-T", "T arc", "segment", "B arc", "leg B-A", "A_LL arc", "drift -> R"]
su = samples(U, 1)
for i, nm in enumerate(names):
    (px_, pz_), (dx_, dz_) = su[2 * i]
    (qx_, qz_), _d = su[2 * i + 1]
    print("    %-11s (%9.5f, %9.5f) -> (%9.5f, %9.5f)  dir (%8.5f, %8.5f)"
          % (nm, px_, pz_, qx_, qz_, dx_, dz_))
sepA = 2 * DR * s_th
print("  arm separation at the end of the 50 mm drift [mm] in", fmt(sepA, 7))
check("C1 both central orbits, integrated from S through the magnets, end exactly on R = (-X, 0)",
      endU == endD == (-X, F(0)))
check("C2 arms leave S at +/-theta and reach R at +/-theta, with p sin(theta) = hbar g (interval)",
      U[0][2] == (-c_th, s_th) and D[0][2] == (-c_th, -s_th) and dirU == (-c_th, s_th) and
      dirD == (-c_th, -s_th) and ((h / lam) * s_th).overlaps(h / d220))
seg = [el for el in U if el[0] == "L"][2]
segD = [el for el in D if el[0] == "L"][2]
check("C3 the common straight segment is x = 0 from z = +8 to z = -8 mm (16 mm, fillets excluded), U down and D up",
      seg[1:] == ((0, Z0), (0, -1), 16) and segD[1:] == ((0, -Z0), (0, 1), 16))
check("C4 joints are continuous in position and direction; every drift length is positive",
      all(su[2 * i + 1] == su[2 * i + 2] for i in range(8)) and all(el[3] > 0 for el in U if el[0] == "L"))
LU, LD = length(U), length(D)
arm_iv = LU.iv()
print("  arm length [mm] in", fmt(arm_iv, 9), "= 100 + 2*leg + 16 + 20*(psi-theta) + 4*(pi/2+psi)")
check("C5 equal arm lengths (exact, as r + a*angle_A + t*angle_T)", LU == LD == Lin(2 * DR + 2 * LEG + 2 * Z0, 2 * RA, 2 * RT))


def reverse(P):
    """The same curve traversed backwards (exact element list)."""
    out_ = []
    for el in reversed(P):
        if el[0] == "L":
            out_.append(("L", cadd(el[1], cmul(C(el[3]), el[2])), cmul(C(-1), el[2]), el[3]))
        else:
            out_.append(("A", el[1], el[2], arc_ends(el)[1], -el[4], el[5], el[6]))
    return out_


sU, sD = samples(U), samples(D)
sR = [(p, (-d[0], -d[1])) for p, d in samples(reverse(U))]      # (U(T - t), v_U(T - t)) at the same t
nS = len(sU)
check("C6 D(t) = C2x U(t), position and direction, at %d equal-time points on lines and arcs (exact)" % nS,
      all(q == (p[0], -p[1]) and dq == (dp[0], -dp[1]) for (p, dp), (q, dq) in zip(sU, sD)))
check("C7 D(t) = Pi_x U(T - t) at the same points (exact)",
      all(q == (-p[0], p[1]) for (p, _a), (q, _b) in zip(sR, sD)))
check("C8 U(T - t) = -U(t) and v_U(T - t) = v_U(t) (exact)",
      all(q == (-p[0], -p[1]) and dq == dp for (p, dp), (q, dq) in zip(sR, sU)))
mU, mD = sU[4 * 9 + 4], sD[4 * 9 + 4]
check("C9 both arms are at the centre (0,0) at half the arm length, with directions -z (U) and +z (D)",
      mU == ((0, 0), (0, -1)) and mD == ((0, 0), (0, 1)))
aU, aD = integ(U, "area"), integ(D, "area")
half_r = U[:4] + [("L", (F(0), Z0), (F(0), F(-1)), Z0)]        # S -> centre along U; closing chord is radial
lobe = integ(half_r, "area").scale(2)
lobe_iv = lobe.iv()
print("  oriented lobe area (right lobe) [mm^2] in", fmt(lobe_iv, 8), "; left lobe is the exact negative")
check("C10 oriented area of the loop U - D is exactly 0 (figure eight), lobes are not 0",
      aU - aD == 0 and (lobe_iv.gt(0) or lobe_iv.lt(0)))
check("C11 int_U r ds = int_D r ds (exact), so uniform-field phases balance",
      integ(U, "x") == integ(D, "x") and integ(U, "z") == integ(D, "z"))
Mx, Mz = integ(U, "Mx") - integ(D, "Mx"), integ(U, "Mz") - integ(D, "Mz")
Mx_iv = Mx.iv()
if Mx_iv.hi < 0:
    Mx_iv = -Mx_iv
print("  first moment of the oriented loop area: |M_x| [mm^3] in", fmt(Mx_iv, 8), "; M_z = 0 exactly")


def chord_moment(P, n):
    pts = [p for p, _d in samples(P, n)]
    return sum((q[1] - p[1]) * (p[0] ** 2 + p[0] * q[0] + q[0] ** 2) / 6 for p, q in zip(pts, pts[1:]))


chord = abs(chord_moment(U, 200) - chord_moment(D, 200))
check("C12 M_z = 0 exactly; |M_x| agrees with an independent 200-chord polygon to 1e-5 relative",
      Mz == 0 and (Mx_iv - chord).within(-chord / 10 ** 5, chord / 10 ** 5))
Qd = integ(U, "xz") - integ(D, "xz")
Q_iv = Qd.iv()
if Q_iv.hi < 0:
    Q_iv = -Q_iv
print("  |int_U xz ds - int_D xz ds| [mm^3] in", fmt(Q_iv, 8))
check("C13 int_D xz ds = -int_U xz ds (exact), difference not 0", integ(D, "xz") == integ(U, "xz").scale(-1) and Q_iv.gt(0))

# magnets
check("C14 fields: C2x image (B_y -> -B_y for z -> -z) and Pi_x image (B_y -> B_y for x -> -x) of every magnet",
      FIELDS["T"] == -FIELDS["B"] and FIELDS["A_UR"] == -FIELDS["A_LR"] and FIELDS["A_UL"] == -FIELDS["A_LL"] and
      FIELDS["A_UR"] == FIELDS["A_UL"] and FIELDS["A_LR"] == FIELDS["A_LL"])


def poles_ok():
    """Sector pole pieces: arcs inside, straight parts outside (upper half; lower half by C2x)."""
    A_c = U[1][1]                                     # centre of the A_UR arc

    def in_T(p):
        x_, z_ = abs(p[0]), p[1]
        # boundary: z >= 8 and beyond the ray from (2, 8) with slope 4/3 (normal to the leg)
        return Z0 <= z_ <= 11 and (x_ - RT) * c_ps - (z_ - Z0) * s_ps <= 0

    def in_A(p):
        x_, z_ = abs(p[0]) - A_c[0], p[1] - A_c[1]    # between the two normals, pole from z = 0.5 to 4 mm
        return (-x_) * c_ps + z_ * s_ps <= 0 and (-x_) * c_th + z_ * s_th >= 0 and F(1, 2) <= p[1] <= 4
    ok = True
    for P in (U, D):
        for el in P:
            pts = [p for p, _d in samples([el], 16)]
            inner = pts[1:-1]
            if el[0] == "L":
                ok &= not any(in_T(p) or in_A(p) for p in inner)
            elif el[6] == "T":
                ok &= all(in_T(p) for p in pts)
            elif el[6] in ("A_UR", "A_UL"):
                ok &= all(in_A(p) for p in pts)
    return ok


check("C15 every arc lies inside its sector pole, every drift, leg and the segment lie outside (exact samples)", poles_ok())
quad_len = F(2)
check("C16 the 2 mm quadrupoles fit at the leg midpoints, > 4 mm clear of both bends", (LEG - quad_len) / 2 > 4)
# The reviewer's arithmetic for the ORIGINAL polygon (X = 6, H = 8, legs 10 mm, rho = 2 mm)
old_turn = cmul((F(0), F(1)), (F(3, 5), F(4, 5)))          # 90 deg + 53.13 deg
old_fillet = 2 * old_turn[1] / (1 + old_turn[0])           # rho*tan(turn/2)
old_straight = 16 - 2 * old_fillet
old_arc = 2 * (PI / 2 + atan_iv(F(3, 4)).__neg__() + PI / 2)   # rho*(pi/2 + 53.13 deg)
old_arm = 2 * (10 - old_fillet) + 2 * old_arc + old_straight
print("  original layout with 2 mm bends: fillet %s mm per side, straight segment %s mm, arm [mm] in %s"
      % (old_fillet, old_straight, fmt(old_arm, 5)))
check("C17 reviewer point 1 reproduced for the original layout: fillet 6 mm, straight 4 mm, arm 22 mm (not 36)",
      old_fillet == 6 and old_straight == 4 and old_arm.within(F("21.9"), F("22.1")))

negctl("original polygon: the leg S-T (10 mm, slope 4/5) leaves S at the splitter angle", lambda: sin_split.contains(F(4, 5)))
negctl("original polygon: 2 mm bends leave a 16 mm common straight segment", lambda: old_straight == 16)
negctl("drift shortened to 40 mm, other dimensions kept: orbit still has x = 0 segment and ends on R",
       lambda: build(SEQ_U, (-c_th, s_th), X, F(40), LEG)[1] == (-X, 0) and
       build(SEQ_U, (-c_th, s_th), X, F(40), LEG)[0][4][1] == (0, Z0))
s_half, c_half = rat_angle(sin_split / 2)
negctl("splitter deflection theta_Bragg instead of 2 theta_Bragg with the same dimensions still closes on R",
       lambda: build(SEQ_U, (-c_half, s_half), X, DR, LEG)[1] == (-X, 0))
negctl("arm length computed from the sharp-corner polygon (tangent vertices) equals the true arm length",
       lambda: not Iv(2 * (DR + RA * ROT["A"][1] / (1 + ROT["A"][0])) + 2 * (LEG + RA * ROT["A"][1] / (1 + ROT["A"][0])
                      + RT * ROT["T"][1] / (1 + ROT["T"][0])) + 2 * (Z0 + RT * ROT["T"][1] / (1 + ROT["T"][0]))).gt(arm_iv))
negctl("B magnet with the same polarity as T still routes arm U to R",
       lambda: build(SEQ_U, (-c_th, s_th), X, DR, LEG, dict(FIELDS, B=-1))[1] == (-X, 0))
negctl("Sagnac-type loop (both lobes with the same sign) has zero area", lambda: lobe.scale(2) == 0)
U_off, _p, _d = build(SEQ_U, (-c_th, s_th), X, DR, LEG)
D_off = [el for el in D]
U_off[-1] = ("L", U_off[-1][1], U_off[-1][2], DR - 1)
D_off[-1] = ("L", D_off[-1][1], D_off[-1][2], DR - 1)
negctl("recombiner plane 1 mm early: the arms still meet at one point", lambda: samples(U_off)[-1][0] == samples(D_off)[-1][0])

# ---------------------------------------------------------------------------
section("C'. Energy closure at R: first-order dispersion of the closed layout")
# Coordinates (q, q', delta): q = offset to the left of the direction of motion, delta = dp/p. Exact rationals.


def rm(A_, B_):
    return [[sum(A_[i][k_] * B_[k_][j] for k_ in range(3)) for j in range(3)] for i in range(3)]


def m_drift(L):
    return [[F(1), F(L), F(0)], [F(0), F(1), F(0)], [F(0), F(0), F(1)]]


def m_sector(r, rot, sg):
    cs, sn = rot                      # normal entry and exit; outside of a CCW bend (sg=+1) is q < 0
    return [[cs, r * sn, -sg * r * (1 - cs)], [-sn / r, cs, -sg * sn], [F(0), F(0), F(1)]]


def m_lens(P):
    return [[F(1), F(0), F(0)], [-F(P), F(1), F(0)], [F(0), F(0), F(1)]]


m_cryst = [[F(1), F(0), F(0)], [F(0), F(1), s_th / c_th], [F(0), F(0), F(1)]]   # fixed kick +hbar*g at S
m_cryst_R = [[F(1), F(0), F(0)], [F(0), F(1), -s_th / c_th], [F(0), F(0), F(1)]]   # fixed kick -hbar*g at R


def half_map(P):
    M_ = m_cryst
    for E_ in [m_drift(DR), m_sector(RA, ROT["A"], -1), m_drift(LEG / 2), m_lens(P), m_drift(LEG / 2),
               m_sector(RT, ROT["T"], +1), m_drift(Z0)]:
        M_ = rm(E_, M_)
    return M_


def full_map(P):
    M_ = half_map(P)
    for E_ in [m_drift(Z0), m_sector(RT, ROT["T"], -1), m_drift(LEG / 2), m_lens(P), m_drift(LEG / 2),
               m_sector(RA, ROT["A"], +1), m_drift(DR), m_cryst_R]:
        M_ = rm(E_, M_)
    return M_


w0, w1 = half_map(0)[0][2], half_map(1)[0][2]
Pq = -w0 / (w1 - w0)                                  # lens power [1/mm] with zero dispersion at the centre
M0, M1 = full_map(0), full_map(Pq)
print("  without quadrupoles: dispersion at R  dq/ddelta = %s mm, dq'/ddelta = %s" % (dec(M0[0][2], 6, False), dec(M0[1][2], 5, False)))
print("  quadrupole at each leg midpoint: 1/f = %s /mm, f = %s mm" % (dec(Pq, 7, False), dec(1 / Pq, 6, False)))
Gq = Brho * Pq * 1000 / (quad_len / 1000)
print("  gradient for 2 mm effective length [T/m] in", fmt(Gq, 5))
print("  bend-plane map S->R with quadrupoles: (q|q) = %s, (q|q') = %s mm, (q'|q) = %s /mm"
      % (dec(M1[0][0], 5, False), dec(M1[0][1], 5, False), dec(M1[1][0], 4, False)))
print("  centre of the segment, with quadrupoles: dx/ddelta = %s, |dx'/ddelta| = %s"
      % (half_map(Pq)[0][2], dec(abs(half_map(Pq)[1][2]), 5, False)))
check("C18 with 1/f = P the position and angle dispersion at R (after the crystal) are both exactly 0", M1[0][2] == 0 and M1[1][2] == 0)
Kr = [[F(-1), F(0), F(0)], [F(0), F(1), F(0)], [F(0), F(0), F(1)]]
MKm = rm(M1, Kr)
MK0 = rm(M0, Kr)
one3 = [[F(int(i == j)) for j in range(3)] for i in range(3)]
check("C19 inversion symmetry gives (M K)^2 = 1 with and without quadrupoles (exact)", rm(MKm, MKm) == one3 and rm(MK0, MK0) == one3)
negctl("layout without the quadrupoles recombines all energies at R", lambda: M0[0][2] == 0 and M0[1][2] == 0)

# independent nonlinear trace in binary64: circles of radius rho(1+delta), sector edges, thin quadrupoles


def trace(dl, P):
    s_, c_ = float(s_th), float(c_th)
    sp_, cp_ = 0.6, 0.8
    P = float(P)
    p = 1.0 + dl
    X_, D_, r_, ra_, z0_ = float(X), float(DR), float(RT), float(RA), float(Z0)
    CA = tuple(float(q) for q in U[1][1])
    A0 = (X_ - D_ * c_, D_ * s_)
    A1 = (CA[0] - ra_ * sp_, CA[1] - ra_ * cp_)
    CT, PT = (r_, z0_), (r_ * (1 + sp_), z0_ + r_ * cp_)
    Q_ = ((A1[0] + PT[0]) / 2, (A1[1] + PT[1]) / 2)
    st = {"p": (X_, 0.0), "d": (-math.sqrt(1 - (s_ / p) ** 2), s_ / p)}

    def to_line(C0, n):
        x_, d_ = st["p"], st["d"]
        t = ((C0[0] - x_[0]) * n[0] + (C0[1] - x_[1]) * n[1]) / (d_[0] * n[0] + d_[1] * n[1])
        st["p"] = (x_[0] + t * d_[0], x_[1] + t * d_[1])

    def mag(C0, n, R_, sg, goal):
        x_, d_ = st["p"], st["d"]
        cx, cz = x_[0] - sg * R_ * d_[1], x_[1] + sg * R_ * d_[0]
        m = (-n[1], n[0])
        ex, ez = C0[0] - cx, C0[1] - cz
        bb = ex * m[0] + ez * m[1]
        q = math.sqrt(bb * bb - ex * ex - ez * ez + R_ * R_)
        cand = [(C0[0] + t * m[0], C0[1] + t * m[1]) for t in (-bb + q, -bb - q)]
        y = min(cand, key=lambda w_: (w_[0] - goal[0]) ** 2 + (w_[1] - goal[1]) ** 2)
        st["p"], st["d"] = y, (-sg * (y[1] - cz) / R_, sg * (y[0] - cx) / R_)

    def quad(C0, n):
        to_line(C0, n)
        nl = (-n[1], n[0])
        q = (st["p"][0] - C0[0]) * nl[0] + (st["p"][1] - C0[1]) * nl[1]
        pl = p * (st["d"][0] * nl[0] + st["d"][1] * nl[1]) - P * q
        pa = math.sqrt(p * p - pl * pl)
        st["d"] = ((pa * n[0] + pl * nl[0]) / p, (pa * n[1] + pl * nl[1]) / p)

    def neg(a):
        return (-a[0], -a[1])
    ut, up_, dn = (-c_, s_), (-cp_, sp_), (0.0, -1.0)
    to_line(CA, ut)
    mag(CA, up_, ra_ * p, -1, A1)
    quad(Q_, up_)
    to_line(CT, up_)
    mag(CT, dn, r_ * p, 1, (0.0, z0_))
    to_line(neg(CT), dn)
    mag(neg(CT), up_, r_ * p, -1, neg(PT))
    quad(neg(Q_), up_)
    to_line(neg(CA), up_)
    mag(neg(CA), ut, ra_ * p, 1, neg(A0))
    to_line((-X_, 0.0), (1.0, 0.0))
    return st["p"][1], p * st["d"][1] - s_


h_ = 1e-6
eta0 = (trace(h_, 0)[0] - trace(-h_, 0)[0]) / (2 * h_)
eta1 = (trace(h_, Pq)[0] - trace(-h_, Pq)[0]) / (2 * h_)
t566 = (trace(h_, Pq)[0] + trace(-h_, Pq)[0]) / (2 * h_ * h_)
print("  [NUMERICAL] nonlinear off-energy trace: |dz/ddelta| = %.3f mm without, |dz/ddelta| < 1e-4 mm with quadrupoles;"
      " second order |z| = %.2e mm * delta^2" % (abs(eta0), abs(t566)))
check("C20 nonlinear trace: central orbit hits R to 1e-9 mm and confirms both dispersion values (dz = dq/cos(theta))",
      abs(trace(0.0, Pq)[0]) < 1e-9 and abs(abs(eta0) - abs(float(M0[0][2] / c_th))) < 1e-3 and abs(eta1) < 1e-4)

# ---------------------------------------------------------------------------
section("D. Spin-rotation pairing along arm U (planar design)")
bends = [ROT[el[5]] if el[4] > 0 else cconj(ROT[el[5]]) for el in U if el[0] == "A"]
bends = [cmul((c_th, -s_th), C(1))] + bends + [cmul((c_th, s_th), C(1))]    # crystal deflections at S and R
types = ["crystal", "mag", "mag", "mag", "mag", "crystal"]


def spin_pairing_ok(tps):
    n = len(bends)
    return all(tps[i] == tps[n - 1 - i] and cmul(bends[i], bends[n - 1 - i]) == C(1) for i in range(n))


prod = C(1)
for b in bends:
    prod = cmul(prod, b)
check("D1 net momentum rotation along U is the identity (on axis before S and after R)", prod == C(1))
check("D2 bends pair as (S,R), (A_UR,A_LL), (T,B): equal type, opposite angle -> net spin rotation 0", spin_pairing_ok(types))
negctl("recombiner-side bend A_LL made electrostatic while A_UR is magnetic",
       lambda: spin_pairing_ok(["crystal", "mag", "mag", "mag", "el", "crystal"]))

# ---------------------------------------------------------------------------
section("E. Certification of the off-diagonal element (finite exact instances)")
# E1: fringe formula and amplitude in the two-mode picture.
phases = [C(1), C(0, 1), C(-1), C(0, -1)]   # e^{i phi}, phi = 0, pi/2, pi, 3pi/2


def P_phi(M, rho, w):
    W = [[C(1), C(0)], [C(0), w]]
    return mtrace(mmul(M, mmul(W, mmul(rho, madj(W)))))


seed = [20261231]


def lcg():
    seed[0] = (1103515245 * seed[0] + 12345) % (1 << 31)
    return seed[0]


def rnd(den=97):
    return F(lcg() % (2 * den + 1) - den, den)


ok_formula = True
ok_amp = True
ok_bound = True
count = 0
while count < 200:
    pU = abs(rnd()) / 2
    pD = abs(rnd()) / 2
    cc = C(rnd() / 2, rnd() / 2)
    if cabs2(cc) > pU * pD:
        continue
    a = abs(rnd())
    d = abs(rnd())
    b = C(rnd() / 2, rnd() / 2)
    M = [[C(a), b], [cconj(b), C(d)]]
    IM = madd(meye(2), mscale(-1, M))
    if not (is_psd2(M) and is_psd2(IM)):
        continue
    rho = [[C(pU), cc], [cconj(cc), C(pD)]]
    Ps = []
    for w in phases:
        P = P_phi(M, rho, w)
        pred = a * pU + d * pD + 2 * cmul(cmul(cconj(b), cc), cconj(w))[0]
        ok_formula &= (P[1] == 0 and P[0] == pred)
        Ps.append(P[0])
    ok_amp &= ((Ps[0] - Ps[2]) ** 2 + (Ps[1] - Ps[3]) ** 2 == 16 * cabs2(b) * cabs2(cc))
    # peak-to-peak 4|b||c| <= 2|c|  <=>  |b|^2 <= 1/4
    ok_bound &= (cabs2(b) <= F(1, 4))
    count += 1
check("E1 P(phi) = a p_U + d p_D + 2 Re(b* c e^{-i phi}) on 200 random exact instances", ok_formula)
check("E2 fringe amplitude identity (P0-Ppi)^2+(Ppi/2-P3pi/2)^2 = 16|b|^2|c|^2", ok_amp)
check("E3 every sampled effect 0<=M<=1 has |M_DU| <= 1/2, hence peak-to-peak <= 2|rho_UD|", ok_bound)
Mt = [[C(F(1, 2)), C(F(1, 2))], [C(F(1, 2)), C(F(1, 2))]]
rt = [[C(F(1, 2)), C(F(1, 2))], [C(F(1, 2)), C(F(1, 2))]]
Pt = [P_phi(Mt, rt, w)[0] for w in phases]
check("E4 bound is tight: pure (|U>+|D>)/sqrt2 with projective readout gives peak-to-peak 1 = 2|rho_UD|",
      max(Pt) - min(Pt) == 1)
negctl("strengthened certificate 'peak-to-peak <= |rho_UD|' holds at the tight instance",
       lambda: max(Pt) - min(Pt) <= F(1, 2))

# E5: contraction of the off-diagonal block under arm-preserving channels (2x2 blocks).


def rotm(cs, sn):
    return [[C(cs), C(-sn)], [C(sn), C(cs)]]


def phasem(p, q):
    return [[p, C(0)], [C(0), q]]


kraus_sets = [
    ([mscale(F(3, 5), rotm(F(5, 13), F(12, 13))), mscale(F(4, 5), rotm(F(8, 17), F(15, 17)))],
     [mscale(F(5, 13), phasem(C(F(3, 5), F(4, 5)), C(1))), mscale(F(12, 13), rotm(F(7, 25), F(24, 25)))]),
    ([[[C(1), C(0)], [C(0), C(F(3, 5))]], [[C(0), C(F(4, 5))], [C(0), C(0)]]],
     [[[C(F(3, 5)), C(0)], [C(0), C(1)]], [[C(0), C(0)], [C(F(4, 5)), C(0)]]]),
    ([phasem(C(F(3, 5), F(4, 5)), C(F(5, 13), F(-12, 13)))],
     [rotm(F(20, 29), F(21, 29))]),
]


def kraus_complete(Ks):
    tot = [[C(0), C(0)], [C(0), C(0)]]
    for K in Ks:
        tot = madd(tot, mmul(madj(K), K))
    return tot == meye(2)


ok_complete = all(kraus_complete(A) and kraus_complete(Bk) for A, Bk in kraus_sets)
check("E5 Kraus completeness sum K^dag K = 1 for all test channels (exact)", ok_complete)
ok_contr = True
ntest = 0
for A, Bk in kraus_sets:
    if len(A) != len(Bk):
        # pad the shorter list with zero operators (still complete)
        z = [[C(0), C(0)], [C(0), C(0)]]
        while len(A) < len(Bk):
            A = A + [z]
        while len(Bk) < len(A):
            Bk = Bk + [z]
    for _ in range(40):
        Xm = [[C(rnd(), rnd()), C(rnd(), rnd())], [C(rnd(), rnd()), C(rnd(), rnd())]]
        Xp = [[C(0), C(0)], [C(0), C(0)]]
        for Ai, Bi in zip(A, Bk):
            Xp = madd(Xp, mmul(Ai, mmul(Xm, madj(Bi))))
        ok_contr &= tracenorm_le(Xp, Xm)
        ntest += 1
check("E6 ||sum_i A_i X B_i^dag||_1 <= ||X||_1 on %d instances (arm-preserving channels)" % ntest, ok_contr)


def mixing_channel_contracts():
    # Non-arm-preserving unitary on the two modes (a 'beam splitter' between U and D).
    Uk = [[C(F(3, 5)), C(F(-4, 5))], [C(F(4, 5)), C(F(3, 5))]]
    rho = [[C(F(9, 10)), C(0)], [C(0), C(F(1, 10))]]       # incoherent: rho_UD = 0
    out = mmul(Uk, mmul(rho, madj(Uk)))
    return cabs2(out[0][1]) <= cabs2(rho[0][1])


negctl("an arm-mixing (non arm-preserving) channel cannot create U-D coherence", mixing_channel_contracts)

# ---------------------------------------------------------------------------
section("F. Coulomb pair phase for the closed device")
ok_lor = True
for bq in [F(1, 2), F(3, 5), F(548, 1000), F(9, 10), F(1, 7)]:
    w = 2 * bq / (1 + bq * bq)
    g2 = 1 / (1 - bq * bq)
    ok_lor &= ((1 + bq * bq) / (2 * bq) == 1 / w)
    ok_lor &= (1 / (1 - w * w) == (g2 * (1 + bq * bq)) ** 2)
check("F1 lab-frame prefactor (1+beta^2)/(2 beta) equals 1/w_rel and gamma_rel = gamma^2(1+beta^2) (exact)", ok_lor)
grid = [F(1, 10), F(1, 3), F(1), F(2), F(7), F(50), F(1000), F(123456)]
ok_ineq = True
nineq = 0
for aa in grid:
    for bb in grid:
        if aa > bb:
            ok_ineq &= (Iv(aa).asinh() - Iv(bb).asinh()).lt(Iv(aa / bb).ln())
            nineq += 1
check("F2 asinh(a) - asinh(b) < ln(a/b) on %d grid pairs (interval-rigorous)" % nineq, ok_ineq)

print("  -- F.1 pair offset b on the shared line (finite beam radius) --")


def euler_gamma():
    n = 400
    H_ = Iv(0)
    for k_ in range(1, n + 1):
        H_ = H_ + Iv(F(1, k_))
    m = H_ - Iv(n).ln() - F(1, 2 * n) + F(1, 12 * n * n)
    return Iv(m.lo - F(1, 120 * n ** 4), m.hi)      # Euler-Maclaurin, alternating remainder


EG = euler_gamma()
bstar = F("0.0015")                                 # mm
wrad = (F("1.0009e-3"), F("1.0010e-3"))             # mm
check("F3 Gaussian beams with rms radius w = 1.001 um per axis have log-mean pair offset exp<ln b> = 2w exp(-gamma_E/2) = 1.5 um",
      EG.within(F("0.57721566"), F("0.57721567")) and
      (Iv(2 * wrad[0]).ln() - EG / 2).lt(Iv(bstar).ln()) and (Iv(2 * wrad[1]).ln() - EG / 2).gt(Iv(bstar).ln()))
Kc = alpha * (1 + beta * beta) / beta
sdK = Kc * PI / (2 * Iv(6).sqrt())
print("  K = alpha (1+beta^2)/beta in", fmt(Kc))
print("  rms spread of the cross-arm phase from the random offset, K pi/(2 sqrt 6) [rad] in", fmt(sdK, 5))

print("  -- F.2 common segment only (closed form): L = 16 mm, both pair types on the same line with the same b = 1.5 um --")
Lseg = 2 * Z0


def seg_same(sv, L=Lseg, b_=bstar):
    return alpha * (L - sv) / (beta * gam * (gam * gam * Iv(sv) * sv + Iv(b_) * b_).sqrt())


def seg_cross(sv, L=Lseg, b_=bstar):
    return Kc * (gam * (Iv(L) - sv) / b_).asinh()


S_LIST = [F(1), F(2), F(4), F(8), F(12), F(15)]
print("    s [mm]   Phi_same [rad]               Phi_cross [rad]              chi = same - cross [rad]")
for sv in S_LIST:
    a_, b_ = seg_same(sv), seg_cross(sv)
    print("    %5s    %s  %s  %s" % (sv, fmt(a_, 5), fmt(b_, 5), fmt(a_ - b_, 5)))
Phi_full, Phi_half = seg_cross(F(0)), seg_cross(Lseg / 2)
bound = Kc * Iv(2).ln()
print("  Phi_ctr(meet at centre) [rad] in", fmt(Phi_full, 7), "; Phi_ctr(|z_m| = 4 mm) in", fmt(Phi_half, 7))
print("  bound K ln 2 for eta = 1/2 [rad] in", fmt(bound, 7))
check("F4 Theorem 4 on the real segment: variation over |z_m| <= 4 mm is below K ln 2 < 0.0121 rad",
      all((Iv(g_ * Lseg / bstar).asinh() - Iv(g_ * Lseg / 2 / bstar).asinh()).lt(Iv(2).ln()) for g_ in (gam.lo, gam.hi))
      and bound.lt(F("0.0121")))
negctl("halved bound (K ln 2)/2 still dominates the variation", lambda: not (Phi_full - Phi_half).gt(bound / 2))
check("F5 segment only: same-arm phase changes by > 0.018 rad between s = 4 and 8 mm, cross-arm phase by < K ln(3/2)",
      (seg_same(F(4)) - seg_same(F(8))).gt(F("0.018")) and
      all((Iv(g_ * 12 / bstar).asinh() - Iv(g_ * 8 / bstar).asinh()).lt(Iv(F(3, 2)).ln()) for g_ in (gam.lo, gam.hi)))

print("  -- F.3 whole device, S to R, on the actual lines and arcs [NUMERICAL, binary64 quadrature] --")
fAL = float((alpha.lo + alpha.hi) / 2)
fBE = float((beta.lo + beta.hi) / 2)
fGA = float((gam.lo + gam.hi) / 2)
fK = float((Kc.lo + Kc.hi) / 2)


class FPath:
    """Binary64 copy of an exact element list; straight continuation outside [0, L] (used only for root finding)."""
    def __init__(self, P):
        self.el, self.br = [], [0.0]
        for el in P:
            if el[0] == "L":
                ln_ = float(el[3])
                self.el.append((0, float(el[1][0]), float(el[1][1]), float(el[2][0]), float(el[2][1])))
            else:
                a_ = ANG[el[5]]
                r = float(el[2])
                ln_ = r * float((a_.lo + a_.hi) / 2)
                self.el.append((1, float(el[1][0]), float(el[1][1]), r, math.atan2(float(el[3][1]), float(el[3][0])), el[4]))
            self.br.append(self.br[-1] + ln_)
        self.L = self.br[-1]

    def __call__(self, u_):
        i, n = 0, len(self.el)
        while i < n - 1 and u_ > self.br[i + 1]:
            i += 1
        q, w_ = self.el[i], u_ - self.br[i]
        if q[0] == 0:
            return q[1] + q[3] * w_, q[2] + q[4] * w_, q[3], q[4]
        a_ = q[4] + q[5] * w_ / q[3]
        return q[1] + q[3] * math.cos(a_), q[2] + q[3] * math.sin(a_), -q[5] * math.sin(a_), q[5] * math.cos(a_)


def gauss(n):
    xs, ws = [], []
    for i in range(n):
        x = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(60):
            p0, p1 = 1.0, x
            for k_ in range(2, n + 1):
                p0, p1 = p1, ((2 * k_ - 1) * x * p1 - (k_ - 1) * p0) / k_
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-15:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


GL8, GL12 = gauss(8), gauss(12)


def light_root(P2, x1, z1, b_, u0, eps):
    """Coordinate u2 = u0 - eps*beta*R of particle 2 on the past (eps=+1) or future (eps=-1) light cone of (x1,z1)."""
    lo_, hi_, R_ = 0.0, 2000.0, 1.0
    for _ in range(200):
        x2, z2, dx, dz = P2(u0 - eps * fBE * R_)
        X_, Z_ = x1 - x2, z1 - z2
        rr = math.sqrt(X_ * X_ + Z_ * Z_ + b_ * b_)
        f_ = rr - R_
        if f_ > 0:
            lo_ = R_
        else:
            hi_ = R_
        Rn = R_ - f_ / ((X_ * dx + Z_ * dz) * eps * fBE / rr - 1)
        if not (lo_ <= Rn <= hi_):
            Rn = 0.5 * (lo_ + hi_)
        done = abs(Rn - R_) < 1e-14 * (1 + R_)
        R_ = Rn
        if done:
            break
    return R_, u0 - eps * fBE * R_


def pair_phase(P1, P2, sv, b_, tol=1e-8, rule=GL8, cur=-1.0):
    """|phase| of e1 on P1 (ahead by sv in time*v) and e2 on P2, both events between S and R:
       alpha/beta * integral du1 (1/2) sum_{ret,adv} (1 - b1.b2)/(R -/+ R.b2)."""
    tot = 0.0
    for eps in (1, -1):
        def g(t):
            x1, z1, ux, uz = P1(t)
            R_, u2 = light_root(P2, x1, z1, b_, t - sv, eps)
            x2, z2, wx, wz = P2(u2)
            return (1 + cur * fBE * fBE * (ux * wx + uz * wz)) / (R_ - eps * fBE * ((x1 - x2) * wx + (z1 - z2) * wz))
        cuts = list(P1.br)
        im = []
        for u2 in P2.br:
            x2, z2, _a, _b = P2(u2)
            im.append(light_root(P1, x2, z2, b_, u2 + sv, -eps)[1])
        lo_, hi_ = max(0.0, im[0]), min(P1.L, im[-1])
        if hi_ <= lo_:
            continue
        m = (P1.L + sv) / 2                      # equal-time meeting point of counter-propagating pairs
        cuts += im + [m]
        k_ = b_ if b_ > 0 else 1.0
        while k_ < 4:
            cuts += [m - k_, m + k_]
            k_ *= 3
        pts = sorted({q for q in cuts if lo_ < q < hi_} | {lo_, hi_})

        def G(a_, c_):
            hh, mm_ = (c_ - a_) / 2, (a_ + c_) / 2
            return hh * sum(w_ * g(mm_ + hh * x_) for x_, w_ in zip(*rule))

        def ad(a_, c_, I_, dep):
            mm_ = (a_ + c_) / 2
            I1, I2 = G(a_, mm_), G(mm_, c_)
            if dep > 40 or abs(I1 + I2 - I_) < tol:
                return I1 + I2
            return ad(a_, mm_, I1, dep + 1) + ad(mm_, c_, I2, dep + 1)
        for a_, c_ in zip(pts, pts[1:]):
            if c_ - a_ > 1e-13:
                tot += ad(a_, c_, G(a_, c_), 0)
    return fAL / fBE * 0.5 * tot


# engine tests on straight lines with known closed forms
Ld = FPath([("L", (F(0), Z0), (F(0), F(-1)), Lseg)])
Lu = FPath([("L", (F(0), -Z0), (F(0), F(1)), Lseg)])
fb = float(bstar)


def exact_same(sv, L=16.0):          # both light-cone events on the line, b = 0
    return fAL * (L - fGA ** 2 * sv) / (fBE * fGA ** 2 * sv)


def exact_head_on(b_, L=16.0):       # meeting at the centre: |T| + beta sqrt(T^2+b^2) <= L
    lo_, hi_ = 0.0, L
    for _ in range(200):
        m = (lo_ + hi_) / 2
        if m + fBE * math.sqrt(m * m + b_ * b_) < L:
            lo_ = m
        else:
            hi_ = m
    return fK * math.asinh(lo_ / b_)


check("F6 engine equals the closed form for co-moving pairs on a line (s = 1, 5 mm), relative error < 1e-9",
      all(abs(pair_phase(Ld, Ld, q, 0.0) / exact_same(q) - 1) < 1e-9 for q in (1.0, 5.0)))
check("F7 engine equals the closed form K asinh(T*/b) for a head-on pair (b = 1.5 um, 1 mm), relative error < 1e-7",
      all(abs(pair_phase(Ld, Lu, 0.0, q) / exact_head_on(q) - 1) < 1e-7 for q in (fb, 1.0)))
negctl("engine with the wrong sign of the current-current term passes the head-on closed form",
       lambda: abs(pair_phase(Ld, Lu, 0.0, fb, cur=1.0) / exact_head_on(fb) - 1) < 1e-7)

PU, PD = FPath(U), FPath(D)
print("    arm length used: %.6f mm; b = 1.5 um for BOTH pair types; s = v * (arrival delay)" % PU.L)
print("    s [mm]   Phi_same   Phi_cross        chi")
DEV_S = [0.5, 1.0, 2.0, 4.0, 8.0, 12.0, 15.0, 20.0, 30.0, 50.0, 100.0]
dev = {}
for q in DEV_S:
    a_, b_ = pair_phase(PU, PU, q, fb), pair_phase(PU, PD, q, fb)
    dev[q] = (a_, b_)
    print("    %5.1f   %9.5f  %9.5f  %9.5f" % (q, a_, b_, a_ - b_ + 0.0 if abs(a_ - b_) > 5e-6 else 0.0))


def chi(q, b_=fb):
    return pair_phase(PU, PU, q, b_, 1e-7) - pair_phase(PU, PD, q, b_, 1e-7)


check("F8 Theorem 5(a): Phi_UU = Phi_DD and Phi_UD = Phi_DU, and exchange of integration particle (s -> -s) agrees, to 1e-7 rad",
      all(abs(pair_phase(PD, PD, q, fb) - dev[q][0]) < 1e-7 and abs(pair_phase(PD, PU, q, fb) - dev[q][1]) < 1e-7 and
          abs(pair_phase(PU, PU, -q, fb) - dev[q][0]) < 1e-7 and abs(pair_phase(PU, PD, -q, fb) - dev[q][1]) < 1e-7
          for q in (1.0, 4.0, 12.0, 30.0)))
check("F9 a finer rule (12-point Gauss, tolerance 1e-10) reproduces Phi_same and Phi_cross to 1e-7 rad",
      all(abs(pair_phase(PU, P2, q, fb, 1e-10, GL12) - dev[q][i]) < 1e-7
          for q in (1.0, 8.0, 15.0) for i, P2 in enumerate((PU, PD))))
slope = (pair_phase(PU, PD, 8.0, fb / 2) - pair_phase(PU, PD, 8.0, 2 * fb)) / math.log(4.0)
check("F10 dPhi_cross/d ln b = -K on the device (head-on logarithm), relative error < 1e-4; Phi_same is b-independent to 1e-5 rad",
      abs(slope / fK - 1) < 1e-4 and abs(pair_phase(PU, PU, 8.0, 2 * fb) - dev[8.0][0]) < 1e-5)
lo_, hi_ = 2.0, 4.0
for _ in range(20):
    mm_ = (lo_ + hi_) / 2
    if chi(mm_) > 0:
        lo_ = mm_
    else:
        hi_ = mm_
print("    chi changes sign at s = %.3f mm" % lo_)
dsame, dcross = dev[4.0][0] - dev[15.0][0], dev[4.0][1] - dev[15.0][1]
print("    change from s = 4 to 15 mm: Phi_same %.5f, Phi_cross %.5f, chi %.5f -> %.5f rad"
      % (dsame, dcross, dev[4.0][0] - dev[4.0][1], dev[15.0][0] - dev[15.0][1]))
check("F11 NEGATIVE FINDING on the device: from s = 4 to 15 mm Phi_same and Phi_cross both change by > 0.18 rad, chi by > 0.07 rad",
      dsame > 0.18 and dcross > 0.18 and abs((dev[4.0][0] - dev[4.0][1]) - (dev[15.0][0] - dev[15.0][1])) > 0.07)
negctl("the segment bound K ln(3/2) also limits the whole-device cross-arm change from s = 4 to 8 mm",
       lambda: dev[4.0][1] - dev[8.0][1] <= fK * math.log(1.5))
negctl("original Remark 4.3 geometry (same-arm d = 0, cross-arm d = 1 mm) gives the device chi(8 mm) within 0.01 rad",
       lambda: abs((pair_phase(PU, PU, 8.0, 0.0) - pair_phase(PU, PD, 8.0, 1.0)) - (dev[8.0][0] - dev[8.0][1])) < 0.01)
negctl("the 1 m / 1 mm parallel-line cross phase equals the device cross phase at s = 8 mm within 0.05 rad",
       lambda: abs(float((Kc * (gam * F(1000) / 1).asinh()).lo) - dev[8.0][1]) < 0.05)

print("  -- F.4 single-electron fringe: Coulomb dephasing by a random second electron --")
edges = [0.05]
while edges[-1] * 1.3 < 2.0:
    edges.append(edges[-1] * 1.3)
edges += [2.0, 3.0, 5.0, 8.0, 12.0, 14.0, 15.0, 15.5, 15.8, 16.0, 16.2, 16.5, 17.0, 18.0, 20.0, 25.0, 35.0, 60.0, 120.0, 250.0]


def deph(rule):
    tot = 0.0
    for a_, c_ in zip(edges, edges[1:]):
        hh, mm_ = (c_ - a_) / 2, (a_ + c_) / 2
        tot += hh * sum(w_ * (1 - math.cos(chi(mm_ + hh * x_))) for x_, w_ in zip(*rule))
    return tot


J8, J5 = deph(GL8), deph(gauss(6))
print("    J = int (1 - cos chi(s)) ds = %.3f mm (s > 0.05 mm), plus at most 0.1 mm from s < 0.05 mm" % J8)
fv, fe = float((v.lo + v.hi) / 2), float(e)
loss = 2 * 1e-12 / (fe * fv) * (J8 + 0.1) * 1e-3
print("    1 pA: Coulomb visibility factor exp(-2 I J/(e v)) >= 1 - %.2e" % loss)
Imax = math.log(1 / 0.9) * fe * fv / (2 * (J8 + 0.1) * 1e-3)
print("    current for a Coulomb visibility factor 0.9 (same model): %.2f nA" % (Imax * 1e9))
check("F12 quadrature of J is stable (6- vs 8-point rule) to 2 percent and the 1 pA Coulomb visibility loss is < 3e-4",
      abs(J8 - J5) < 0.02 * J8 and loss < 3e-4)

print("  -- F.5 BENCHMARK ONLY (parallel lines, not this device) --")
p051 = alpha * F(1) / (beta * F("0.026"))
print("  Even-Haim et al. example (s = 2.6 cm, L = 1 m), non-relativistic [rad] in", fmt(p051, 6))
print("  same example with co-moving relativistic factor 1/gamma^2  [rad] in", fmt(p051 / (gam * gam), 6))
check("F13 benchmark: the co-moving formula reproduces the quoted 0.51 rad of arXiv:2507.09243",
      p051.within(F("0.505"), F("0.515")))

# ---------------------------------------------------------------------------
section("G. Coherence budget numbers for the closed layout")
hb_e = hbar / e                                  # V s
ln2 = Iv(2).ln()
out = {}
for fwhm in [F("0.3"), F("0.7")]:
    sig = Iv(fwhm) / (2 * (2 * ln2).sqrt())
    lc = hb_e * v / sig                           # m
    dLmax = (2 * (Iv(F(10, 9)).ln())).sqrt() * lc
    out[fwhm] = (sig, lc, dLmax)
    print("  FWHM %s eV: sigma_E [eV] in %s; hbar v/sigma_E [m] in %s; dL_max(V>=0.9) [m] in %s"
          % (dec(fwhm, 1, False), fmt(sig, 6), fmt(lc, 6), fmt(dLmax, 6)))
check("G1 chromatic path tolerance for 0.3 eV FWHM lies in (0.3, 0.5) um", out[F("0.3")][2].within(F("3e-7"), F("5e-7")))
amir = F("0.001")
expo = (2 * amir / out[F("0.3")][1]) * (2 * amir / out[F("0.3")][1]) / 2
print("  one-sided mirror 1 mm from the crossing: visibility exponent in", fmt(expo, 6))
check("G2 one-sided mirror layout: Gaussian visibility factor exp(-x) with x > 10^6", expo.gt(F(10) ** 6))
Tarm = (arm_iv / 1000) / v
rate = Iv(F("1e-12")) / e
occ = 2 * rate * Tarm
print("  transit time of one arm [s] in", fmt(Tarm, 6), "; crossing time [s] in", fmt(Tarm / 2, 6))
print("  1 pA: P(another electron inside during transit) <= 2 r T in", fmt(occ, 6))
check("G3 single-electron regime at 1 pA: overlap probability < 1.3e-2", occ.lt(F("1.3e-2")))
e_hb = 1 / hb_e                                  # 1/(T m^2)
grad_sens = e_hb * (Mx_iv / F(10) ** 9)          # rad per (T/m)
Gtol = F("0.1") / grad_sens
A_lobe = lobe_iv if lobe_iv.lo > 0 else -lobe_iv
A_sag = 2 * A_lobe / F(10) ** 6                  # m^2, Sagnac-type comparison loop
B_sag = F("0.1") / (e_hb * A_sag)
print("  e/hbar [1/(T m^2)] in", fmt(e_hb))
print("  figure-eight: phase per unit gradient dB_y/dx [rad/(T/m)] in", fmt(grad_sens, 6))
print("  figure-eight: gradient-noise tolerance for 0.1 rad [T/m] in", fmt(Gtol, 6))
print("  Sagnac-type loop (area 2 x lobe) [mm^2] in", fmt(2 * A_lobe, 6), ": uniform-field tolerance for 0.1 rad [T] in", fmt(B_sag, 6))
check("G4 gradient tolerance of the closed layout lies in (1e-11, 1e-10) T/m", Gtol.within(F("1e-11"), F("1e-10")))
check("G5 Sagnac-type comparison loop would need uniform-field stability < 1 pT", B_sag.lt(F("1e-12")))
negctl("the original polygon tolerance 3.43e-10 T/m still holds for the closed layout", lambda: not Gtol.lt(F("3.42e-10")))
rot_sens = 2 * Etot * e * A_sag / (hbar * c * c)
print("  Sagnac-type loop rotation sensitivity [rad per rad/s] in", fmt(rot_sens, 6), "(figure-eight: 0 at first order)")
quad_sens = (e_hb / v) * (Q_iv / F(10) ** 9)
print("  electric quadrupole K_xz sensitivity [rad per V/m^2] in", fmt(quad_sens, 6))
knob = e_hb * (Iv(F("0.001")) / v)
print("  phase knob: 1 mm electrode on one leg [rad per V] in", fmt(knob, 6))
check("G6 phase-knob scale is between 1e3 and 1e5 rad/V", knob.within(F(1000), F(100000)))
print("  magnet fields [T]: T and B (2 mm radius) in", fmt(Brho / F("0.002"), 6), "; A magnets (10 mm radius) in", fmt(Brho / F("0.010"), 6))
k0 = 2 * PI / lam                                # 1/m


def kick(P, name):
    """(p_out - p_in)/p of an arm at a magnet, exact; 0 if the arm does not pass it."""
    for i, el in enumerate(P):
        if el[0] == "A" and el[6] == name:
            return csub(P[i + 1][2], P[i - 1][2])
    return C(0)


def rel_kick(name):
    return csub(kick(U, name), kick(D, name))


tot_k = C(0)
for nm in FIELDS:
    tot_k = cadd(tot_k, rel_kick(nm))
kT, kA = rel_kick("T"), rel_kick("A_UR")
sensT = k0 * abs(kT[0])
sensA = k0 * Iv(cabs2(kA)).sqrt()
sensX = 4 * PI / d220
print("  rigid-shift phase, T magnet along x [rad/pm] in", fmt(sensT / F(10) ** 12, 5), "; 0.1 rad at [pm]", fmt(F(10) ** 11 / sensT, 4))
print("  rigid-shift phase, one A magnet, worst direction [rad/pm] in", fmt(sensA / F(10) ** 12, 5), "; 0.1 rad at [pm]", fmt(F(10) ** 11 / sensA, 4))
print("  rigid-shift phase, crystal S against R along z [rad/pm] in", fmt(sensX / F(10) ** 12, 5), "; 0.1 rad at [pm]", fmt(F(10) ** 11 / sensX, 4))
check("G7 common translation of all magnets gives 0; T shift along z gives 0; T and B shifts along x cancel when equal (exact)",
      tot_k == (0, 0) and kT[1] == 0 and kT[0] == -rel_kick("B")[0] != 0)
negctl("a 1 pm shift of the T magnet along x changes the phase by less than 0.1 rad", lambda: (sensT / F(10) ** 12).lt(F("0.1")))
sig3 = out[F("0.3")][0]
shear = 2 * abs(M0[0][2]) * sig3 / Erho
tilt = 2 * abs(M0[1][2]) * sig3 / Erho
print("  without quadrupoles, 1-sigma energy (0.3 eV FWHM): arm shear at R [mm] in", fmt(shear, 4), ", relative tilt [rad] in", fmt(tilt, 4),
      ", fringe period lambda/tilt [m] in", fmt(lam / tilt, 4))
check("G8 without quadrupoles the 1-sigma shear at R exceeds 0.5 um, so the achromatic condition C18 is needed", shear.gt(F("0.0005")))

# ---------------------------------------------------------------------------
print("")
nm = len(RESULTS)
npass = sum(1 for _, ok in RESULTS if ok)
nn = len(NEG)
ndet = sum(1 for _, ok in NEG if ok)
print("SUMMARY: %d/%d main checks passed; %d/%d negative-control mutations detected." % (npass, nm, ndet, nn))
if npass == nm and ndet == nn and nn >= 8:
    print("RESULT: ALL CHECKS PASSED")
    sys.exit(0)
print("RESULT: FAILURE")
sys.exit(1)
