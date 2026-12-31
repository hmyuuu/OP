#!/usr/bin/env python3
"""verify_all.py -- Physics Commons PC-5961 (PC-005961), Partial Result verifier.

Counter-propagating 100 keV electron interferometer ("C2x/PxT figure-eight design").
Author: Huai-Ming Yu (Independent researcher, https://github.com/hmyuuu).

Properties:
  * Python standard library only (fractions, math.isqrt, sys).
  * No network, no files read or written, no threads, no randomness except a
    fixed-seed integer LCG. The output is deterministic.
  * Exact arithmetic with fractions.Fraction for all geometric, algebraic and
    matrix identities.
  * Outward-rounded dyadic interval arithmetic (precision 2^-200) for sqrt, ln,
    asinh and pi. Each printed interval encloses the true value, given that the
    measured CODATA constants lie in their +/-3 sigma bands.
  * Every main check must pass. Every negative-control mutation must be
    detected (the mutated check must FAIL). The exit code is 0 only if both hold.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
"""
from fractions import Fraction as F
from math import isqrt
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

# splitter: Si(220) +/-g at normal incidence, sin(theta) = lambda/d220, d220 = a/sqrt(8)
d220 = a_si / Iv(8).sqrt()
sin_split = lam / d220
print("  d_220(Si) [m] in", fmt(d220))
print("  sin(theta_split) = lambda/d_220 in", fmt(sin_split))
sep50 = 2 * F("0.05") * sin_split   # small-angle separation after 50 mm (tan ~ sin, rel. err < 2e-4)
print("  arm separation after 50 mm drift ~ 2*L*sin(theta) [m] in", fmt(sep50, 6))
Bmag = Brho / F("0.002")
print("  dipole field for 2 mm bend radius [T] in", fmt(Bmag, 6))
check("B5 split angle sin(theta) in (0.019, 0.020)", sin_split.within(F("0.019"), F("0.020")))

# ---------------------------------------------------------------------------
section("C. Exact geometry of the polygonal design (units: mm; plane y = 0)")
X, H = F(6), F(8)
S = (X, F(0), F(0))
Tv = (F(0), F(0), H)
Bv = (F(0), F(0), -H)
R = (-X, F(0), F(0))
U = [S, Tv, Bv, R]
D = [S, Bv, Tv, R]


def sub3(a, b):
    return tuple(a[i] - b[i] for i in range(3))


def add3(a, b):
    return tuple(a[i] + b[i] for i in range(3))


def sc3(s, a):
    return tuple(F(s) * a[i] for i in range(3))


def dot3(a, b):
    return sum(a[i] * b[i] for i in range(3))


def cross3(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def exact_len(a, b):
    d2 = dot3(sub3(b, a), sub3(b, a))
    n, dd = d2.numerator, d2.denominator
    rn, rd = isqrt(n), isqrt(dd)
    assert rn * rn == n and rd * rd == dd, "segment length not rational"
    return F(rn, rd)


def path_len_iv(P):
    tot = Iv(0)
    for i in range(len(P) - 1):
        d = sub3(P[i + 1], P[i])
        tot = tot + Iv(dot3(d, d)).sqrt()
    return tot


def path_len(P):
    return sum(exact_len(P[i], P[i + 1]) for i in range(len(P) - 1))


def point_at(P, s):
    s = F(s)
    for i in range(len(P) - 1):
        L = exact_len(P[i], P[i + 1])
        if s <= L:
            return add3(P[i], sc3(s / L, sub3(P[i + 1], P[i]))), sc3(1 / L, sub3(P[i + 1], P[i]))
        s -= L
    raise AssertionError("beyond path")


def C2x(p):
    return (p[0], -p[1], -p[2])


def Pix(p):
    return (-p[0], p[1], p[2])


LU, LD = path_len(U), path_len(D)
print("  arm lengths L_U = %s mm, L_D = %s mm" % (LU, LD))
check("C1 equal arm lengths (exact)", LU == LD == 2 * exact_len(S, Tv) + 2 * H)
samples = [F(k, 4) for k in range(0, 4 * int(LU) + 1)]
ok_c2x = all(point_at(D, s)[0] == C2x(point_at(U, s)[0]) for s in samples)
ok_pix = all(point_at(D, s)[0] == Pix(point_at(U, LU - s)[0]) for s in samples)
check("C2 D(t) = C2x U(t) at all %d sample times (exact)" % len(samples), ok_c2x)
check("C3 D(t) = Pi_x U(T - t) at all sample times (exact)", ok_pix)
sc = exact_len(S, Tv) + H
pu, du = point_at(U, sc)
pd, dd_ = point_at(D, sc)
check("C4 both packets at the centre (0,0,0) at the same time s = %s mm" % sc, pu == pd == (0, 0, 0))
check("C5 directions there are -z (U) and +z (D): exactly opposite momenta", du == (0, 0, -1) and dd_ == (0, 0, 1))


def loop_of(Up, Dp):
    return Up + list(reversed(Dp))[1:]


def oriented_area_y(P):
    """y-component of (1/2) closed-loop integral r x dr for a polygon in the xz-plane: z dx - x dz."""
    A = F(0)
    for i in range(len(P) - 1):
        (x1, _, z1), (x2, _, z2) = P[i], P[i + 1]
        A += (z1 * x2 - x1 * z2)
    return A / 2


def moment_x(P):
    # integral over enclosed (oriented) region of x dA, via closed integral of (x^2/2) dz
    M = F(0)
    for i in range(len(P) - 1):
        (x1, _, z1), (x2, _, z2) = P[i], P[i + 1]
        M += (z2 - z1) * (x1 * x1 + x1 * x2 + x2 * x2) / 6
    return M


def moment_z(P):
    M = F(0)
    for i in range(len(P) - 1):
        (x1, _, z1), (x2, _, z2) = P[i], P[i + 1]
        M -= (x2 - x1) * (z1 * z1 + z1 * z2 + z2 * z2) / 6
    return M


def centroid_int(P):
    tot = (F(0), F(0), F(0))
    for i in range(len(P) - 1):
        L = exact_len(P[i], P[i + 1])
        tot = add3(tot, sc3(L / 2, add3(P[i], P[i + 1])))
    return tot


def xz_int(P):
    tot = F(0)
    for i in range(len(P) - 1):
        L = exact_len(P[i], P[i + 1])
        (x1, _, z1), (x2, _, z2) = P[i], P[i + 1]
        # integral_0^1 (x1+(x2-x1)u)(z1+(z2-z1)u) du * L
        tot += L * (x1 * z1 + (x1 * (z2 - z1) + z1 * (x2 - x1)) / 2 + (x2 - x1) * (z2 - z1) / 3)
    return tot


loop = loop_of(U, D)
A_loop = oriented_area_y(loop)
lobeR = oriented_area_y([S, Tv, Bv, S])
lobeL = oriented_area_y([Bv, R, Tv, Bv])
print("  oriented lobe areas: right %s mm^2, left %s mm^2" % (lobeR, lobeL))
check("C6 oriented area of loop U - D is exactly 0 (figure-eight)", A_loop == 0 and lobeR == -lobeL != 0)
dcen = sub3(centroid_int(U), centroid_int(D))
check("C7 time-weighted centroid difference int_U r ds - int_D r ds = 0 (exact)", dcen == (0, 0, 0))
Mx, Mz = moment_x(loop), moment_z(loop)
print("  first moments of the oriented loop area: M_x = %s mm^3, M_z = %s mm^3" % (Mx, Mz))
check("C8 |M_x| = (2/3) X^2 H and M_z = 0", abs(Mx) == F(2, 3) * X * X * H and Mz == 0)
Qu, Qd = xz_int(U), xz_int(D)
print("  int_U x z ds = %s mm^3, int_D x z ds = %s mm^3" % (Qu, Qd))
check("C9 int_U xz ds - int_D xz ds = 2 l X H / 3", Qu - Qd == 2 * exact_len(S, Tv) * X * H / 3)

# Magnet polarity: electron (q = -1) Lorentz force F = -(v x B) must point along the turn.


def turn_ok(vin, vout, Bf):
    Fv = sc3(-1, cross3(vin, Bf))
    n = sub3(sc3(dot3(vin, vin), vout), sc3(dot3(vout, vin), vin))
    return cross3(Fv, n) == (0, 0, 0) and dot3(Fv, n) > 0


B_top = (F(0), F(-1), F(0))
B_bot = C2x(B_top)          # C2x is a proper rotation: B(R r) = R B(r)
d_ST, d_TB, d_BR = sub3(Tv, S), sub3(Bv, Tv), sub3(R, Bv)
d_SB, d_BT, d_TR = sub3(Bv, S), sub3(Tv, Bv), sub3(R, Tv)


def magnets_ok(Bt, Bb):
    return (turn_ok(d_ST, d_TB, Bt) and turn_ok(d_BT, d_TR, Bt) and
            turn_ok(d_TB, d_BR, Bb) and turn_ok(d_SB, d_BT, Bb))


check("C10 one top dipole turns U in (from S) and D out (to R); C2x-image bottom dipole does the converse",
      magnets_ok(B_top, B_bot))
check("C11 top dipole obeys Pi_x T symmetry: B(Pi_x r) = Pi_x B(r) for uniform B_y", Pix(B_top) == B_top)
interior = [F(2 * k + 1, 8) for k in range(0, 4 * int(LU))]   # never on a vertex
dmid_ok = all(point_at(U, LU - s)[1] == point_at(U, s)[1] for s in interior)
inv_ok = all(point_at(U, LU - s)[0] == sc3(-1, point_at(U, s)[0]) for s in samples)
check("C12 U(T - t) = -U(t) (inversion) and velocity palindrome v_U(T - t) = v_U(t)", inv_ok and dmid_ok)

negctl("Sagnac-type layout (recombine on the split side) has zero loop area",
       lambda: oriented_area_y(loop_of([S, Tv, Bv, S], [S, Bv, Tv, S])) == 0)
R2 = (-X + 1, F(0), F(0))
negctl("recombiner displaced by 1 mm keeps loop area 0 and centroid balance",
       lambda: oriented_area_y(loop_of([S, Tv, Bv, R2], [S, Bv, Tv, R2])) == 0 and
       sub3(centroid_int([S, Tv, Bv, R2]), centroid_int([S, Bv, Tv, R2])) == (0, 0, 0))
S2 = (X, F(0), F(1))
negctl("splitter displaced 1 mm along z keeps equal arm lengths (interval test)",
       lambda: not (path_len_iv([S2, Tv, Bv, R]) - path_len_iv([S2, Bv, Tv, R])).gt(0) and
       not (path_len_iv([S2, Tv, Bv, R]) - path_len_iv([S2, Bv, Tv, R])).lt(0))
negctl("bottom dipole with the same polarity as the top dipole still routes both arms",
       lambda: magnets_ok(B_top, B_top))

# ---------------------------------------------------------------------------
section("D. Spin-rotation pairing along arm U (planar design)")
# Direction sequence (unit vectors, exact 3-4-5): beam enters along -x, leaves along -x.
u = lambda vec: sc3(1 / exact_len((0, 0, 0), vec), vec)
dirs = [(-1, 0, 0), u(d_ST), u(d_TB), u(d_BR), (-1, 0, 0)]
dirs = [tuple(F(x) for x in d) for d in dirs]
types = ["mag", "mag", "mag", "mag"]        # bend element type at S, T, B, R


def rot_c(a, b):
    """In-plane rotation a->b as an exact unit complex number in the (x,z) plane."""
    za = C(a[0], a[2])
    zb = C(b[0], b[2])
    return cmul(zb, cconj(za))


bends = [rot_c(dirs[i], dirs[i + 1]) for i in range(4)]


def spin_pairing_ok(tps):
    n = len(bends)
    for i in range(n):
        j = n - 1 - i
        if tps[i] != tps[j]:
            return False
        if cmul(bends[i], bends[j]) != C(1):
            return False
    return True


prod = C(1)
for b in bends:
    prod = cmul(prod, b)
check("D1 net momentum rotation along U is the identity", prod == C(1))
check("D2 bends pair as (S,R), (T,B): equal element type, opposite angle -> net spin rotation 0",
      spin_pairing_ok(types))
negctl("recombiner-side bend made electrostatic while splitter-side bend is magnetic",
       lambda: spin_pairing_ok(["mag", "mag", "mag", "el"]))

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
section("F. Coulomb pair phase: counter- vs co-propagating (straight-line eikonal model)")
# F1: Lorentz-invariance identity at rational beta: prefactor (1+b^2)/(2b) = 1/w, w = 2b/(1+b^2),
#     and gamma_w = gamma^2 (1+b^2)
ok_lor = True
for bq in [F(1, 2), F(3, 5), F(548, 1000), F(9, 10), F(1, 7)]:
    w = 2 * bq / (1 + bq * bq)
    g2 = 1 / (1 - bq * bq)
    ok_lor &= ((1 + bq * bq) / (2 * bq) == 1 / w)
    ok_lor &= (1 / (1 - w * w) == (g2 * (1 + bq * bq)) ** 2)
check("F1 lab-frame prefactor (1+beta^2)/(2 beta) equals 1/w_rel and gamma_rel = gamma^2(1+beta^2) (exact)", ok_lor)
# F2: asinh(a) - asinh(b) <= ln(a/b) for a >= b > 0 (grid, interval-rigorous)
grid = [F(1, 10), F(1, 3), F(1), F(2), F(7), F(50), F(1000), F(123456)]
ok_ineq = True
nineq = 0
for aa in grid:
    for bb in grid:
        if aa > bb:
            lhs = Iv(aa).asinh() - Iv(bb).asinh()
            rhs = Iv(aa / bb).ln()
            ok_ineq &= lhs.lt(rhs)
            nineq += 1
check("F2 asinh(a) - asinh(b) < ln(a/b) on %d grid pairs (interval-rigorous)" % nineq, ok_ineq)
Kc = alpha * (1 + beta * beta) / beta
Lc, dc = F(1), F("0.001")
argF = gam * Lc / dc
Phi_full = Kc * argF.asinh()
Phi_half = Kc * (argF / 2).asinh()
var = Phi_full - Phi_half
bound = Kc * Iv(2).ln()
print("  K = alpha (1+beta^2)/beta              in", fmt(Kc))
print("  Phi(meet at centre), L=1 m, d=1 mm [rad] in", fmt(Phi_full))
print("  Phi(meet at |z_m| = L/4)          [rad] in", fmt(Phi_half))
print("  bound K ln 2 for eta = 1/2         [rad] in", fmt(bound))
check("F3 variation over meeting points |z_m| <= L/4 is below K ln 2 (eta=1/2)", var.lt(bound))
check("F4 K ln 2 < 0.0121 rad (separation-insensitive to 1.2 percent of a radian)", bound.lt(F("0.0121")))
negctl("halved bound (K ln 2)/2 still dominates the variation", lambda: not var.gt(bound / 2))


def Phi_co(s, dd, L, rel=True):
    g = gam if rel else Iv(1)
    return alpha * (L - s) / (beta * g * (g * g * Iv(s) * s + Iv(dd) * dd).sqrt())


p051 = alpha * F(1) / (beta * F("0.026"))
print("  Even-Haim et al. example (2.6 cm, 1 m), non-relativistic [rad] in", fmt(p051, 6))
print("  same example with co-moving relativistic factor 1/gamma^2  [rad] in", fmt(p051 / (gam * gam), 6))
check("F5 reproduces the quoted 0.51 rad of arXiv:2507.09243 (non-relativistic formula)",
      p051.within(F("0.505"), F("0.515")))
pc1 = Phi_co(F("0.01"), dc, Lc)
pc4 = Phi_co(F("0.04"), dc, Lc)
print("  co-propagating pair phase, s = 1 cm / 4 cm [rad]:", fmt(pc1, 6), fmt(pc4, 6))
check("F6 co-propagating pair phase changes by > 0.5 rad between s = 1 cm and 4 cm", (pc1 - pc4).gt(F("0.5")))
negctl("co-propagating pair phase obeys the same separation-independent bound K ln 2",
       lambda: not (pc1 - pc4).gt(bound))
# F7: honest residual. In free space the twisting strength of a pair is the difference
# chi(s) = Phi_same(s) - Phi_cross(s): same-arm pairs co-move on one line at separation s
# (shared-segment time (L-s)/v), cross-arm pairs meet at z_m = s/2 (X = L - s).


def Phi_same(s, L):
    return alpha * (L - s) / (beta * gam * gam * Iv(s))


def Phi_cross(s, L, dd):
    return Kc * (gam * (Iv(L) - s) / dd).asinh()


s1, s2 = F("0.1"), F("0.5")
ps1, ps2 = Phi_same(s1, Lc), Phi_same(s2, Lc)
px1, px2 = Phi_cross(s1, Lc, dc), Phi_cross(s2, Lc, dc)
print("  free space, L = 1 m, d = 1 mm: Phi_same(0.1 m), Phi_same(0.5 m) [rad]:", fmt(ps1, 6), fmt(ps2, 6))
print("  free space, L = 1 m, d = 1 mm: Phi_cross(0.1 m), Phi_cross(0.5 m) [rad]:", fmt(px1, 6), fmt(px2, 6))
print("  twisting chi = Phi_same - Phi_cross at 0.1 m, 0.5 m [rad]:", fmt(ps1 - px1, 6), fmt(ps2 - px2, 6))
check("F7 cross-arm term varies by < K ln(9/5) between s = 0.1 m and 0.5 m (log-robust)",
      (px1 - px2).lt(Kc * Iv(F(9, 5)).ln()))
check("F8 RESIDUAL (negative finding): same-arm term varies by > 0.07 rad over the same range",
      (ps1 - ps2).gt(F("0.07")))

# ---------------------------------------------------------------------------
section("G. Coherence budget numbers for the design point")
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
Lm = F(LU) / 1000                               # m
Tarm = Iv(Lm) / v
rate = Iv(F("1e-12")) / e
occ = 2 * rate * Tarm
print("  transit time of one arm [s] in", fmt(Tarm, 6), "; crossing time [s] in", fmt(Iv(F(sc) / 1000) / v, 6))
print("  1 pA: P(another electron inside during transit) <= 2 r T in", fmt(occ, 6))
check("G3 single-electron regime at 1 pA: overlap probability < 3e-3", occ.lt(F("3e-3")))
e_hb = 1 / hb_e                                  # 1/(T m^2)
Mx_m = Iv(abs(Mx)) / F(10) ** 9
grad_sens = e_hb * Mx_m                          # rad per (T/m)
Gtol = F("0.1") / grad_sens
A_sag = Iv(2 * abs(lobeR)) / F(10) ** 6          # m^2, Sagnac-type comparison loop
B_sag = F("0.1") / (e_hb * A_sag)
print("  e/hbar [1/(T m^2)] in", fmt(e_hb))
print("  figure-eight: phase per unit gradient dB_y/dx [rad/(T/m)] in", fmt(grad_sens, 6))
print("  figure-eight: gradient-noise tolerance for 0.1 rad [T/m] in", fmt(Gtol, 6))
print("  Sagnac-type loop (area %s mm^2): uniform-field tolerance for 0.1 rad [T] in %s" % (2 * abs(lobeR), fmt(B_sag, 6)))
check("G4 figure-eight rejects uniform B; gradient tolerance > 0.3 nT/m", Gtol.gt(F("3e-10")))
check("G5 Sagnac-type comparison loop would need uniform-field stability < 1 pT", B_sag.lt(F("1e-12")))
rot_sens = 2 * Etot * e * A_sag / (hbar * c * c)
print("  Sagnac-type loop rotation sensitivity [rad per rad/s] in", fmt(rot_sens, 6), "(figure-eight: 0 at first order)")
quad_sens = (e_hb / v) * (Iv(abs(Qu - Qd)) / F(10) ** 9)
print("  electric quadrupole K_xz sensitivity [rad per V/m^2] in", fmt(quad_sens, 6))
knob = e_hb * (Iv(F("0.001")) / v)
print("  phase knob: 1 mm electrode on one arm [rad per V] in", fmt(knob, 6))
Ey_sens = e_hb * F("0.001") * (Iv(2 * H / 1000) / v)
print("  offset variant (d = 1 mm, 16 mm segment): uniform E_y sensitivity [rad per V/m] in", fmt(Ey_sens, 6))
check("G6 phase-knob scale is between 1e3 and 1e5 rad/V", knob.within(F(1000), F(100000)))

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
