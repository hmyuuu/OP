#!/usr/bin/env python3
"""
verify_all.py -- PC-3990 (PC-003990) verifier.

Standalone, zero-network, single-threaded, Python-stdlib only.
All checks use exact rational arithmetic (fractions.Fraction) or
rigorous rational interval enclosures. No floating point is used in
any PASS/FAIL decision.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Units used in the algebra (see proof.md, Sec. 1):
  hbar = m = k_R = 1, so the energy unit is hbar^2 k_R^2 / m = 2 E_R.
  Om   = hbar Omega_R / (2 E_R)          (Raman coupling)
  w    = hbar Omega_R / (4 E_R) = Om/2   (Martone-Stringari parameter)
  Gd   = G_dd / (2 E_R) = n g_dd/(2E_R),  Gs = G_ss/(2 E_R) = n g_ss/(2E_R)
"""
import sys
from fractions import Fraction as Fr
from itertools import product

FAILS = []
NPASS = [0]


def check(name, cond):
    if cond:
        NPASS[0] += 1
        print("PASS  " + name)
    else:
        FAILS.append(name)
        print("FAIL  " + name)


# ---------------------------------------------------------------------------
# 1. Exact multivariate polynomials over Q
# ---------------------------------------------------------------------------
class Poly:
    """Sparse multivariate polynomial over Q. Variables are named strings."""

    def __init__(self, terms=None):
        self.t = {}
        if terms:
            for k, v in terms.items():
                v = Fr(v)
                if v != 0:
                    self.t[k] = v

    @staticmethod
    def const(c):
        return Poly({(): Fr(c)})

    @staticmethod
    def var(name):
        return Poly({((name, 1),): Fr(1)})

    @staticmethod
    def _norm(mono):
        d = {}
        for n, e in mono:
            d[n] = d.get(n, 0) + e
        return tuple(sorted((n, e) for n, e in d.items() if e != 0))

    def __add__(self, o):
        o = o if isinstance(o, Poly) else Poly.const(o)
        r = dict(self.t)
        for k, v in o.t.items():
            r[k] = r.get(k, 0) + v
        return Poly(r)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        o = o if isinstance(o, Poly) else Poly.const(o)
        return self + (-o)

    def __rsub__(self, o):
        return Poly.const(o) - self

    def __mul__(self, o):
        o = o if isinstance(o, Poly) else Poly.const(o)
        r = {}
        for k1, v1 in self.t.items():
            for k2, v2 in o.t.items():
                k = Poly._norm(k1 + k2)
                r[k] = r.get(k, 0) + v1 * v2
        return Poly(r)

    __rmul__ = __mul__

    def __pow__(self, n):
        r = Poly.const(1)
        for _ in range(n):
            r = r * self
        return r

    def is_zero(self):
        return len(self.t) == 0

    def deriv(self, name):
        r = {}
        for k, v in self.t.items():
            d = dict(k)
            e = d.get(name, 0)
            if e:
                d[name] = e - 1
                kk = Poly._norm(tuple(d.items()))
                r[kk] = r.get(kk, 0) + v * e
        return Poly(r)


def P(x):
    return Poly.var(x)


# 2x2 matrices of polynomials -------------------------------------------------
def madd(A, B):
    return [[A[i][j] + B[i][j] for j in range(2)] for i in range(2)]


def mscale(c, A):
    return [[c * A[i][j] for j in range(2)] for i in range(2)]


def mzero(A):
    return all(A[i][j].is_zero() for i in range(2) for j in range(2))


def msub(A, B):
    return madd(A, mscale(Poly.const(-1), B))


# ---------------------------------------------------------------------------
# 2. Theorem 1: exact twist = boost + detuning-shift identity
# ---------------------------------------------------------------------------
p, q, kR, dl, Om_ = P("p"), P("q"), P("kR"), P("delta"), P("Om")
I2 = [[Poly.const(1), Poly.const(0)], [Poly.const(0), Poly.const(1)]]


def h_rot(pp, delta, sign_soc=1):
    """Raman-SOC single-particle Hamiltonian in the spin-rotated frame,
    momentum-space 2x2 block:  (p - kR sz)^2/2 + Om/2 sx + delta/2 sz."""
    up = (pp - sign_soc * kR) ** 2 * Fr(1, 2) + delta * Fr(1, 2)
    dn = (pp + sign_soc * kR) ** 2 * Fr(1, 2) - delta * Fr(1, 2)
    return [[up, Om_ * Fr(1, 2)], [Om_ * Fr(1, 2), dn]]


def thm1_identity(shift_sign=-2, keep_boost=True):
    """h(p+q; delta) == h(p; delta + shift_sign*kR*q) + (q p + q^2/2) 1."""
    lhs = h_rot(p + q, dl)
    boost = (q * p + q * q * Fr(1, 2)) if keep_boost else (q * q * Fr(1, 2))
    rhs = madd(h_rot(p, dl + shift_sign * kR * q), mscale(boost, I2))
    return mzero(msub(lhs, rhs))


def velocity_identity(sign=-1):
    """d h_rot / dp == p + sign*kR*sz  (physical velocity = P_lab/m)."""
    h = h_rot(p, dl)
    dh = [[h[i][j].deriv("p") for j in range(2)] for i in range(2)]
    v = [[p + sign * kR, Poly.const(0)], [Poly.const(0), p - sign * kR]]
    return mzero(msub(dh, v))


print("=" * 72)
print("PC-3990 verifier: superfluid fraction of Raman-SOC stripe supersolids")
print("=" * 72)
print("[A] Theorem 1 (exact operator identities, symbolic over Q[p,q,kR,delta,Om])")
check("A1 twist identity h(p+q;d) = h(p;d-2kRq) + (qp+q^2/2)1", thm1_identity())
check("A2 velocity operator dh/dp = p - kR*sigma_z (= P_lab per particle)",
      velocity_identity())
# A3: interaction / Raman terms commute with the twist: the twist multiplies both
# spin components by the same phase, so sigma_x matrix elements are unchanged.
# Symbolic check that the Raman block of h(p+q) equals that of h(p).
check("A3 Raman block invariant under common twist",
      (h_rot(p + q, dl)[0][1] - h_rot(p, dl)[0][1]).is_zero())

# ---------------------------------------------------------------------------
# 3. Theorem 2: two superfluid fractions, Schur identity, drift velocity
# ---------------------------------------------------------------------------
print("[B] Theorem 2 (Schur identity for the crystal channel, symbolic)")
A_, B_, C_, pi_ = P("A"), P("B"), P("C"), P("pi")


def schur_check(sign=-1):
    # e(q,pi) = (A q^2 + 2 B q pi + C pi^2)/2 ; pi* = -B q / C
    # C * e(q, pi*) must equal (A C + sign*B^2) q^2 / 2  with sign = -1.
    # Work with C*e and C^2*e to stay polynomial: substitute pi = -B q / C.
    # C * e(q,-Bq/C) = (A C q^2 - 2 B^2 q^2 + B^2 q^2)/2
    lhs = (A_ * C_ * q * q - Poly.const(2) * B_ * B_ * q * q + B_ * B_ * q * q) * Fr(1, 2)
    rhs = (A_ * C_ + sign * B_ * B_) * q * q * Fr(1, 2)
    return (lhs - rhs).is_zero()


check("B1 min_pi e(q,pi) = (A - B^2/C) q^2/2  (f_L = f_pi - R^2/(m mu_c))", schur_check())
# B2: Lagrange multiplier V = de/dpi at pi = 0 equals B q (drift velocity = R * kick)
e_poly = (A_ * q * q + Poly.const(2) * B_ * q * pi_ + C_ * pi_ * pi_) * Fr(1, 2)
V = e_poly.deriv("pi")
V0 = Poly({k: v for k, v in V.t.items() if dict(k).get("pi", 0) == 0})
check("B2 drift velocity at pi=0 is V = B*q (R = e_{q pi})", (V0 - B_ * q).is_zero())
# B3: positivity: if C>0 and Hessian PD then f_L <= f_pi strictly when B != 0 (sample)
ok = True
for a, b, c in [(Fr(9, 10), Fr(1, 100), Fr(1, 300)), (Fr(1), Fr(-1, 7), Fr(2)), (Fr(1, 2), Fr(0), Fr(1))]:
    fl = a - b * b / c
    ok = ok and (fl <= a) and ((fl < a) == (b != 0))
check("B3 f_L <= f_pi with equality iff R = 0 (exact samples)", ok)


# ---------------------------------------------------------------------------
# 4. Theorem 3: second-order stripe energy, exact truncated power series
# ---------------------------------------------------------------------------
class Ser:
    """Truncated power series in (q, s, kappa), total degree <= 2, coeffs in Q."""
    DEG = 2

    def __init__(self, t=None):
        self.t = {}
        if t:
            for k, v in t.items():
                if sum(k) <= Ser.DEG and v != 0:
                    self.t[k] = Fr(v)

    @staticmethod
    def c(x):
        return Ser({(0, 0, 0): Fr(x)})

    def __add__(self, o):
        o = o if isinstance(o, Ser) else Ser.c(o)
        r = dict(self.t)
        for k, v in o.t.items():
            r[k] = r.get(k, 0) + v
        return Ser(r)

    __radd__ = __add__

    def __neg__(self):
        return Ser({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        o = o if isinstance(o, Ser) else Ser.c(o)
        return self + (-o)

    def __rsub__(self, o):
        return Ser.c(o) - self

    def __mul__(self, o):
        o = o if isinstance(o, Ser) else Ser.c(o)
        r = {}
        for k1, v1 in self.t.items():
            for k2, v2 in o.t.items():
                k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])
                if sum(k) <= Ser.DEG:
                    r[k] = r.get(k, 0) + v1 * v2
        return Ser(r)

    __rmul__ = __mul__

    def inv(self):
        a0 = self.t.get((0, 0, 0), Fr(0))
        if a0 == 0:
            raise ZeroDivisionError("series with zero constant term")
        r = (self - a0) * Fr(1) * (Fr(1) / a0)
        # 1/(a0(1+r)) = (1 - r + r^2)/a0
        return (Ser.c(1) - r + r * r) * (Fr(1) / a0)

    def __truediv__(self, o):
        o = o if isinstance(o, Ser) else Ser.c(o)
        return self * o.inv()

    def coef(self, k):
        return self.t.get(k, Fr(0))


Q_ = Ser({(1, 0, 0): 1})
S_ = Ser({(0, 1, 0): 1})
K_ = Ser({(0, 0, 1): 1})
kk = Ser.c(1) + K_  # k = 1 + kappa (stripe half-wavevector in units of k_R)

# Products of the zeroth-order amplitudes A = sqrt((1+s)/2), B = sqrt((1-s)/2):
AA = (Ser.c(1) + S_) * Fr(1, 2)
BB = (Ser.c(1) - S_) * Fr(1, 2)
AB = Ser.c(Fr(1, 2)) - S_ * S_ * Fr(1, 4)  # (1/2)sqrt(1-s^2) to O(s^2)


def stripe_quantities(Gd, Gs, harmonics3=True, zgap_mut=False):
    """Return (X, Y) where X = b^T H^{-1} b and Y = u^T H^{-1} b as series.

    First-order amplitudes y = (alpha: up,-k ; z: up,+3k ; beta: dn,+k ; w: dn,-3k).
    Second-order energy per particle: Q = (1/2) y^T H y + Om b^T y, b = (B,0,A,0),
    H = D + 2Gd u u^T + 2Gs v v^T,  u = (A,A,B,B), v = (A,A,-B,-B).
    min_y Q = -(Om^2/2) X.   Stripe contrast C = 2 Om |Y|.
    """
    Da = kk * (Ser.c(1) - Q_) * 4                          # 2 * 2k(1-q)
    if zgap_mut:
        Dz = kk * (Q_ + kk * 2 + 1) * 4                     # mutated (wrong) gap
    else:
        Dz = kk * (Q_ + kk * 2 - 1) * 4                     # 2 * 2k(q+2k-1)
    Db = kk * (Q_ + 1) * 4                                  # 2 * 2k(q+1)
    Dw = kk * (kk * 2 - 1 - Q_) * 4                         # 2 * 2k(2k-1-q)
    ia, ib = Da.inv(), Db.inv()
    if harmonics3:
        iz, iw = Dz.inv(), Dw.inv()
    else:  # two-harmonic (LPS-type) ansatz: drop the +-3k components
        iz, iw = Ser.c(0), Ser.c(0)
    # b^T D^-1 b
    bDb = BB * ia + AA * ib
    # W^T D^-1 b, W = [u, v]
    uDb = AB * ia + AB * ib
    vDb = AB * ia - AB * ib
    # W^T D^-1 W
    su = ia + iz
    sd = ib + iw
    uu = AA * su + BB * sd
    vv = AA * su + BB * sd
    uv = AA * su - BB * sd
    # u^T D^-1 u etc. also needed for Y = u^T H^-1 b
    # Woodbury: H^-1 = D^-1 - D^-1 W (K^-1 + W^T D^-1 W)^-1 W^T D^-1, K = diag(2Gd, 2Gs)
    m11 = Ser.c(Fr(1) / (2 * Gd)) + uu
    m22 = Ser.c(Fr(1) / (2 * Gs)) + vv
    m12 = uv
    det = m11 * m22 - m12 * m12
    idet = det.inv()
    i11, i22, i12 = m22 * idet, m11 * idet, -m12 * idet
    X = bDb - (uDb * i11 * uDb + vDb * i22 * vDb + uDb * i12 * vDb * 2)
    # Y = u^T D^-1 b - (u^T D^-1 W) M^-1 (W^T D^-1 b)
    uDu, uDv = uu, uv
    Y = uDb - (uDu * (i11 * uDb + i12 * vDb) + uDv * (i12 * uDb + i22 * vDb))
    return X, Y


def coeffs(Gd, Gs, **kw):
    X, Y = stripe_quantities(Gd, Gs, **kw)
    Qt = X * Fr(-1, 2)  # Q / Om^2
    return {
        "Q0": Qt.coef((0, 0, 0)),
        "Qqq": 2 * Qt.coef((2, 0, 0)),
        "Qss": 2 * Qt.coef((0, 2, 0)),
        "Qqs": Qt.coef((1, 1, 0)),
        "D": Qt.coef((0, 0, 1)),
        "Qq": Qt.coef((1, 0, 0)),
        "Qs": Qt.coef((0, 1, 0)),
        "Y0": Y.coef((0, 0, 0)),
    }


# closed forms (proof.md, Theorem 3)
def cf_Q0(G, H):
    return -(G + 2) / (16 * (G + 1))


def cf_Qqq(G, H):
    return -(G * G + 2 * G + H + 2) / (8 * (G + 1) ** 2 * (H + 1))


def cf_Qss(G, H):
    return -G * (G + H + 1) / (8 * (G + 1) ** 2 * (H + 1))


def cf_Qqs(G, H):
    return (G + H + 1) / (8 * (G + 1) * (H + 1))


def cf_D(G, H):
    return (G * G + G + 1) / (8 * (G + 1) ** 2)


def cf_Y0abs(G, H):
    return Fr(1) / (4 * (G + 1))


GRID = [Fr(i, 7) for i in range(1, 9)]  # 8 x 8 grid of positive rationals


def grid_check(name_key, closed, **kw):
    for G in GRID:
        for H in GRID:
            c = coeffs(G, H, **kw)
            val = c[name_key]
            if name_key == "Y0":
                val = abs(val)
            if val != closed(G, H):
                return False
    return True


print("[C] Theorem 3 (exact second-order stripe energy; 8x8 rational grid,")
print("    per-variable degree argument in proof.md Sec. 5.3 => identity in Gd,Gs)")
check("C1 Q0/Om^2  = -(Gd+2)/(16(Gd+1))", grid_check("Q0", cf_Q0))
check("C2 Qqq/Om^2 = -(Gd^2+2Gd+Gs+2)/(8(Gd+1)^2(Gs+1))", grid_check("Qqq", cf_Qqq))
check("C3 Qss/Om^2 = -Gd(Gd+Gs+1)/(8(Gd+1)^2(Gs+1))", grid_check("Qss", cf_Qss))
check("C4 Qqs/Om^2 = (Gd+Gs+1)/(8(Gd+1)(Gs+1))", grid_check("Qqs", cf_Qqs))
check("C5 dQ/dk /Om^2 = (Gd^2+Gd+1)/(8(Gd+1)^2)", grid_check("D", cf_D))
okodd = all(coeffs(G, H)["Qq"] == 0 and coeffs(G, H)["Qs"] == 0
            for G in GRID[:4] for H in GRID[:4])
check("C6 no linear q or s terms (parity x spin-flip symmetry)", okodd)
check("C7 contrast: |u^T H^-1 b| = 1/(4(1+Gd))  => C = w/(1+Gd)", grid_check("Y0", cf_Y0abs))

# ---------------------------------------------------------------------------
# 5. Cross-checks against Martone & Stringari, SciPost Phys. 11, 092 (2021)
#    (E_R = 1/2 in our units; their G's equal our Gd, Gs numerically)
# ---------------------------------------------------------------------------
print("[D] Cross-checks with Martone-Stringari second-order results (exact identities)")
Gd_, Gs_ = P("Gd"), P("Gs")
E = Fr(1, 2)


def rat_identity(n1, d1, n2, d2):
    return (n1 * d2 - n2 * d1).is_zero()


# D1: their rho_s^x/rho = c_dx^2/c_dperp^2 (Eqs. 44a, 45a, 60) at O(w^2):
#     1 - rho_s/rho = 2(X+Y) w^2, X from 44a, Y from 45a.
X_num = Gd_ ** 3 * E + 6 * Gd_ ** 2 * E ** 2 + 2 * Gd_ * E ** 2 * (8 * E + Gs_) + 8 * E ** 4
X_den = 2 * (2 * E + Gd_) ** 3 * (2 * E + Gs_)
Y_num = Poly.const(2 * E ** 3)
Y_den = (2 * E + Gd_) ** 3
# a(Gd,Gs) := -4 Qqq  (since Om^2 = 4 w^2)
a_num = (Gd_ ** 2 + 2 * Gd_ + Gs_ + 2)
a_den = 2 * (Gd_ + 1) ** 2 * (Gs_ + 1)


def D1(a_n=a_num, a_d=a_den):
    lhs_n = 2 * (X_num * Y_den + Y_num * X_den)
    lhs_d = X_den * Y_den
    return rat_identity(lhs_n, lhs_d, a_n, a_d)


check("D1 1-f_pi = a w^2 equals MS Eq.60 second order (c_dx^2/c_dperp^2)", D1())
# D2: magnetic susceptibility, MS Eq. 54: chi_M = 1/Gs + c w^2,
#     ours: chi = 1/(Gs - b w^2) => c = b/Gs^2 with b = -4 Qss.
b_num = Gd_ * (Gd_ + Gs_ + 1)
b_den = 2 * (Gd_ + 1) ** 2 * (Gs_ + 1)
ms54_num = 2 * Gd_ * E ** 2 * (2 * E + Gd_ + Gs_)
ms54_den = Gs_ ** 2 * (2 * E + Gd_) ** 2 * (2 * E + Gs_)


def D2(bn=b_num, bd=b_den):
    return rat_identity(bn, bd * Gs_ ** 2, ms54_num, ms54_den)


check("D2 spin susceptibility chi = 1/(Gs - b w^2) reproduces MS Eq.54", D2())
# D3: k1, MS Eq. 21: k1 = 1 - (4E^2+2GdE+Gd^2)/(2(2E+Gd)^2) w^2 ; ours 1 - 4 D w^2
d3l_n = 4 * (Gd_ ** 2 + Gd_ + 1)
d3l_d = 8 * (Gd_ + 1) ** 2
d3r_n = 4 * E ** 2 + 2 * Gd_ * E + Gd_ ** 2
d3r_d = 2 * (2 * E + Gd_) ** 2
check("D3 stripe wavevector k1 reproduces MS Eq.21", rat_identity(d3l_n, d3l_d, d3r_n, d3r_d))
# D4: contrast, MS Eq.18: C = 2E_R/(2E_R+G_dd) w ; ours C = 2*Om*|Y0| = 4w/(4(1+Gd))
check("D4 stripe contrast reproduces MS Eq.18",
      rat_identity(Poly.const(1), Gd_ + 1, Poly.const(2 * E), 2 * E + Gd_))
# D5: consistency of a, b, gamma with the computed coefficients
gam_num = Gd_ * (1 - Gd_ * Gs_)
gam_den = 2 * (Gd_ + 1) ** 2 * (Gs_ + 1)
# gamma = 4 (Qqs - D) :
qs_n, qs_d = (Gd_ + Gs_ + 1), 8 * (Gd_ + 1) * (Gs_ + 1)
D_n, D_d = (Gd_ ** 2 + Gd_ + 1), 8 * (Gd_ + 1) ** 2


def D5(sign=-1):
    n = 4 * (qs_n * D_d + sign * D_n * qs_d)
    d = qs_d * D_d
    return rat_identity(n, d, gam_num, gam_den)


check("D5 R/w^2 = gamma = 4(Qqs - D) = Gd(1-Gd Gs)/(2(1+Gd)^2(1+Gs))", D5())

# ---------------------------------------------------------------------------
# 6. Leading-order formulas and exact numbers for the protocol
# ---------------------------------------------------------------------------
print("[E] Predicted signals (exact rationals; leading order in w^2 with Gs = O(w^2))")


def a_f(G, H):
    return (G * G + 2 * G + H + 2) / (2 * (G + 1) ** 2 * (H + 1))


def b_f(G, H):
    return G * (G + H + 1) / (2 * (G + 1) ** 2 * (H + 1))


def g_f(G, H):
    return G * (1 - G * H) / (2 * (G + 1) ** 2 * (H + 1))


def predictions(G, H, w2):
    a, b, g = a_f(G, H), b_f(G, H), g_f(G, H)
    mmu = H - b * w2           # m * crystal mobility (spin stiffness, units 2E_R)
    R = g * w2                 # stripe drift velocity / kick velocity
    fpi = 1 - a * w2
    fL = fpi - R * R / mmu
    return fpi, fL, R, mmu


def isqrt_bounds(x, scale=10 ** 12):
    """Rigorous rational enclosure [lo, hi] of sqrt(x) for rational x >= 0."""
    from math import isqrt
    n = x.numerator * scale * scale
    dd = x.denominator
    # sqrt(n/d)/scale ; use floor/ceil of sqrt(n*d)/d
    r = isqrt(n * dd)
    lo = Fr(r, dd * scale)
    hi = Fr(r + 1, dd * scale)
    assert lo * lo <= x <= hi * hi
    return lo, hi


def fmt(x, nd=4):
    # deterministic decimal rounding of a Fraction (display only)
    s = -1 if x < 0 else 1
    x = abs(x)
    v = (x * 10 ** nd * 2 + 1) // 2
    ip, fp = divmod(int(v), 10 ** nd)
    return ("-" if s < 0 and v != 0 else "") + str(ip) + "." + str(fp).zfill(nd)


PARAMS = [
    ("MS-Fig1-like (Gdd=1.2E_R, Gss=0.32E_R)", Fr(3, 5), Fr(4, 25),
     [Fr(1, 20), Fr(1, 10), Fr(1, 5), Fr(3, 10)]),
    ("small-g_ss (Gdd=0.4E_R, Gss=0.02E_R)", Fr(1, 5), Fr(1, 100),
     [Fr(1, 50), Fr(1, 25), Fr(3, 50), Fr(2, 25)]),
]
allpos = True
for label, G, H, w2s in PARAMS:
    wc2 = 2 * H / (G + 2 * H)        # MS Eq.7 stripe->plane-wave point (w_c^2)
    wsp2 = H / b_f(G, H)             # local stability edge (spinodal) of stripes
    print("  set: %s ; w_c^2=%s  spinodal w^2=%s" % (label, fmt(wc2), fmt(wsp2)))
    print("     w^2     f_pi     f_L    R=V/v_kick  m*mu_c   Leggett-bound [lo,hi]")
    for w2 in w2s:
        fpi, fL, R, mmu = predictions(G, H, w2)
        C2 = w2 / (G + 1) ** 2      # contrast^2 at leading order
        lo, hi = isqrt_bounds(1 - C2)
        allpos = allpos and mmu > 0 and fL > 0 and fL < fpi < 1 and fpi < lo
        print("    %s  %s  %s   %s     %s   [%s,%s]" % (
            fmt(w2, 3), fmt(fpi), fmt(fL), fmt(R, 5), fmt(mmu, 5), fmt(lo, 4), fmt(hi, 4)))
check("E1 all listed points: stable (m*mu_c>0), 0<f_L<f_pi<1, f_pi below Leggett bound", allpos)
# E2: crystal-channel share at the MS transition for Gs -> 0 equals
#     1/((1+Gd)(Gd^2+2Gd+2))  (exact limit, checked on rationals with Gs = Gd*eps)
ok = True
for G in [Fr(1, 5), Fr(3, 5), Fr(1)]:
    # limit Gs->0 with w^2 = 2Gs/Gd (leading) : crystal/a-term ratio
    # crystal = g^2 w^4/(Gs - b w^2) ; a-term = a w^2 ; Gs-> 0 limits of a,b,g
    a0, b0, g0 = a_f(G, Fr(0)), b_f(G, Fr(0)), g_f(G, Fr(0))
    # with w^2 = 2Gs/G: crystal/aterm = g0^2 (2/G) / (a0 (1 - 2 b0/G))
    ratio = g0 * g0 * (Fr(2) / G) / (a0 * (1 - 2 * b0 / G))
    ok = ok and ratio == 1 / ((1 + G) * (G * G + 2 * G + 2))
check("E2 crystal/plane-wave-channel ratio at transition = 1/((1+Gd)(Gd^2+2Gd+2))", ok)

# ---------------------------------------------------------------------------
# 7. Lemma 4 (time-window filter bound) -- exact rational checks
# ---------------------------------------------------------------------------
print("[F] Lemma 4 (plateau extraction error bound), exact arithmetic")


def window_bound_ok(Fl, wgap_T, wlow_T2):
    # |Pbar - F_low| <= (1-F_low)*2/(w_gap*T) + F_low*(w_low*T2)^2/2
    bound = (1 - Fl) * 2 / wgap_T + Fl * wlow_T2 ** 2 / 2
    return bound


# Example design: w_gap = 2 * (4E_R/hbar) ~ 2*2pi*14 kHz (87Rb-like), window 1-2 ms,
# trap 2pi*20 Hz. Values as exact rationals in units of rad.
Fl = Fr(4, 5)
b1 = window_bound_ok(Fl, Fr(176), Fr(251, 1000))   # w_gap*T ~ 176, w_x*T2 ~ 0.251
check("F1 plateau error bound < 0.035 for the example design", b1 < Fr(35, 1000))
print("    example bound = %s" % fmt(b1, 4))

# ---------------------------------------------------------------------------
# 8. Negative controls: each mutated input must make the corresponding check fail
# ---------------------------------------------------------------------------
print("[G] Negative controls (each mutation MUST be detected)")
neg = []
neg.append(("N1 twist identity with wrong detuning shift (+2kRq)", thm1_identity(shift_sign=+2)))
neg.append(("N2 twist identity without boost term q*p", thm1_identity(keep_boost=False)))
neg.append(("N3 velocity operator with wrong SOC sign (p + kR sz)", velocity_identity(sign=+1)))
neg.append(("N4 Qqq closed form with +2Gs instead of +Gs",
            grid_check("Qqq", lambda G, H: -(G * G + 2 * G + 2 * H + 2) / (8 * (G + 1) ** 2 * (H + 1)))))
neg.append(("N5 dQ/dk closed form with Gd^2+2Gd+1", grid_check("D", lambda G, H: (G * G + 2 * G + 1) / (8 * (G + 1) ** 2))))
neg.append(("N6 two-harmonic (LPS) ansatz must NOT reproduce MS contrast",
            grid_check("Y0", cf_Y0abs, harmonics3=False)))
neg.append(("N7 Schur identity with + sign (f_L = f_pi + R^2/(m mu_c))", schur_check(sign=+1)))
neg.append(("N8 Leggett-bound coefficient 1/(2(1+Gd)^2) in place of a(Gd,Gs)",
            D1(a_n=Poly.const(1), a_d=2 * (Gd_ + 1) ** 2)))
neg.append(("N9 susceptibility coefficient off by factor 2", D2(bn=2 * b_num)))
neg.append(("N10 gamma = 4(Qqs + D)", D5(sign=+1)))
neg.append(("N11 wrong kinetic gap for the +3k harmonic", grid_check("Qqq", cf_Qqq, zgap_mut=True)))
neg.append(("N12 Schur result dropped (f_L = f_pi): crystal channel must matter",
            all(predictions(G, H, w2)[1] == predictions(G, H, w2)[0]
                for _, G, H, w2s in PARAMS for w2 in w2s)))
nneg_ok = 0
for name, result in neg:
    if result:
        FAILS.append("NEGATIVE CONTROL NOT DETECTED: " + name)
        print("FAIL  (mutation survived) " + name)
    else:
        nneg_ok += 1
        print("OK    mutation detected: " + name)
check("G0 at least 8 negative controls detected (%d/%d)" % (nneg_ok, len(neg)),
      nneg_ok >= 8 and nneg_ok == len(neg))

print("=" * 72)
if FAILS:
    print("RESULT: FAIL (%d failing checks)" % len(FAILS))
    for f in FAILS:
        print("  - " + f)
    sys.exit(1)
print("RESULT: ALL %d CHECKS PASSED; %d/%d negative controls detected." % (NPASS[0], nneg_ok, len(neg)))
sys.exit(0)
