#!/usr/bin/env python3
"""
verify_all.py -- PC-3990 (PC-003990) verifier.

Standalone, zero-network, single-threaded, Python-stdlib only.
All checks use exact rational arithmetic (fractions.Fraction) or
rigorous interval enclosures with dyadic-rational endpoints and outward
rounding. No floating point is used anywhere.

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


# B4-B6: Theorem 2' -- everything from three static responses of the lab-frame
# Hamiltonian at q=0:  s = chi h + lam V,  p = lam h + eta V  (perturbation -h s - V p).
# By Theorem 1, W(q,h,V) = q^2/2 - (chi (h+q)^2 + 2 lam (h+q)(V-q) + eta (V-q)^2)/2.
chi_, lam_, eta_, h_, Vv = P("chi"), P("lam"), P("eta"), P("h"), P("V")


def W_poly(shift=1):
    a, b = h_ + shift * q, Vv - q
    return (q * q - (chi_ * a * a + 2 * lam_ * a * b + eta_ * b * b)) * Fr(1, 2)


def at0(poly, *names):
    return Poly({k: v for k, v in poly.t.items() if not any(n in names for n, _ in k)})


def thm2p_fL(shift=1):
    w = at0(W_poly(shift), "h", "V")          # h = V = 0 : Leggett (crystal at rest)
    return (w - (1 - chi_ + 2 * lam_ - eta_) * q * q * Fr(1, 2)).is_zero()


check("B4 f_L = 1 - chi + 2 lam - eta  (three static responses)", thm2p_fL())
p_of = -at0(W_poly(), "h").deriv("V")         # pi = -dW/dV at h=0
# pi = 0  <=>  eta V = (eta - lam) q, i.e. R = 1 - lam/eta ; pi = eta V at q=0 => m mu_c = 1/eta
check("B5 fixed crystal momentum: R = 1 - lam/eta, m mu_c = 1/eta",
      (p_of - (eta_ * Vv - (eta_ - lam_) * q)).is_zero())
# f_pi = 1 - chi + lam^2/eta ; Eq.(2'): f_L = f_pi - R^2 eta, multiply by eta:
check("B6 Theorem 2 recovered: eta f_L = eta f_pi - (eta - lam)^2",
      (eta_ * (1 - chi_ + 2 * lam_ - eta_)
       - (eta_ * (1 - chi_) + lam_ * lam_) + (eta_ - lam_) * (eta_ - lam_)).is_zero())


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


def stripe_quantities(Gd, Gs, harmonics3=True, zgap_mut=False, fixed_pi=False):
    """Return (X, Y) where X = b^T H^{-1} b and Y = u^T H^{-1} b as series.

    First-order amplitudes y = (alpha: up,-k ; z: up,+3k ; beta: dn,+k ; w: dn,-3k).
    Second-order energy per particle: Q = (1/2) y^T H y + Om b^T y, b = (B,0,A,0),
    H = D + 2Gd u u^T + 2Gs v v^T,  u = (A,A,B,B), v = (A,A,-B,-B).
    min_y Q = -(Om^2/2) X.   Stripe contrast C = 2 Om |Y|.

    fixed_pi=True: the series variable s is the crystal momentum pi, and the full
    constraint <P_rot>/N - q = pi is kept, INCLUDING the O(Om^2) momentum
    2k(-alpha^2 + z^2 + beta^2 - w^2) of the small components.  This shifts
    D -> D - 4 Gs pi diag(-1, 1, 1, -1)  (proof.md Sec. 5.2).
    """
    Da = kk * (Ser.c(1) - Q_) * 4                          # 2 * 2k(1-q)
    if zgap_mut:
        Dz = kk * (Q_ + kk * 2 + 1) * 4                     # mutated (wrong) gap
    else:
        Dz = kk * (Q_ + kk * 2 - 1) * 4                     # 2 * 2k(q+2k-1)
    Db = kk * (Q_ + 1) * 4                                  # 2 * 2k(q+1)
    Dw = kk * (kk * 2 - 1 - Q_) * 4                         # 2 * 2k(2k-1-q)
    if fixed_pi:
        dop = S_ * (4 * Gs)
        Da, Dz, Db, Dw = Da + dop, Dz - dop, Db - dop, Dw + dop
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


def cf_a(G, H):
    return -4 * cf_Qqq(G, H)


def cf_b(G, H):
    return -4 * cf_Qss(G, H)


def cf_gam(G, H):                       # e_{qs}/w^2 : NOT the drift coefficient
    return 4 * (cf_Qqs(G, H) - cf_D(G, H))


def cf_Gam(G, H):                       # R/w^2 (corrected drift coefficient)
    return (G + 2 * G * H + 2 * H + H * H) / (2 * (1 + G) ** 2 * (1 + H))


def cf_bpi(G, H):                       # (Gs - m mu_c)/w^2
    return (G + G * G + 3 * G * H + 2 * G * H * H + 2 * H * H + H ** 3 - G * G * H * H) / (
        2 * (1 + G) ** 2 * (1 + H))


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



def direct_Gam(Gam=cf_Gam, fixed_pi=True):
    return all(4 * (c["Qqs"] - c["D"]) == Gam(G, H) for G in GRID for H in GRID
               for c in [coeffs(G, H, fixed_pi=fixed_pi)])


def direct_bpi(bpi=cf_bpi):
    return all(-4 * (c["Qss"] + 2 * H * c["D"]) == bpi(G, H) for G in GRID for H in GRID
               for c in [coeffs(G, H, fixed_pi=True)])


check("C8 R/w^2 = Gamma = (Gd+2GdGs+2Gs+Gs^2)/(2(1+Gd)^2(1+Gs)), full pi constraint", direct_Gam())
check("C9 (Gs - m mu_c)/w^2 = b_pi, full pi constraint", direct_bpi())
check("C10 Theorem 2' route: Gamma = gamma + a Gs , b_pi = b + 2 gamma Gs + a Gs^2",
      all(cf_Gam(G, H) == cf_gam(G, H) + cf_a(G, H) * H and
          cf_bpi(G, H) == cf_b(G, H) + 2 * cf_gam(G, H) * H + cf_a(G, H) * H * H
          for G in GRID for H in GRID))
check("C11 Gamma/gamma = 237/113 = 2.097... at (Gd,Gs) = (0.6,0.16)",
      cf_Gam(Fr(3, 5), Fr(4, 25)) / cf_gam(Fr(3, 5), Fr(4, 25)) == Fr(237, 113))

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


check("D5 e_qs/w^2 = gamma = 4(Qqs - D) = Gd(1-Gd Gs)/(2(1+Gd)^2(1+Gs))", D5())

# ---------------------------------------------------------------------------
# 6. Certified Gross-Pitaevskii values (interval Newton), and leading order
# ---------------------------------------------------------------------------
SH = 160                       # dyadic endpoints: integers * 2^-SH
ONE = 1 << SH


class Iv:
    """Closed interval [lo, hi]*2^-SH with outward rounding."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    @staticmethod
    def of(x):
        if isinstance(x, Iv):
            return x
        x = Fr(x)
        n = x.numerator << SH
        return Iv(n // x.denominator, -((-n) // x.denominator))

    def __add__(self, o):
        o = Iv.of(o)
        return Iv(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __sub__(self, o):
        o = Iv.of(o)
        return Iv(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        return Iv.of(o) - self

    def __mul__(self, o):
        o = Iv.of(o)
        c = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Iv(min(c) >> SH, -((-max(c)) >> SH))

    __rmul__ = __mul__

    def inv(self):
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError("interval contains 0")
        n = ONE * ONE
        return Iv(n // self.hi, -((-n) // self.lo))

    def __truediv__(self, o):
        return self * Iv.of(o).inv()

    def mid(self):
        m = (self.lo + self.hi) >> 1
        return Iv(m, m)

    def frac(self):
        return Fr(self.lo, ONE), Fr(self.hi, ONE)

    def within(self, lo, hi):
        a, b = self.frac()
        return Fr(lo) < a and b < Fr(hi)

    def has0(self):
        return self.lo <= 0 <= self.hi

    def width_ok(self):
        return self.hi - self.lo < ONE >> 80


def idot(a, b):
    r = Iv(0, 0)
    for x, y in zip(a, b):
        r = r + x * y
    return r


def isolve(A, rhs):
    """Interval Gaussian elimination, several right-hand sides. Encloses A^-1 rhs."""
    n = len(A)
    M = [list(A[i]) + [r[i] for r in rhs] for i in range(n)]
    for c in range(n):
        pr = max(range(c, n), key=lambda i: abs(M[i][c].lo + M[i][c].hi))
        M[c], M[pr] = M[pr], M[c]
        iv = M[c][c].inv()
        for i in range(c + 1, n):
            if M[i][c].lo == 0 == M[i][c].hi:
                continue
            f = M[i][c] * iv
            M[i] = M[i][:c + 1] + [x - f * y for x, y in zip(M[i][c + 1:], M[c][c + 1:])]
    out = []
    for r in range(len(rhs)):
        x = [None] * n
        for i in range(n - 1, -1, -1):
            x[i] = (M[i][n + r] - idot(M[i][i + 1:n], x[i + 1:])) / M[i][i]
        out.append(x)
    return out


def posdef(A):
    """True only if every symmetric matrix enclosed by A is positive definite (LDL^T)."""
    n = len(A)
    M = [list(r) for r in A]
    for c in range(n):
        if M[c][c].lo <= 0:
            return False
        iv = M[c][c].inv()
        for i in range(c + 1, n):
            f = M[i][c] * iv
            for j in range(c + 1, n):
                M[i][j] = M[i][j] - f * M[c][j]
    return True


class GP:
    """Truncated GP functional: spin-up/down real amplitudes on harmonics p k, p odd,
    |p| <= Pmax, twist q, optional pin -|V0| cos(2k x) (pin minimum at x = 0)."""

    def __init__(self, Pmax, Om, Gd, Gs, V0=Fr(0)):
        self.ps = list(range(-Pmax, Pmax + 1, 2))
        self.J = J = len(self.ps)
        self.n = 2 * J
        self.p = self.ps * 2
        self.sg = [1] * J + [-1] * J
        self.Om, self.Gd, self.Gs, self.V0 = Fr(Om), Fr(Gd), Fr(Gs), Fr(V0)

    def fields(self, y):
        """SN_m y for both spins, and n_m, s_m (m = 0..J-1)."""
        J, z = self.J, Iv(0, 0)
        a, nn, ss = [], [], []
        for m in range(J):
            row = []
            for sp in (0, J):
                for j in range(J):
                    l = y[sp + j - m] if j - m >= 0 else z
                    r = y[sp + j + m] if j + m < J else z
                    row.append((l + r) * Fr(1, 2))
            up, dn = idot(y[:J], row[:J]), idot(y[J:], row[J:])
            a.append(row)
            nn.append(up + dn)
            ss.append(up - dn)
        return a, nn, ss

    def h_eff(self, k, nn, ss):
        J, n = self.J, self.n
        Om, Gd, Gs = Iv.of(self.Om / 2), Iv.of(self.Gd), Iv.of(self.Gs)
        M = [[Iv(0, 0)] * n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                if (i < J) == (j < J):
                    m = abs(i - j)
                    x = Gd * nn[m] + Gs * ss[m] * self.sg[i]
                    if m == 0:
                        v = k * self.p[i] - self.sg[i]
                        x = x + v * v * Fr(1, 2)
                    elif m == 1:
                        x = x - self.V0 / 2
                    M[i][j] = x
                elif abs(i - j) == J:
                    M[i][j] = Om
        return M

    def system(self, y, mu, k, free_k, hess=True):
        """F = (grad E - 2 mu y, 1 - y.y [, dE/dk]) and its Jacobian; also the Hessian."""
        n = self.n
        a, nn, ss = self.fields(y)
        M = self.h_eff(k, nn, ss)
        F = [(idot(M[i], y) - mu * y[i]) * 2 for i in range(n)] + [1 - idot(y, y)]
        v = [k * self.p[i] - self.sg[i] for i in range(n)]
        if free_k:
            F.append(idot([v[i] * self.p[i] * y[i] for i in range(n)], y))
        if not hess:
            return F, None, None
        H = [[None] * n for _ in range(n)]
        g4 = [(Iv.of(self.Gd * (4 if m == 0 else 8)), Iv.of(self.Gs * (4 if m == 0 else 8)))
              for m in range(self.J)]
        for i in range(n):
            for j in range(i, n):
                x = M[i][j] * 2
                if i == j:
                    x = x - mu * 2
                sgn = self.sg[i] * self.sg[j]
                for m in range(self.J):
                    x = x + (g4[m][0] + g4[m][1] * sgn) * (a[m][i] * a[m][j])
                H[i][j] = H[j][i] = x
        JJ = [H[i] + [y[i] * (-2)] for i in range(n)]
        JJ.append([y[i] * (-2) for i in range(n)] + [Iv(0, 0)])
        if free_k:
            c = [v[i] * y[i] * (2 * self.p[i]) for i in range(n)]
            for i in range(n):
                JJ[i].append(c[i])
            JJ[n].append(Iv(0, 0))
            JJ.append(c + [Iv(0, 0), idot([y[i] * self.p[i] ** 2 for i in range(n)], y)])
        return F, JJ, H

    def ground(self, k=None, phase=1):
        """Certified stationary state. phase=+1: density maximum at x=0 (n_2k > 0);
        phase=-1: density minimum at x=0. k=None: optimal k. Newton from a homotopy in
        Om and V0, then one interval-Newton inclusion test N(X) in int X."""
        J, n = self.J, self.n
        y = [Iv(0, 0)] * n
        ix = {p: j for j, p in enumerate(self.ps)}
        y[ix[1]] = Iv.of(Fr(7, 10))
        y[J + ix[-1]] = Iv.of(Fr(-7, 10) * phase)
        y[ix[-1]] = Iv.of(Fr(1, 20))
        y[J + ix[1]] = Iv.of(Fr(-1, 20) * phase)
        if phase < 0:
            y[ix[-1]], y[J + ix[1]] = -y[ix[-1]], -y[J + ix[1]]
        free = k is None
        kk = Iv.of(1) if free else k
        Om, V0 = self.Om, self.V0
        mu = Iv.of(self.Gd / 2)
        N = 4
        for st in range(1, N + 1):
            self.Om, self.V0 = Om * st / N, V0 * st / N
            for _ in range(40):
                F, JJ, _h = self.system(y, mu, kk, free)
                d = isolve(JJ, [F])[0]
                y = [(y[i] - d[i]).mid() for i in range(n)]
                mu = (mu - d[n]).mid()
                if free:
                    kk = (kk - d[n + 1]).mid()
                if all(max(abs(x.lo), abs(x.hi)) < ONE >> 120 for x in d):
                    break
        self.Om, self.V0 = Om, V0
        x0 = y + [mu] + ([kk] if free else [])
        rad = ONE >> 100
        box = [Iv(x.lo - rad, x.hi + rad) for x in x0]
        F = self.system(y, mu, kk, free, hess=False)[0]
        JJ = self.system(box[:n], box[n], box[n + 1] if free else kk, free)[1]
        d = isolve(JJ, [F])[0]
        new = [x - e for x, e in zip(x0, d)]
        self.certified = all(b.lo < x.lo and x.hi < b.hi for x, b in zip(new, box))
        self.y, self.mu, self.k = new[:n], new[n], (new[n + 1] if free else kk)
        # local minimum among normalized real states: H + t y y^T positive definite
        self.H = self.system(self.y, self.mu, self.k, False)[2]
        self.stable = posdef([[self.H[i][j] + self.y[i] * self.y[j] * 64 for j in range(n)]
                              for i in range(n)])
        self.n2k = self.fields(self.y)[1][1]
        return self

    def energy(self):
        _a, nn, ss = self.fields(self.y)
        # E = mu - interaction energy
        e = Iv(0, 0)
        for m in range(self.J):
            w = Fr(1, 2) if m == 0 else Fr(1)
            e = e + (nn[m] * nn[m] * self.Gd + ss[m] * ss[m] * self.Gs) * w
        return self.mu - e

    def response(self):
        n, y, H = self.n, self.y, self.H
        z = Iv(0, 0)
        gy = [x * 2 for x in y]
        gs = [y[i] * (2 * self.sg[i]) for i in range(n)]
        gp = [self.k * y[i] * (2 * self.p[i]) for i in range(n)]
        hq = [a - b for a, b in zip(gp, gs)]
        neg_ = lambda v: [-x for x in v]
        A1 = [H[i] + [-gy[i]] for i in range(n)] + [neg_(gy) + [z]]
        zq, zh, zV = isolve(A1, [neg_(hq) + [z], gs + [z], gp + [z]])
        A2 = [H[i] + [-gy[i], -gp[i]] for i in range(n)] + [neg_(gy) + [z, z], neg_(gp) + [z, z]]
        wq, wp = isolve(A2, [neg_(hq) + [z, z], [z] * n + [z, Iv.of(-1)]])
        return {"fL": 1 + idot(hq, zq), "chi": idot(gs, zh), "lam": idot(gs, zV),
                "eta": idot(gp, zV), "fpi": 1 + idot(hq, wq), "R": wq[n + 1], "mmu": wp[n + 1]}


def a_f(G, H):
    return cf_a(G, H)


def predictions(G, H, w2, Gam=cf_Gam):
    """Leading order, Eq. (5): f_pi, f_L, R, m mu_c."""
    R = Gam(G, H) * w2
    mmu = H - cf_bpi(G, H) * w2
    fpi = 1 - cf_a(G, H) * w2
    return fpi, fpi - R * R / mmu, R, mmu


def isqrt_iv(x):
    """Enclosure of sqrt(x), x rational >= 0, as a pair of rationals (error < 1e-30)."""
    from math import isqrt
    S = 10 ** 30
    r = isqrt(x.numerator * S * S // x.denominator)
    lo, hi = Fr(r, S), Fr(r + 1, S)
    assert lo * lo <= x <= hi * hi
    return lo, hi


def fmt(x, nd=4):
    # deterministic decimal rounding of a Fraction (display only)
    s = -1 if x < 0 else 1
    x = abs(x)
    v = (x * 10 ** nd * 2 + 1) // 2
    ip, fp = divmod(int(v), 10 ** nd)
    return ("-" if s < 0 and v != 0 else "") + str(ip) + "." + str(fp).zfill(nd)


def fiv(x, nd=4):
    """Print an enclosure; both endpoints must round to the same decimal."""
    lo, hi = x.frac()
    assert fmt(lo, nd) == fmt(hi, nd)
    return fmt(lo, nd)


def solve_w2(G, H, w2, Pmax=9):
    # Om = 2w is irrational for general w^2: a 1e-30-accurate rational value is used.
    g = GP(Pmax, 2 * isqrt_iv(Fr(w2))[0], G, H).ground()
    g.r = g.response()
    return g


print("[E] Corrected signals. GP = certified enclosure for the |p|<=9 truncated GP functional")
print("    (interval Newton; all printed digits certified). LO = leading order, Eq. (5).")
PARAMS = [
    ("MS-Fig1-like (Gdd=1.2E_R, Gss=0.32E_R)", Fr(3, 5), Fr(4, 25),
     [Fr(1, 10000), Fr(1, 100), Fr(1, 10), Fr(1, 5), Fr(1, 4), Fr(3, 10)]),
    ("small-g_ss (Gdd=0.4E_R, Gss=0.02E_R)", Fr(1, 5), Fr(1, 100),
     [Fr(1, 10000), Fr(1, 50), Fr(1, 25), Fr(3, 50), Fr(2, 25)]),
]
SOL = {}
cert = phys = ident = True
for label, G, H, w2s in PARAMS:
    wc2 = 2 * H / (G + 2 * H)        # MS Eq.7 stripe->plane-wave point (w_c^2)
    print("  set: %s ; w_c^2=%s" % (label, fmt(wc2)))
    print("     w^2    | GP: f_pi    f_L     f_pi-f_L     R      m*mu_c  R/(gam w^2) | LO: f_pi   f_L     R      m*mu_c")
    for w2 in w2s:
        g = SOL[(G, H, w2)] = solve_w2(G, H, w2)
        r = g.r
        fpi, fL, R, mmu = predictions(G, H, w2)
        cert = cert and g.certified and g.stable and all(v.width_ok() for v in r.values())
        phys = phys and r["mmu"].lo > 0 and r["fL"].lo > 0 and r["fL"].hi < r["fpi"].lo and r["fpi"].hi < ONE
        # Theorems 2 and 2' against the independently solved constrained problem
        chi, lam, eta = r["chi"], r["lam"], r["eta"]
        ident = ident and all(x.has0() for x in (
            r["fpi"] - r["R"] * r["R"] / r["mmu"] - r["fL"], 1 - chi + 2 * lam - eta - r["fL"],
            1 - chi + lam * lam / eta - r["fpi"], 1 - lam / eta - r["R"], eta.inv() - r["mmu"]))
        print("    %s  |  %s  %s  %s  %s  %s   %s    |  %s  %s  %s  %s" % (
            fmt(w2, 4), fiv(r["fpi"], 5), fiv(r["fL"], 5), fiv(r["fpi"] - r["fL"], 6), fiv(r["R"], 6),
            fiv(r["mmu"], 5), fiv(r["R"] / (cf_gam(G, H) * w2), 4),
            fmt(fpi), fmt(fL), fmt(R, 5), fmt(mmu, 5)))
check("E1 interval Newton: every GP state exists, is isolated and is a local minimum (real amplitudes)", cert)
check("E2 0 < f_L < f_pi < 1 and m*mu_c > 0 (certified GP)", phys)
check("E3 Theorems 2 and 2' hold for the certified GP states (independent linear solves)", ident)
G1, H1, G2, H2 = Fr(3, 5), Fr(4, 25), Fr(1, 5), Fr(1, 100)


def limit_ok(Gam, tol=Fr(1, 1000)):
    """|R_GP/(Gam w^2) - 1| < tol at w^2 = 1e-4, both sets."""
    return all((SOL[(G, H, Fr(1, 10000))].r["R"] / (Gam(G, H) * Fr(1, 10000)) - 1).within(-tol, tol)
               for G, H in ((G1, H1), (G2, H2)))


check("E4 w->0: R_GP = Gamma w^2 to 1e-3 at w^2=1e-4 (both sets)", limit_ok(cf_Gam))
rr = SOL[(G1, H1, Fr(3, 10))].r
check("E5 reviewer point 2: at w^2=0.3, 0.0469 < R_GP < 0.0470 (gamma w^2 = 0.0274)",
      rr["R"].within(Fr(469, 10000), Fr(470, 10000)))


def split_ok(Gam, tol=Fr(1, 100)):
    w2 = Fr(1, 100)
    r = SOL[(G1, H1, w2)].r
    lo = (Gam(G1, H1) * w2) ** 2 / (H1 - cf_bpi(G1, H1) * w2)
    return ((r["fpi"] - r["fL"]) / lo - 1).within(-tol, tol)


check("E6 split f_pi-f_L = Gamma^2 w^4/(Gs - b_pi w^2) to 1% at w^2=0.01 (Gss=0.32E_R)", split_ok(cf_Gam))


def fL_ok(G, H, w2, tol):
    old = 1 - cf_a(G, H) * w2 - (cf_gam(G, H) * w2) ** 2 / (H - cf_b(G, H) * w2)
    new = predictions(G, H, w2)[1]
    return all((SOL[(G, H, w2)].r["fL"] - f).within(-tol, tol) for f in (old, new))


check("E7 f_L: the submitted and the corrected formula both match GP to 6e-5 at w^2=0.01",
      fL_ok(G1, H1, Fr(1, 100), Fr(6, 100000)))
ok = True
for G in [Fr(1, 5), Fr(3, 5), Fr(1)]:
    # limit Gs->0 with w^2 = 2Gs/Gd: crystal/a-term = Gam0^2 (2/G)/(a0 (1 - 2 bpi0/G))
    a0, b0, g0 = cf_a(G, Fr(0)), cf_bpi(G, Fr(0)), cf_Gam(G, Fr(0))
    ok = ok and g0 == cf_gam(G, Fr(0)) and b0 == cf_b(G, Fr(0))
    ok = ok and g0 * g0 * (Fr(2) / G) / (a0 * (1 - 2 * b0 / G)) == 1 / ((1 + G) * (G * G + 2 * G + 2))
check("E8 Gs->0: Gamma=gamma, b_pi=b, channel ratio at transition = 1/((1+Gd)(Gd^2+2Gd+2))", ok)
g7 = solve_w2(G1, H1, Fr(3, 10), Pmax=7)
check("E9 harmonic cutoff: |p|<=7 and |p|<=9 agree to 1e-6 (f_L, f_pi, R, m*mu_c at w^2=0.3)",
      g7.certified and all((g7.r[x] - rr[x]).within(Fr(-1, 10 ** 6), Fr(1, 10 ** 6))
                           for x in ("fL", "fpi", "R", "mmu")))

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
# 7b. Static pin, corrected (reviewer point 1)
# ---------------------------------------------------------------------------
print("[P] Pinned crystal, V(x) = -|V0| cos(2k1 x), set small-g_ss, w^2 = 0.08 (certified GP)")
w2P = Fr(2, 25)
OmP = 2 * isqrt_iv(w2P)[0]
free = SOL[(G2, H2, w2P)]
kP = free.k.mid()
PIN = {}
print("    |V0|   | pin on density MAXIMUM: n_2k    f_L(V0)   | on MINIMUM (old scripts): n_2k   'f_L(V0)'   E(min)-E(max)")
okP = True
for V0 in [Fr(3, 1000), Fr(1, 100), Fr(1, 50)]:
    st = []
    for ph in (1, -1):
        g = GP(9, OmP, G2, H2, V0).ground(k=kP, phase=ph)
        g.r = g.response()
        okP = okP and g.certified
        st.append(g)
    PIN[V0] = st
    print("    %s  |                 %s   %s   |                   %s   %s   %s" % (
        fmt(V0, 3), fiv(st[0].n2k, 5), fiv(st[0].r["fL"], 5), fiv(st[1].n2k, 5), fiv(st[1].r["fL"], 5),
        fiv(st[1].energy() - st[0].energy(), 6)))
check("P1 interval Newton certifies all six pinned stationary states", okP)


def pin_ok(idx):
    """f_L(V0) = 0.9221, 0.9222 at |V0| = 0.01, 0.02 (rounded to 4 decimals)."""
    h = Fr(1, 20000)
    return (PIN[Fr(1, 100)][idx].r["fL"].within(Fr(9221, 10000) - h, Fr(9221, 10000) + h) and
            PIN[Fr(1, 50)][idx].r["fL"].within(Fr(9222, 10000) - h, Fr(9222, 10000) + h))


def pin_ground(idx):
    """The pinned state is stable against sliding (n_2k > 0) and lower in energy."""
    return all(st[idx].n2k.lo > 0 and st[idx].stable and
               (st[1 - idx].energy() - st[idx].energy()).lo > 0 for st in PIN.values())


check("P2 reviewer point 1: pin on the maximum gives f_L(V0) = 0.9221, 0.9222", pin_ok(0))
check("P3 the maximum state is stable against sliding (n_2k>0) and lower in E than the minimum state",
      pin_ground(0))
check("P4 f_L(V0) - f_L(0) lies in (0, 0.0023) for all three pins",
      all((st[0].r["fL"] - free.r["fL"]).within(0, Fr(23, 10000)) for st in PIN.values()))

# ---------------------------------------------------------------------------
# 7c. Comparison with Poli, Martone, Stringari, Recati, arXiv:2604.01751
# ---------------------------------------------------------------------------
print("[H] Dictionary to arXiv:2604.01751 (Eqs. 8-11): rho_s/rho0=f_L, rho_fr/rho0=R/(m mu_c),")
print("    gamma_PMSR=1/R, nu=(rho_s+rho_fr/gamma)/rho0=f_pi")
fp_, R_, X_, Vf = P("fpi"), P("R"), P("X"), P("Vfr")   # X = 1/(m mu_c)


def pmsr_map(rho_fr=None):
    """Our e(q,pi) gives j = f_pi q + R pi, g = q + pi, V = R q + pi/X, so pi = X (V - R q).
    Compare with j = rho_s q + rho_fr V, and k_R s = g - j = rho_laser q + (gamma-1) rho_fr V."""
    rs = fp_ - R_ * R_ * X_
    rf = R_ * X_ if rho_fr is None else rho_fr
    pi_v = X_ * (Vf - R_ * q)
    j = fp_ * q + R_ * pi_v
    g = q + pi_v
    lasers = 1 - rs - rf
    c1 = (j - (rs * q + rf * Vf)).is_zero()                       # Eq. (8), lasers at rest
    c2 = (R_ * (g - j) - (R_ * lasers * q + (1 - R_) * rf * Vf)).is_zero()   # spin relation, gamma = 1/R
    c3 = (rs + rf * R_ - fp_).is_zero()                           # nu = f_pi  <=>  Eq. (2)
    return c1 and c2 and c3


check("H1 their current, spin relation and nu are Theorem 2 in other variables (exact)", pmsr_map())
# End Matter: rho_fr = <<J P>>, rho_laser = -<<J S>>, J = P - S -> eta-lam, chi-lam
check("H2 End Matter responses: rho_fr=eta-lam, rho_laser=chi-lam, rho_n=1-f_L",
      ((eta_ - lam_) + (chi_ - lam_) - (chi_ - 2 * lam_ + eta_)).is_zero())
f9 = SOL[(G1, H1, Fr(1, 4))]
f3 = GP(3, 1, G1, H1).ground()
f3.r = f3.response()
f1 = GP(1, 1, G1, H1).ground()
f1.r = f1.response()


def fig3(g):
    """Do rho_s/rho0, rho_fr/rho0, gamma round to the printed 0.82, 0.42, 24.2?"""
    r = g.r
    return (g.certified and r["fL"].within(Fr(815, 1000), Fr(825, 1000)) and
            (r["R"] / r["mmu"]).within(Fr(415, 1000), Fr(425, 1000)) and
            r["R"].inv().within(Fr(2415, 100), Fr(2425, 100)))


print("    Fig. 3 point (hbar Om_R=2E_R, Gdd=1.2E_R, Gss=0.32E_R); published: 0.82, 0.42, 24.2 (nu = 0.837)")
for nm, g in (("|p|<=9", f9), ("|p|<=3", f3), ("|p|<=1", f1)):
    r = g.r
    print("      %s: rho_s/rho0=%s  rho_fr/rho0=%s  gamma=%s  nu=%s  rho_laser/rho0=%s" % (
        nm, fiv(r["fL"], 4), fiv(r["R"] / r["mmu"], 4), fiv(r["R"].inv(), 2), fiv(r["fpi"], 4),
        fiv(1 - r["fL"] - r["R"] / r["mmu"], 4)))
check("H3 Fig. 3 (0.82, 0.42, 24.2) reproduced to every printed digit with harmonics |p|<=3", fig3(f3))
check("H4 cutoff-converged values (|p|<=9) agree with Fig. 3 within 2%",
      f9.r["fL"].within(Fr(82, 100) * Fr(98, 100), Fr(82, 100) * Fr(102, 100)) and
      (f9.r["R"] / f9.r["mmu"]).within(Fr(42, 100) * Fr(98, 100), Fr(42, 100) * Fr(102, 100)) and
      f9.r["R"].inv().within(Fr(242, 10) * Fr(98, 100), Fr(242, 10) * Fr(102, 100)))


def chi_rel(g, exact=True):
    """exact: (1-R)^2/(m mu_c) = chi - (1 - f_pi).  else: 1/(m mu_c) = k1^2 chi (old Eq. 2')."""
    r = g.r
    if exact:
        return ((1 - r["R"]) * (1 - r["R"]) / r["mmu"] - r["chi"] + 1 - r["fpi"]).has0()
    return (r["mmu"].inv() - g.k * g.k * r["chi"]).has0()


check("H5 exact susceptibility relation, new Eq. (2'), at every GP point",
      all(chi_rel(g) for g in SOL.values()))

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
            all((g.r["fpi"] - g.r["fL"]).has0() for g in SOL.values())))
neg.append(("N13 submitted drift law R = gamma w^2 against GP at w->0", limit_ok(cf_gam)))
neg.append(("N14 submitted gamma in place of Gamma, full pi constraint", direct_Gam(Gam=cf_gam)))
neg.append(("N15 O(Om^2) momentum of the small components dropped (pi = k1 s)", direct_Gam(fixed_pi=False)))
neg.append(("N16 submitted b in place of b_pi", direct_bpi(bpi=cf_b)))
neg.append(("N17 split computed with gamma instead of Gamma", split_ok(cf_gam)))
neg.append(("N18 pin on the density minimum (submitted pinstatic/pinschur) gives 0.9221, 0.9222", pin_ok(1)))
neg.append(("N19 pin on the density minimum is stable against sliding and lower in E", pin_ground(1)))
neg.append(("N20 dictionary with rho_fr = R^2/(m mu_c)", pmsr_map(rho_fr=R_ * R_ * X_)))
neg.append(("N21 two-harmonic ansatz |p|<=1 reproduces Fig. 3 of arXiv:2604.01751", fig3(f1)))
neg.append(("N22 submitted Eq. (2') 1/(m mu_c) = k1^2 chi as an exact relation",
            chi_rel(SOL[(G1, H1, Fr(3, 10))], exact=False)))
neg.append(("N23 Theorem 2' with the wrong sign of the detuning shift", thm2p_fL(shift=-1)))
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
