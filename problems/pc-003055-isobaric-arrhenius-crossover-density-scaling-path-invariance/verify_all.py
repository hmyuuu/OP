#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_all.py -- PC-3055 (PC-003055) verifier.

Persistence of the low-temperature super-Arrhenius-to-Arrhenius crossover
under isobaric cooling: path invariance under density scaling.

Standalone. Python standard library only. No network. No threads.
All arithmetic is exact (fractions.Fraction) or rigorous interval arithmetic
with Fraction endpoints. No floating point is used in any PASS/FAIL decision.
Floats appear only in printed decimal summaries.

Run:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Exit code 0 only if every check passes AND every negative-control mutation
is detected (i.e. makes at least one check fail).

Notation (k_B = 1, mass m = 1):
  beta = 1/T,  Gamma = h(rho)/T,  gamma(rho) = d ln h / d ln rho,
  reduced time  t~ = t * rho^(1/3) * T^(1/2),
  density scaling (DS):  ln tau = L(Gamma) - (1/3) ln rho - (1/2) ln T + const,
  apparent activation energy along a path:  E = d ln tau / d beta,
  path log-expansivity  a = - d ln rho / d ln T  (a = alpha_P*T on an isobar).
Theorem 1 (identity checked below):
  E_path = (E_V - T/2) (1 + gamma a) + T/2 - T a / 3.
"""

import sys
from fractions import Fraction as Fr

RESULTS = []          # list of (name, ok)
VERBOSE = True


def fmt(x, nd=6):
    """Deterministic decimal rendering of a Fraction (display only)."""
    x = Fr(x)
    neg = x < 0
    x = -x if neg else x
    scale = 10 ** nd
    q = (x.numerator * scale * 2 + x.denominator) // (2 * x.denominator)
    s = str(q).rjust(nd + 1, "0")
    out = s[:-nd] + "." + s[-nd:]
    return ("-" if neg else "") + out


def record(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    if VERBOSE:
        print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                             (" | " + detail) if detail else ""))
    return bool(ok)


# ---------------------------------------------------------------------------
# Exact forward-mode automatic differentiation over the rationals.
# ---------------------------------------------------------------------------
class D:
    __slots__ = ("v", "d")

    def __init__(self, v, d=0):
        self.v = Fr(v)
        self.d = Fr(d)

    @staticmethod
    def lift(x):
        return x if isinstance(x, D) else D(x, 0)

    def __add__(self, o):
        o = D.lift(o)
        return D(self.v + o.v, self.d + o.d)
    __radd__ = __add__

    def __sub__(self, o):
        o = D.lift(o)
        return D(self.v - o.v, self.d - o.d)

    def __rsub__(self, o):
        return D.lift(o) - self

    def __neg__(self):
        return D(-self.v, -self.d)

    def __mul__(self, o):
        o = D.lift(o)
        return D(self.v * o.v, self.v * o.d + self.d * o.v)
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = D.lift(o)
        return D(self.v / o.v, (self.d * o.v - self.v * o.d) / (o.v * o.v))

    def __rtruediv__(self, o):
        return D.lift(o) / self

    def __pow__(self, k):
        assert isinstance(k, int)
        if k == 0:
            return D(1, 0)
        if k < 0:
            return D(1, 0) / (self ** (-k))
        return D(self.v ** k, k * self.v ** (k - 1) * self.d)


def dlog(x):
    """d(ln x)/ds for a dual number x(s)."""
    return x.d / x.v


# ---------------------------------------------------------------------------
# Systems with density scaling.  Each system gives rho and h(rho) as functions
# of a rational "density coordinate" r, so that non-integer exponents stay
# rational:  IPL with n = 10 uses rho = r^3, h = rho^(10/3) = r^10.
# ---------------------------------------------------------------------------
class System:
    def __init__(self, name, rho_of_r, h_of_r):
        self.name = name
        self.rho_of_r = rho_of_r
        self.h_of_r = h_of_r

    def gamma_at(self, r):
        """gamma = d ln h / d ln rho, exact, at density coordinate r."""
        rr = D(r, 1)
        return dlog(self.h_of_r(rr)) / dlog(self.rho_of_r(rr))


def ipl_system(n, q):
    """IPL v ~ r^-n; rho = x^q, h = rho^(n/3) = x^(q n/3); need q*n % 3 == 0."""
    assert (q * n) % 3 == 0
    p = q * n // 3
    return System("IPL n=%d" % n, lambda x: x ** q, lambda x: x ** p)


def lj_isomorph_system(gamma0):
    """Isomorph-theory LJ scaling function (Boehling et al. 2012, NJP 14 113035):
       h(rho) = (gamma0/2 - 1) (rho/rho0)^4 - (gamma0/2 - 2) (rho/rho0)^2,
       here with rho0 = 1 and rho = x."""
    g = Fr(gamma0)
    return System("LJ-isomorph gamma0=%s" % g,
                  lambda x: x,
                  lambda x: (g / 2 - 1) * x ** 4 - (g / 2 - 2) * x ** 2)


# ---------------------------------------------------------------------------
# Apparent activation energy along a path, exactly.
# A path is given by dual numbers r(s), T(s) of a parameter s.
# ln tau = L(Gamma) - (1/3) ln rho - (1/2) ln T     (DS, Newtonian reduced units)
# E = d ln tau / d beta = (d ln tau/ds) / (d beta/ds)
# ---------------------------------------------------------------------------
PREF_RHO = Fr(1, 3)     # exponent of rho in t~ = t rho^(1/3) T^(1/2)
PREF_T = Fr(1, 2)       # exponent of T


def E_path(sys_, Lp, r, T, prefs=None):
    p_rho, p_T = (PREF_RHO, PREF_T) if prefs is None else prefs
    rho = sys_.rho_of_r(r)
    h = sys_.h_of_r(r)
    Gam = h / T
    beta = D(1, 0) / T
    dlntau = Lp(Gam.v) * Gam.d - p_rho * dlog(rho) - p_T * dlog(T)
    return dlntau / beta.d


def E_isochore(sys_, Lp, rv, Tv, prefs=None):
    """Isochoric activation energy at state (r, T): parameter s = beta."""
    beta = D(Fr(1) / Fr(Tv), 1)
    T = D(1, 0) / beta
    r = D(rv, 0)
    return E_path(sys_, Lp, r, T, prefs)


def a_path(sys_, r, T):
    """a = - d ln rho / d ln T along the path."""
    rho = sys_.rho_of_r(r)
    return -dlog(rho) / dlog(T)


def theorem1_rhs(EV, T, gam, a):
    return (EV - T / 2) * (1 + gam * a) + T / 2 - T * a / 3


# Relaxation laws L'(Gamma) (only the derivative enters E).
def Lp_crossover(b, Gc):
    """Super-Arrhenius -> Arrhenius: L' = b G^2/(G^2+Gc^2), increasing, -> b."""
    b, Gc = Fr(b), Fr(Gc)
    return lambda G: b * G * G / (G * G + Gc * Gc)


def Lp_parabolic(J2, Go):
    """Parabolic law: L = J2 (G - Go)^2  =>  L' = 2 J2 (G - Go)."""
    J2, Go = Fr(J2), Fr(Go)
    return lambda G: 2 * J2 * (G - Go)


def Lp_generic():
    return lambda G: Fr(3, 7) + G / 5 + G * G / 11 - G ** 3 / 97


# ---------------------------------------------------------------------------
# Toy isobar for IPL n = 10 (illustrative harmonic equation of state):
#   P = rho T (1 + n/2) + (n/3) e0 rho^(1 + n/3),  e0 = 1, P = n/3 (rho0 = 1).
# With rho = r^3:  T(r) = (5/9) (1 - r^13) / r^3,  0 < r < 1.
# ---------------------------------------------------------------------------
C_TOY = Fr(5, 9)


def toy_T(r):
    return C_TOY * (1 - r ** 13) / r ** 3


def toy_pressure(rv, Tv, n=10, e0=1):
    rho = Fr(rv) ** 3
    return rho * Tv * (1 + Fr(n, 2)) + Fr(n, 3) * e0 * rho * Fr(rv) ** 10


# ===========================================================================
# CHECK GROUP A: Theorem 1 identity (exact).
# ===========================================================================
def group_A():
    systems = [ipl_system(10, 3), ipl_system(12, 1), ipl_system(6, 1),
               lj_isomorph_system(Fr(5)), lj_isomorph_system(Fr(27, 5))]
    laws = [("crossover", Lp_crossover(Fr(7, 2), Fr(3, 2))),
            ("parabolic", Lp_parabolic(Fr(5, 4), Fr(1, 3))),
            ("generic", Lp_generic())]
    # paths: (name, r(s), T(s), s-values)
    paths = [
        ("isochore", lambda s: D(Fr(11, 10), 0), lambda s: D(s, 1),
         [Fr(1, 3), Fr(1, 2), Fr(4, 5)]),
        ("linear", lambda s: D(Fr(13, 10), 0) - D(s, 1) / 4,
         lambda s: D(s, 1), [Fr(2, 5), Fr(3, 5), Fr(9, 10)]),
        ("quadratic", lambda s: D(1, 0) + D(s, 1) / 3 - D(s, 1) ** 2 / 7,
         lambda s: D(s, 1) + D(s, 1) ** 2 / 5, [Fr(1, 4), Fr(1, 2), Fr(1, 1)]),
        ("density-increasing-on-heating", lambda s: D(1, 0) + D(s, 1) / 9,
         lambda s: D(s, 1), [Fr(1, 2), Fr(7, 10)]),
    ]
    n_ok = n_tot = 0
    for sy in systems:
        for lname, Lp in laws:
            for pname, rf, Tf, svals in paths:
                for s in svals:
                    r = rf(s)
                    T = Tf(s)
                    Ep = E_path(sy, Lp, r, T)
                    EV = E_isochore(sy, Lp, r.v, T.v)
                    gam = sy.gamma_at(r.v)
                    a = a_path(sy, r, T)
                    rhs = theorem1_rhs(EV, T.v, gam, a)
                    n_tot += 1
                    n_ok += (Ep == rhs)
    record("A1 Theorem 1 identity E_path=(E_V-T/2)(1+gamma a)+T/2-Ta/3, exact",
           n_ok == n_tot, "%d/%d exact equalities" % (n_ok, n_tot))
    # A2: on the toy isobar the identity holds and a = alpha_P*T computed
    #     independently from the equation of state P(rho,T) via implicit diff.
    sy = ipl_system(10, 3)
    Lp = Lp_crossover(1, 1)
    ok = True
    for rv in [Fr(1, 2), Fr(7, 10), Fr(9, 10), Fr(99, 100)]:
        r = D(rv, 1)
        T = toy_T(r)
        # pressure constant along the path:
        P1 = toy_pressure(rv, T.v)
        ok &= (P1 == Fr(10, 3))
        a = a_path(sy, r, T)
        # independent: alpha_P T = -(T/rho)(drho/dT)_P = T (dP/dT)_rho /(rho (dP/drho)_T)
        rho = rv ** 3
        dPdT = rho * Fr(6)
        # (dP/drho)_T; rho^(13/3) = r^13 and d/drho = (1/(3 r^2)) d/dr
        dPdrho = T.v * 6 + Fr(10, 3) * 13 * rv ** 12 / (3 * rv ** 2)
        a_indep = T.v * dPdT / (rho * dPdrho)
        ok &= (a == a_indep)
        EV = E_isochore(sy, Lp, rv, T.v)
        ok &= E_path(sy, Lp, r, T) == theorem1_rhs(EV, T.v, sy.gamma_at(rv), a_indep)
    record("A2 Toy IPL-10 isobar: constant P, a = alpha_P*T from EOS, identity holds",
           ok)
    # A3: gamma for IPL equals n/3 exactly; LJ isomorph gamma(rho0)=gamma0.
    ok = (ipl_system(10, 3).gamma_at(Fr(7, 5)) == Fr(10, 3)
          and ipl_system(12, 1).gamma_at(Fr(3, 2)) == 4)
    for g0 in [Fr(5), Fr(27, 5), Fr(9, 2)]:
        ok &= lj_isomorph_system(g0).gamma_at(Fr(1)) == g0
    record("A3 gamma(IPL n)=n/3 and LJ-isomorph gamma(rho0)=gamma0 exactly", ok)
    # A4: general reduced-time exponents (p_rho, p_T):
    #   E_path = (E_V - p_T T)(1 + gamma a) + p_T T - p_rho T a.
    #   p = (0, 0) is DS for the raw time, tau = F(T V^gamma); then
    #   E_V / E_P = 1/(1 + gamma a): Casalini & Roland, cond-mat/0503489, Eq. (3).
    ok = True
    sy = lj_isomorph_system(Fr(5))
    Lp = Lp_crossover(Fr(2), Fr(1))
    for prefs in [(Fr(0), Fr(0)), (Fr(1, 3), Fr(1, 2)), (Fr(2, 3), Fr(-1, 4))]:
        pr, pt = prefs
        for s in [Fr(1, 3), Fr(3, 4)]:
            r = D(Fr(13, 10), 0) - D(s, 1) / 4
            T = D(s, 1)
            Ep = E_path(sy, Lp, r, T, prefs)
            EV = E_isochore(sy, Lp, r.v, T.v, prefs)
            g = sy.gamma_at(r.v)
            a = a_path(sy, r, T)
            ok &= Ep == (EV - pt * T.v) * (1 + g * a) + pt * T.v - pr * T.v * a
            if prefs == (Fr(0), Fr(0)):
                ok &= EV / Ep == 1 / (1 + g * a)
    record("A4 general prefactor form; p=(0,0) gives E_V/E_P = 1/(1+gamma a) "
           "[Casalini-Roland Eq.(3)]", ok)


# ===========================================================================
# CHECK GROUP B: exact IPL scaling of Newtonian dynamics (Lemma 0), in a
# polydisperse non-additive mixture, with exact rational velocity Verlet.
# ===========================================================================
SIG = {}  # pair diameters sigma_ij (non-additive), filled below


def ipl_force_pairs(X, n, sig, smooth=False):
    """Forces for v_ij(r) = (sigma_ij/r)^n (+ optional smoothing c2 (r/sigma)^2).
       n even so that r^-n is rational in r^2."""
    N = len(X)
    Fv = [[Fr(0), Fr(0)] for _ in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            dx = X[i][0] - X[j][0]
            dy = X[i][1] - X[j][1]
            r2 = dx * dx + dy * dy
            s2 = sig[(i, j)] ** 2
            # -dv/dr / r = n s^n r^-(n+2)
            f_over_r = n * (s2 / r2) ** (n // 2) / r2
            if smooth:
                # v_smooth = c2 (r/s)^2 => -dv/dr / r = -2 c2 / s^2
                f_over_r += -2 * Fr(1, 10) / s2
            Fv[i][0] += f_over_r * dx
            Fv[i][1] += f_over_r * dy
            Fv[j][0] -= f_over_r * dx
            Fv[j][1] -= f_over_r * dy
    return Fv


def verlet(X, V, n, sig, dt, steps, smooth=False):
    X = [list(p) for p in X]
    V = [list(p) for p in V]
    A = ipl_force_pairs(X, n, sig, smooth)
    for _ in range(steps):
        for i in range(len(X)):
            for k in range(2):
                X[i][k] = X[i][k] + V[i][k] * dt + A[i][k] * dt * dt / 2
        A2 = ipl_force_pairs(X, n, sig, smooth)
        for i in range(len(X)):
            for k in range(2):
                V[i][k] = V[i][k] + (A[i][k] + A2[i][k]) * dt / 2
        A = A2
    return X, V


SCALE_T_EXP = None  # filled in group_B (mutation hook)
SCALE_TIME_EXP = None


def group_B(n=10, smooth=False, tag="B1"):
    sig = {(0, 1): Fr(1), (0, 2): Fr(23, 20), (1, 2): Fr(11, 10)}  # non-additive
    X0 = [[Fr(0), Fr(0)], [Fr(6, 5), Fr(1, 10)], [Fr(1, 2), Fr(5, 4)]]
    V0 = [[Fr(1, 10), Fr(-1, 20)], [Fr(-1, 15), Fr(1, 30)], [Fr(0), Fr(1, 25)]]
    dt = Fr(1, 50)
    lam = Fr(6, 5)
    # Scaled state: x' = lam x, T' = lam^(-te) T, v' = lam^(-te/2) v,
    # dt' = lam^(1 + n/2) dt.  Correct: te = n.
    te = SCALE_T_EXP if SCALE_T_EXP is not None else n
    se = SCALE_TIME_EXP if SCALE_TIME_EXP is not None else 1 + n // 2
    vs = lam ** (-(te // 2)) if te % 2 == 0 else None
    if vs is None:
        record(tag + " IPL scaling (odd exponent not representable)", False)
        return
    X1, V1 = verlet(X0, V0, n, sig, dt, 2, smooth)
    Xs = [[lam * c for c in p] for p in X0]
    Vs = [[vs * c for c in p] for p in V0]
    X2, V2 = verlet(Xs, Vs, n, sig, dt * lam ** se, 2, smooth)
    ok = all(X2[i][k] == lam * X1[i][k] for i in range(3) for k in range(2))
    ok &= all(V2[i][k] == vs * V1[i][k] for i in range(3) for k in range(2))
    # invariance of Gamma = rho^(n/3)/T and of reduced time t rho^(1/3) T^(1/2):
    # rho' = lam^-3 rho, T' = lam^-te T => Gamma' = lam^(te-n) Gamma
    gam_ratio_exp = te - n
    # reduced time: lam^se * lam^-1 * lam^(-te/2)
    red_t_exp = se - 1 - te // 2
    ok &= (gam_ratio_exp == 0 and red_t_exp == 0)
    label = ("IPL n=%d polydisperse non-additive 3-body Verlet: trajectory maps "
             "exactly; Gamma and reduced time invariant" % n)
    if smooth:
        label = "smoothed-cutoff potential (c2 r^2 term) does NOT scale exactly"
        ok = not ok
    record(tag + " " + label, ok)


# ===========================================================================
# Interval arithmetic with Fraction endpoints.
# ===========================================================================
class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = Fr(lo)
        self.hi = Fr(lo if hi is None else hi)
        assert self.lo <= self.hi

    @staticmethod
    def lift(x):
        return x if isinstance(x, I) else I(x)

    def __add__(self, o):
        o = I.lift(o)
        return I(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__

    def __sub__(self, o):
        o = I.lift(o)
        return I(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        return I.lift(o) - self

    def __mul__(self, o):
        o = I.lift(o)
        c = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
        return I(min(c), max(c))
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = I.lift(o)
        assert o.lo > 0 or o.hi < 0, "division by interval containing 0"
        return self * I(min(1 / o.lo, 1 / o.hi), max(1 / o.lo, 1 / o.hi))

    def __rtruediv__(self, o):
        return I.lift(o) / self

    def __pow__(self, k):
        assert isinstance(k, int) and k >= 0 and self.lo >= 0
        return I(self.lo ** k, self.hi ** k)


# Toy isobar pieces in u = r^13 (monotone in r on (0,1)):
#   Gamma = u / (c (1-u)),  a = 3(1-u)/(3+10u),  h(1+gamma a) = 13 r^10/(3+10u),
#   T = c (1-u)/r^3.
def toy_pieces_I(rI):
    u = rI ** 13
    one_minus_u = 1 - u
    Gam = u / (C_TOY * one_minus_u)
    a = 3 * one_minus_u / (3 + 10 * u)
    gfac = 13 * rI ** 10 / (3 + 10 * u)
    T = C_TOY * one_minus_u / rI ** 3
    return Gam, a, gfac, T


def EP_toy_I(rI, Lp_I):
    Gam, a, gfac, T = toy_pieces_I(rI)
    return Lp_I(Gam) * gfac + T / 2 - T * a / 3, Gam, T


def Lp_crossover_I(b, Gc):
    b, Gc = Fr(b), Fr(Gc)

    def f(G):
        # b G^2/(G^2+Gc^2) = b / (1 + Gc^2/G^2) : monotone increasing for G>0
        assert G.lo > 0
        return I(b / (1 + Gc * Gc / (G.lo * G.lo)), b / (1 + Gc * Gc / (G.hi * G.hi)))
    return f


def enclose(f, lo, hi, nsub):
    """Rigorous enclosure of f over [lo,hi] by uniform subdivision."""
    lo, hi = Fr(lo), Fr(hi)
    w = (hi - lo) / nsub
    mn = mx = None
    for k in range(nsub):
        v = f(I(lo + k * w, lo + (k + 1) * w))
        mn = v.lo if mn is None else min(mn, v.lo)
        mx = v.hi if mx is None else max(mx, v.hi)
    return mn, mx


# ===========================================================================
# CHECK GROUP C: Theorem 2 / Corollary 3 / Proposition 4 on the toy isobar.
# ===========================================================================
def r_of_Gamma_toy(G):
    """u = c G/(1 + c G), r = u^(1/13): return the exact u (r not needed)."""
    G = Fr(G)
    return C_TOY * G / (1 + C_TOY * G)


def group_C():
    b, Gc = Fr(1), Fr(1)
    Lp = Lp_crossover(b, Gc)
    LpI = Lp_crossover_I(b, Gc)
    sy = ipl_system(10, 3)

    # C0: the hand-derived closed forms used by the interval code agree
    #     exactly with automatic differentiation of the toy isobar:
    #     Gamma, a, g = h(1+gamma a) = dGamma/dbeta, T; and
    #     d ln g / d ln r = 30(1-u)/(3+10u) > 0 (g increases on cooling).
    ok = True
    for rv in [Fr(1, 3), Fr(3, 5), Fr(4, 5), Fr(19, 20), Fr(999, 1000)]:
        r = D(rv, 1)
        T = toy_T(r)
        h = sy.h_of_r(r)
        Gam = h / T
        beta = D(1, 0) / T
        a = a_path(sy, r, T)
        g_ad = Gam.d / beta.d                      # dGamma/dbeta along isobar
        Gi, ai, gi, Ti = toy_pieces_I(I(rv))
        ok &= (Gi.lo == Gi.hi == Gam.v) and (ai.lo == ai.hi == a)
        ok &= (Ti.lo == Ti.hi == T.v) and (gi.lo == gi.hi == g_ad)
        ok &= g_ad == h.v * (1 + sy.gamma_at(rv) * a)
        u = rv ** 13
        gd = 13 * r ** 10 / (3 + 10 * (r ** 13))
        ok &= (gd.d * rv / gd.v == 30 * (1 - u) / (3 + 10 * u)) and gd.d > 0
    record("C0 toy isobar closed forms (Gamma, a, g=dGamma/dbeta=h(1+gamma a), T) "
           "match exact AD; g increases on cooling", ok)

    # C1: Theorem 2(ii): E_P -> b h(rho0) = b as T -> 0 on the toy isobar.
    #     Exact values at r = 1 - 10^-k, k=2..6; check |E_P - b| < 30*10^-k
    #     and strictly decreasing.
    devs = []
    ok = True
    for k in range(2, 7):
        rv = 1 - Fr(1, 10 ** k)
        r = D(rv, 1)
        T = toy_T(r)
        Ep = E_path(sy, Lp, r, T)
        devs.append(abs(Ep - b))
        ok &= abs(Ep - b) < Fr(30, 10 ** k)
    ok &= all(devs[i + 1] < devs[i] for i in range(len(devs) - 1))
    record("C1 Thm 2(ii) toy isobar: |E_P - b h(rho0)| -> 0 as T -> 0",
           ok, "devs at r=1-1e-2..1e-6: " + ", ".join(fmt(d, 8) for d in devs))

    # C2: Theorem 2(iii): parabolic isochoric law => E_P unbounded on isobar.
    Lpp = Lp_parabolic(Fr(1, 4), Fr(1))
    vals = []
    for k in range(2, 7):
        rv = 1 - Fr(1, 10 ** k)
        r = D(rv, 1)
        vals.append(E_path(sy, Lpp, r, toy_T(r)))
    ok = all(vals[i + 1] > 5 * vals[i] for i in range(len(vals) - 1)) and vals[-1] > 6 * 10 ** 4
    record("C2 Thm 2(iii) parabolic law: E_P on toy isobar grows without bound",
           ok, "E_P = " + ", ".join(fmt(v, 2) for v in vals))

    # C3: Corollary 3: the crossover Gamma window [G1, G2] maps to the SAME
    #     reduced-tau window on the isochore rho=1 and on the toy isobar.
    #     Lower Gamma bound for L' >= (1-delta) b with delta = 1/20:
    delta = Fr(1, 20)
    # b G^2/(G^2+1) >= (1-d) b  <=>  G^2 >= (1-d)/d = 19  => G1 = 5 (>sqrt 19)
    G1, G2 = Fr(5), Fr(25)
    ok = Lp(G1) >= (1 - delta) * b and Lp(Fr(43, 10)) < (1 - delta) * b
    # On the isochore rho=1: Gamma = 1/T  => T in [1/25, 1/5].
    # On the toy isobar: u in [u(G1), u(G2)], T = c(1-u)/r^3.
    u1, u2 = r_of_Gamma_toy(G1), r_of_Gamma_toy(G2)
    ok &= (u1 / (C_TOY * (1 - u1)) == G1) and (u2 / (C_TOY * (1 - u2)) == G2)
    # reduced tau depends only on Gamma -> identical windows by construction;
    # check the T windows differ (path-dependent temperatures, same tau~):
    ok &= (u1 != Fr(1, 5))
    record("C3 Cor 3: same Gamma (hence same reduced-tau) crossover window on "
           "isochore and isobar; plateau threshold Gamma_x in (4.3, 5]", ok,
           "u-window on isobar [%s, %s]" % (fmt(u1), fmt(u2)))

    # C4: Proposition 4 on the window: rigorous enclosure of E_P/b over the
    #     isobar segment with Gamma in [5, 25], versus E_V on the isochore.
    #     r-range: r = u^(1/13); enclose using r-intervals that cover u-range.
    #     Find rational r_lo <= u1^(1/13), r_hi >= u2^(1/13).
    def root13_lo(u):
        lo, hi = Fr(0), Fr(1)
        for _ in range(40):
            mid = (lo + hi) / 2
            if mid ** 13 <= u:
                lo = mid
            else:
                hi = mid
        return lo, hi
    rlo, _ = root13_lo(u1)
    _, rhi = root13_lo(u2)
    mn, mx = enclose(lambda rI: EP_toy_I(rI, LpI)[0], rlo, rhi, 400)
    # Prop 4 bound: E_P in [(1-d) b min g, b max g] + [T/2 - Ta/3 range]
    gmn, gmx = enclose(lambda rI: toy_pieces_I(rI)[2], rlo, rhi, 400)
    cmn, cmx = enclose(lambda rI: (lambda p: p[3] / 2 - p[3] * p[1] / 3)(toy_pieces_I(rI)),
                       rlo, rhi, 400)
    ok = (mn >= (1 - delta) * b * gmn + cmn and mx <= b * gmx + cmx)
    flat_P = mx / mn
    # isochore rho=1: E_V = L'(G) + T/2 with G = 1/T in [5,25]
    EVmin = Lp(G1) + Fr(1, 50)        # L' increasing, T/2 >= 1/50
    EVmax = b + Fr(1, 10)             # L' < b, T/2 <= 1/10
    flat_V = EVmax / EVmin
    ok &= flat_P < Fr(13, 10) and flat_V < Fr(6, 5)
    record("C4 Prop 4: rigorous enclosure of E_P on isobar window obeys "
           "[(1-d)b*min g + c_min, b*max g + c_max]", ok,
           "E_P in [%s, %s], g=h(1+gamma a) in [%s, %s], max/min E_P <= %s, "
           "isochore max/min E_V <= %s" % (fmt(mn, 4), fmt(mx, 4), fmt(gmn, 4),
                                          fmt(gmx, 4), fmt(flat_P, 4), fmt(flat_V, 4)))

    # C5: E_P >= E_V' where E_V' is the isochoric energy at the SAME state
    #     (gamma a >= 0 on an isobar with alpha_P >= 0): exact spot checks.
    ok = True
    for rv in [Fr(3, 5), Fr(4, 5), Fr(9, 10), Fr(19, 20), Fr(99, 100)]:
        r = D(rv, 1)
        T = toy_T(r)
        Ep = E_path(sy, Lp, r, T)
        EV = E_isochore(sy, Lp, rv, T.v)
        a = a_path(sy, r, T)
        ok &= (a > 0) and (Ep - T.v / 2 + T.v * a / 3 >= EV - T.v / 2)
        ok &= (Ep - T.v / 2 + T.v * a / 3) <= (EV - T.v / 2) * (1 + sy.gamma_at(rv) * a)
    record("C5 isobar with alpha_P>0: E_V - T/2 <= E_P - T/2 + Ta/3 = (E_V - T/2)(1+gamma a)",
           ok)

    # C6: Corollary 6 (isochoric reconstruction from isobaric data):
    #     L'(Gamma) = (E_P - T/2 + T a/3) / g,  g = h(rho)(1 + gamma a),
    #     recovers the isochoric slope exactly, for crossover and parabolic L'.
    ok = True
    for LpX in [Lp, Lp_parabolic(Fr(1, 4), Fr(1)), Lp_generic()]:
        for rv in [Fr(2, 5), Fr(7, 10), Fr(9, 10), Fr(99, 100)]:
            r = D(rv, 1)
            T = toy_T(r)
            Ep = E_path(sy, LpX, r, T)
            a = a_path(sy, r, T)
            Gam = sy.h_of_r(r).v / T.v
            ok &= reconstruct_Lp(Ep, T.v, a, sy.h_of_r(D(rv)).v, sy.gamma_at(rv)) == LpX(Gam)
    record("C6 Cor 6: isochoric slope L'(Gamma) reconstructed exactly from "
           "isobaric E_P and the equation of state", ok)


def lemma5b_rhs(L):
    return -L * L / (1 + L)


def reconstruct_Lp(Ep, T, a, h, gam):
    return (Ep - T / 2 + T * a / 3) / (h * (1 + gam * a))


# ===========================================================================
# CHECK GROUP D: Proposition 5 (fragility), LJ-isomorph gamma bounds.
# ===========================================================================
def group_D():
    # D1: m = E(Tg)/(ln10 * Tg).  Identity:
    #   m_P = (m_V - 1/(2 ln10)) (1 + gamma a_g) + (1/2 - a_g/3)/ln10
    # verified exactly for symbolic ln10 by treating 1/ln10 as a rational
    # placeholder L (identity is linear in L).
    ok = True
    sy = ipl_system(10, 3)
    Lp = Lp_crossover(Fr(3), Fr(2))
    for Lval in [Fr(1, 2), Fr(3, 7), Fr(1)]:
        for rv in [Fr(7, 10), Fr(9, 10)]:
            r = D(rv, 1)
            T = toy_T(r)
            Ep = E_path(sy, Lp, r, T)
            EV = E_isochore(sy, Lp, rv, T.v)
            a = a_path(sy, r, T)
            g = sy.gamma_at(rv)
            mP = Ep * Lval / T.v
            mV = EV * Lval / T.v
            ok &= mP == (mV - Lval / 2) * (1 + g * a) + (Fr(1, 2) - a / 3) * Lval
    record("D1 Prop 5 fragility identity m_P = (m_V - 1/(2ln10))(1+gamma a_g) "
           "+ (1/2 - a_g/3)/ln10, exact", ok)

    # D2: LJ isomorph h: for gamma0 > 4, h>0 and gamma(rho) > 4 for
    #     rho > rho* = sqrt((g0/2-2)/(g0/2-1)); interval bound on [0.95, 1.25].
    ok = True
    for g0 in [Fr(5), Fr(27, 5)]:
        sy = lj_isomorph_system(g0)
        A, C = g0 / 2 - 1, g0 / 2 - 2
        rstar2 = C / A
        ok &= rstar2 < Fr(95, 100) ** 2
        # gamma(rho) = (4A x^2 - 2C)/(A x^2 - C) with x^2 = rho^2 in [lo^2, hi^2]
        def gam_I(xI, A=A, C=C):
            x2 = xI ** 2
            return (4 * A * x2 - 2 * C) / (A * x2 - C)
        mn, mx = enclose(gam_I, Fr(95, 100), Fr(125, 100), 200)
        ok &= mn > 4 and mx < 8
        ok &= sy.gamma_at(Fr(1)) == g0
    record("D2 LJ-isomorph h(rho): gamma(rho) in (4, 8) on rho/rho0 in [0.95,1.25] "
           "for gamma0 in {5, 5.4}", ok)

    # D3: Lemma 5(b). Power-law h = rho^gamma and constant alpha_P on an
    #     isobar segment: ln rho = -alpha T + const, a = alpha T, so
    #     ln c = gamma ln rho + ln(1 + gamma a) and
    #     d ln c / d ln T = -(gamma a)^2 / (1 + gamma a)   (second order).
    #     Computed exactly by AD of ln c in T (logs handled via dlog).
    ok = True
    for gam in [Fr(10, 3), Fr(4), Fr(5)]:
        for alpha in [Fr(1, 10), Fr(3, 10), Fr(1)]:
            for Tv in [Fr(1, 20), Fr(2, 5), Fr(1)]:
                T = D(Tv, 1)
                a = alpha * T
                dlnc_dT = gam * (-alpha) + dlog(1 + gam * a)
                lhs = Tv * dlnc_dT
                L = gam * alpha * Tv
                ok &= lhs == lemma5b_rhs(L) and lhs <= 0
                # Lemma 5(a) local bound: |d ln c/d ln T| <= Lam + Lam/(1+Lam)
                ok &= abs(lhs) <= L + L / (1 + L)
    record("D3 Lemma 5(b): constant gamma, alpha_P => d ln c/d ln T = "
           "-(gamma alpha_P T)^2/(1+gamma alpha_P T)", ok)


# ===========================================================================
# Main and negative controls
# ===========================================================================
def run_all():
    group_A()
    group_B()
    group_B(n=10, smooth=True, tag="B2")
    group_B(n=12, tag="B3")
    group_C()
    group_D()


def main():
    global VERBOSE, RESULTS, PREF_RHO, PREF_T, SCALE_T_EXP, SCALE_TIME_EXP
    global theorem1_rhs, ipl_system, toy_T, lj_isomorph_system, Lp_crossover_I
    global reconstruct_Lp, toy_pieces_I, lemma5b_rhs
    print("PC-3055 verifier: path invariance of the Arrhenius crossover under "
          "density scaling")
    print("=" * 78)
    run_all()
    main_ok = all(ok for _, ok in RESULTS)
    n_main = len(RESULTS)
    print("-" * 78)
    print("Main checks: %d/%d PASS" % (sum(ok for _, ok in RESULTS), n_main))
    print("=" * 78)
    print("Negative controls (each mutation must make >= 1 check FAIL):")

    orig = dict(PREF_RHO=PREF_RHO, PREF_T=PREF_T, rhs=theorem1_rhs,
                ipl=ipl_system, toyT=toy_T, lj=lj_isomorph_system,
                lpI=Lp_crossover_I, rec=reconstruct_Lp, pieces=toy_pieces_I,
                l5b=lemma5b_rhs)

    def restore():
        global PREF_RHO, PREF_T, SCALE_T_EXP, SCALE_TIME_EXP
        global theorem1_rhs, ipl_system, toy_T, lj_isomorph_system, Lp_crossover_I
        global reconstruct_Lp, toy_pieces_I, lemma5b_rhs
        PREF_RHO, PREF_T = orig["PREF_RHO"], orig["PREF_T"]
        lemma5b_rhs = orig["l5b"]
        reconstruct_Lp = orig["rec"]
        toy_pieces_I = orig["pieces"]
        theorem1_rhs = orig["rhs"]
        ipl_system = orig["ipl"]
        toy_T = orig["toyT"]
        lj_isomorph_system = orig["lj"]
        Lp_crossover_I = orig["lpI"]
        SCALE_T_EXP = SCALE_TIME_EXP = None

    def m1():
        global PREF_RHO
        PREF_RHO = Fr(0)          # drop rho^(1/3) in reduced time

    def m2():
        global PREF_T
        PREF_T = Fr(0)            # drop T^(1/2) in reduced time

    def m3():
        global theorem1_rhs
        o = orig["rhs"]
        theorem1_rhs = lambda EV, T, g, a: o(EV, T, g * Fr(3, 2), a)  # gamma=n/2

    def m4():
        global theorem1_rhs
        theorem1_rhs = lambda EV, T, g, a: (EV - T / 2) * (1 - g * a) + T / 2 - T * a / 3

    def m5():
        global theorem1_rhs
        theorem1_rhs = lambda EV, T, g, a: EV          # "E_P = E_V" claim

    def m6():
        global SCALE_T_EXP
        SCALE_T_EXP = 12          # T' = lam^-12 T for an n=10 system

    def m7():
        global SCALE_TIME_EXP
        SCALE_TIME_EXP = 5        # t' = lam^(n/2) t instead of lam^(1+n/2) t

    def m8():
        global ipl_system
        o = orig["ipl"]
        def bad(n, q):
            s = o(n, q)
            return System(s.name, s.rho_of_r, lambda x: s.h_of_r(x) * x)  # wrong h
        ipl_system = bad

    def m9():
        global toy_T
        toy_T = lambda r: C_TOY * (1 - r ** 12) / r ** 3   # EOS no longer isobaric

    def m10():
        global lj_isomorph_system
        def bad(g0):
            g = Fr(g0)
            return System("bad", lambda x: x,
                          lambda x: (g / 2 - 1) * x ** 2 - (g / 2 - 2) * x ** 4)
        lj_isomorph_system = bad

    def m11():
        global Lp_crossover_I
        o = orig["lpI"]
        def bad(b, Gc):
            f = o(b, Gc)
            return lambda G: f(G) * Fr(2)    # isobar slope != isochore slope
        Lp_crossover_I = bad

    def m12():
        global theorem1_rhs
        # Ignore the prefactor corrections T/2 - Ta/3
        theorem1_rhs = lambda EV, T, g, a: EV * (1 + g * a)

    def m13():
        global reconstruct_Lp
        # reconstruction that ignores the expansivity factor (1 + gamma a)
        reconstruct_Lp = lambda Ep, T, a, h, gam: (Ep - T / 2 + T * a / 3) / h


    def m14():
        global toy_pieces_I
        o = orig["pieces"]

        def bad(rI):
            G, a, g, T = o(rI)
            return G, a, 13 * rI ** 10 / (3 + 9 * rI ** 13), T
        toy_pieces_I = bad

    def m15():
        global lemma5b_rhs
        lemma5b_rhs = lambda L: -L      # first-order drift claim

    mutations = [
        ("M1 drop rho^(1/3) from reduced time unit", m1),
        ("M2 drop T^(1/2) from reduced time unit", m2),
        ("M3 use gamma = n/2 instead of n/3 in Theorem 1", m3),
        ("M4 sign error: (1 - gamma a) in Theorem 1", m4),
        ("M5 claim pointwise path independence E_P = E_V", m5),
        ("M6 IPL temperature scaling T' = lam^-12 T for n = 10", m6),
        ("M7 IPL time scaling t' = lam^(n/2) t", m7),
        ("M8 wrong scaling function h = rho^(n/3) * r", m8),
        ("M9 toy EOS perturbed (r^12 instead of r^13): not an isobar", m9),
        ("M10 LJ isomorph h with exponents 4 and 2 swapped", m10),
        ("M11 isobar uses a different L' than the isochore (DS violated)", m11),
        ("M12 drop reduced-unit prefactor corrections T/2 - Ta/3", m12),
        ("M13 isochoric reconstruction ignores factor (1 + gamma a)", m13),
        ("M14 wrong closed form g = 13 r^10/(3 + 9u) in interval code", m14),
        ("M15 claim first-order isobaric drift d ln c/d ln T = -gamma a", m15),
    ]
    all_detected = True
    VERBOSE = False
    for name, mut in mutations:
        RESULTS = []
        mut()
        try:
            run_all()
            failed = [n for n, ok in RESULTS if not ok]
            detected = len(failed) > 0
            why = failed[0].split(" ")[0] if failed else "-"
        except (AssertionError, ZeroDivisionError) as e:
            detected, why = True, "exception:" + type(e).__name__
        restore()
        all_detected &= detected
        print("  %-66s %s (%s)" % (name, "DETECTED" if detected else "MISSED", why))
    VERBOSE = True
    print("-" * 78)
    print("Negative controls detected: %s" % ("ALL" if all_detected else "NOT ALL"))
    final = main_ok and all_detected
    print("OVERALL: %s" % ("PASS" if final else "FAIL"))
    return 0 if final else 1


if __name__ == "__main__":
    sys.exit(main())
