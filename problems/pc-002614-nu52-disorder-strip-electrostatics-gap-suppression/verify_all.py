#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_all.py -- PC-2614 (PC-002614) verifier.

Disorder-induced suppression of the nu = 5/2 transport gap:
fractional-charge incompressible-strip law + saddle-network map.

Contributor: Huai-Ming Yu (Independent researcher, https://github.com/hmyuuu).

Standalone. Standard library only. No network. Single thread.
Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Exact parts use fractions.Fraction. Integrals with no closed form use
Gauss-Legendre quadrature with a fixed node set; each such result is checked
at two resolutions. These parts are high-precision numerics, not interval
certificates. The script states this where it applies.

Exit code 0 only if every positive check passes AND every negative-control
mutation is rejected.
"""
import cmath
import math
import sys
from fractions import Fraction as Fr

RESULTS = []          # (name, passed)
NEG = []              # (name, rejected)


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name, ("  -- " + detail) if detail else ""))
    return bool(ok)


def neg(name, mutated_check_result, detail=""):
    rejected = not mutated_check_result
    NEG.append((name, rejected))
    print("[%s] NEG %s%s" % ("REJECTED" if rejected else "NOT-REJECTED", name,
                             ("  -- " + detail) if detail else ""))


def fmt(x, n=6):
    return "%.*g" % (n, x)


# ---------------------------------------------------------------------------
# 0. Constants (verified against NIST CODATA pages, physics.nist.gov/cuu)
# ---------------------------------------------------------------------------
E_CHARGE = Fr("1.602176634e-19")      # C, exact (SI 2019)
H_PLANCK = Fr("6.62607015e-34")       # J s, exact
K_B = Fr("1.380649e-23")              # J/K, exact
EPS0 = Fr("8.8541878188e-12")         # F/m, CODATA 2022 (NIST page)
EPS_R = Fr("12.9")                    # GaAs, value used by Dean et al. PRL 100, 146803
PI = math.pi

print("=" * 78)
print("PC-2614 verifier: strip law + saddle-network map for the nu=5/2 gap")
print("=" * 78)
print("Section 0: constants")
check("C0.1 e, h, kB are the exact SI 2019 values",
      E_CHARGE == Fr(1602176634, 10 ** 28) and H_PLANCK == Fr(662607015, 10 ** 42)
      and K_B == Fr(1380649, 10 ** 29))
HBAR = float(H_PLANCK) / (2 * PI)
check("C0.2 hbar = h/(2 pi) matches NIST 1.054571817e-34 to 10 digits",
      abs(HBAR / 1.054571817e-34 - 1) < 1e-9, fmt(HBAR, 10))


def ell0_sq(nu, n_m2):
    """Magnetic length squared from nu = n h/(e B):  l0^2 = hbar/(eB) = nu/(2 pi n)."""
    return nu / (2 * PI * n_m2)


def ell0_sq_direct(nu, n_m2):
    B = float(H_PLANCK) * n_m2 / (nu * float(E_CHARGE))
    return HBAR / (float(E_CHARGE) * B)


ok = all(abs(ell0_sq(nu, n) / ell0_sq_direct(nu, n) - 1) < 1e-12
         for nu in (1 / 3, 2.5, 3.5) for n in (1e15, 1.6e15, 3e15))
check("C0.3 l0^2 = nu/(2 pi n) equals hbar/(eB) with B = n h/(nu e)", ok)

# ---------------------------------------------------------------------------
# Gauss-Legendre machinery (deterministic, stdlib)
# ---------------------------------------------------------------------------
_GL = {}


def gl(n):
    if n in _GL:
        return _GL[n]
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        p0, p1 = 1.0, x
        for k in range(2, n + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        dp = n * (x * p1 - p0) / (x * x - 1)
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    _GL[n] = (xs, ws)
    return _GL[n]


def rule(a, b, panels, n):
    X, W = gl(n)
    h = (b - a) / panels
    out = []
    for p in range(panels):
        c = a + (p + 0.5) * h
        for x, w in zip(X, W):
            out.append((c + 0.5 * h * x, 0.5 * h * w))
    return out


def integrate(f, a, b, panels=32, n=16):
    return sum(w * f(x) for x, w in rule(a, b, panels, n))


check("C0.4 Gauss-Legendre sanity: int_0^1 x^7 dx = 1/8",
      abs(integrate(lambda x: x ** 7, 0, 1, 1, 8) - 0.125) < 1e-15)

# ---------------------------------------------------------------------------
# 1. Lemma 1: incompressible strip of a fractional QH liquid (CSG-type law)
#    Gaussian units inside this section: sheet charge in uniform dielectric eps.
#    Strip |x|<a has pinned density; uncompensated charge sigma = e n' x.
#    Closed form: F(z) = int sigma(x')/(z-x') dx' = -i pi e n' (z - sqrt(z^2-a^2)).
# ---------------------------------------------------------------------------
print()
print("Section 1: Lemma 1 (strip electrostatics)")


def sqrt_branch(z, a):
    # sqrt(z^2-a^2) with cut on [-a,a], ~ z at infinity
    return cmath.sqrt(z - a) * cmath.sqrt(z + a)


def F_closed(z, a=1.0, npr=1.0, sign=+1):
    return -1j * PI * npr * (z - sign * sqrt_branch(z, a))


def sigma_metal(x, a=1.0, npr=1.0):
    # charge density in the compressible regions, |x|>a
    return npr * (x - math.copysign(math.sqrt(x * x - a * a), x))


def F_numeric(z, a=1.0, npr=1.0):
    # strip part
    s = integrate(lambda x: npr * x / (z - x), -a, a, 128, 16)
    # metal parts, x = +-a cosh u ; sigma(a cosh u) = n' a e^{-u}
    def g(u):
        ch, sh = math.cosh(u), math.sinh(u)
        sg = npr * a * math.exp(-u)
        return sg * a * sh * (1 / (z - a * ch) - 1 / (z + a * ch))
    s += integrate(g, 0.0, 60.0, 240, 16)
    return s


ZPTS = [0.3 + 0.5j, -1.7 + 0.3j, 2.5 + 1.0j, 3j, 1.0 + 0.4j, -0.6 + 1.5j]


def lemma1_representation(Fc):
    err = max(abs(F_numeric(z) - Fc(z)) for z in ZPTS)
    return err < 1e-9, err


ok, err = lemma1_representation(F_closed)
check("L1.1 closed form F(z) = Cauchy transform of strip+metal charge (6 points)", ok,
      "max |F_num - F_closed| = %.2e" % err)

# boundary values: inside strip Im F = -pi sigma = -pi n' x; outside Re F = 0
eta = 1e-13
ok1 = all(abs(F_closed(x + 1j * eta).imag + PI * x) < 1e-6 for x in (-0.9, -0.3, 0.0, 0.5, 0.95))
ok2 = all(abs(F_closed(x + 1j * eta).real) < 1e-6 for x in (-5.0, -1.2, 1.01, 2.0, 40.0))
ok3 = all(abs(F_closed(x + 1j * eta).imag + PI * sigma_metal(x)) < 1e-6 for x in (-3.0, 1.5, 7.0))
check("L1.2 boundary values: strip charge n'x, zero field in metal, metal charge formula",
      ok1 and ok2 and ok3)
ok = abs(sigma_metal(1.0) - 1.0) < 1e-15 and abs(sigma_metal(-1.0) + 1.0) < 1e-15
check("L1.3 charge density continuous at strip edges (no inverse-sqrt edge singularity)", ok)


def potential_jump(prefactor=PI ** 2, a=1.0, npr=1.0):
    # field inside: E_x = (2/eps) Re F = -2 pi n' sqrt(a^2-x^2);  V = -int E_x dx
    # substitution x = a sin(t) removes the endpoint square-root singularity
    V_num = integrate(lambda t: 2 * PI * npr * (a * math.cos(t)) * (a * math.cos(t)),
                      -PI / 2, PI / 2, 16, 16)
    V_claim = prefactor * npr * a * a
    return abs(V_num / V_claim - 1) < 1e-12, V_num, V_claim


ok, Vn, Vc = potential_jump()
check("L1.4 potential jump across strip V = pi^2 e n' a^2 / eps (Gaussian)", ok,
      "V_num=%s V_claim=%s" % (fmt(Vn, 12), fmt(Vc, 12)))


def strip_halfwidth_sq_SI(Delta_J, q, g, eps_r=float(EPS_R)):
    """a^2 = 4 eps0 eps_r Delta / (pi e e* g) with e* = q e."""
    e = float(E_CHARGE)
    return 4 * float(EPS0) * eps_r * Delta_J / (PI * e * (q * e) * g)


# SI consistency: V_SI = pi e g a^2/(4 eps0 eps_r) and e* V = Delta
Delta_test, q_test, g_test = 0.4 * float(K_B), 0.25, 4e19
a2 = strip_halfwidth_sq_SI(Delta_test, q_test, g_test)
V_SI = PI * float(E_CHARGE) * g_test * a2 / (4 * float(EPS0) * float(EPS_R))
check("L1.5 SI form: e* V = Delta when a^2 = 4 eps0 eps_r Delta/(pi e e* g)",
      abs(q_test * float(E_CHARGE) * V_SI / Delta_test - 1) < 1e-12)


def lam_sq_dimensionless(delta_s, g, l0):
    return delta_s / (PI ** 2 * g * l0 ** 3)


def lam_sq_SI(Delta_J, q, g, l0):
    return strip_halfwidth_sq_SI(Delta_J, q, g) * q / l0 ** 2   # l_q^2 = l0^2/q


def E_C(l0, eps_r=float(EPS_R)):
    return float(E_CHARGE) ** 2 / (4 * PI * float(EPS0) * eps_r * l0)


ok = True
for (nu, n, q, DK, g) in [(2.5, 1.6e15, 0.25, 0.40, 4e19), (3.5, 1.6e15, 0.25, 0.14, 1e19),
                          (1 / 3, 1.1e15, 1 / 3, 7.8, 2e20)]:
    l0 = math.sqrt(ell0_sq(nu, n))
    D = DK * float(K_B)
    ok &= abs(lam_sq_SI(D, q, g, l0) / lam_sq_dimensionless(D / E_C(l0), g, l0) - 1) < 1e-12
check("L1.6 lambda^2 = (a/l_q)^2 = delta_s/(pi^2 g l0^3), delta_s = Delta_s/(e^2/4 pi eps l0); "
      "q and eps_r drop out", ok)

# ---------------------------------------------------------------------------
# 2. Lemma 2: statistics of the screened Poisson-donor density landscape
# ---------------------------------------------------------------------------
print()
print("Section 2: Lemma 2 (Gaussian donor landscape)")


def gamma_int(k, c):
    """exact int_0^inf q^k e^{-c q} dq = k!/c^{k+1} (c rational)."""
    return Fr(math.factorial(k)) / Fr(c) ** (k + 1)


def moments_exact(power_grad=3):
    # Variance:  N/(2 pi) int q e^{-2qd} dq ;  grad: N/(2 pi) int q^3 e^{-2qd}
    # returned as coefficient c with <.> = c * N/(pi d^p)   (d = 1)
    var = gamma_int(1, 2) / 2           # times N/(pi d^2)
    grad = gamma_int(power_grad, 2) / 2  # times N/(pi d^4)
    lap = gamma_int(5, 2) / 2           # times N/(pi d^6)
    return var, grad, lap


var, grad, lap = moments_exact()
check("L2.1 <dn^2> = N/(8 pi d^2) exactly", var == Fr(1, 8))
check("L2.2 <|grad n|^2> = 3N/(16 pi d^4) exactly", grad == Fr(3, 16))
check("L2.3 <(lap n)^2> = 15N/(16 pi d^6) exactly", lap == Fr(15, 16))
# independent numeric check of the q-integrals with d = 0.37
d0 = 0.37
num = integrate(lambda q: q ** 3 * math.exp(-2 * q * d0), 0, 60, 120, 16) / (2 * PI)
check("L2.4 numeric q-integral agrees with 3/(16 pi d^4) at d=0.37",
      abs(num / (3 / (16 * PI * d0 ** 4)) - 1) < 1e-10)


def background_grad_sq(NB, zc, coeff=Fr(1, 8)):
    # 2 * int_{zc}^inf NB * 3/(16 pi z^4) dz = NB/(8 pi zc^3)
    return float(coeff) * NB / (PI * zc ** 3)


NB, zc = 3.3e18, 4.2e-8
# substitution z = zc/t, dz = zc/t^2 dt, t in (0,1]
numBI = 2 * integrate(lambda t: NB * 3 / (16 * PI) * (t / zc) ** 4 * zc / t ** 2, 0, 1, 16, 16)
check("L2.5 background impurities |z|>zc: <|grad n|^2> = N_B/(8 pi zc^3)",
      abs(numBI / background_grad_sq(NB, zc) - 1) < 1e-12)


def contour_factor_claim():
    return math.gamma(1.25) / math.gamma(1.5)


def contour_factor_numeric():
    # Rayleigh with E[R^2]=1: p(r) = 2 r e^{-r^2}; contour weight r p(r)
    num = integrate(lambda r: r * (2 * r * math.exp(-r * r)) * r ** -0.5, 0, 12, 240, 16)
    den = integrate(lambda r: r * (2 * r * math.exp(-r * r)), 0, 12, 240, 16)
    return num / den


cf_n, cf_c = contour_factor_numeric(), contour_factor_claim()
check("L2.6 contour-weighted mean of a ~ g^{-1/2} equals Gamma(5/4)/Gamma(3/2) * a(g_rms)",
      abs(cf_n / cf_c - 1) < 1e-9, "factor = %s" % fmt(cf_c, 8))

# ---------------------------------------------------------------------------
# 3. The DHM saddle-network map (independent re-implementation)
#    sigma(Es) = (1/kT) int_0^Ds dE T(E-Es) e^{-E/kT},  T = 1/(1+exp(-alpha (E-Es)/Ds)),
#    alpha = 2 pi lambda^2  (from sqrt(UxUy) = Ds/(2 a^2), lambda = a/l_q),
#    Es uniform on [0, Ds]; network: ln sigma_eff = <ln sigma> (Dykhne).
#    Units: Ds = 1, beta = Ds/kT. Apparent gap D_app(beta) = -2 d<ln sigma>/d beta.
# ---------------------------------------------------------------------------
print()
print("Section 3: saddle-network map (d'Ambrumenil-Halperin-Morf model)")


class SaddleMap:
    def __init__(self, lam, res=0, alpha_factor=2.0, tunneling=True, average="log"):
        self.alpha = alpha_factor * PI * lam * lam
        self.tunneling = tunneling
        self.average = average
        nes, nE = [((8, 8), (16, 12)), ((12, 12), (24, 16))][res]
        self.ES = rule(0.0, 1.0, *nes)
        self.EE = rule(0.0, 1.0, *nE)

    def _T(self, E, es):
        if not self.tunneling:
            return 1.0 if E > es else 0.0
        x = -self.alpha * (E - es)
        return 1.0 / (1.0 + math.exp(x)) if x < 700 else 0.0

    def dapp(self, b):
        if self.average == "log":
            acc = 0.0
            for es, wes in self.ES:
                m0 = m1 = 0.0
                for E, w in self.EE:
                    f = w * self._T(E, es) * math.exp(-b * E)
                    m0 += f
                    m1 += f * E
                acc += wes * (m1 / m0)
            return 2 * (acc - 1 / b)
        # mutation: arithmetic mean of sigma instead of Dykhne log-mean
        S0 = S1 = 0.0
        for es, wes in self.ES:
            m0 = m1 = 0.0
            for E, w in self.EE:
                f = w * self._T(E, es) * math.exp(-b * E)
                m0 += f
                m1 += f * E
            S0 += wes * b * m0
            S1 += wes * (m0 - b * m1)
        return -2 * (S1 / S0)

    def inflection(self):
        bs = [0.25 * 1.1 ** k for k in range(60)]
        v = [self.dapp(b) for b in bs]
        k = max(range(len(v)), key=v.__getitem__)
        lo, hi = bs[max(k - 1, 0)], bs[min(k + 1, len(bs) - 1)]
        gr = (math.sqrt(5) - 1) / 2
        for _ in range(48):
            c = hi - gr * (hi - lo)
            dd = lo + gr * (hi - lo)
            if self.dapp(c) > self.dapp(dd):
                hi = dd
            else:
                lo = c
        b = 0.5 * (lo + hi)
        return self.dapp(b), b          # (Delta_i/Delta_s, beta_i = Delta_s/kT_i)

    def band(self, frac=0.95):
        Di, bi = self.inflection()
        target = frac * Di

        def solve(lo, hi):
            flo = self.dapp(lo) - target
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                fm = self.dapp(mid) - target
                if (fm > 0) == (flo > 0):
                    lo, flo = mid, fm
                else:
                    hi = mid
            return 0.5 * (lo + hi)
        bu = solve(bi / 50, bi)      # high-T side (small beta)
        bd = solve(bi, bi * 50)      # low-T side
        return Di, bi, bu, bd


def F_tau(lam, res=0, **kw):
    Di, bi = SaddleMap(lam, res, **kw).inflection()
    return Di, Di * bi


MAP_CACHE = {}


def F_tau_c(lam):
    key = round(lam, 15)
    if key not in MAP_CACHE:
        MAP_CACHE[key] = F_tau(lam)
    return MAP_CACHE[key]


def reproduce_DHM(fun):
    F17, t17 = fun(1.7)
    F084, t084 = fun(0.84)
    ok = (abs(F17 - 0.80) <= 0.01 and abs(t17 - 5.4) <= 0.1
          and abs(F084 - 0.25) <= 0.01 and abs(t084 - 1.0) <= 0.1)
    return ok, (F17, t17, F084, t084)


ok, vals = reproduce_DHM(F_tau_c)
check("M3.1 reproduces DHM table: a/l_q=1.7 -> Di/Ds=0.80, Di/Ti=5.4 ; a/l_q=0.84 -> 0.25, 1.0",
      ok, "got 1.7:(%s, %s) 0.84:(%s, %s)" % tuple(fmt(v, 5) for v in vals))
F17b, t17b = F_tau(1.7, res=1)
F084b, t084b = F_tau(0.84, res=1)
conv = max(abs(F17b - vals[0]), abs(t17b - vals[1]) / 5, abs(F084b - vals[2]), abs(t084b - vals[3]))
check("M3.2 quadrature converged (two resolutions agree to < 1e-6)", conv < 1e-6, "diff %.1e" % conv)
Fbig, tbig = F_tau_c(6.0)
check("M3.3 weak-tunneling limit: a/l_q = 6 gives Di/Ds > 0.99", Fbig > 0.99, fmt(Fbig, 6))
lams = [0.8, 1.0, 1.2, 1.5, 2.0, 3.0]
FT = [F_tau_c(l) for l in lams]
mono = all(FT[i][0] < FT[i + 1][0] and FT[i][1] < FT[i + 1][1] for i in range(len(FT) - 1))
check("M3.4 Di/Ds and Di/Ti strictly increase with a/l_q on the grid "
      + ",".join(str(l) for l in lams), mono)
print("      table  a/l_q : Di/Ds : Di/Ti")
for l, (F, t) in zip(lams, FT):
    print("      %5.2f : %.4f : %.4f" % (l, F, t))
Di, bi, bu, bd = SaddleMap(1.7).band()
TuTd = bd / bu
mix = bi / (0.6 * bu + 0.4 * bd)
check("M3.5 a/l_q=1.7: activated window T_u/T_d <= 2.5 and 1/T_i ~ 0.6/T_u + 0.4/T_d (10%)",
      TuTd <= 2.5 and abs(mix - 1) < 0.10,
      "T_u/T_d=%s, ratio=%s" % (fmt(TuTd, 5), fmt(mix, 5)))


def invert_tau(tau):
    lo, hi = 0.6, 4.0
    for _ in range(26):
        mid = 0.5 * (lo + hi)
        if F_tau_c(mid)[1] < tau:
            lo = mid
        else:
            hi = mid
    lam = 0.5 * (lo + hi)
    return lam, F_tau_c(lam)[0]


# ---------------------------------------------------------------------------
# 4. Tests against published extractions (DHM PRL 106, 126804; arXiv:1008.0969v3)
# ---------------------------------------------------------------------------
print()
print("Section 4: tests on published data")
n_dean = 1.6e15           # m^-2  (1.6e11 cm^-2)
d_dean = 160e-9           # m
nu5, nu7 = Fr(5, 2), Fr(7, 2)

# 4a: direct test with DHM's rounded (lambda, Delta_s): R = (lam7^2 nu7 Ds5)/(lam5^2 nu5 Ds7) = 1


def R_interval(l5, l7, D5, D7, nu_ratio):
    lo = (l7[0] ** 2 * nu_ratio * D5[0]) / (l5[1] ** 2 * D7[1])
    hi = (l7[1] ** 2 * nu_ratio * D5[1]) / (l5[0] ** 2 * D7[0])
    return lo, hi


def iv(x, half):
    return (Fr(x) - Fr(half), Fr(x) + Fr(half))


l5, l7 = iv("1.7", "0.05"), iv("0.84", "0.005")
D5, D7 = iv("0.40", "0.005"), iv("0.14", "0.005")


def test_4a(nu_ratio=nu7 / nu5):
    # lambda^2 = a^2 q / l0^2 and a^2 q = 4 eps Delta/(pi e^2 g): with one g,
    # lam7^2/lam5^2 = (D7/D5)(l0_5^2/l0_7^2) = (D7/D5)(nu5/nu7)  =>  R = 1.
    lo, hi = R_interval(l5, l7, D5, D7, nu_ratio)
    return lo <= 1 <= hi, (lo, hi)


ok, (lo, hi) = test_4a()
Rpt = (Fr("0.84") ** 2 * (nu7 / nu5) * Fr("0.40")) / (Fr("1.7") ** 2 * Fr("0.14"))
check("T4.1 5/2 vs 7/2 (same sample): strip law predicts R=1; DHM rounded data give R in "
      "[%s, %s], point %s" % (fmt(float(lo), 5), fmt(float(hi), 5), fmt(float(Rpt), 5)), ok)

# 4b: same test recomputed from the measured inputs (Delta_i, Delta_i/T_i) through our map
tau5, tau7 = iv("5.4", "0.05"), iv("1.0", "0.05")
Di5, Di7 = iv("0.32", "0.005"), iv("0.035", "0.0005")
inv = {}
for key, t in (("5lo", tau5[0]), ("5hi", tau5[1]), ("7lo", tau7[0]), ("7hi", tau7[1]),
               ("5c", Fr("5.4")), ("7c", Fr("1.0"))):
    inv[key] = invert_tau(float(t))


def R_from(l5_, F5, l7_, F7, Di5_, Di7_, nu_ratio):
    Ds5 = Di5_ / F5
    Ds7 = Di7_ / F7
    return (l7_ ** 2 * nu_ratio * Ds5) / (l5_ ** 2 * Ds7)


def test_4b(nu_ratio=7 / 5):
    # R increases with lam7 (lam^2 F increasing), decreases with lam5; monotone in Di's
    Rlo = R_from(inv["5hi"][0], inv["5hi"][1], inv["7lo"][0], inv["7lo"][1],
                 float(Di5[0]), float(Di7[1]), nu_ratio)
    Rhi = R_from(inv["5lo"][0], inv["5lo"][1], inv["7hi"][0], inv["7hi"][1],
                 float(Di5[1]), float(Di7[0]), nu_ratio)
    Rc = R_from(inv["5c"][0], inv["5c"][1], inv["7c"][0], inv["7c"][1], 0.32, 0.035, nu_ratio)
    return Rlo <= 1 <= Rhi, (Rlo, Rhi, Rc)


ok, (Rlo, Rhi, Rc) = test_4b()
check("T4.2 same test from measured (Delta_i, Delta_i/T_i) via our map: R in [%s, %s], "
      "point %s" % (fmt(Rlo, 5), fmt(Rhi, 5), fmt(Rc, 5)), ok)
print("      map inversion: 5/2 -> a/l_q=%s, Ds=%s K ; 7/2 -> a/l_q=%s, Ds=%s K" % (
    fmt(inv["5c"][0], 5), fmt(0.32 / inv["5c"][1], 4), fmt(inv["7c"][0], 5),
    fmt(0.035 / inv["7c"][1], 4)))

# 4c: inferred effective Poisson charge density N_eff for the Dean sample


def N_eff_from(lam, Ds_K, nu, n_m2, d_m):
    l0 = math.sqrt(ell0_sq(nu, n_m2))
    delta_s = Ds_K * float(K_B) / E_C(l0)
    g = delta_s / (PI ** 2 * lam ** 2 * l0 ** 3)
    return (16 * PI / 3) * g ** 2 * d_m ** 4, g, delta_s, l0


N5, g5, ds5, l05 = N_eff_from(1.7, 0.40, 2.5, n_dean, d_dean)
N7, g7, ds7, l07 = N_eff_from(0.84, 0.14, 3.5, n_dean, d_dean)
print("      nu=5/2: l0=%s nm, E_C=%s K, delta_s=%s, g=%s m^-3, N_eff=%s cm^-2" % (
    fmt(l05 * 1e9, 5), fmt(E_C(l05) / float(K_B), 5), fmt(ds5, 4), fmt(g5, 4), fmt(N5 * 1e-4, 4)))
print("      nu=7/2: l0=%s nm, E_C=%s K, delta_s=%s, g=%s m^-3, N_eff=%s cm^-2" % (
    fmt(l07 * 1e9, 5), fmt(E_C(l07) / float(K_B), 5), fmt(ds7, 4), fmt(g7, 4), fmt(N7 * 1e-4, 4)))
check("T4.3 N_eff(5/2) and N_eff(7/2) agree within 10% and both lie in [1e9, 4e9] cm^-2",
      abs(N5 / N7 - 1) < 0.10 and 1e13 <= N5 <= 4e13 and 1e13 <= N7 <= 4e13,
      "ratio=%s" % fmt(N5 / N7, 5))
check("T4.4 N_eff/n < 0.02 (remote-charge landscape far smoother than uncorrelated donors)",
      N5 / n_dean < 0.02, fmt(N5 / n_dean, 4))
lam_P = 1.7 * (N5 / n_dean) ** 0.25
FP, tP = F_tau_c(lam_P)
check("T4.5 if charges were uncorrelated with N = n: a/l_q=%s and Di/Ds=%s (< 0.2, outside "
      "DHM-valid range; activated 5/2 transport essentially lost)" % (fmt(lam_P, 4), fmt(FP, 4)),
      FP < 0.2)

# 4d: the strip law on the lowest-LL hierarchy data of Du et al. sample A (DHM Fig. 3 table)
LLL = [(Fr(1, 3), Fr("7.8"), 30), (Fr(2, 5), Fr("3.4"), 35), (Fr(3, 7), Fr("2.4"), 36),
       (Fr(4, 9), Fr("1.3"), 34), (Fr(5, 11), Fr("0.8"), 22)]


def lll_g(nu, Ds, a_nm):
    q = Fr(1, nu.denominator)
    return strip_halfwidth_inv(Ds, q, a_nm)


def strip_halfwidth_inv(Ds_K, q, a_nm):
    e = float(E_CHARGE)
    return 4 * float(EPS0) * float(EPS_R) * float(Ds_K) * float(K_B) / (PI * e * float(q) * e * (a_nm * 1e-9) ** 2)


gs = [lll_g(nu, Ds, a) for nu, Ds, a in LLL]
spread = max(gs) / min(gs)
print("      LLL g (m^-3): " + ", ".join("%s:%s" % (nu, fmt(g, 4)) for (nu, _, _), g in zip(LLL, gs)))
check("T4.6 NEGATIVE FINDING recorded: one common g does NOT fit the LLL hierarchy "
      "(spread of inferred g = %s > 2)" % fmt(spread, 4), spread > 2)

# 4e: Gamma decomposition for the 5/2 state of the Dean sample (Delta_h from DHM)
Dh5 = 1.0
Gamma_total = Dh5 - 0.32
Gamma_tunnel = 0.40 - 0.32
Gamma_saddle = Dh5 - 0.40
check("T4.7 Gamma(5/2) = %s K splits into saddle-gap part %s K + tunneling part %s K "
      "(tunneling = Ds(1-F(lambda)))" % (fmt(Gamma_total, 3), fmt(Gamma_saddle, 3), fmt(Gamma_tunnel, 3)),
      abs(Gamma_tunnel + Gamma_saddle - Gamma_total) < 1e-12
      and abs(0.40 * (1 - F_tau_c(1.7)[0]) - Gamma_tunnel) < 0.01)

# 4f: size of the linear-gradient approximation in Lemma 1 for the Dean sample
a5 = 1.7 * 2 * l05
a7 = 0.84 * 2 * l07
curv = a5 * math.sqrt(5.0) / d_dean    # a * sqrt(<(lap n)^2>/<|grad n|^2>) = a sqrt(5)/d
check("T4.8 CAVEAT recorded: curvature parameter a*sqrt(5)/d = %s for 5/2 (a = %s nm) is < 1 "
      "but not << 1" % (fmt(curv, 4), fmt(a5 * 1e9, 4)), 0.5 < curv < 1.0)

# 4g: naive point-charge pair attraction across the strip cannot give Delta_s
Eatt5 = (1 / 16) * E_C(l05) * l05 / (2 * a5) / float(K_B)
Eatt7 = (1 / 16) * E_C(l07) * l07 / (2 * a7) / float(K_B)
check("T4.9 NEGATIVE FINDING recorded: (e/4)^2/(eps 2a) = %s K at 5/2 (Dh-Eatt=%s vs Ds=0.40) "
      "and %s K > Dh=0.85 K at 7/2" % (fmt(Eatt5, 4), fmt(1.0 - Eatt5, 4), fmt(Eatt7, 4)),
      Eatt7 > 0.85 and abs((1.0 - Eatt5) - 0.40) > 0.1)

# ---------------------------------------------------------------------------
# 5. Negative controls: each mutation must make its check fail
# ---------------------------------------------------------------------------
print()
print("Section 5: negative-control mutations (each must be REJECTED)")
neg("N1 strip closed form with sqrt sign flipped",
    lemma1_representation(lambda z: F_closed(z, sign=-1))[0])
neg("N2 potential jump prefactor pi instead of pi^2", potential_jump(prefactor=PI)[0])
neg("N3 gradient moment with q^2 instead of q^3 integrand", moments_exact(power_grad=2)[1] == Fr(3, 16))
neg("N4 background-impurity coefficient 1/16 instead of 1/8",
    abs(numBI / background_grad_sq(NB, zc, coeff=Fr(1, 16)) - 1) < 1e-12)
neg("N5 contour factor without length weighting (Gamma(3/4))",
    abs(cf_n / math.gamma(0.75) - 1) < 1e-9)
neg("N6 saddle map with alpha = pi lambda^2 (factor 2 dropped)",
    reproduce_DHM(lambda l: F_tau(l, alpha_factor=1.0))[0])
neg("N7 saddle map without tunneling (step transmission)",
    reproduce_DHM(lambda l: F_tau(l, tunneling=False))[0])
neg("N8 arithmetic mean of saddle conductances instead of Dykhne log-mean",
    reproduce_DHM(lambda l: F_tau(l, average="arith"))[0])
neg("N9 5/2-vs-7/2 test with l0 independent of nu (nu ratio dropped)",
    test_4a(nu_ratio=Fr(1))[0])
neg("N10 5/2-vs-7/2 map test with l0^2 ~ 1/nu (inverted ratio)", test_4b(nu_ratio=5 / 7)[0])
neg("N11 magnetic length l0^2 = nu/(pi n)",
    all(abs((nu / (PI * n)) / ell0_sq_direct(nu, n) - 1) < 1e-12 for nu in (2.5, 3.5) for n in (1.6e15,)))
neg("N12 N_eff with d^2 instead of d^4 (claims same window)",
    1e13 <= (16 * PI / 3) * g5 ** 2 * d_dean ** 2 <= 4e13)

# ---------------------------------------------------------------------------
print()
npass = sum(1 for _, p in RESULTS if p)
nrej = sum(1 for _, r in NEG if r)
print("SUMMARY: positive checks passed %d/%d ; negative controls rejected %d/%d" % (
    npass, len(RESULTS), nrej, len(NEG)))
allok = npass == len(RESULTS) and nrej == len(NEG) and len(NEG) >= 8
print("OVERALL: %s" % ("ALL CHECKS PASSED" if allok else "FAILURE"))
sys.exit(0 if allok else 1)
