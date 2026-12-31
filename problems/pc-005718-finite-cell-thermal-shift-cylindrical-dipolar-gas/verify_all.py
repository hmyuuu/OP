#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_all.py -- PC-5718 (PC-005718) Partial Result verifier, revision 1.

Ab-initio low-temperature shift of the modulation boundary in a cylindrical
dipolar gas.  Contributor: Huai-Ming Yu (hmyuuu), Independent researcher.

Standalone, zero-network, single-threaded, Python-stdlib-only.
All arithmetic is exact (fractions.Fraction) or rigorous outward-rounded
interval arithmetic on rationals.  No floating point is used anywhere.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
Exit status 0  <=>  every positive check passes AND every negative-control
mutation is detected (its mutated claim fails).

Sections:  A parameter audit;  B known inequalities (Lemmas 1-3, Thms 1-2 and
the Falk-Bruch form they follow from);  C exact contrast thresholds (Thm 3)
and the exact pin of chi^-1 at a crossing;  D hypothesis H1 examined
(Landau model, certified two-mode quasi-1D eGPE model);  E first-harmonic
versus max-min contrast.  Revision 1 withdraws the old Theorem 4 (shift
bracket, 1/L_x law, zero-bulk-shift reading); nothing from it is computed.
"""
import sys
from fractions import Fraction as F
from math import isqrt, factorial

# ---------------------------------------------------------------------------
# 0. Rigorous rational interval arithmetic
# ---------------------------------------------------------------------------
PBITS = 256
SCALE = 1 << PBITS


def _round(x, up):
    """Round a rational to PBITS significant bits (relative grid), outward."""
    x = F(x)
    n, d = x.numerator, x.denominator
    if n == 0:
        return x
    e = abs(n).bit_length() - d.bit_length()      # ~ log2|x|
    sh = PBITS - e
    if sh >= 0:
        num, den = n << sh, d
        q = -((-num) // den) if up else num // den
        return F(q, 1 << sh)
    num, den = n, d << (-sh)
    q = -((-num) // den) if up else num // den
    return F(q << (-sh))


def rd(x):
    """Round down to PBITS significant bits."""
    return _round(x, False)


def ru(x):
    """Round up to PBITS significant bits."""
    return _round(x, True)


class I(object):
    """Closed interval [lo, hi] with rational end points."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = F(lo)
        hi = lo if hi is None else F(hi)
        if lo > hi:
            raise ValueError("empty interval")
        self.lo, self.hi = lo, hi

    @staticmethod
    def c(x):
        return x if isinstance(x, I) else I(x)

    def __add__(self, o):
        o = I.c(o)
        return I(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __sub__(self, o):
        o = I.c(o)
        return I(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        return I.c(o) - self

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __mul__(self, o):
        o = I.c(o)
        p = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
        return I(rd(min(p)), ru(max(p)))

    __rmul__ = __mul__

    def inv(self):
        if self.lo > 0 or self.hi < 0:
            return I(rd(1 / self.hi), ru(1 / self.lo))
        raise ZeroDivisionError("interval contains 0")

    def __truediv__(self, o):
        return self * I.c(o).inv()

    def __rtruediv__(self, o):
        return I.c(o) * self.inv()

    def sq(self):
        if self.lo >= 0:
            return I(rd(self.lo * self.lo), ru(self.hi * self.hi))
        return self * self


def isqrt_I(x):
    """Rigorous enclosure of sqrt of a non-negative interval."""
    x = I.c(x)
    if x.lo < 0:
        raise ValueError("sqrt of negative")

    def lo_(q):
        q = F(q)
        a, b = q.numerator, q.denominator
        return F(isqrt(a * b * SCALE * SCALE), b * SCALE)

    def hi_(q):
        q = F(q)
        a, b = q.numerator, q.denominator
        return F(isqrt(a * b * SCALE * SCALE) + 1, b * SCALE)

    return I(lo_(x.lo), hi_(x.hi))


def arctan_inv(n, terms):
    """Bracket arctan(1/n), n >= 2, with the alternating Taylor series."""
    x = F(1, n)
    s = F(0)
    sums = []
    for k in range(terms):
        s += F((-1) ** k) * x ** (2 * k + 1) / (2 * k + 1)
        sums.append(s)
    a, b = sums[-1], sums[-2]
    return I(min(a, b), max(a, b))


def pi_I():
    # Machin: pi = 16 arctan(1/5) - 4 arctan(1/239)
    return 16 * arctan_inv(5, 120) - 4 * arctan_inv(239, 40)


PI = pi_I()


def exp_I(q):
    """Rigorous enclosure of exp(q) for a rational q."""
    q = F(q)
    if q < 0:
        return exp_I(-q).inv()
    s = 0
    while q / (1 << s) > F(1, 2):
        s += 1
    r = q / (1 << s)
    term = F(1)
    tot = F(1)
    K = 70
    for i in range(1, K + 1):
        term = term * r / i
        tot += term
    rem = 2 * r ** (K + 1) / factorial(K + 1)   # Lagrange remainder, e^r <= 2
    e = I(rd(tot), ru(tot + rem))
    for _ in range(s):
        e = e.sq()
    return e


def dec_dn(x, d):
    x = F(x)
    v = (x.numerator * 10 ** d) // x.denominator
    return _fmt(v, d)


def dec_up(x, d):
    x = F(x)
    v = -((-x.numerator * 10 ** d) // x.denominator)
    return _fmt(v, d)


def _fmt(v, d):
    sgn = "-" if v < 0 else ""
    v = abs(v)
    s = str(v).rjust(d + 1, "0")
    return sgn + (s[:-d] + "." + s[-d:] if d > 0 else s)


def show(iv, d):
    iv = I.c(iv)
    return "[" + dec_dn(iv.lo, d) + ", " + dec_up(iv.hi, d) + "]"


def inside(iv, lo, hi):
    iv = I.c(iv)
    return F(lo) <= iv.lo and iv.hi <= F(hi)


class LCG(object):
    """Deterministic integer generator (no dependence on the random module)."""

    def __init__(self, seed):
        self.s = seed

    def nxt(self, n):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) % (1 << 64)
        return (self.s >> 33) % n


# ---------------------------------------------------------------------------
# 1. Primary-source constants (all verified online; see proof.md Sec. 1)
# ---------------------------------------------------------------------------
# CODATA 2022 (NIST, physics.nist.gov/cuu):
H_PLANCK = F("6.62607015e-34")        # J Hz^-1, exact
K_B = F("1.380649e-23")               # J K^-1, exact
U_AMU = F("1.66053906892e-27")        # kg  (uncert. 3.1e-10 rel.)
A0_BOHR = F("5.29177210544e-11")      # m   (uncert. 1.6e-10 rel.)
E_HARTREE = F("4.3597447222060e-18")  # J   (uncert. 1.1e-12 rel.)
# NIST Atomic Weights and Isotopic Compositions: 162Dy
M_DY162_U = F("161.9268056")          # u   (+-0.0000020)
# Problem / paper (arXiv:2610.23687v1) parameters
ADD_A0 = F("129.2")                   # a_dd in Bohr radii
N_ATOMS = 300
LX_R0 = 40
NU_PERP = 5050                        # Hz
C6_RED_PAPER = F("0.02978")           # C6 in units eps0 r0^6 (paper)
# Li et al., J. Phys. B 50, 014005 (2017), arXiv:1607.05628v1, Table 6 / text
C6_AU_LO, C6_AU_HI = 2271, 2277       # |C6| range in atomic units
C6_AU_ISO_3SF = 2270                  # isotropic C6,00 = -2.27(3) a.u.
# Paper numbers (a in a0)
A_PIMC, A_PIMC_ERR = F("49.37"), F("0.95")
A_EGPE_LX40, A_EGPE_LOPT = F("42.37"), F("44.18")
T_LOW_NK = 572
C_TH = F(2, 5)
FS_TH = F(1, 10)


def model(add_a0=ADD_A0, lx_r0=LX_R0, n_atoms=N_ATOMS, pi=PI):
    """Derived quantities in SI and in reduced units (eps0, r0)."""
    m = M_DY162_U * U_AMU
    r0 = 3 * add_a0 * A0_BOHR
    hbar2 = I(H_PLANCK ** 2) / (4 * pi.sq())
    eps0 = hbar2 / (m * r0 ** 2)                    # J
    d = {}
    d["r0_nm"] = r0 * 10 ** 9
    d["n1d_um"] = F(n_atoms) / (lx_r0 * r0) / 10 ** 6
    d["eps0"] = eps0
    d["eps0_uK"] = eps0 / K_B * 10 ** 6
    d["l2"] = I(H_PLANCK) / (4 * pi.sq() * NU_PERP * m * r0 ** 2)  # (l_perp/r0)^2
    d["hw"] = d["l2"].inv()                                         # hbar w / eps0
    d["m"] = m
    d["r0"] = r0
    d["pi"] = pi

    def c6red(c6au):
        return F(c6au) * E_HARTREE * A0_BOHR ** 6 / (eps0 * r0 ** 6)

    d["c6red"] = c6red

    def tau(t_kelvin):
        return F(t_kelvin) * K_B / eps0

    d["tau"] = tau
    return d


M = model()

CHECKS = []
MUTANTS = []


def check(cid, desc):
    def deco(fn):
        CHECKS.append((cid, desc, fn))
        return fn
    return deco


def mutant(mid, desc):
    def deco(fn):
        MUTANTS.append((mid, desc, fn))
        return fn
    return deco


# ---------------------------------------------------------------------------
# Section A. Parameter audit of the card / paper
# ---------------------------------------------------------------------------
@check("A0", "pi enclosure from Machin series")
def _a0():
    ok = inside(PI, F("3.14159265358979"), F("3.14159265358980"))
    return ok, "pi in " + show(PI, 16)


def n1d_check(d):
    v = d["n1d_um"]
    ok = inside(I(v), F("365.6"), F("365.7")) and abs(v / 365 - 1) < F(2, 1000)
    return ok, "n_1D = N/(L_x) = " + show(I(v), 4) + " um^-1 (card/paper: 365)"


@check("A1", "r0 = 3 a_dd in nm")
def _a1():
    v = I(M["r0_nm"])
    return inside(v, F("20.510"), F("20.512")), "r0 = " + show(v, 6) + " nm"


@check("A2", "axial density N/L_x reproduces the stated 365 um^-1")
def _a2():
    return n1d_check(M)


@check("A3", "energy unit eps0 = hbar^2/(m r0^2) and temperatures in eps0")
def _a3():
    e = M["eps0_uK"]
    t1 = M["tau"](F(T_LOW_NK, 10 ** 9))
    tc = M["tau"](F("1.1e-6"))
    ok = inside(e, F("7.12"), F("7.13")) and inside(t1, F("0.0803"), F("0.0804"))
    return ok, ("eps0/k_B = " + show(e, 6) + " uK; k_B(572 nK)/eps0 = " + show(t1, 6)
                + "; k_B(1.1 uK)/eps0 = " + show(tc, 6))


@check("A4", "transverse oscillator length and hbar w_perp in reduced units")
def _a4():
    l2 = M["l2"]
    l = isqrt_I(l2)
    ok = inside(l, F("5.42"), F("5.421")) and inside(M["hw"], F("0.0340"), F("0.0341"))
    return ok, ("l_perp/r0 = " + show(l, 6) + "; (l_perp/r0)^2 = " + show(l2, 5)
                + "; hbar w_perp/eps0 = " + show(M["hw"], 6))


def c6_window_check(d):
    """0.02978 (4 s.f., i.e. [0.029775, 0.029785)) must be reachable by some
    C6 in the Li et al. range [2271, 2277] a.u.; report the implied C6."""
    lo = d["c6red"](C6_AU_LO)
    hi = d["c6red"](C6_AU_HI)
    ok = lo.lo < F("0.029785") and hi.hi >= F("0.029775")
    implied = I(C6_RED_PAPER) / d["c6red"](1)
    return ok, ("C6(2271 a.u.) = " + show(lo, 7) + ", C6(2277 a.u.) = " + show(hi, 7)
                + " eps0 r0^6; 0.02978 <-> C6 = " + show(implied, 3)
                + " a.u. (upper edge of the range, within 4-s.f. rounding)")


@check("A5", "paper C6 = 0.02978 is consistent (4 s.f.) with Li et al. range 2271..2277 a.u.")
def _a5():
    return c6_window_check(M)


def rounds_to_02978(c6au, d=M):
    v = d["c6red"](c6au)
    return F("0.029775") <= v.lo and v.hi < F("0.029785")


@check("A6", "0.02978 is the 4-s.f. value of C6 = 2277 a.u. (not of 2.27e3)")
def _a6():
    ok = rounds_to_02978(C6_AU_HI) and not rounds_to_02978(C6_AU_ISO_3SF)
    return ok, ("C6=2277 a.u. -> " + show(M["c6red"](2277), 6) + " ; C6=2270 a.u. -> "
                + show(M["c6red"](2270), 6))


def paper_diffs():
    return (A_PIMC - A_EGPE_LOPT, A_PIMC - A_EGPE_LX40, A_EGPE_LOPT - A_EGPE_LX40)


@check("A7", "reported boundary differences (a in a0)")
def _a7():
    d1, d2, d3 = paper_diffs()
    ok = d1 == F("5.19") and d2 == F("7.00") and d3 == F("1.81")
    return ok, ("PIMC(0.5Tc)-eGPE(L_opt) = 5.19 +- 0.95 ; PIMC(0.5Tc)-eGPE(L_x=40 r0) = "
                "7.00 +- 0.95 ; eGPE(L_opt)-eGPE(L_x=40 r0) = 1.81")


# ---------------------------------------------------------------------------
# Section B. Known inequalities (Lemmas 1-3, Theorems 1-2): exact checks
# ---------------------------------------------------------------------------
def coth_coeff_ok(c3, nmax=400):
    """Coefficientwise proof of y cosh y <= sinh y + c3*y^2 sinh y, all y>0.
    Coefficient of y^(2n+1): 1/(2n)!  vs  1/(2n+1)! + c3/(2n-1)! (n>=1)."""
    if not (F(1, factorial(0)) <= F(1, factorial(1))):
        return False
    for n in range(1, nmax + 1):
        lhs = F(1, factorial(2 * n))
        rhs = F(1, factorial(2 * n + 1)) + F(c3) / factorial(2 * n - 1)
        if lhs > rhs:
            return False
    return True


@check("B1", "y coth y <= 1 + y^2/3 (coefficientwise, n<=400) and >= 1")
def _b1():
    ok = coth_coeff_ok(F(1, 3))
    # lower bound y cosh y >= sinh y: 1/(2n)! >= 1/(2n+1)!
    ok2 = all(F(1, factorial(2 * n)) >= F(1, factorial(2 * n + 1)) for n in range(401))
    # algebraic identity behind the general-n step: (2n+1)(2n)/3 - 2n = 2n(2n-2)/3
    ok3 = all(F((2 * n + 1) * 2 * n, 3) - 2 * n == F(2 * n * (2 * n - 2), 3) for n in range(1, 401))
    return ok and ok2 and ok3, "coefficient inequalities and identity hold"


def hfun(x):
    """(x/2) coth(x/2) as an interval, x>0 rational."""
    e = exp_I(-F(x))                       # in (0,1)
    lo = F(x) / 2 * (1 + e.lo) / (1 - e.lo)
    hi = F(x) / 2 * (1 + e.hi) / (1 - e.hi)
    return I(rd(lo), ru(hi))


def h_bounds_ok(c):
    for j in range(1, 161):
        x = F(j, 8)
        h = hfun(x)
        if h.lo < 1 or h.hi > 1 + c * x * x:
            return False
    return True


@check("B2", "interval sanity: 1 <= (x/2)coth(x/2) <= 1 + x^2/12 on x = j/8, j=1..160")
def _b2():
    return h_bounds_ok(F(1, 12)), "h(1/8) in " + show(hfun(F(1, 8)), 12)


def holder_samples():
    g = LCG(5718)
    out = []
    for _ in range(300):
        k = 2 + g.nxt(6)
        xs = [F(g.nxt(50), 1 + g.nxt(9)) for _ in range(k)]
        ws = [F(1 + g.nxt(20)) for _ in range(k)]
        W = sum(ws)
        m1 = sum(w * x for w, x in zip(ws, xs)) / W
        m2 = sum(w * x ** 2 for w, x in zip(ws, xs)) / W
        m4 = sum(w * x ** 4 for w, x in zip(ws, xs)) / W
        out.append((m1, m2, m4))
    return out


@check("B3", "Hoelder: (E|X|)^2 E|X|^4 >= (E|X|^2)^3 and E|X| <= sqrt(E|X|^2) (300 exact samples)")
def _b3():
    ok = all(m1 * m1 * m4 >= m2 ** 3 and m1 * m1 <= m2 for (m1, m2, m4) in holder_samples())
    return ok, "all samples satisfy both inequalities exactly"


def spectra(seed=2610, count=40):
    g = LCG(seed)
    out = []
    for _ in range(count):
        n = 3 + g.nxt(4)
        en = sorted(set(F(g.nxt(13), 4) for _ in range(n)))   # spacings >= 1/4
        beta = [F(1, 2), F(1), F(2), F(5)][g.nxt(4)]
        a = {}
        for i in range(len(en)):
            for j in range(len(en)):
                if i != j:
                    a[(i, j)] = F(g.nxt(7), 1 + g.nxt(3))
        out.append((en, beta, a))
    return out


def sumrule_terms(en, beta, a):
    """Return intervals S, kT*chi, m1 (=2E_k) built termwise from spectral data."""
    ex = [exp_I(-beta * e) for e in en]
    Z = I(0)
    for e in ex:
        Z = Z + e
    p = [e / Z for e in ex]
    S = I(0)
    kTchi = I(0)
    m1 = I(0)
    diff_lo = I(0)
    diff_hi = I(0)
    kT = F(1) / beta
    for (i, j), w in a.items():
        om = en[j] - en[i]
        s_t = F(w, 2) * (p[i] + p[j])
        c_t = kT * w * (p[i] - p[j]) / om
        m_t = w * (p[i] - p[j]) * om
        S = S + s_t
        kTchi = kTchi + c_t
        m1 = m1 + m_t
        # termwise h(x) with x = beta*om evaluated directly (avoids cancellation)
        x = beta * abs(om)
        h = hfun(x)
        # S_t - kT chi_t = kT chi_t (h-1) ;  kT chi_t*(1 + x^2/12) - S_t = kT chi_t (1+x^2/12-h)
        diff_lo = diff_lo + c_t * (h - 1)
        diff_hi = diff_hi + c_t * (1 + x * x / 12 - h)
    return S, kTchi, m1, diff_lo, diff_hi


def sandwich_ok(fac_lo=F(1), fac_hi=F(1, 12)):
    for en, beta, a in spectra():
        S, kTchi, m1, dlo, dhi = sumrule_terms(en, beta, a)
        kT = F(1) / beta
        # lower: S >= fac_lo * kT chi   ;  upper: S <= kT chi + fac_hi*beta*m1
        lower = S - fac_lo * kTchi
        upper = kTchi + fac_hi * beta * m1 - S
        if fac_lo == 1 and fac_hi == F(1, 12):
            if dlo.lo < 0 or dhi.lo < 0 or lower.lo < 0 or upper.lo < 0:
                return False
        else:
            if lower.hi < 0 or upper.hi < 0:
                return False
    return True


@check("B4", "spectral sum-rule sandwich kT chi <= S <= kT chi + beta*m1/12 (40 random spectra)")
def _b4():
    return sandwich_ok(), "termwise factors h(beta*omega) - 1 in [0, (beta*omega)^2/12]"


def cs_t0_ok(reverse=False):
    g = LCG(42)
    for _ in range(300):
        k = 2 + g.nxt(6)
        b = [F(1 + g.nxt(30), 1 + g.nxt(5)) for _ in range(k)]
        om = [F(1 + g.nxt(40), 1 + g.nxt(7)) for _ in range(k)]
        if len(set(om)) < 2:
            om[0] = om[0] + 1
        S = sum(b)
        Ek = sum(x * y for x, y in zip(b, om))
        chi = 2 * sum(x / y for x, y in zip(b, om))
        if not reverse and S * S > Ek * chi / 2:
            return False
        if reverse and S * S < Ek * chi / 2:
            return False
    return True


@check("B5", "T=0 Cauchy-Schwarz S(k)^2 <= E_k chi(k)/2 (300 exact spectra)")
def _b5():
    return cs_t0_ok(), "holds exactly"


def fsum_ok(target_factor=F(1)):
    g = LCG(7)
    for _ in range(200):
        k = 1 + g.nxt(5)
        supp = list(range(-8, 9))
        w = {p: F(g.nxt(9)) for p in supp}
        W = sum(w.values())
        if W == 0:
            continue
        w = {p: v / W for p, v in w.items()}
        E = lambda p: F(p * p, 2)            # hbar = m = 1
        tot = F(0)
        for mm in range(-8 - k, 9):
            pm = w.get(mm, F(0))
            pl = w.get(mm + k, F(0))
            tot += (pm - pl) * (E(mm + k) - E(mm))
        if tot != target_factor * k * k:     # 2 E_k = k^2
            return False
    return True


@check("B6", "f-sum rule sum a(p_m - p_l)(E_l - E_m) = 2E_k = hbar^2 k^2/m (free ring, exact)")
def _b6():
    return fsum_ok(), "200 random (also non-symmetric) momentum distributions"


def single_mode_ok():
    # S = (E/eps) coth(beta eps /2), chi = 2E/eps^2 : check sandwich and T=0 equality
    for E in [F(1, 20), F(1, 5), F(1)]:
        for eps in [F(1, 50), F(1, 10), F(1, 2), F(2)]:
            for beta in [F(1, 2), F(5), F(30)]:
                h = hfun(beta * eps)                     # (beta eps/2) coth(beta eps/2)
                S = h * (F(2) * E / (beta * eps * eps))  # = (E/eps) coth
                kTchi = F(2) * E / (beta * eps * eps)
                if (S - kTchi).lo < 0:
                    return False
                if (kTchi + E * beta / 6 - S).lo < 0:
                    return False
            # T=0: S0 = E/eps, chi = 2E/eps^2, S0^2 == E chi/2
            if (E / eps) ** 2 != E * (2 * E / eps ** 2) / 2:
                return False
    return True


@check("B7", "single-mode (Bogoliubov/Feynman) model saturates T=0 bound and obeys sandwich")
def _b7():
    return single_mode_ok(), "S0^2 = E chi/2 exactly; kT chi <= S <= kT chi + E/(6kT)"


# ---------------------------------------------------------------------------
# Section B (continued). Known inequalities: Falk-Bruch form
# ---------------------------------------------------------------------------
def coth_iv(y):
    """coth on an interval y > 0 (coth is decreasing; (1+e)/(1-e) increases with e = e^{-2y})."""
    y = I.c(y)
    if y.lo <= 0:
        raise ValueError("coth needs y > 0")
    e_small = exp_I(-2 * y.hi)
    e_large = exp_I(-2 * y.lo)
    return I(rd((1 + e_small.lo) / (1 - e_small.lo)), ru((1 + e_large.hi) / (1 - e_large.hi)))


def phi_fb(r):
    """Phi(r) = sqrt(r) coth(1/sqrt(r)) (Bjornberg-Ueltschi Eq. 4.13)."""
    sr = isqrt_I(r)
    return sr * coth_iv(sr.inv())


def fb_ok(phi=phi_fb):
    """Falk-Bruch (Lemma 4.2 of arXiv:2204.12896): 4g/c <= Phi(4b/c), with
    g = S(k), b = kT chi(k), c = beta * m1 = 2 beta E_k for A = rho_{-k}/sqrt(N).
    Spectra with a single transition frequency (two-level) are the equality
    case (Dirac spectral measure); there the gap must enclose 0 to 1e-60."""
    worst = None
    nsat = 0
    for en, beta, a in spectra():
        S, kTchi, m1, _, _ = sumrule_terms(en, beta, a)
        c = m1 * beta
        if c.lo <= 0:
            continue
        gap = phi(4 * kTchi / c) - 4 * S / c
        freqs = set(abs(en[j] - en[i]) for (i, j), w in a.items() if w != 0)
        if len(freqs) == 1:
            if gap.lo < -F(1, 10 ** 60) or gap.hi < 0:
                return False, None, 0
            nsat += 1
            continue
        if gap.lo < 0:
            return False, None, 0
        worst = gap.lo if worst is None else min(worst, gap.lo)
    return True, worst, nsat


@check("B8", "Duhamel product (A,A) with A = rho_-k/sqrt(N) equals k_B T chi(k) (pair integral, convexity bounds)")
def _b8():
    return duhamel_ok(F(1)), "int_0^1 e^{-(1-s)bE_m - s bE_l} ds = (e^{-bE_l}-e^{-bE_m})/(b(E_m-E_l)) inside midpoint/trapezoid bounds"


def duhamel_ok(factor):
    g = LCG(1969)
    for _ in range(12):
        Em = F(g.nxt(9), 4)
        El = Em + F(1 + g.nxt(9), 4)
        if g.nxt(2):
            Em, El = El, Em
        b = [F(1, 2), F(1), F(2)][g.nxt(3)]
        n = 32
        vals = [exp_I(-b * Em + F(j, n) * b * (Em - El)) for j in range(n + 1)]
        mids = [exp_I(-b * Em + F(2 * j + 1, 2 * n) * b * (Em - El)) for j in range(n)]
        trap = I(0)
        for j in range(n):
            trap = trap + (vals[j] + vals[j + 1]) * F(1, 2 * n)
        mid = I(0)
        for v in mids:
            mid = mid + v * F(1, n)
        closed = factor * (exp_I(-b * El) - exp_I(-b * Em)) / (b * (Em - El))
        # convex integrand: midpoint <= integral <= trapezoid
        if closed.hi < mid.lo or closed.lo > trap.hi:
            return False
    return True


@check("B9", "Falk-Bruch inequality 4g/c <= Phi(4b/c) on 40 random spectra; equality for a single mode")
def _b9():
    ok, worst, nsat = fb_ok()
    # single mode: S=(E/e)coth(b e/2), chi=2E/e^2 -> equality
    E, eps, beta = F(1, 5), F(1, 2), F(3)
    S = (E / eps) * coth_iv(I(beta * eps / 2))
    kTchi = I(2 * E / (eps * eps)) / beta
    c = 2 * beta * E
    gap = phi_fb(4 * kTchi / c) - 4 * S / c
    sat = abs(gap.lo) < F(1, 10 ** 40) and abs(gap.hi) < F(1, 10 ** 40)
    return ok and sat, ("multi-frequency spectra: smallest certified margin " + dec_dn(worst, 8)
                        + "; " + str(nsat) + " two-level spectra and the single-mode Bogoliubov case saturate it")


def reductions_ok(kind):
    """Exact algebra: (c/4)(4b/c + 1/3) = b + c/12 -> Thm 1 upper with c = 2 beta E;
    (c/4)(sqrt(4b/c) + 4b/c) = sqrt(bc)/2 + b -> Cor 4.3 -> Thm 2 as T -> 0."""
    g = LCG(180)
    for _ in range(200):
        p = F(1 + g.nxt(50), 1 + g.nxt(7))
        q = F(1 + g.nxt(50), 1 + g.nxt(7))
        b, c = p * p, q * q
        if kind == "thm1":
            beta = F(1 + g.nxt(9), 1 + g.nxt(4))
            E = c / (2 * beta)
            if (c / 4) * (4 * b / c + F(1, 3)) != b + E / (6 * (1 / beta)) * 1:
                return False
        elif kind == "cor43":
            if (c / 4) * (2 * p / q + 4 * b / c) != p * q / 2 + b:
                return False
        elif kind == "bad":
            if (c / 4) * (4 * b / c + F(1, 3)) != b + c / 6:
                return False
    return True


@check("B10", "Thm 1 upper = FB + Phi(s) <= s + 1/3 ; Thm 2 = T->0 limit of FB Cor. 4.3 (exact algebra)")
def _b10():
    ok = reductions_ok("thm1") and reductions_ok("cor43")
    return ok, ("Phi(s) <= s+1/3 is B1 with y = 1/sqrt(s); g <= b + c/12 = kT chi + E_k/(6kT); "
                "g <= sqrt(bc)/2 + b = sqrt(E_k chi/2) + kT chi")


# ---------------------------------------------------------------------------
# Section C. Exact contrast thresholds for the PC-5718 cell (Theorem 3)
# ---------------------------------------------------------------------------
TAU = M["tau"](F(T_LOW_NK, 10 ** 9))


def Ek(nstar, lx_r0=LX_R0, pi=PI):
    # E_k/eps0 = (k r0)^2/2 with k = 2 pi n*/L_x
    return (2 * pi * nstar / lx_r0).sq() / 2


def thresholds(N, c, tau, E, kappa):
    Nc2 = N * c * c
    chi0_nec = I(Nc2 * Nc2) / (8 * E)                 # T=0 single slice, necessary
    chiT_suff = I(kappa * Nc2) / (4 * tau)            # T>0, sufficient (kurtosis kappa)
    chiT_nec_c = I(Nc2) / (4 * tau)                   # T>0 centroid, necessary
    chiT_nec_s = (I(Nc2) / 4 - E / (6 * tau)) / tau   # T>0 single slice, necessary
    return chi0_nec, chiT_suff, chiT_nec_c, chiT_nec_s


@check("C1", "susceptibility thresholds for C_1 = 0.4 in the N=300 cell (n*=2, T=572 nK)")
def _c1():
    E = Ek(2)
    c0, cs, cc, cns = thresholds(N_ATOMS, C_TH, TAU, E, 2)
    R2 = cs / c0
    R3 = thresholds(N_ATOMS, C_TH, TAU, E, 3)[1] / c0
    ok = R2.hi < F("0.052") and R3.hi < F("0.077") and cns.lo > 0
    msg = ("E_k/eps0 = " + show(E, 6) + "; chi_nec(T=0) = " + show(c0, 1)
           + "; chi_suff(T, kappa=2) = " + show(cs, 2) + "; chi_nec(T, centroid) = "
           + show(cc, 2) + "; chi_nec(T, single) = " + show(cns, 2)
           + " [units 1/eps0]; ratio kappa=2: " + show(R2, 5) + ", kappa=3: " + show(R3, 5))
    return ok, msg




# ---------------------------------------------------------------------------
# Section C (continued). Exact pin of chi^-1 at a crossing
# ---------------------------------------------------------------------------

def pin_bounds(N, c=C_TH, tau=TAU, nstar=2, lx_r0=LX_R0):
    """Upper bounds on the EXACT chi(k*)^-1 at any state with C_1 >= c
    (units eps0): T=0 single slice, T>0 centroid, T>0 single slice."""
    E = Ek(nstar, lx_r0)
    Nc2 = N * c * c
    t0 = 8 * E / I(Nc2 * Nc2)
    tc = I(4) * tau / Nc2
    ts = I.c(tau) / (I(Nc2) / 4 - E / (6 * tau))
    return t0, tc, ts


@check("C2", "exact pin of chi^-1 where C_1 >= 0.4 (reciprocals of C1) and the N-law H1 would force")
def _c2():
    t0, tc, ts = pin_bounds(300)
    t0b, tcb, _ = pin_bounds(600, lx_r0=80, nstar=4)
    t0c, tcc, _ = pin_bounds(1200, lx_r0=160, nstar=8)
    eps = F(1, 10 ** 30)
    ok = (inside(t0 / t0b, 4 - eps, 4 + eps) and inside(t0 / t0c, 16 - eps, 16 + eps)
          and inside(tc / tcb, 2 - eps, 2 + eps) and inside(tc / tcc, 4 - eps, 4 + eps)
          and t0.hi < F("0.000172") and tc.hi < F("0.0067"))
    return ok, ("N=300: chi^-1 <= " + show(t0, 7) + " (T=0), <= " + show(tc, 6)
                + " (572 nK, centroid), <= " + show(ts, 6) + " (572 nK, single slice) eps0; "
                "fixed n1D and k*: T=0 bound scales N^-2 (ratios 4, 16), T>0 bound N^-1 (ratios 2, 4). "
                "Under H1 with N-independent (s, a_*) this forces 0 < a_N - a_* <= bound/s -> 0.")


# ---------------------------------------------------------------------------
# Section D. Hypothesis H1 examined (reviewer point 1)
# ---------------------------------------------------------------------------
def chi_positive(strict=True):
    for en, beta, a in spectra():
        S, kTchi, m1, _, _ = sumrule_terms(en, beta, a)
        if strict and kTchi.lo <= 0:
            return False
        if not strict and kTchi.hi < 0:
            return True
    return strict


@check("D1", "exact chi(k) > 0 for every spectrum (Lemma 1): H1 with s > 0 forces a_cell > a_*")
def _d1():
    return chi_positive(), "every term a_ml (p_m - p_l)/omega_ml >= 0; total > 0 on all 40 spectra"


def landau_cross(s, b4, astar, c, sign=-1):
    """e(A) = s (a - a_*) A^2 + b4 A^4 ; contrast C_1 = 2A."""
    a_c = astar + sign * b4 * c * c / (2 * s)
    A = c / 2
    de = 2 * s * (a_c - astar) * A + 4 * b4 * A ** 3
    d2e = 2 * s * (a_c - astar) + 12 * b4 * A * A
    return a_c, de, d2e


@check("D2", "Landau model of a continuous transition: C_1 = c at a_* - b c^2/(2s) < a_*, N-independent, chi_RPA^-1 < 0")
def _d2():
    ok = True
    for s in (F(1, 3), F(7, 5), F(2)):
        for b4 in (F(1, 2), F(3)):
            for astar in (F(25), F("42.37")):
                a_c, de, d2e = landau_cross(s, b4, astar, C_TH)
                chi_inv = s * (a_c - astar)
                ok = ok and de == 0 and d2e > 0 and a_c < astar and chi_inv == -b4 * C_TH ** 2 / 2
    return ok, "stationary minimum at A = c/2 exactly; a_* - a_c = b c^2/(2s) contains no N"


# ---- quasi-1D two-mode variational eGPE model (units r0, eps0) -----------
U_FIX = F(9, 4)                      # sigma^2 / l_perp^2, fixed
ADD_R0 = F(1, 3)                     # a_dd / r0
KSTAR = PI * F(1, 10)                # k* = 2 pi / (20 r0)


def q_of(j):
    """Q-argument q = (j k*)^2 sigma^2 / 2 as an interval."""
    s2 = M["l2"] * U_FIX
    return (KSTAR * j).sq() * s2 / 2


def Qenc(q, h=F(1, 128), T=40):
    """Rigorous enclosure of Q(q) = q e^q E1(q) = q int_0^inf e^-t/(q+t) dt.
    g(t) = e^-t/(q+t) is convex and decreasing: midpoint <= int <= trapezoid;
    tail int_T^inf g <= e^-T/(q+T)."""
    q = I.c(q)
    n = int(T / h)
    eh = exp_I(-h)
    ehalf = exp_I(-h / 2)
    trap = I(0)
    mid = I(0)
    e = I(1)
    prev = I(1) / q
    for i in range(1, n + 1):
        em = e * ehalf                    # e^{-(i-1/2)h}
        tm = h * (2 * i - 1) / 2
        mid = mid + em / (q + tm)
        e = e * eh                        # e^{-ih}
        cur = e / (q + h * i)
        trap = trap + (prev + cur) / 2
        prev = cur
    tail = exp_I(-T) / (q + T)
    lo = mid.lo * h
    hi = (trap.hi * h) + tail.hi
    return q * I(rd(lo), ru(hi))


QK = Qenc(q_of(1))
Q2K = Qenc(q_of(2))


@check("D3", "rigorous enclosures of Q(q) = q e^q E1(q) at k* and 2k* (sigma^2 = 9/4 l_perp^2)")
def _d3():
    ok = inside(QK, F("0.79"), F("0.81")) and inside(Q2K, F("0.92"), F("0.94"))
    return ok, ("q(k*) in " + show(q_of(1), 6) + ", Q(k*) in " + show(QK, 6)
                + "; q(2k*) in " + show(q_of(2), 5) + ", Q(2k*) in " + show(Q2K, 6))


class TwoMode(object):
    """e(x; a) per particle, psi = sqrt(n1)(sqrt(1-x) + sqrt(2x) cos k* x)."""

    def __init__(self, a_a0, N=N_ATOMS, lx_r0=LX_R0):
        a = F(a_a0) / (3 * ADD_A0)                # a_s in r0
        self.n1 = F(N, lx_r0)                     # atoms per r0
        s2 = M["l2"] * U_FIX
        self.Ek = KSTAR.sq() / 2
        pref = I(2) / s2                          # 2/sigma^2 = 4 pi/(2 pi sigma^2)
        self.V1 = pref * (a + ADD_R0 * (F(1, 2) - F(3, 2) * QK))
        self.V2 = pref * (a + ADD_R0 * (F(1, 2) - F(3, 2) * Q2K))
        q5 = 1 + F(3, 2) * (ADD_R0 / a) ** 2
        a52 = isqrt_I(I(a)) * (a * a)
        n32 = isqrt_I(I(self.n1)) * self.n1
        sig3 = isqrt_I(s2) * s2
        # Lambda = (4/25) gamma_QF n1^{3/2}/(pi sigma^2)^{3/2} = 512/(75 pi) a^{5/2} Q5 n1^{3/2}/sigma^3
        self.Lam = I(F(512, 75)) * a52 * q5 * n32 / (PI * sig3)

    def chi2inv(self):
        """2 chi_RPA^-1(k*) of the uniform state = e'(0)."""
        return self.Ek + 2 * self.n1 * self.V1 + F(15, 2) * self.Lam

    def eprime(self, X):
        X = I.c(X)
        one_m = 1 - X
        m5p = F(15, 4) * (2 * one_m.sq() - X.sq()) / isqrt_I(one_m)
        return (self.Ek + 2 * self.n1 * self.V1 * (1 - 2 * X)
                + (self.n1 / 2) * X * self.V2 + self.Lam * m5p)


def sign_on(model, lo, hi, want_neg, depth=0):
    """Certify e'(x) < 0 (want_neg) or > 0 on [lo, hi] by adaptive bisection."""
    v = model.eprime(I(lo, hi))
    if (want_neg and v.hi < 0) or ((not want_neg) and v.lo > 0):
        return True
    if (want_neg and v.lo >= 0) or ((not want_neg) and v.hi <= 0) or depth > 22:
        return False
    m = (lo + hi) / 2
    return sign_on(model, lo, m, want_neg, depth + 1) and sign_on(model, m, hi, want_neg, depth + 1)


def xc_bounds():
    """x_c solves 2 sqrt(2 x (1-x)) = 0.4, i.e. x (1-x) = 1/50: x_c = (1 - sqrt(23/25))/2."""
    r = isqrt_I(I(F(23, 25)))            # sqrt(1 - 4/50)
    xc = (1 - r) / 2
    return xc.lo, xc.hi


A_STAR_LO, A_STAR_HI = F("24.90"), F("24.92")
A_ONE, A_TWO = F("23.8"), F("24.0")


@check("D4", "two-mode model: RPA instability a_* in [24.90, 24.92] a0 (2 chi^-1 changes sign, increasing in a)")
def _d4():
    lo = TwoMode(A_STAR_LO).chi2inv()
    hi = TwoMode(A_STAR_HI).chi2inv()
    return lo.hi < 0 < hi.lo, ("2chi^-1(24.90) in " + show(lo, 7) + ", 2chi^-1(24.92) in "
                               + show(hi, 7) + " eps0")


def m5_derivative_ok():
    """M5(c) = c^5 + 10 c^3 (1-c^2) + (15/2) c (1-c^2)^2 ; claim dM5/dx = (15/4)(2c^4-(1-c^2)^2)/c
    with x = 1 - c^2, i.e. dM5/dc = -(15/2)(2 c^4 - (1-c^2)^2). Polynomial identity, exact."""
    def poly_mul(p, q):
        r = [F(0)] * (len(p) + len(q) - 1)
        for i, x in enumerate(p):
            for j, y in enumerate(q):
                r[i + j] += x * y
        return r

    def add(p, q):
        n = max(len(p), len(q))
        return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]
    one_m_c2 = [F(1), F(0), F(-1)]
    M5 = add(add([0, 0, 0, 0, 0, F(1)], poly_mul([0, 0, 0, F(10)], one_m_c2)),
             poly_mul([0, F(15, 2)], poly_mul(one_m_c2, one_m_c2)))
    dM5 = [i * M5[i] for i in range(1, len(M5))]
    rhs = [x * F(-15, 2) for x in add([0, 0, 0, 0, F(2)], [-y for y in poly_mul(one_m_c2, one_m_c2)])]
    n = max(len(dM5), len(rhs))
    dM5 += [F(0)] * (n - len(dM5))
    rhs += [F(0)] * (n - len(rhs))
    return dM5 == rhs


def m5_mean_ok():
    """<(a + b cos)^5> over a period = a^5 + 5 a^3 b^2 + (15/8) a b^4, using
    <cos^n> = C(n, n/2)/2^n (n even), 0 (n odd); with a = c, b^2 = 2x this is
    c^5 + 10 c^3 x + (15/2) c x^2 = M5.  Exact on random rationals."""
    g = LCG(5)
    for _ in range(50):
        a = F(1 + g.nxt(30), 1 + g.nxt(9))
        b = F(g.nxt(30), 1 + g.nxt(9))
        mean = sum(F(factorial(5), factorial(n) * factorial(5 - n)) * a ** (5 - n) * b ** n
                   * (F(factorial(n), factorial(n // 2) ** 2 * 2 ** n) if n % 2 == 0 else 0)
                   for n in range(6))
        x = b * b / 2
        if mean != a ** 5 + 10 * a ** 3 * x + F(15, 2) * a * x * x:
            return False
    return True


@check("D5", "two-mode model: every minimiser has C_1 > 0.4 for a <= 23.8 a0 and C_1 < 0.4 for a >= 24.0 a0")
def _d5():
    xl, xh = xc_bounds()
    m1 = TwoMode(A_ONE)
    m2 = TwoMode(A_TWO)
    neg = sign_on(m1, F(0), xh, True)
    pos = sign_on(m2, xl, F(1, 3), False)
    # monotonicity in a: d e'/da = (2/s^2)[2 n1 (1-2x) + (n1/2) x] + Lambda'(a) M5'(x), all >= 0 on [0,1/3]
    mono = m5_mean_ok() and m5_derivative_ok() and (2 * (1 - F(1, 3)) ** 2 - F(1, 3) ** 2) == F(7, 9) and 1 - 2 * F(1, 3) > 0
    chi_at_a2 = m2.chi2inv() / 2
    ok = neg and pos and mono and chi_at_a2.hi < 0
    return ok, ("x_c in " + show(I(xl, xh), 8) + "; e' < 0 on [0, x_c] at 23.8 a0, e' > 0 on [x_c, 1/3] at 24.0 a0; "
                "so the C_1 = 0.4 point of the model lies in (23.8, 24.0) a0, at least 0.90 a0 below a_*; "
                "chi_RPA^-1(24.0 a0) in " + show(chi_at_a2, 7) + " eps0 < 0")


def window_for(N, lx_r0):
    m = TwoMode(A_TWO, N=N, lx_r0=lx_r0)
    xl, _ = xc_bounds()
    return m.eprime(I(xl))


@check("D6", "mean-field crossing window is the same for N = 300, 600, 1200 at fixed n1D (no 1/L_x approach to a_*)")
def _d6():
    w1 = window_for(300, 40)
    w2 = window_for(600, 80)
    w3 = window_for(1200, 160)
    ok = (w1.lo, w1.hi) == (w2.lo, w2.hi) == (w3.lo, w3.hi)
    return ok, "e'(x_c; 24.0 a0) = " + show(w1, 9) + " eps0 for all three cells"


# ---------------------------------------------------------------------------
# Section E. First-harmonic versus max-min contrast (reviewer point 2)
# ---------------------------------------------------------------------------
def sin_I(x, terms=40):
    x = I.c(x)
    s = I(0)
    p = x
    for n in range(terms):
        s = s + p * F((-1) ** n, factorial(2 * n + 1))
        p = p * x * x
    m = max(abs(x.lo), abs(x.hi))
    rem = m ** (2 * terms + 1) / factorial(2 * terms + 1)
    return I(rd(s.lo - rem), ru(s.hi + rem))


def cos_I(x, terms=40):
    x = I.c(x)
    s = I(0)
    p = I(1)
    for n in range(terms):
        s = s + p * F((-1) ** n, factorial(2 * n))
        p = p * x * x
    m = max(abs(x.lo), abs(x.hi))
    rem = m ** (2 * terms) / factorial(2 * terms)
    return I(rd(s.lo - rem), ru(s.hi + rem))


def trig_profile_stats(coef):
    """f(theta) = sum_n coef[n] cos(n theta), coef[0] = 1 (mean 1).
    Returns (first-harmonic contrast C_1 = coef[1], exact f at 0 and pi, sup bound)."""
    f0 = sum(coef.values())
    fpi = sum(v * (-1) ** n for n, v in coef.items())
    bound_hi = coef.get(0, 0) + sum(abs(v) for n, v in coef.items() if n > 0)
    bound_lo = coef.get(0, 0) - sum(abs(v) for n, v in coef.items() if n > 0)
    return coef.get(1, F(0)), f0, fpi, bound_hi, bound_lo


@check("E1", "no lower bound on C_1 from C_mm: f = 1 + C cos 2y has C_mm = C and C_1 = 0")
def _e1():
    ok = True
    for C in (F(1, 10), F(2, 5), F(9, 10)):
        c1, f0, fpi, bh, bl = trig_profile_stats({0: F(1), 2: C})
        fquarter = 1 - C                       # cos(2 * pi/2) = -1
        cmm = (bh - fquarter) / (bh + fquarter)
        ok = ok and c1 == 0 and f0 == bh and fquarter == bl and cmm == C
    return ok, "C_mm = 0.4 with C_1 = 0 (and C_mm = 0.1, 0.9 likewise)"


@check("E2", "no upper bound on C_mm from C_1: f = 1 + 2A cos y + (1-2A) cos 3y >= 0 has C_mm = 1, C_1 = 2A")
def _e2():
    ok = True
    for A in (F(1, 20), F(1, 10), F(1, 5), F(1, 4)):
        c1, f0, fpi, bh, bl = trig_profile_stats({0: F(1), 1: 2 * A, 3: 1 - 2 * A})
        cmm = (bh - fpi) / (bh + fpi)
        ok = ok and bl == 0 and fpi == 0 and f0 == bh == 2 and cmm == 1 and c1 == 2 * A
    return ok, "C_1 = 0.1, 0.2, 0.4, 0.5 all with C_mm = 1"


def histograms(count=120, seed=15898):
    g = LCG(seed)
    out = []
    for _ in range(count):
        B = [6, 8, 12, 16][g.nxt(4)]
        h = [F(g.nxt(20)) for _ in range(B)]
        if sum(h) == 0:
            h[0] = F(1)
        mean = sum(h) / B
        out.append([x / mean for x in h])
    return out


def hist_c1(h):
    """|first Fourier coefficient| of a piecewise-constant profile on B equal bins (x2 = C_1)."""
    B = len(h)
    re = I(0)
    im = I(0)
    for b, v in enumerate(h):
        th = PI * F(2 * b + 1, B)
        re = re + cos_I(th) * v
        im = im + sin_I(th) * v
    mod = isqrt_I((re.sq() + im.sq()) * F(1, B * B))
    sinc = sin_I(PI / B) / (PI / B)
    return 2 * mod * sinc


def lemma6_ok(kind="ok"):
    for h in histograms():
        fmax, fmin = max(h), min(h)
        cmm = (fmax - fmin) / (fmax + fmin)
        c1 = hist_c1(h)
        if kind == "ok":
            if cmm == 1:
                continue
            if (4 * cmm / (PI * (1 - cmm)) - c1).lo < 0:
                return False
        elif kind == "lower":                 # mutated: C_1 >= C_mm / 2
            if (c1 - cmm / 2).hi < 0:
                return False
    if kind == "lower":
        c1, f0, fpi, bh, bl = trig_profile_stats({0: F(1), 2: F(2, 5)})
        if c1 < F(2, 5) / 2:
            return False
    return True


@check("E3", "Lemma 6 (one-sided): C_1 <= 4 C_mm/(pi (1 - C_mm)) on 120 random histograms")
def _e3():
    up = 4 * C_TH / (PI * (1 - C_TH))
    return lemma6_ok(), ("so C_mm = 0.4 only gives C_1 in [0, " + dec_up(up.hi, 4)
                         + "]; the lower end 0 is attained (E1): no two-sided relation exists")


@check("E4", "inside the two-mode ansatz only: C_mm = C_1/(1+x) (a model-restricted two-sided relation)")
def _e4():
    ok = True
    for c, s in ((F(12, 13), F(5, 13)), (F(24, 25), F(7, 25)), (F(15, 17), F(8, 17))):
        x = s * s
        # f = (c + sqrt2 s cos)^2: max (c+sqrt2 s)^2, min (c-sqrt2 s)^2 ; C_mm / C_1 = 1/(c^2 + 2 s^2)
        ratio = F(4) / (2 * c * c + 4 * s * s) / 2
        ok = ok and x <= F(1, 3) and ratio == 1 / (1 + x) and c * c + s * s == 1
    return ok, "C_mm/C_1 = 1/(1+x) in [3/4, 1] for x <= 1/3; this does not transfer to the paper's histograms"


# ---------------------------------------------------------------------------
# Negative controls: each mutated claim MUST fail
# ---------------------------------------------------------------------------
@mutant("N1", "L_x = 30 r0 instead of 40 r0 must break the 365 um^-1 density")
def _n1():
    return n1d_check(model(lx_r0=30))[0]


@mutant("N2", "a_dd = 130 a0 must push 0.02978 outside the C6 window")
def _n2():
    return c6_window_check(model(add_a0=F(130)))[0]


@mutant("N3", "claim C6 = 2271 a.u. rounds to 0.02978")
def _n3():
    return rounds_to_02978(2271)


@mutant("N4", "coth upper bound 1 + y^2/3 replaced by 1 + y^2/6 (Phi(s) <= s + 1/6)")
def _n4():
    return coth_coeff_ok(F(1, 6))


@mutant("N5", "reversed Hoelder (E|X|)^2 E|X|^4 <= (E|X|^2)^3")
def _n5():
    return all(m1 * m1 * m4 <= m2 ** 3 for (m1, m2, m4) in holder_samples())


@mutant("N6", "wrong temperature factor: S >= 2 kT chi")
def _n6():
    return sandwich_ok(fac_lo=F(2), fac_hi=F(1, 12))


@mutant("N7", "wrong f-sum factor: S <= kT chi + beta m1/120")
def _n7():
    return sandwich_ok(fac_lo=F(1), fac_hi=F(1, 120))


@mutant("N8", "reversed T=0 Cauchy-Schwarz S^2 >= E_k chi/2")
def _n8():
    return cs_t0_ok(reverse=True)


@mutant("N9", "f-sum with 2E_k replaced by E_k")
def _n9():
    return fsum_ok(F(1, 2))


@mutant("N10", "paper difference 49.37 - 42.37 = 7.10")
def _n10():
    return A_PIMC - A_EGPE_LX40 == F("7.10")


@mutant("N11", "pi replaced by 22/7 must fail the pi enclosure")
def _n11():
    return inside(I(F(22, 7)), F("3.14159265358979"), F("3.14159265358980"))


@mutant("N12", "h-bound with 1 + x^2/24 must fail on the grid")
def _n12():
    return h_bounds_ok(F(1, 24))


@mutant("N13", "ratio claim kappa=2 threshold ratio < 0.04 must fail")
def _n13():
    E = Ek(2)
    c0, cs, _, _ = thresholds(N_ATOMS, C_TH, TAU, E, 2)
    return (cs / c0).hi < F("0.04")


@mutant("N14", "[pt 3] T=0 Falk-Bruch form S <= sqrt(E_k chi/2) applied at T > 0 (Phi(s) -> sqrt(s))")
def _n14():
    return fb_ok(phi=lambda r: isqrt_I(r))[0]


@mutant("N15", "[pt 3] Duhamel product with a wrong factor 1/2: (A,A) = kT chi/2")
def _n15():
    return duhamel_ok(F(1, 2))


@mutant("N16", "[pt 3] Thm 1 upper read as g <= b + c/6 (i.e. E_k/(3kT))")
def _n16():
    return reductions_ok("bad")


@mutant("N17", "[pt 1] some exact spectrum has chi(k) < 0 (needed for chi^-1 = s(a_s - a_*) below a_*)")
def _n17():
    return chi_positive(strict=False)


@mutant("N18", "[pt 1] Landau crossing above a_*: a_c = a_* + b c^2/(2s) is a stationary minimum")
def _n18():
    a_c, de, d2e = landau_cross(F(2), F(3), F(25), C_TH, sign=+1)
    return de == 0 and d2e > 0


@mutant("N19", "[pt 1] two-mode crossing at or above a_*: e' < 0 on [0, x_c] at a = 24.90 a0")
def _n19():
    _, xh = xc_bounds()
    return sign_on(TwoMode(A_STAR_LO), F(0), xh, True)


@mutant("N20", "[pt 1] chi_RPA^-1 >= 0 at the two-mode crossing window edge a = 24.0 a0")
def _n20():
    return TwoMode(A_TWO).chi2inv().lo >= 0


@mutant("N21", "[pt 1] crossing window moves with L_x: e'(x_c; 24.0) at N=600, L=80 differs from N=300")
def _n21():
    a, b = window_for(300, 40), window_for(600, 80)
    return (a.lo, a.hi) != (b.lo, b.hi)


@mutant("N22", "[pt 1] H1 T=0 window scales as N^-1 instead of N^-2")
def _n22():
    t0 = pin_bounds(300)[0]
    t0b = pin_bounds(600, lx_r0=80, nstar=4)[0]
    return inside(t0 / t0b, F(2) - F(1, 10 ** 30), F(2) + F(1, 10 ** 30))


@mutant("N23", "[pt 2] two-sided relation C_1 >= C_mm/2 for all profiles")
def _n23():
    return lemma6_ok("lower")


@mutant("N24", "[pt 2] upper bound C_mm <= 2 C_1 for all profiles")
def _n24():
    c1, f0, fpi, bh, bl = trig_profile_stats({0: F(1), 1: F(1, 10), 3: F(9, 10)})
    cmm = (bh - fpi) / (bh + fpi)
    return cmm <= 2 * c1


@mutant("N25", "[model] Q(k*) < 0.79")
def _n25():
    return QK.hi < F("0.79")


def main():
    print("PC-5718 (PC-005718) verifier, revision 1 -- exact rational / interval arithmetic, stdlib only")
    print("Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu")
    print("-" * 78)
    npass = 0
    for cid, desc, fn in CHECKS:
        ok, msg = fn()
        npass += bool(ok)
        print("[" + ("PASS" if ok else "FAIL") + "] " + cid + " " + desc)
        print("       " + msg)
    print("-" * 78)
    nkill = 0
    for mid, desc, fn in MUTANTS:
        res = fn()
        killed = not res
        nkill += killed
        print("[" + ("KILLED " if killed else "SURVIVED") + "] " + mid + " " + desc)
    print("-" * 78)
    print("positive checks passed: " + str(npass) + "/" + str(len(CHECKS)))
    print("negative controls killed: " + str(nkill) + "/" + str(len(MUTANTS)))
    allok = npass == len(CHECKS) and nkill == len(MUTANTS) and len(MUTANTS) >= 8
    print("RESULT: " + ("ALL VERIFIED" if allok else "VERIFICATION FAILED"))
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
