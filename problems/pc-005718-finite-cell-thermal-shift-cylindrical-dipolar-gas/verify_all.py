#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_all.py -- PC-5718 (PC-005718) Partial Result verifier.

Ab-initio low-temperature shift of the modulation boundary in a cylindrical
dipolar gas.  Contributor: Huai-Ming Yu (hmyuuu), Independent researcher.

Standalone, zero-network, single-threaded, Python-stdlib-only.
All arithmetic is exact (fractions.Fraction) or rigorous outward-rounded
interval arithmetic on rationals.  No floating point is used anywhere.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
Exit status 0  <=>  every positive check passes AND every negative-control
mutation is detected (its mutated claim fails).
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
# Section B. Exact lemmas behind the sum-rule sandwich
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
# Section C. Consequences for the PC-5718 cell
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


def u_mf(a_a0):
    # Gaussian variational width: u^2 = 1 + 2 gamma, gamma = n1D (a + a_dd/2)
    gamma = F(N_ATOMS, LX_R0) * (F(a_a0) + ADD_A0 / 2) / (3 * ADD_A0)
    return isqrt_I(1 + 2 * gamma), gamma


@check("C2", "mean-field Gaussian width u = sigma^2/l_perp^2 near the boundary")
def _c2():
    parts = []
    ok = True
    for a in (A_EGPE_LX40, A_EGPE_LOPT, A_PIMC):
        u, g = u_mf(a)
        parts.append("a=" + dec_dn(a, 2) + ": gamma=" + show(I(g), 4) + ", u=" + show(u, 4))
        ok = ok and inside(u, F("2.2"), F("2.4"))
    return ok, "; ".join(parts)


def dfs_bracket(ueff, N=N_ATOMS, lx_r0=LX_R0, nstar=2, kappa=2, tau=TAU, c=C_TH):
    """Finite-size estimator shift bracket, in units of a0.
    s~ = 2 n1D r0 / (u_eff (l/r0)^2)  [eps0 per r0]."""
    n1d_r0 = F(N, lx_r0)
    s = I(2 * n1d_r0) / (I.c(ueff) * M["l2"])
    E = Ek(nstar, lx_r0)
    Nc2 = N * c * c
    lower = (I(4) * tau / (kappa * Nc2) - 8 * E / (Nc2 * Nc2)) / s
    up_c = I(4) * tau / (s * Nc2)
    up_s = I(4) * tau / (s * (Nc2 - 2 * E / (3 * tau)))
    conv = 3 * ADD_A0           # r0 in a0
    return lower * conv, up_c * conv, up_s * conv


@check("C3", "finite-cell estimator shift Delta_fs (a0), T=572 nK vs T=0, N=300, kappa=2")
def _c3():
    rows = []
    ok = True
    for label, ue in (("u_eff=1", I(1)), ("u_eff=3/2", I(F(3, 2))), ("u_eff=2", I(2)),
                      ("u_eff=u_MF(44.18)", u_mf(A_EGPE_LOPT)[0])):
        lo, uc, us = dfs_bracket(ue)
        rows.append(label + ": centroid " + show(I(lo.lo, uc.hi), 3) + ", single-slice "
                    + show(I(lo.lo, us.hi), 3))
        ok = ok and lo.lo > 0
    return ok, " | ".join(rows)


@check("C4", "Delta_fs bracket overlaps the reported shifts (7.00+-0.95 same cell; 5.19+-0.95)")
def _c4():
    lo1, uc1, _ = dfs_bracket(I(1))
    loM, ucM, _ = dfs_bracket(u_mf(A_EGPE_LOPT)[0])
    same_cell = (F("6.05"), F("7.95"))
    lopt = (F("4.24"), F("6.14"))
    ov1 = lo1.lo <= lopt[1] and uc1.hi >= lopt[0]
    ovM = loM.lo <= same_cell[1] and ucM.hi >= same_cell[0]
    # and the u_eff=u_MF bracket contains the whole same-cell central value 7.00
    cont = loM.hi < F("7.00") < ucM.lo
    return ov1 and ovM and cont, ("u_eff=1 bracket " + show(I(lo1.lo, uc1.hi), 3)
                                  + " overlaps [4.24,6.14]; u_eff=u_MF bracket "
                                  + show(I(loM.lo, ucM.hi), 3) + " contains 7.00")


def scaling_ok(power=1):
    _, u40, _ = dfs_bracket(I(1), N=300, lx_r0=40, nstar=2)
    _, u80, _ = dfs_bracket(I(1), N=600, lx_r0=80, nstar=4)
    _, u160, _ = dfs_bracket(I(1), N=1200, lx_r0=160, nstar=8)
    # centroid upper bound must scale exactly as 1/L (fixed n1D, fixed k*)
    r1 = u40 / u80
    r2 = u40 / u160
    return inside(r1, F(2) ** power - F(1, 10 ** 30), F(2) ** power + F(1, 10 ** 30)) and \
        inside(r2, F(4) ** power - F(1, 10 ** 30), F(4) ** power + F(1, 10 ** 30)), (u40, u80, u160)


@check("C5", "finite-size scaling: Delta_fs upper bound = B/L_x at fixed n1D and k*")
def _c5():
    ok, (a, b, c) = scaling_ok(1)
    return ok, ("u_eff=1 centroid upper bound at L_x=40,80,160 r0: " + show(a, 3) + ", "
                + show(b, 3) + ", " + show(c, 3) + " a0")


@check("C6", "Delta_fs bracket at T = 100 nK (u_eff=1, N=300): shift persists at low T")
def _c6():
    t100 = M["tau"](F(1, 10 ** 7))
    lo, uc, _ = dfs_bracket(I(1), tau=t100)
    ok = lo.lo > 0
    return ok, "T = 100 nK: centroid bracket " + show(I(lo.lo, uc.hi), 4) + " a0"


def pimc_vs_mf_bracket(ueff, kappa=2):
    """PIMC(T) crossing vs a noise-free mean-field T=0 boundary a_*(0):
    Delta_fs in [4kT/(s kappa N c^2), 4kT/(s N c^2)] (centroid estimator)."""
    n1d_r0 = F(N_ATOMS, LX_R0)
    s = I(2 * n1d_r0) / (I.c(ueff) * M["l2"])
    Nc2 = N_ATOMS * C_TH * C_TH
    conv = 3 * ADD_A0
    lo = I(4) * TAU / (s * kappa * Nc2) * conv
    hi = I(4) * TAU / (s * Nc2) * conv
    return lo, hi


@check("C7", "implied window for the bulk shift a_*(T)-a_*(0) = 7.00+-0.95 - Delta_fs (same cell)")
def _c7():
    rows = []
    ok = True
    for label, ue in (("u_eff=1", I(1)), ("u_eff=u_MF(44.18)", u_mf(A_EGPE_LOPT)[0])):
        lo, hi = pimc_vs_mf_bracket(ue)
        blo = F("6.05") - hi.hi
        bhi = F("7.95") - lo.lo
        rows.append(label + ": Delta_fs in " + show(I(lo.lo, hi.hi), 3) + " -> bulk shift in "
                    + show(I(blo, bhi), 3) + " a0 (before eGPE-vs-exact correction)")
        ok = ok and blo < bhi
    lo, hi = pimc_vs_mf_bracket(u_mf(A_EGPE_LOPT)[0])
    ok = ok and (F("6.05") - hi.hi) < 0      # zero bulk shift is not excluded
    return ok, " | ".join(rows)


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


@mutant("N4", "coth upper bound 1 + y^2/3 replaced by 1 + y^2/6 (i.e. x^2/24 in h)")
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


@mutant("N11", "finite-size bound scaling as 1/L^2 instead of 1/L")
def _n11():
    return scaling_ok(2)[0]


@mutant("N12", "pi replaced by 22/7 must fail the pi enclosure")
def _n12():
    return inside(I(F(22, 7)), F("3.14159265358979"), F("3.14159265358980"))


@mutant("N13", "h-bound with 1 + x^2/24 must fail on the grid")
def _n13():
    return h_bounds_ok(F(1, 24))


@mutant("N14", "ratio claim kappa=2 threshold ratio < 0.04 must fail")
def _n14():
    E = Ek(2)
    c0, cs, _, _ = thresholds(N_ATOMS, C_TH, TAU, E, 2)
    return (cs / c0).hi < F("0.04")


def main():
    print("PC-5718 (PC-005718) verifier -- exact rational / interval arithmetic, stdlib only")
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
