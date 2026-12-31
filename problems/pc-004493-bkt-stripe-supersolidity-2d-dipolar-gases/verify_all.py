#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_all.py -- standalone verifier for the PC-4493 (PC-004493) partial result
"BKT coherence loss versus stripe melting in 2D tilted-dipole stripe supersolids".

Author / sole contributor: Huai-Ming Yu (Independent researcher, https://github.com/hmyuuu).

Properties
  * Python standard library only (fractions, math.isqrt, sys).  Zero network.  Single thread.
  * Every certified number is computed in exact rational arithmetic (fractions.Fraction)
    or in rational interval arithmetic with outward rounding on a 2^-320 dyadic grid.
    No floating-point number enters any certified check.
  * Each claim is a function that returns True/False.  The negative-control section
    runs mutated versions of the claims; every mutation must return False.
  * The final line is "ALL CHECKS PASSED" only if every check passes and every
    negative control fails.

Run:   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
Optional (NOT part of the certified run, uses floats):  python3 -I -B verify_all.py --egpe
  re-runs the exploratory float eGPE stripe solver that produced the data in Part D.

Scope of Part C (revision 2)
  * f_s = 0.90 of He et al. (arXiv:2512.13280) is a SIMULATED Leggett-bound value for the metastable
    trapped stripe state produced by a real-time teGPE ramp (no temperature or noise term; the
    experimental thermal cloud is absent from the simulation).  It is not measured and not finite-T.
  * C4/C5 are certified arithmetic on a CONDITIONAL input (a continuous stripe branch with C = 0.436
    at the nbar = 100 um^-2 roton parameters).  C6 certifies that no such branch bifurcates there:
    the uniform state of the infinite-system T = 0 eGPE is linearly stable at nbar = 100 um^-2.
    C7 certifies that mean field alone (no LHY) is roton-unstable there.
"""
import sys
from fractions import Fraction as Fr
from math import isqrt

PREC = 320
ONE = Fr(1)


# ----------------------------------------------------------------------------------
# Rational interval arithmetic with outward rounding
# ----------------------------------------------------------------------------------
def _dn(x):
    x = Fr(x)
    return Fr((x.numerator << PREC) // x.denominator, 1 << PREC)


def _up(x):
    x = Fr(x)
    return Fr(-(((-x.numerator) << PREC) // x.denominator), 1 << PREC)


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = Fr(lo)
        hi = lo if hi is None else Fr(hi)
        if lo > hi:
            raise ValueError("empty interval")
        self.lo, self.hi = lo, hi

    @staticmethod
    def c(x):
        return x if isinstance(x, I) else I(x)

    def __add__(a, b):
        b = I.c(b)
        return I(_dn(a.lo + b.lo), _up(a.hi + b.hi))

    __radd__ = __add__

    def __neg__(a):
        return I(-a.hi, -a.lo)

    def __sub__(a, b):
        b = I.c(b)
        return I(_dn(a.lo - b.hi), _up(a.hi - b.lo))

    def __rsub__(a, b):
        return I.c(b) - a

    def __mul__(a, b):
        b = I.c(b)
        p = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
        return I(_dn(min(p)), _up(max(p)))

    __rmul__ = __mul__

    def recip(a):
        if a.lo <= 0 <= a.hi:
            raise ZeroDivisionError("interval contains 0")
        return I(_dn(1 / a.hi), _up(1 / a.lo))

    def __truediv__(a, b):
        return a * I.c(b).recip()

    def __rtruediv__(a, b):
        return I.c(b) * a.recip()

    def pos(a):
        return a.lo > 0

    def neg(a):
        return a.hi < 0

    def width(a):
        return a.hi - a.lo

    def contains(a, x):
        return a.lo <= Fr(x) <= a.hi

    def hull(a, b):
        return I(min(a.lo, b.lo), max(a.hi, b.hi))


def sqrt_I(a):
    a = I.c(a)
    if a.lo < 0:
        raise ValueError("sqrt of negative")
    lo = Fr(isqrt((a.lo.numerator << (2 * PREC)) // a.lo.denominator), 1 << PREC)
    n = -(((-a.hi.numerator) << (2 * PREC)) // a.hi.denominator)
    r = isqrt(n)
    if r * r < n:
        r += 1
    return I(lo, Fr(r, 1 << PREC))


def exp_point(x):
    """Enclosure of exp(x) for rational x."""
    x = Fr(x)
    k = 0
    while abs(x) > Fr(1, 4):
        x /= 2
        k += 1
    s = I(0)
    t = I(1)
    for n in range(40):
        s = s + t
        t = t * x / (n + 1)
    r = _up(2 * max(abs(t.lo), abs(t.hi)))  # |x|<=1/4: tail <= t/(1-1/4) <= 2|t|
    s = s + I(-r, r)
    for _ in range(k):
        s = s * s
    return s


def exp_I(a):
    a = I.c(a)
    return I(exp_point(a.lo).lo, exp_point(a.hi).hi)


def _atan_inv_bracket(k, N):
    s, terms = Fr(0), []
    for n in range(N + 1):
        s += Fr((-1) ** n, (2 * n + 1) * k ** (2 * n + 1))
        terms.append(s)
    return min(terms[-1], terms[-2]), max(terms[-1], terms[-2])


def pi_I():
    a_lo, a_hi = _atan_inv_bracket(5, 50)
    b_lo, b_hi = _atan_inv_bracket(239, 20)
    return I(_dn(16 * a_lo - 4 * b_hi), _up(16 * a_hi - 4 * b_lo))


PI = pi_I()
SQRTPI = sqrt_I(PI)
SQRT2 = sqrt_I(2)


def sin_point(x):
    x = Fr(x)
    s, t = I(0), I(x)
    for n in range(1, 40):
        s = s + t
        t = t * (-x * x) / ((2 * n) * (2 * n + 1))
    r = _up(abs(t.hi) + abs(t.lo))
    return s + I(-r, r)


def cos_point(x):
    x = Fr(x)
    s, t = I(0), I(1)
    for n in range(1, 40):
        s = s + t
        t = t * (-x * x) / ((2 * n - 1) * (2 * n))
    r = _up(abs(t.hi) + abs(t.lo))
    return s + I(-r, r)


def sincos_deg(deg):
    """sin, cos of an angle in degrees, 0 < deg < 90 (both monotone there)."""
    x = PI * Fr(deg) / 180
    s = I(sin_point(x.lo).lo, sin_point(x.hi).hi)
    c = I(cos_point(x.hi).lo, cos_point(x.lo).hi)
    return s, c


def fmt(x, nd=6):
    """Outward-rounded decimal rendering of an interval (or exact Fraction)."""
    if not isinstance(x, I):
        x = I(x)
    sc = 10 ** nd

    def dn(f):
        return (f.numerator * sc) // f.denominator

    def up(f):
        return -((-f.numerator * sc) // f.denominator)

    def s(n):
        sign = "-" if n < 0 else ""
        n = abs(n)
        return "%s%d.%0*d" % (sign, n // sc, nd, n % sc)

    return "[%s, %s]" % (s(dn(x.lo)), s(up(x.hi)))


# ----------------------------------------------------------------------------------
# The special function F(q) = sqrt(pi) q e^{q^2} erfc(q)  (quasi-2D dipolar kernel)
#   v(q) := sqrt(pi) e^{q^2} erfc(q) = sqrt(pi) e^{q^2} - 2 S(q),
#   S(q) = sum_{n>=0} 2^n q^{2n+1}/(2n+1)!!   ( = (sqrt(pi)/2) e^{q^2} erf(q) ).
# ----------------------------------------------------------------------------------
def v_point(q):
    q = Fr(q)
    q2 = q * q
    E = exp_point(q2)
    S, t, n = I(0), I(q), 0
    while True:
        S = S + t
        ratio = 2 * q2 / (2 * n + 3)
        t = t * ratio
        n += 1
        if n > 8 and ratio < Fr(1, 2) and t.hi < Fr(1, 1 << (PREC - 8)):
            break
    S = S + I(0, _up(2 * t.hi))  # positive tail, later ratios < 1/2
    return SQRTPI * E - 2 * S


def v_I(q):
    """v is strictly decreasing on (0,inf) (Lemma F, v < 1/q gives v' = 2qv-2 < 0)."""
    q = I.c(q)
    if q.lo <= 0:
        raise ValueError("q must be > 0")
    return I(v_point(q.hi).lo, v_point(q.lo).hi)


def F_all(q, v=None):
    q = I.c(q)
    if v is None:
        v = v_I(q)
    q2 = q * q
    F = q * v
    F1 = (1 + 2 * q2) * v - 2 * q
    F2 = 2 * q * (3 + 2 * q2) * v - 4 * (1 + q2)
    return F, F1, F2, v


def Phi_sq(q):
    """Phi(q)^2 = F/(q F') * (1 - q F''/F')/2 = v (F' - q F'') / (2 F'^2)."""
    q = I.c(q)
    F, F1, F2, v = F_all(q)
    return v * (F1 - q * F2) / (2 * F1 * F1)


# ----------------------------------------------------------------------------------
# Exact polynomial helpers (univariate in q, and bivariate in (q, v) with v' = 2qv - 2)
# ----------------------------------------------------------------------------------
def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def pscale(a, c):
    return [c * x for x in a]


def pder(a):
    return [i * a[i] for i in range(1, len(a))] or [Fr(0)]


def ptrim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def peq(a, b):
    return ptrim([Fr(x) for x in a]) == ptrim([Fr(x) for x in b])


def R_of(P, Q):
    """For C = P/Q return (N, D) with R[C] := C' - 2qC + 2 = N/D, D = Q^2."""
    Q2 = pmul(Q, Q)
    N = padd(padd(pmul(pder(P), Q), pscale(pmul(P, pder(Q)), -1)),
             padd(pscale(pmul([0, 1], pmul(P, Q)), -2), pscale(Q2, 2)))
    return N, Q2


def bv_add(a, b):
    out = dict(a)
    for k, c in b.items():
        out[k] = out.get(k, 0) + c
    return {k: c for k, c in out.items() if c != 0}


def bv_scale(a, s):
    return {k: s * c for k, c in a.items() if s * c != 0}


def bv_D(a):
    """d/dq of sum c q^i v^j, with v' = 2 q v - 2."""
    out = {}
    for (i, j), c in a.items():
        if i:
            out = bv_add(out, {(i - 1, j): c * i})
        if j:
            out = bv_add(out, {(i + 1, j): 2 * j * c, (i, j - 1): -2 * j * c})
    return out


# ----------------------------------------------------------------------------------
# Reporting
# ----------------------------------------------------------------------------------
RESULTS = []


def report(tag, ok, detail=""):
    RESULTS.append((tag, bool(ok)))
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", tag, (" -- " + detail) if detail else ""))


# ==================================================================================
# PART A.  Exact algebra (Fractions)
# ==================================================================================
# A1. Comparison functions for v(q) = sqrt(pi) e^{q^2} erfc(q):
#     C1 = 1/q, C2 = 2q/(1+2q^2), C3 = 2(1+q^2)/(q(3+2q^2)).
#     (C - v)' = 2q (C - v) + R[C]; R<0 on (0,inf) => C > v ; R>0 => C < v.
COMP = {
    "C1": ([1], [0, 1], [-1], [0, 0, 1], -1),
    "C2": ([0, 2], [1, 0, 2], [4], pmul([1, 0, 2], [1, 0, 2]), +1),
    "C3": ([2, 0, 2], [0, 3, 0, 2], [-6], pmul([0, 0, 1], pmul([3, 0, 2], [3, 0, 2])), -1),
}


def check_R(P, Q, Nt, Dt, sign):
    N, D = R_of([Fr(x) for x in P], [Fr(x) for x in Q])
    # N/D == Nt/Dt  <=>  N*Dt == Nt*D ; and Nt is a nonzero constant of the stated sign
    if not peq(pmul(N, [Fr(x) for x in Dt]), pmul([Fr(x) for x in Nt], D)):
        return False
    Nt = ptrim([Fr(x) for x in Nt])
    return len(Nt) == 1 and Nt[0] * sign > 0


def check_F_derivatives(F2_claim=None):
    F = {(1, 1): Fr(1)}
    F1 = bv_D(F)
    F2 = bv_D(F1)
    ok1 = F1 == {(0, 1): 1, (2, 1): 2, (1, 0): -2}           # (1+2q^2) v - 2q
    target2 = F2_claim if F2_claim is not None else {(1, 1): 6, (3, 1): 4, (0, 0): -4, (2, 0): -4}
    ok2 = F2 == target2                                        # 2q(3+2q^2) v - 4(1+q^2)
    # F'' = -2 q (3+2q^2) (C3 - v)  and  q(3+2q^2) C3 = 2(1+q^2):
    ok3 = bv_add(F2, bv_add({(0, 0): 4, (2, 0): 4}, {(1, 1): -6, (3, 1): -4})) == {}
    # F' = (1+2q^2)(v - C2) and (1+2q^2) C2 = 2q:
    ok4 = bv_add(F1, {(0, 1): -1, (2, 1): -2, (1, 0): 2}) == {}
    # F - q F' = 2 q^3 (1/q - v) = 2 q^3 (C1 - v)
    FmqF1 = bv_add(F, bv_scale({(i + 1, j): c for (i, j), c in F1.items()}, -1))
    ok5 = FmqF1 == {(2, 0): 2, (3, 1): -2}
    return ok1 and ok2 and ok3 and ok4 and ok5


# A2. Gaussian decoupling by symmetry.  Gradient vector g = (dx phi, dy phi, dx Th, dy Th).
#   C2_y : (x,z)->(-x,-z)     signs (-,+,-,+)
#   M_y  : y -> -y            signs (+,-,-,+)   (Theta -> -Theta, so dyTh even, dxTh odd)
#   T    : psi -> psi^*       signs (-,-,+,+)   (phi -> -phi, Theta unchanged)
GEN = {"C2y": (-1, 1, -1, 1), "My": (1, -1, -1, 1), "T": (-1, -1, 1, 1)}


def group_from(gens):
    G = {(1, 1, 1, 1)}
    changed = True
    while changed:
        changed = False
        for g in list(G):
            for h in gens:
                p = tuple(a * b for a, b in zip(g, h))
                if p not in G:
                    G.add(p)
                    changed = True
    return sorted(G)


def reynolds(M, G):
    n = len(M)
    out = [[Fr(0)] * n for _ in range(n)]
    for s in G:
        for a in range(n):
            for b in range(n):
                out[a][b] += Fr(s[a] * s[b]) * M[a][b] / len(G)
    return out


GENERIC_M = [[Fr(1, a + b + 1) + Fr(a * b + 1, 7) for b in range(4)] for a in range(4)]


def check_decoupled(gens, need_diagonal=True):
    R = reynolds(GENERIC_M, group_from([GEN[g] for g in gens]))
    cross_ok = all(R[a][b] == 0 for a in (0, 1) for b in (2, 3))
    diag_ok = all(R[a][b] == 0 for a in range(4) for b in range(4) if a != b)
    keep_ok = all(R[a][a] == GENERIC_M[a][a] for a in range(4))
    return cross_ok and keep_ok and (diag_ok if need_diagonal else True)


# A3. Topological defects.  Condensate psi = e^{i phi} sum_j c_j e^{i j (G y + Theta)}.
#   A defect with windings (a, b) of (phi, Theta) in units of 2 pi is allowed iff
#   a + j b is an integer for every j with c_j != 0.
def allowed_defects(harmonics, box=3):
    out = []
    for A in range(-2 * box, 2 * box + 1):
        for B in range(-2 * box, 2 * box + 1):
            a, b = Fr(A, 2), Fr(B, 2)
            if all((a + j * b).denominator == 1 for j in harmonics):
                out.append((a, b))
    return out


def check_Z2(harmonics):
    return all(a.denominator == 1 and b.denominator == 1 for a, b in allowed_defects(harmonics))


# A4. Composite defects never unbind first when energies are additive:
#   (m,n) is relevant iff E(m,n) < t, with E = m^2 Jphi + n^2 JTh (decoupled sectors).
def check_elementary_first(energy):
    vals = [Fr(1, 3), Fr(1, 2), Fr(1), Fr(3, 2), Fr(2), Fr(5)]
    for Jp in vals:
        for Jt in vals:
            for t in vals:
                rel = [(m, n) for m in range(-3, 4) for n in range(-3, 4)
                       if (m, n) != (0, 0) and energy(m, n, Jp, Jt) < t]
                for (m, n) in rel:
                    if m != 0 and (1, 0) not in rel:
                        return False
                    if n != 0 and (0, 1) not in rel:
                        return False
    return True


def E_decoupled(m, n, Jp, Jt):
    return m * m * Jp + n * n * Jt


def E_coupled(m, n, Jp, Jt):   # positive-definite stiffness with a cross term -2 Jc m n
    Jc = Fr(9, 10) * min(Jp, Jt)
    return m * m * Jp + n * n * Jt - 2 * m * n * Jc


# A5. Universal BKT relations with symbolic constants (pi replaced by any rational p > 0:
#     the identities are polynomial in p).  K = m J/hbar^2,  lambda^2 = 2 p hbar^2/(m kT).
def check_universal(jump_factor=Fr(2)):
    for p in (Fr(22, 7), Fr(355, 113), Fr(3)):
        for hb in (Fr(1), Fr(3, 2)):
            for m in (Fr(1), Fr(5, 3)):
                for kT in (Fr(1, 10), Fr(7, 3)):
                    J = jump_factor * kT / p
                    K = m * J / hb ** 2
                    lam2 = 2 * p * hb ** 2 / (m * kT)
                    eta = kT / (2 * p * J)
                    if K * lam2 != 4 or eta != Fr(1, 4):
                        return False
    return True


# A6. Momentum-peak exponent sum rule: g1 harmonic j decays with exponent
#     eta_phi + j^2 eta_G + 2 j c, where c is the phi-Theta cross covariance (0 by A2).
def check_sum_rule(cross=Fr(0)):
    for ep in (Fr(1, 4), Fr(1, 10)):
        for eg in (Fr(1, 4), Fr(1, 20), Fr(3, 7)):
            for j in range(-3, 4):
                expo = ep + j * j * eg + 2 * j * cross
                if expo != ep + j * j * eg:
                    return False
    return True


# A7. Weak-contrast averages for nu(u) = 1 + C cos u (exact power series in C^2):
#     <1/nu> = (1-C^2)^(-1/2),  <sin^2 u / nu> = (1 - sqrt(1-C^2))/C^2.
def binom_gen(alpha, k):
    r = Fr(1)
    for i in range(k):
        r = r * (alpha - i) / (i + 1)
    return r


def cos_moment(k2):   # <cos^{k2} u> over a period, exact
    if k2 % 2:
        return Fr(0)
    k = k2 // 2
    num = 1
    for i in range(k):
        num = num * (2 * k - i) // (i + 1)
    return Fr(num, 4 ** k)


def check_leggett_series(fs_series=None, K=14):
    # coefficient of C^{2k} in <1/nu> = sum_n (-C)^n <cos^n> ; Leggett f_s = 1/<1/nu>
    inv_avg = [cos_moment(2 * k) for k in range(K)]
    ok1 = all(inv_avg[k] == binom_gen(Fr(-1, 2), k) * (-1) ** k for k in range(K))
    # f_s series = 1/inv_avg; compare to sqrt(1-C^2) = sum binom(1/2,k)(-1)^k C^{2k}
    fs = [Fr(0)] * K
    fs[0] = 1 / inv_avg[0]
    for k in range(1, K):
        fs[k] = -sum(inv_avg[i] * fs[k - i] for i in range(1, k + 1)) / inv_avg[0]
    target = fs_series if fs_series is not None else [binom_gen(Fr(1, 2), k) * (-1) ** k for k in range(K)]
    ok2 = fs == target[:K]
    # <sin^2/nu> = sum_k C^{2k} (<cos^{2k}> - <cos^{2k+2}>) vs (1 - sqrt(1-C^2))/C^2
    lhs = [cos_moment(2 * k) - cos_moment(2 * k + 2) for k in range(K - 1)]
    rhs = [-binom_gen(Fr(1, 2), k + 1) * (-1) ** (k + 1) for k in range(K - 1)]
    return ok1 and ok2 and lhs == rhs


# A8. Landau stiffness: E(G) = min_A [ r(G) A^2 + (u/2) A^4 ] = -r^2/(2u)  (r<0);
#     at the roton minimum r'(G*) = 0:  E''(G*) = A0^2 r''(G*).
def check_landau(factor=Fr(1)):
    for r0, r2, r3, u in ((Fr(-1, 5), Fr(3), Fr(7), Fr(2)), (Fr(-3), Fr(1, 4), Fr(-5), Fr(9, 2))):
        r = [r0, Fr(0), r2, r3]                          # r(G*+x) polynomial in x
        Emin = pscale(pmul(r, r), Fr(-1) / (2 * u))
        Epp = 2 * Emin[2]                                # E''(G*)
        A0sq = -r0 / u
        if Epp != factor * A0sq * 2 * r2:
            return False
    return True


# A9. Orientational stiffness (envelope theorem with s = sin^2 alpha):
#   E(s) = min_A [(r + c s) A^2 + (u/2) A^4] = -(r + c s)^2/(2u);
#   d^2 E / d alpha^2 at 0 = 2 c A0^2 (relaxation of the profile does not contribute).
def sin2_series(K=6):  # sin^2 a = (1 - cos 2a)/2 Taylor coefficients in a
    out = [Fr(0)] * (2 * K + 1)
    f = Fr(1)
    for n in range(1, K + 1):
        f = f * (2 * n - 1) * (2 * n)
        out[2 * n] = -Fr((-1) ** n * 4 ** n, 2) / f
    return out


def check_orientation(factor=Fr(2)):
    s = sin2_series()
    if s[2] != 1 or s[4] != Fr(-1, 3):
        return False
    for r, c, u in ((Fr(-1, 2), Fr(3, 7), Fr(5)), (Fr(-2), Fr(1, 9), Fr(1, 3))):
        lin = pscale(s, c)
        lin[0] += r
        E = pscale(pmul(lin, lin), Fr(-1) / (2 * u))     # E(alpha) Taylor series
        A0sq = -r / u
        if 2 * E[2] != factor * c * A0sq:
            return False
    return True


# ==================================================================================
# PART B.  Interval-certified facts about F
# ==================================================================================
def check_F_quadrature(q, use_wrong=False, N=1500, S=6):
    """(1/sqrt pi) int e^{-s^2} q^2/(q^2+s^2) ds = F(q): monotone Riemann sums on [0,S]."""
    q = Fr(q)
    h = Fr(S, N)
    vals = []
    for i in range(N + 1):
        s = i * h
        vals.append(exp_point(-s * s) * (q * q / (q * q + s * s)))
    lower = I(0)
    upper = I(0)
    for i in range(N):
        lower = lower + vals[i + 1] * h
        upper = upper + vals[i] * h
    tail = Fr(1, 12) * exp_point(-S * S).hi     # int_S^inf e^{-s^2} <= e^{-S^2}/(2S)
    integral = I(lower.lo, upper.hi + tail)
    enclosure = 2 * integral / SQRTPI
    if use_wrong:
        Fq = SQRTPI * q * (v_point(q) / SQRTPI) / exp_point(q * q)   # drops e^{q^2}
    else:
        Fq, _, _, _ = F_all(I(q))
    return enclosure.lo <= Fq.lo and Fq.hi <= enclosure.hi, enclosure, Fq


def check_F_signs(qs):
    for q in qs:
        F, F1, F2, v = F_all(I(q))
        q = Fr(q)
        C1, C2, C3 = 1 / q, 2 * q / (1 + 2 * q * q), 2 * (1 + q * q) / (q * (3 + 2 * q * q))
        if not (F.pos() and (1 - F).pos() and F1.pos() and F2.neg()):
            return False
        if not (v.lo > C2 and v.hi < C3 and C3 < C1):
            return False
    return True


# ==================================================================================
# PART C.  He et al. (arXiv:2512.13280) parameters, certified
# ==================================================================================
H = Fr(662607015, 10 ** 42)                 # Planck constant, exact (SI 2019)
KB = Fr(1380649, 10 ** 29)                  # Boltzmann constant, exact (SI 2019)
HBAR = I(H) / (2 * PI)
AMU = I(Fr(166053906610, 10 ** 38), Fr(166053906710, 10 ** 38))     # CODATA 2018 +- 1 sigma
A0 = I(Fr(529177210823, 10 ** 22), Fr(529177210983, 10 ** 22))      # Bohr radius +- 1 sigma
M_ER = I(Fr(1659302831, 10 ** 7), Fr(1659303031, 10 ** 7)) * AMU   # 166Er mass, +-1e-5 u
A_DD = I(65, 66) * A0                     # paper value 65.5 a0, widened to [65, 66] a0
OMEGA_Z = 2 * PI * I(813, 827)            # 2 pi x 820(7) Hz
EPS_DD = Fr(146, 100)


def lz():
    return sqrt_I(HBAR / (M_ER * OMEGA_Z))


def d_param(nbar_um2, theta_deg, l=None):
    l = lz() if l is None else l
    s, c = sincos_deg(theta_deg)
    nbar = Fr(nbar_um2) * 10 ** 12
    return 6 * sqrt_I(2 * PI) * nbar * A_DD * l * c * c


def h_roton(q, d):
    _, F1, _, _ = F_all(I(q))
    return I(q) - d * F1


def certify_root(d, a, b, monotone_sign=+1):
    """q* in [a,b]: h(a)<0<h(b) and h strictly increasing (h' = 1 - d F'' > 0, Lemma F)."""
    ha, hb = h_roton(a, d), h_roton(b, d)
    if monotone_sign > 0:
        return ha.neg() and hb.pos()
    return ha.pos() and hb.neg()


def bisect_root(d, a, b, steps=30):
    a, b = Fr(a), Fr(b)
    for _ in range(steps):
        mid = (a + b) / 2
        hm = h_roton(mid, d)
        if hm.neg():
            a = mid
        elif hm.pos():
            b = mid
        else:
            break
    return a, b


def Phi_on(a, b, pieces=8):
    out = None
    for k in range(pieces):
        lo = Fr(a) + (Fr(b) - Fr(a)) * k / pieces
        hi = Fr(a) + (Fr(b) - Fr(a)) * (k + 1) / pieces
        P = sqrt_I(Phi_sq(I(lo, hi)))
        out = P if out is None else out.hull(P)
    return out


def orient_positive(sin2_theta, q=Fr(1, 4)):
    """Sign of the orientational kernel coefficient 3 sin^2(theta) F(q) (Theorem 4)."""
    F, _, _, _ = F_all(I(q))
    return (3 * I.c(sin2_theta) * F).pos()


def lambda2(T_nK):
    T = Fr(T_nK, 10 ** 9)
    return I(H * H) / (2 * PI * M_ER * KB * T)


def roton_gap(nb, theta_deg, a, b, lhy=True, nsub=6, nq=16):
    """Certified enclosure of min_k nbar r(k) / (hbar omega_z) for the uniform state of the
    quasi-2D eGPE used in Part D (same model and same LHY form as the --egpe float solver).
    Lengths in units of l_z, n = nbar l_z^2, add = a_dd/l_z, a_s = add/eps_dd, X = n add:
        nbar r(q) = q^2/2 + g0 X [ (1/eps + 3cos^2 - 1) - 3 cos^2 F(q) ] + K X^{3/2} add,
        g0 = 2 sqrt(2pi),   q = k_y l_z/sqrt2,   d = 3 g0 X cos^2 (as in d_param),
        K X^{3/2} add = (15/4) c_L n^{3/2},  c_L = (2/5) gamma sqrt(2pi/5) pi^{-5/4},
        gamma = (32/3) 4 pi a_s sqrt(a_s^3/pi) (1 + (3/2) eps^2)  =>
        K = (15/4)(2/5)(128/3) sqrt(pi) (1 + 3 eps^2/2) eps^{-5/2} sqrt(2pi/5) pi^{-5/4}.
    k along y minimizes U(k) at fixed |k|, so this is the global minimum over 2D k.
    d/dq of q^2/2 - d F(q) is the roton function h(q), which is < 0 below and > 0 above the
    certified root interval [a, b] (valid for the whole parameter box), so the minimum over
    q in [0, inf) lies in [a, b].  The box a_dd in [65,66] a0, omega_z in 2pi[813,827] Hz is split
    into nsub x nsub sub-boxes and [a, b] into nq pieces; on a piece [p, p'] the lower bound uses
    p^2/2 and F(p') (F increasing, cos^2 > 0)."""
    s, c = sincos_deg(theta_deg)
    eps = EPS_DD
    g0 = 2 * sqrt_I(2 * PI)
    br0 = 1 / I(eps) + 3 * c * c - 1
    c3 = 3 * c * c
    K = (Fr(15, 4) * Fr(2, 5) * Fr(128, 3) * SQRTPI * (1 + Fr(3, 2) * eps * eps)
         * sqrt_I(2 * PI / 5) / (PI * sqrt_I(SQRTPI)) / (I(eps) * I(eps) * sqrt_I(I(eps))))
    a, b = Fr(a), Fr(b)
    qs = [a + (b - a) * k / nq for k in range(nq + 1)]
    Fp = [F_all(I(q))[0] for q in qs]
    lo_all, hi_all = None, None
    for i in range(nsub):
        add_a0 = I(65 + Fr(i, nsub), 65 + Fr(i + 1, nsub))
        for j in range(nsub):
            w = 2 * PI * I(813 + Fr(14 * j, nsub), 813 + Fr(14 * (j + 1), nsub))
            l = sqrt_I(HBAR / (M_ER * w))
            add = add_a0 * A0 / l
            X = I(Fr(nb) * 10 ** 12) * l * l * add
            L = K * X * sqrt_I(X) * add if lhy else I(0)
            lo_box, hi_box = None, None
            for k in range(nq):
                p, pp = qs[k], qs[k + 1]
                lo = (I(p) * I(p) / 2 + g0 * X * (br0 - c3 * Fp[k + 1]) + L).lo
                hi = (I(pp) * I(pp) / 2 + g0 * X * (br0 - c3 * Fp[k]) + L).hi
                lo_box = lo if lo_box is None else min(lo_box, lo)
                hi_box = hi if hi_box is None else min(hi_box, hi)
            lo_all = lo_box if lo_all is None else min(lo_all, lo_box)
            hi_all = hi_box if hi_all is None else max(hi_all, hi_box)
    return I(lo_all, max(lo_all, hi_all))


# ==================================================================================
# PART D.  Stored output of the exploratory float eGPE solver (theta=70 deg, eps_dd=1.46,
#          omega_z=2pi*820 Hz, nbar=200 um^-2, G l_z = 0.305).  Certified arithmetic only.
# ==================================================================================
NU = ["8.981370520590e-01", "7.325964127156e-01", "5.599556283508e-01", "4.086261278391e-01",
      "2.877965741793e-01", "1.969888178668e-01", "1.316514974855e-01", "8.619065697562e-02",
      "5.540643795587e-02", "3.503115791835e-02", "2.181007920622e-02", "1.338174721046e-02",
      "8.095086080086e-03", "4.828936825034e-03", "2.840141177931e-03", "1.646193194510e-03",
      "9.395052298779e-04", "5.272343934000e-04", "2.903388857518e-04", "1.564140478084e-04",
      "8.205297523206e-05", "4.160582145171e-05", "2.013766037508e-05", "9.085938858519e-06",
      "3.622670657373e-06", "1.075511685827e-06", "-3.578224833456e-09", "-3.794999307237e-07",
      "-4.435404403810e-07", "-3.874153092101e-07", "-2.992865183959e-07", "-2.155825808781e-07",
      "-1.482331516444e-07", "-9.850746576472e-08", "-6.372990281034e-08", "-4.032165718699e-08",
      "-2.502206141929e-08", "-1.525850158531e-08", "-9.153736274134e-09", "-5.405381286500e-09"]
NINV = Fr("15.921239457727")       # <n><1/n> of the stored profile
GL = Fr("0.305")                   # G * l_z of the stored profile
JYY_NUM = Fr("0.5179")             # float finite-difference J_Theta^y / (hbar^2 nbar/m), fixed mu
NBAR_D = 200


def part_D():
    l = lz()
    d = d_param(NBAR_D, 70, l)
    s, c = sincos_deg(70)
    tan2 = (s * s) / (c * c)
    q1 = I(GL) / SQRT2
    tot = I(0)
    for j, nu in enumerate(NU, start=1):
        F, _, _, _ = F_all(q1 * j)
        tot = tot + F * (Fr(nu) * Fr(nu))
    Axx = d * tan2 / (q1 * q1) * tot            # = (d tan^2/(2 q^2)) sum_{j != 0}
    Jphi = sqrt_I(1 / I(NINV))                   # Leggett, in units hbar^2 nbar/m
    Jyy_crit = Jphi * Jphi / Axx                 # J_Theta > J_phi  <=>  J^y > Jphi^2/J^x
    ratio_num = sqrt_I(Axx * JYY_NUM) / Jphi
    return d, Axx, Jphi, Jyy_crit, ratio_num


# ==================================================================================
# PART E.  Single-harmonic model (illustration of where O(C^4) terms matter)
#   Xi(C)^2 = A B / sqrt(1-C^2),  A = tan^2 F C^2/(4 q F'),
#   B = (1 - sqrt(1-C^2))/4 + (q |F''|/F') C^2/8   (d eliminated by the roton condition)
# ==================================================================================
def Xi_model(C, q, tan2):
    C = Fr(C)
    F, F1, F2, v = F_all(I(q))
    A = tan2 * F * C * C / (4 * q * F1)
    r = sqrt_I(1 - C * C)
    B = (1 - r) / 4 + (-(I(q) * F2) / F1) * C * C / 8
    return sqrt_I(A * B / r)


# ==================================================================================
def main():
    print("PC-4493 verifier: BKT coherence loss vs stripe melting (2D tilted-dipole gas)")
    print("arithmetic: exact Fractions + rational intervals, outward rounding 2^-%d" % PREC)
    print("pi in %s (width < 1e-60: %s)" % (fmt(PI, 12), PI.width() < Fr(1, 10 ** 60)))
    print()
    print("== PART A: exact algebra ==")
    for name, (P, Q, Nt, Dt, sg) in COMP.items():
        report("A1 R[%s] has exact form with sign %s on (0,inf)" % (name, "+" if sg > 0 else "-"),
               check_R(P, Q, Nt, Dt, sg))
    report("A1 F'=(1+2q^2)(v-C2), F''=-2q(3+2q^2)(C3-v), F-qF'=2q^3(C1-v)", check_F_derivatives())
    report("A2 bilinear phi-Theta couplings forbidden by T alone", check_decoupled(["T"], need_diagonal=False))
    report("A2 bilinear phi-Theta couplings forbidden by C2y+My alone", check_decoupled(["C2y", "My"]))
    report("A2 full group {C2y,My,T}: stiffness matrix diagonal in (dx phi,dy phi,dx Th,dy Th)",
           check_decoupled(["C2y", "My", "T"]))
    report("A3 c0 != 0 (dipolar stripe, psi>=0): defect lattice is Z^2 (no half defects)",
           check_Z2([0, 1, -1, 2, -2]))
    report("A3 contrast: c0 = 0 (LO/SOC-type stripe) admits (1/2,1/2) composites",
           (Fr(1, 2), Fr(1, 2)) in allowed_defects([1, -1]))
    report("A4 additive defect energies: a composite is relevant only if both elementary are",
           check_elementary_first(E_decoupled))
    report("A5 universal jump: J=2kT/pi <=> K lambda^2 = 4, eta = 1/4", check_universal())
    report("A6 momentum-peak sum rule eta_j = eta_phi + j^2 eta_G", check_sum_rule())
    report("A7 <1/nu>=(1-C^2)^-1/2, f_s=sqrt(1-C^2), <sin^2/nu>=(1-sqrt(1-C^2))/C^2 (to C^26)",
           check_leggett_series())
    report("A8 Landau compression stiffness E''(G*) = A0^2 r''(G*)", check_landau())
    report("A9 orientational stiffness d2E/dalpha2 = 2 c A0^2 (no relaxation term)", check_orientation())
    print()
    print("== PART B: interval facts about F(q) = sqrt(pi) q e^{q^2} erfc(q) ==")
    for q in (Fr(1, 4), Fr(1, 2), Fr(3, 2)):
        ok, enc, Fq = check_F_quadrature(q)
        report("B1 F(%s) series %s inside quadrature %s" % (q, fmt(Fq, 6), fmt(enc, 4)), ok)
    report("B2 0<F<1, F'>0, F''<0 and C2 < v < C3 < C1 at q in {1/100,1/10,1/4,1/2,1,2,4}",
           check_F_signs([Fr(1, 100), Fr(1, 10), Fr(1, 4), Fr(1, 2), Fr(1), Fr(2), Fr(4)]))
    p0 = sqrt_I(Phi_sq(I(Fr(1, 10 ** 4))))
    report("B3 Phi(1e-4) = %s -> 1/sqrt2 = 0.707107 (Phi = 2^-1/2 (1 + 3q/sqrt(pi) + O(q^2)))" % fmt(p0),
           p0.lo > Fr(7071, 10 ** 4) and p0.hi < Fr(7073, 10 ** 4))
    rng = Phi_on(Fr(15, 100), Fr(40, 100), pieces=50)
    report("B4 Phi(q) on q in [0.15,0.40] enclosed in %s" % fmt(rng, 4), rng.lo > Fr(85, 100) and rng.hi < Fr(125, 100))
    print()
    print("== PART C: He et al. parameters (166Er, theta=70 deg, eps_dd=1.46, omega_z=2pi*820(7) Hz) ==")
    l = lz()
    print("l_z [nm]          = %s" % fmt(l * 10 ** 9, 3))
    s70, c70 = sincos_deg(70)
    tan70 = s70 / c70
    print("tan(70 deg)       = %s" % fmt(tan70, 6))
    report("C0 orientational kernel coefficient 3 sin^2(70 deg) F(1/4) > 0", orient_positive(s70 * s70))
    print("tan/(4 sqrt2)     = %s  (lower bound on kappa from Phi >= 1/sqrt2)" % fmt(tan70 / (4 * SQRT2), 4))
    kap = {}
    for nb in (100, 200):
        d = d_param(nb, 70, l)
        a, b = bisect_root(d, Fr(1, 100), Fr(2))
        ok_root = certify_root(d, a, b)
        Ph = Phi_on(a, b, pieces=8)
        kappa = tan70 * Ph / 4
        kap[nb] = (kappa, a, b, d)
        report("C1 nbar=%d um^-2: d=%s, unique roton root q*=%s, G*=%s um^-1"
               % (nb, fmt(d, 5), fmt(I(a, b), 5), fmt(I(a, b) * SQRT2 / (l * 10 ** 6), 4)), ok_root)
        print("      Phi(q*) = %s   kappa = tan(theta) Phi/4 = %s" % (fmt(Ph, 5), fmt(kappa, 5)))
    kappa = kap[100][0]
    # f_s = 0.90 is the SIMULATED Leggett-bound value of He et al. (real-time teGPE ramp, no
    # temperature or noise term, thermal cloud absent; the trapped stripe state is metastable).
    # It is not a measured value and not a finite-temperature value.
    C_fs = sqrt_I(Fr(19, 100))          # single-harmonic contrast with f_s = sqrt(1-C^2) = 0.90
    print("simulated f_s=0.90 (He et al.: T=0 real-time teGPE ramp, metastable trapped stripe; not measured)")
    print("single-harmonic contrast with Leggett f_s=0.90: C = sqrt(0.19) = %s" % fmt(C_fs, 5))
    print("CONDITIONAL ILLUSTRATION (not a certified prediction for the experiment): weak-contrast law")
    print("  of Theorem 7 evaluated at nbar=100 um^-2, as if a continuous stripe branch with contrast C existed")
    print("  there; in this model the uniform state is linearly stable at nbar=100 (see C6)")
    pref = PI * HBAR * HBAR * (Fr(100) * 10 ** 12) / (2 * M_ER * KB) * 10 ** 9   # nK
    rows = []
    for Cv in (Fr(1, 5), Fr(3, 10), None, Fr(6, 10)):
        CC = C_fs if Cv is None else I(Cv)
        Tm = pref * kappa * CC * CC
        Dm = 4 / (kappa * CC * CC)
        rows.append((CC, Tm, Dm))
        print("      C=%s : kappa C^2=%s  T_m^(0)=%s nK  D_m=4/(kappa C^2)=%s"
              % (fmt(CC, 3), fmt(kappa * CC * CC, 4), fmt(Tm, 2), fmt(Dm, 2)))
    lam = lambda2(30)
    D30 = I(Fr(100) * 10 ** 12) * lam
    print("      nbar lambda_T^2 at T=30 nK, nbar=100 um^-2: %s" % fmt(D30, 2))
    gt = sqrt_I(8 * PI) * (A_DD / EPS_DD) / l * (1 + EPS_DD * (3 * c70 * c70 - 1))
    report("C2 effective 2D coupling g~ = sqrt(8pi)(a_s/l_z)(1+eps(3cos^2-1)) = %s > 0" % fmt(gt, 5), gt.pos())
    e121 = exp_point(Fr(121, 10))
    report("C3 Prokof'ev-Svistunov D_c = ln(380/g~) < 12.1 (since 380/g~ < e^12.1)",
           (380 / gt).hi < e121.lo)
    CC, Tm, Dm = rows[2]
    report("C4 [conditional illustration] C=0.436 on a continuous branch: D_m=4/(kappa C^2) = %s > 25 > D_c"
           % fmt(Dm, 2), Dm.lo > 25)
    report("C5 [conditional illustration] same assumption: T_m^(0) = %s nK < 70 nK" % fmt(Tm, 2), Tm.hi < 70)
    gap100 = roton_gap(100, 70, kap[100][1], kap[100][2])
    report("C6 uniform state at nbar=100 um^-2 linearly stable: min_k nbar r(k)/(hbar w_z) = %s > 0"
           % fmt(gap100, 5), gap100.pos())
    print("      -> no stripe branch bifurcates at nbar=100 (roton gap open); Theorem 7 is not applicable")
    print("         there, so C4/C5 are conditional numbers, not certified values for the experiment")
    gapMF = roton_gap(100, 70, kap[100][1], kap[100][2], lhy=False)
    report("C7 same model without LHY (mean field, He et al. Eq. 1): min_k nbar r(k)/(hbar w_z) = %s < 0"
           % fmt(gapMF, 5), gapMF.neg())
    print("      -> mean field alone is roton-unstable at nbar=100 (the 'RI' label of He et al. Fig. 1a);")
    print("         the LHY term reopens the gap in the infinite-system eGPE")
    print()
    print("== PART D: strongly modulated eGPE stripe (nbar=200 um^-2, float data, certified arithmetic) ==")
    d, Axx, Jphi, Jcrit, rnum = part_D()
    print("      d = %s ; q1 = G l/sqrt2 = %s" % (fmt(d, 5), fmt(I(GL) / SQRT2, 5)))
    report("D1 exact orientational stiffness J^x/(hbar^2 nbar/m) = %s > 40" % fmt(Axx, 3), Axx.lo > 40)
    report("D2 Leggett J_phi/(hbar^2 nbar/m) = <n><1/n>^-1/2 = %s < 0.26" % fmt(Jphi, 4), Jphi.hi < Fr(26, 100))
    report("D3 J_Theta > J_phi iff J^y/(hbar^2 nbar/m) > %s ; float value %s exceeds it by > 300x"
           % (fmt(Jcrit, 6), JYY_NUM), JYY_NUM > 300 * Jcrit.hi)
    print("      stiffness ratio J_Theta/J_phi with the float J^y: %s" % fmt(rnum, 2))
    print()
    print("== PART E: single-harmonic model of the general bound (illustration) ==")
    a, b = kap[100][1], kap[100][2]
    tan2 = tan70 * tan70
    qm = (a + b) / 2
    x90 = Xi_model(Fr(9, 10), qm, tan2)
    x95 = Xi_model(Fr(95, 100), qm, tan2)
    report("E1 model Xi(0.90) = %s < 1 < Xi(0.95) = %s" % (fmt(x90, 4), fmt(x95, 4)), x90.hi < 1 < x95.lo)
    print()
    print("== NEGATIVE CONTROLS (each mutated claim must FAIL) ==")
    muts = [
        ("N1 wrong comparison function C3 = 2(1+q^2)/(q(3+q^2))",
         lambda: check_R([2, 0, 2], [0, 3, 0, 1], [-6], pmul([0, 0, 1], pmul([3, 0, 2], [3, 0, 2])), -1)),
        ("N2 wrong F'' claim 2q(3+q^2)v - 4(1+q^2)",
         lambda: check_F_derivatives({(1, 1): 6, (3, 1): 2, (0, 0): -4, (2, 0): -4})),
        ("N3 drop T and My (keep C2y only): decoupling", lambda: check_decoupled(["C2y"])),
        ("N4 LO/SOC-type stripe c0=0: Z^2 defect lattice", lambda: check_Z2([1, -1])),
        ("N5 bilinear cross stiffness: elementary defects unbind first",
         lambda: check_elementary_first(E_coupled)),
        ("N6 wrong universal jump J = kT/pi", lambda: check_universal(Fr(1))),
        ("N7 nonzero phi-Theta cross covariance: sum rule", lambda: check_sum_rule(Fr(1, 50))),
        ("N8 Leggett f_s = 1 - C^2/2 (exact only to O(C^2))",
         lambda: check_leggett_series([Fr(1), Fr(-1, 2)] + [Fr(0)] * 12)),
        ("N9 Landau stiffness with factor 1/2", lambda: check_landau(Fr(1, 2))),
        ("N10 orientational stiffness with factor 1 (d2 sin^2/da2 = 1)", lambda: check_orientation(Fr(1))),
        ("N11 F without e^{q^2} against quadrature", lambda: check_F_quadrature(Fr(1, 2), use_wrong=True)[0]),
        ("N12 roton root claimed in [0.30,0.40] (nbar=100)",
         lambda: certify_root(kap[100][3], Fr(30, 100), Fr(40, 100))),
        ("N13 untilted dipoles theta=0: positive orientational stiffness",
         lambda: orient_positive(Fr(0))),   # sin^2(0) = 0 exactly -> J^x = 0
        ("N14 roton gap at nbar=100 without the LHY term: uniform state stable",
         lambda: roton_gap(100, 70, kap[100][1], kap[100][2], lhy=False).pos()),
    ]
    neg_ok = True
    nfail = 0
    for tag, fn in muts:
        try:
            r = bool(fn())
        except Exception:
            r = False
        print("[%s] %s" % ("correctly FAILED" if not r else "WRONGLY PASSED", tag))
        neg_ok = neg_ok and (not r)
        nfail += (not r)
    print()
    npass = sum(1 for _, ok in RESULTS if ok)
    print("checks passed: %d/%d ; negative controls failing as required: %d/%d"
          % (npass, len(RESULTS), nfail, len(muts)))
    if npass == len(RESULTS) and neg_ok:
        print("ALL CHECKS PASSED")
        return 0
    print("SOME CHECKS FAILED")
    return 1


# ==================================================================================
# Optional float eGPE solver (exploratory; NOT used in the certified run)
# ==================================================================================
def egpe_float():
    import math
    import cmath
    a0 = 5.29177210903e-11
    u = 1.66053906660e-27
    hbar = 6.62607015e-34 / (2 * math.pi)
    m = 165.9302931 * u

    def params(theta_deg, eps, wz_hz, n2d_um2, add_a0=65.5):
        l = math.sqrt(hbar / (m * 2 * math.pi * wz_hz))
        add = add_a0 * a0 / l
        as_ = add / eps
        gam = (32 / 3) * (4 * math.pi * as_) * math.sqrt(as_ ** 3 / math.pi) * (1 + 1.5 * eps ** 2)
        return dict(l=l, add=add, as_=as_, th=math.radians(theta_deg), n=n2d_um2 * 1e12 * l * l,
                    gs=2 * math.sqrt(2 * math.pi) * as_, gdd=2 * math.sqrt(2 * math.pi) * add,
                    cL=0.4 * gam * math.sqrt(2 * math.pi / 5) * math.pi ** (-1.25))

    def Fq(q):
        return math.sqrt(math.pi) * q * math.exp(q * q) * math.erfc(q) if q < 20 else 1 - 0.5 / q ** 2

    def Uy(k, P):
        c2 = math.cos(P['th']) ** 2
        return P['gs'] + P['gdd'] * (3 * c2 - 1) - 3 * P['gdd'] * Fq(k / math.sqrt(2)) * c2

    def fft(a):
        n = len(a)
        if n == 1:
            return a[:]
        ev, od = fft(a[0::2]), fft(a[1::2])
        out = [0] * n
        for k in range(n // 2):
            t = cmath.exp(-2j * math.pi * k / n) * od[k]
            out[k], out[k + n // 2] = ev[k] + t, ev[k] - t
        return out

    def ifft(a):
        r = fft([x.conjugate() for x in a])
        return [x.conjugate() / len(a) for x in r]

    def energy(P, G, psi):
        N = len(psi)
        ks = [(j if j <= N // 2 else j - N) * G for j in range(N)]
        pk = fft([complex(p) for p in psi])
        kin = 0.5 * sum(ks[j] ** 2 * abs(pk[j]) ** 2 for j in range(N)) / N ** 2
        dens = [p * p for p in psi]
        rho = [x / N for x in fft([complex(x) for x in dens])]
        inter = 0.5 * sum(Uy(abs(ks[j]), P) * abs(rho[j]) ** 2 for j in range(N))
        return kin + inter + sum(P['cL'] * x ** 2.5 for x in dens) / N, rho, dens

    def solve(P, G, N=128, iters=6000, tau=0.3, amp=0.9):
        n = P['n']
        ks = [(j if j <= N // 2 else j - N) * G for j in range(N)]
        U = [Uy(abs(k), P) for k in ks]
        psi = [math.sqrt(n) * (1 + amp * math.cos(2 * math.pi * i / N)) for i in range(N)]
        for it in range(iters):
            dens = [p * p for p in psi]
            dk = fft([complex(x) for x in dens])
            V = [x.real for x in ifft([dk[j] * U[j] for j in range(N)])]
            W = [(V[i] + 2.5 * P['cL'] * dens[i] ** 1.5) * psi[i] for i in range(N)]
            pk, wk = fft([complex(p) for p in psi]), fft([complex(w) for w in W])
            psi = [x.real for x in ifft([(pk[j] - tau * wk[j]) / (1 + tau * 0.5 * ks[j] ** 2) for j in range(N)])]
            s = math.sqrt(n / (sum(p * p for p in psi) / N))
            psi = [p * s for p in psi]
        E, rho, dens = energy(P, G, psi)
        return E, rho, dens

    P = params(70, 1.46, 820, 200)
    E, rho, dens = solve(P, 0.305)
    n = P['n']
    print("float eGPE: n l^2=%.6f  C=%.6f  <n><1/n>=%.9f" % (
        n, (max(dens) - min(dens)) / (max(dens) + min(dens)), n * sum(1 / x for x in dens) / len(dens)))
    print("nu_j:", ["%.6e" % (rho[j].real / n) for j in range(1, 13)])
    # J^y at fixed mu from E(n,G) finite differences
    Gs = [0.295, 0.305, 0.315]
    tab = {}
    for f in (0.98, 1.0, 1.02):
        Pf = params(70, 1.46, 820, 200 * f)
        tab[f] = (Pf['n'], [solve(Pf, G)[0] for G in Gs])
    h = 0.01
    E0 = tab[1.0][1]
    fGG = (E0[2] - 2 * E0[1] + E0[0]) / h ** 2
    dn = tab[1.02][0] - tab[1.0][0]
    fGn = ((tab[1.02][1][2] - tab[1.02][1][0]) - (tab[0.98][1][2] - tab[0.98][1][0])) / (2 * h * 2 * dn)
    fnn = (tab[1.02][1][1] - 2 * E0[1] + tab[0.98][1][1]) / dn ** 2
    print("J^y/(hbar^2 nbar/m) fixed n: %.4f ; fixed mu: %.4f" % (fGG / n, (fGG - fGn ** 2 / fnn) / n))
    # Revision 2: search for a stationary stripe at nbar = 100 um^-2 (the He et al. reference density).
    # Strong seeds (amp 0.9, C ~ 0.99) at G l_z in [0.20, 0.40] and a weak seed (amp 0.22, C ~ 0.44)
    # at the roton G* l_z ~ 0.27 all relax to the uniform state (C -> 0, E -> E_uniform).
    P = params(70, 1.46, 820, 100)
    n = P['n']
    Eu = 0.5 * Uy(0, P) * n * n + P['cL'] * n ** 2.5
    print("nbar=100 um^-2: uniform E/area = %.9f" % Eu)
    for G, amp in ((0.20, 0.9), (0.25, 0.9), (0.30, 0.9), (0.35, 0.9), (0.40, 0.9), (0.27, 0.22)):
        E, rho, dens = solve(P, G, amp=amp)
        print("  seed amp=%.2f G l_z=%.2f -> C=%.4f  E-E_uniform=%.2e"
              % (amp, G, (max(dens) - min(dens)) / (max(dens) + min(dens)), E - Eu))


if __name__ == "__main__":
    if "--egpe" in sys.argv[1:]:
        egpe_float()
        sys.exit(0)
    sys.exit(main())
