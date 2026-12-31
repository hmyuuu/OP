#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_all.py  --  PC-4013 (PC-004013) partial result:
"Controlled atomic parity-violation amplitudes in neutral samarium".

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

What this script does
---------------------
It checks every exact statement and every quoted number in proof.md.
  * Standard library only.  No network.  Single thread.  Deterministic output.
  * Exact arithmetic: fractions.Fraction, plus an exact field of complex
    surds  Q(i, sqrt(2), sqrt(3), ...)  for all angular-momentum algebra.
  * Every physical number is propagated as a rational interval [lo, hi]
    with outward rounding (square roots and cube roots are bracketed by
    integer roots), so the printed bounds are rigorous for the stated inputs.
  * Section N runs deliberate mutations ("negative controls").  Each one
    must make its target check FAIL.

Run:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
Exit status 0 only if all positive checks pass and all negative controls fail.
"""
import sys
from fractions import Fraction as Fr
from math import gcd, isqrt, factorial

# ---------------------------------------------------------------------------
# 0. Exact complex-surd field.  An element is a finite sum
#        sum_k  c_k * sqrt(m_k) * i^(e_k),   c_k rational, m_k squarefree, e_k in {0,1}.
#    The numbers sqrt(m) for distinct squarefree m are linearly independent
#    over Q, so this representation is canonical and "== 0" is exact.
# ---------------------------------------------------------------------------


def _sqf(n):
    """n > 0 -> (g, m) with n = g*g*m and m squarefree."""
    g, m, d = 1, 1, 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            g *= d ** (e // 2)
            if e % 2:
                m *= d
        d += 1
    return g, m * n


class S:
    __slots__ = ("t",)

    def __init__(self, t=None):
        self.t = {} if t is None else {k: v for k, v in t.items() if v != 0}

    @staticmethod
    def r(x):
        if isinstance(x, float):
            raise TypeError("floats are not allowed in exact arithmetic")
        x = Fr(x)
        return S({(1, 0): x}) if x else S()

    @staticmethod
    def i(x=1):
        x = Fr(x)
        return S({(1, 1): x}) if x else S()

    @staticmethod
    def sqrt(x):
        x = Fr(x)
        if x < 0:
            raise ValueError("sqrt of negative rational")
        if x == 0:
            return S()
        g, m = _sqf(x.numerator * x.denominator)
        return S({(m, 0): Fr(g, x.denominator)})

    def __add__(a, b):
        b = _S(b)
        t = dict(a.t)
        for k, v in b.t.items():
            t[k] = t.get(k, 0) + v
        return S(t)

    __radd__ = __add__

    def __neg__(a):
        return S({k: -v for k, v in a.t.items()})

    def __sub__(a, b):
        return a + (-_S(b))

    def __rsub__(a, b):
        return _S(b) + (-a)

    def __mul__(a, b):
        b = _S(b)
        t = {}
        for (m1, i1), c1 in a.t.items():
            for (m2, i2), c2 in b.t.items():
                g = gcd(m1, m2)
                m = (m1 // g) * (m2 // g)
                c = c1 * c2 * g
                e = i1 + i2
                if e == 2:
                    c, e = -c, 0
                t[(m, e)] = t.get((m, e), 0) + c
        return S(t)

    __rmul__ = __mul__

    def __truediv__(a, x):
        x = Fr(x)
        return S({k: v / x for k, v in a.t.items()})

    def conj(a):
        return S({(m, e): (-v if e else v) for (m, e), v in a.t.items()})

    def iszero(a):
        return not a.t

    def __eq__(a, b):
        return (a - _S(b)).iszero()

    def __hash__(a):
        return hash(tuple(sorted(a.t.items())))

    def is_rational(a):
        return all(k == (1, 0) for k in a.t)

    def rat(a):
        assert a.is_rational()
        return a.t.get((1, 0), Fr(0))

    def __repr__(a):
        if not a.t:
            return "0"
        parts = []
        for (m, e), c in sorted(a.t.items()):
            s = str(c)
            if m != 1:
                s += "*sqrt(%d)" % m
            if e:
                s += "*i"
            parts.append(s)
        return " + ".join(parts)


def _S(x):
    if isinstance(x, float):
        raise TypeError("floats are not allowed in exact arithmetic")
    return x if isinstance(x, S) else S.r(x)


def s_ratio(a, b):
    """Return rational q with a == q*b, or None if no such rational exists."""
    if b.iszero():
        return None
    (k0, v0) = next(iter(sorted(b.t.items())))
    if k0 not in a.t:
        return None if not a.iszero() else Fr(0)
    q = a.t[k0] / v0
    return q if (a - b * q).iszero() else None


# ---------------------------------------------------------------------------
# 0b. Rational interval arithmetic with outward rounding.
# ---------------------------------------------------------------------------
class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = Fr(lo)
        self.hi = Fr(lo if hi is None else hi)
        assert self.lo <= self.hi, (self.lo, self.hi)

    def __add__(a, b):
        b = _I(b)
        return Iv(a.lo + b.lo, a.hi + b.hi)

    __radd__ = __add__

    def __neg__(a):
        return Iv(-a.hi, -a.lo)

    def __sub__(a, b):
        return a + (-_I(b))

    def __rsub__(a, b):
        return _I(b) + (-a)

    def __mul__(a, b):
        b = _I(b)
        p = [a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi]
        return Iv(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(a, b):
        b = _I(b)
        assert b.lo > 0 or b.hi < 0, "division by interval containing 0"
        return a * Iv(1 / b.hi, 1 / b.lo) if b.lo > 0 else a * Iv(1 / b.hi, 1 / b.lo)

    def __rtruediv__(a, b):
        return _I(b) / a

    def absv(a):
        if a.lo >= 0:
            return Iv(a.lo, a.hi)
        if a.hi <= 0:
            return Iv(-a.hi, -a.lo)
        return Iv(0, max(-a.lo, a.hi))

    def hull(a, b):
        b = _I(b)
        return Iv(min(a.lo, b.lo), max(a.hi, b.hi))

    def contains(a, x):
        return a.lo <= Fr(x) <= a.hi


def _I(x):
    return x if isinstance(x, Iv) else Iv(x)


_SC = 10 ** 20


def isqrt_iv(x):
    x = _I(x)
    assert x.lo >= 0
    lo = Fr(isqrt((x.lo * _SC * _SC).numerator // (x.lo * _SC * _SC).denominator), _SC)
    n_hi = x.hi * _SC * _SC
    hi = Fr(isqrt(-(-n_hi.numerator // n_hi.denominator)) + 1, _SC)
    return Iv(lo, hi)


def _iroot(n, k):
    """floor(n**(1/k)) for integer n >= 0."""
    if n < 2:
        return n
    lo, hi = 0, 1
    while hi ** k <= n:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** k <= n:
            lo = mid
        else:
            hi = mid
    return lo


def root_iv(x, k):
    x = _I(x)
    assert x.lo >= 0
    sc = 10 ** 15
    nlo = x.lo * sc ** k
    nhi = x.hi * sc ** k
    lo = Fr(_iroot(nlo.numerator // nlo.denominator, k), sc)
    hi = Fr(_iroot(-(-nhi.numerator // nhi.denominator), k) + 1, sc)
    return Iv(lo, hi)


# ---------------------------------------------------------------------------
# 0c. Deterministic decimal formatting of exact rationals (outward for intervals).
# ---------------------------------------------------------------------------
def _exp10(x):
    x = abs(Fr(x))
    e = len(str(x.numerator)) - len(str(x.denominator))
    while x >= Fr(10) ** (e + 1):
        e += 1
    while x < Fr(10) ** e:
        e -= 1
    return e


def sci(x, sig=4, mode="round"):
    x = Fr(x)
    if x == 0:
        return "0"
    neg = x < 0
    ax = -x if neg else x
    e = _exp10(ax)
    mant = ax / Fr(10) ** e * 10 ** (sig - 1)
    if mode == "round":
        mi = round(mant)
    else:
        up = (mode == "up") != neg   # outward rounding of a signed value
        mi = -(-mant.numerator // mant.denominator) if up else mant.numerator // mant.denominator
    if mi >= 10 ** sig:
        mi //= 10
        e += 1
    s = str(mi)
    s = s[0] + ("." + s[1:] if len(s) > 1 else "")
    return ("-" if neg else "") + s + "e%+03d" % e


def fx(x, nd=2):
    """fixed-point string of a rational, rounded half-even at nd decimals."""
    x = Fr(x)
    q = round(x * 10 ** nd)
    sgn = "-" if q < 0 else ""
    q = abs(q)
    s = str(q).rjust(nd + 1, "0")
    return sgn + (s[:-nd] + "." + s[-nd:] if nd else s)


def ivs(v, sig=4):
    return "[%s, %s]" % (sci(v.lo, sig, "down"), sci(v.hi, sig, "up"))


# ---------------------------------------------------------------------------
# 0d. Exact Wigner symbols (all angular momenta given DOUBLED, as ints).
# ---------------------------------------------------------------------------
def ph(n):
    """(-1)**n as an exact int for any integer n (also negative)."""
    return -1 if n % 2 else 1


def _f2(n2):
    assert n2 % 2 == 0 and n2 >= 0, n2
    return factorial(n2 // 2)


def threej(j1, j2, j3, m1, m2, m3):
    if m1 + m2 + m3 != 0 or (j1 + j2 + j3) % 2:
        return S()
    if j3 > j1 + j2 or j3 < abs(j1 - j2):
        return S()
    if abs(m1) > j1 or abs(m2) > j2 or abs(m3) > j3:
        return S()
    if (j1 - m1) % 2 or (j2 - m2) % 2 or (j3 - m3) % 2:
        return S()
    pre = Fr(_f2(j1 + j2 - j3) * _f2(j1 - j2 + j3) * _f2(-j1 + j2 + j3), _f2(j1 + j2 + j3 + 2))
    pre *= _f2(j1 + m1) * _f2(j1 - m1) * _f2(j2 + m2) * _f2(j2 - m2) * _f2(j3 + m3) * _f2(j3 - m3)
    a1 = (j3 - j2 + m1) // 2
    a2 = (j3 - j1 - m2) // 2
    b1 = (j1 + j2 - j3) // 2
    b2 = (j1 - m1) // 2
    b3 = (j2 + m2) // 2
    tot = Fr(0)
    for k in range(max(0, -a1, -a2), min(b1, b2, b3) + 1):
        tot += Fr(ph(k), factorial(k) * factorial(a1 + k) * factorial(a2 + k)
                  * factorial(b1 - k) * factorial(b2 - k) * factorial(b3 - k))
    sign = ph((j1 - j2 - m3) // 2)
    return S.sqrt(pre) * (sign * tot)


def _tri(a, b, c):
    return (a + b + c) % 2 == 0 and abs(a - b) <= c <= a + b


def _delta(a, b, c):
    return Fr(_f2(a + b - c) * _f2(a - b + c) * _f2(-a + b + c), _f2(a + b + c + 2))


def sixj(j1, j2, j3, j4, j5, j6):
    if not (_tri(j1, j2, j3) and _tri(j1, j5, j6) and _tri(j4, j2, j6) and _tri(j4, j5, j3)):
        return S()
    pre = _delta(j1, j2, j3) * _delta(j1, j5, j6) * _delta(j4, j2, j6) * _delta(j4, j5, j3)
    a = [(j1 + j2 + j3) // 2, (j1 + j5 + j6) // 2, (j4 + j2 + j6) // 2, (j4 + j5 + j3) // 2]
    b = [(j1 + j2 + j4 + j5) // 2, (j2 + j3 + j5 + j6) // 2, (j3 + j1 + j6 + j4) // 2]
    tot = Fr(0)
    for t in range(max(a), min(b) + 1):
        den = 1
        for x in a:
            den *= factorial(t - x)
        for y in b:
            den *= factorial(y - t)
        tot += Fr(ph(t) * factorial(t + 1), den)
    return S.sqrt(pre) * tot


def cg(j1, m1, j2, m2, J, M):
    return threej(j1, j2, J, m1, m2, -M) * (S.sqrt(J + 1) * (ph((j1 - j2 + M) // 2)))


# ---------------------------------------------------------------------------
# 0e. Small exact matrix toolkit (lists of lists of S).
# ---------------------------------------------------------------------------
def mzero(n, m=None):
    return [[S() for _ in range(n if m is None else m)] for _ in range(n)]


def mid(n):
    A = mzero(n)
    for k in range(n):
        A[k][k] = S.r(1)
    return A


def mm(A, B):
    n, k, m = len(A), len(B), len(B[0])
    C = mzero(n, m)
    for i in range(n):
        Ai = A[i]
        for l in range(k):
            a = Ai[l]
            if a.iszero():
                continue
            Bl = B[l]
            Ci = C[i]
            for j in range(m):
                if not Bl[j].iszero():
                    Ci[j] = Ci[j] + a * Bl[j]
    return C


def madd(*Ms):
    n, m = len(Ms[0]), len(Ms[0][0])
    C = mzero(n, m)
    for M in Ms:
        for i in range(n):
            for j in range(m):
                if not M[i][j].iszero():
                    C[i][j] = C[i][j] + M[i][j]
    return C


def msc(c, A):
    c = _S(c)
    return [[c * x for x in row] for row in A]


def dag(A):
    return [[A[j][i].conj() for j in range(len(A))] for i in range(len(A[0]))]


def mtr(A):
    t = S()
    for k in range(len(A)):
        t = t + A[k][k]
    return t


def meq(A, B):
    return all((A[i][j] - B[i][j]).iszero() for i in range(len(A)) for j in range(len(A[0])))


def mzero_q(A):
    return all(x.iszero() for row in A for x in row)


def spin_mats(j2):
    """Angular-momentum matrices for spin j = j2/2; basis M = j, j-1, ..., -j."""
    Ms = list(range(j2, -j2 - 1, -2))
    n = len(Ms)
    Jz, Jp, Jm = mzero(n), mzero(n), mzero(n)
    for a, M in enumerate(Ms):
        Jz[a][a] = S.r(Fr(M, 2))
    for a, M in enumerate(Ms):         # J+ |M> = sqrt(j(j+1)-M(M+1)) |M+1>
        if M + 2 <= j2:
            b = Ms.index(M + 2)
            Jp[b][a] = S.sqrt(Fr(j2 * (j2 + 2), 4) - Fr(M * (M + 2), 4))
    for a, M in enumerate(Ms):
        if M - 2 >= -j2:
            b = Ms.index(M - 2)
            Jm[b][a] = S.sqrt(Fr(j2 * (j2 + 2), 4) - Fr(M * (M - 2), 4))
    half = Fr(1, 2)
    Jx = msc(half, madd(Jp, Jm))
    Jy = msc(S.i(Fr(-1, 2)), madd(Jp, msc(-1, Jm)))      # (J+ - J-)/(2i)
    sph = {+2: msc(-S.sqrt(Fr(1, 2)), Jp), 0: Jz, -2: msc(S.sqrt(Fr(1, 2)), Jm)}   # q doubled
    return {"x": Jx, "y": Jy, "z": Jz, "+": Jp, "-": Jm, "sph": sph, "Ms": Ms}


def vdot_op(v, J):
    """v . J for a (complex-surd) 3-vector v and spin matrices J."""
    return madd(msc(v[0], J["x"]), msc(v[1], J["y"]), msc(v[2], J["z"]))


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vconj(a):
    return [x.conj() for x in a]


# ---------------------------------------------------------------------------
# bookkeeping
# ---------------------------------------------------------------------------
RESULTS = []
OUT = []


def say(s=""):
    OUT.append(s)


def check(name, ok):
    RESULTS.append((name, bool(ok)))
    say("  [%s] %s" % ("PASS" if ok else "FAIL", name))
    return bool(ok)


# ===========================================================================
# INPUT DATA (each line carries its public source; see README.md)
# ===========================================================================
D = {}
# --- Sm I level energies, cm^-1 (NIST ASD, Sm I; 5D0 from arXiv:2605.22318) ---
D["E7F"] = {0: Fr("0.00"), 1: Fr("292.58"), 2: Fr("811.92"), 3: Fr("1489.55"),
            4: Fr("2273.09"), 5: Fr("3125.46"), 6: Fr("4020.66")}
D["E5D"] = {0: Fr("14564.90"), 1: Fr("15914.55"), 2: Fr("17864.29"), 3: Fr("20195.76")}
D["E5D0_unc"] = Fr("0.02")
# odd-parity J=1 levels used as NSD intermediates (NIST ASD); order as in arXiv:2605.22318 Table 2
D["oddJ1"] = [("9G1o", Fr("13999.50")), ("9F1o", Fr("14863.85")), ("7G1o", Fr("15650.55")),
              ("5D1o", Fr("16112.33")), ("7D1o", Fr("16690.76"))]
# CI energies of arXiv:2605.22318 Table 2, column [9spdfg]
D["CI_5D0"] = Fr(15848)
D["CI_oddJ1"] = [Fr(11789), Fr(12751), Fr(13485), Fr(13961), Fr(14386)]
# --- optical rotation, Lucas et al. PRA 58, 3457 (1998): R = Im(E1_PV/M1), units 1e-8 ---
D["R"] = {662: (Fr("2.1"), Fr("1.8")), 628: (Fr(-7), Fr(16)), 611: (Fr(-6), Fr(8)),
          569: (Fr(-17), Fr(30)), 558: (Fr(-6), Fr(12))}
# --- |M1| reduced matrix elements, Bohr magnetons ---
D["M1_662"] = Iv(Fr("0.47"))                          # Lucas et al. (quoted in arXiv:2612.05092)
D["M1_628"] = Iv(Fr("0.13"), Fr("0.160"))             # arXiv:2605.22318 Table 3 (two values)
D["M1_701"] = Iv(Fr("0.27"), Fr("0.325"))             # arXiv:2605.22318 Table 3 (two values)
# --- nuclear data (IAEA nuclear-moments database, recommended) ---
D["I2"] = 7                                            # I = 7/2 for 147Sm and 149Sm
D["mu147"] = Iv(Fr("-0.8104"), Fr("-0.8076"))         # -0.8090(14) mu_N
D["mu149"] = Iv(Fr("-0.6688"), Fr("-0.6666"))         # -0.6677(11) mu_N
D["rrms147"] = Fr("4.9892")                            # fm, Angeli-Marinova (via arXiv:2605.22318)
D["rrms149"] = Fr("5.0134")
# --- hyperfine: A(4f6 6s2 7F1) of 147Sm, Childs & Goodman PRA 6, 2011 (1972) ---
D["A1_147"] = Fr("-33.493")                            # MHz
# --- E1 oscillator strengths 7F0 -> odd J=1 (Komarovskii 1970 / Blagoev 1977 via arXiv:1509.04422) ---
D["f_9G1"] = Fr("12.5e-4")
D["f_9F1"] = Fr("28.2e-4")
# --- NSD reduced amplitude of arXiv:2605.22318 Eq.(2)/(24) and its Table 4 spread (units i*kappa*e*a0) ---
D["NSD_red"] = Fr("3e-13")
D["NSD_spread"] = Iv(Fr("2.25e-14"), Fr("3e-13"))
# --- arXiv:2605.22318v3 (8 Sep 2026), Methods Sec. .3: close-level hfs x NSI estimate (not in v2) ---
D["v3_C_per_mu"] = Iv(Fr("1.015e-4"), Fr("1.025e-4"))  # |C| = 1.02e-4 |mu|, Eq.(46) (rounding bracket)
D["v3_dPV_7F0_5D1"] = Fr("9.30e-13")                     # <7F0|d_PV,z|5D1>, units (-Q_W/N) i e a0, Eq.(52)
D["v3_QWN"] = Fr("0.93")                                 # (-Q_W/N) used in v3, text after Eq.(56)
D["v3_dkappa_close"] = Fr("0.004")                       # effective delta kappa_hfs from Eqs.(47),(55)
D["v3_kappa"] = Fr("0.08")                               # kappa ~ 0.08, text after Eq.(56)
# --- electroweak couplings (PDG SM values) and natural Sm composition (IUPAC) ---
D["C1u"], D["C1d"] = Fr("-0.1887"), Fr("0.3419")
D["abund"] = {144: Fr("0.0307"), 147: Fr("0.1499"), 148: Fr("0.1124"), 149: Fr("0.1382"),
              150: Fr("0.0738"), 152: Fr("0.2675"), 154: Fr("0.2275")}
# --- constants (CODATA 2018/2022 exact decimal values) ---
C = {}
C["alpha"] = 1 / Fr("137.035999177")
C["MHz_per_cm"] = Fr("29979.2458")
C["muB_cm_per_T"] = Fr("0.46686447783")
C["gs"] = Fr("2.00231930436")
C["Eh_cm"] = Fr("219474.6313632")
C["muB_SI"] = Fr("9.2740100783e-24")
C["muN_SI"] = Fr("5.0507837461e-27")
C["h_SI"] = Fr("6.62607015e-34")
C["a0_SI"] = Fr("5.29177210903e-11")
C["mu0_4pi"] = Fr("1.00000000055e-7")


def QW(Z, N):
    return -2 * (Z * (2 * D["C1u"] + D["C1d"]) + N * (D["C1u"] + 2 * D["C1d"]))


# ===========================================================================
# SECTION A.  Assignment of the five optical-rotation lines
# ===========================================================================
def edlen_n(sigma_cm):
    """Edlen (1966) refractive index of standard air; sigma in cm^-1 (vacuum)."""
    s2 = (Fr(sigma_cm) / 10000) ** 2          # (um^-1)^2
    return 1 + Fr(1, 10 ** 8) * (Fr("8342.13") + Fr("2406030") / (130 - s2) + Fr("15997") / (Fr("38.9") - s2))


def line_table(E7F, E5D):
    rows = []
    for J in sorted(E7F):
        for Jp in sorted(E5D):
            if abs(J - Jp) > 1 or (J == 0 and Jp == 0):
                continue
            sig = E5D[Jp] - E7F[J]
            lvac = Fr(10 ** 7) / sig
            lair = lvac / edlen_n(sig)
            rows.append((J, Jp, sig, lvac, lair))
    return rows


def assign_lines(E7F, E5D):
    rows = line_table(E7F, E5D)
    out = {}
    for lam in (662, 628, 611, 569, 558):
        near = sorted(rows, key=lambda r: abs(r[4] - lam))
        out[lam] = (near[0], near[1])
    return out


EXPECTED_ASSIGN = {662: (2, 1), 628: (0, 1), 611: (3, 2), 569: (1, 2), 558: (4, 3)}


def check_assignment(E7F, E5D, expected):
    a = assign_lines(E7F, E5D)
    ok = True
    for lam, (best, second) in a.items():
        ok &= (best[0], best[1]) == expected[lam]
        ok &= abs(best[4] - lam) < Fr(1, 2)          # within 0.5 nm
        ok &= abs(second[4] - lam) > 5               # next candidate > 5 nm away
    return ok


def section_A():
    say("=" * 78)
    say("SECTION A. Assignment of the five measured optical-rotation lines")
    say("=" * 78)
    say("  all M1-allowed 4f6 6s2 7F_J -> 5D_J' pairs (|dJ|<=1, not 0-0):")
    say("    J -> J'   sigma/cm^-1    lambda_vac/nm   lambda_air/nm")
    for (J, Jp, sig, lv, la) in line_table(D["E7F"], D["E5D"]):
        say("    %d -> %d   %11s   %13s   %13s" % (J, Jp, fx(sig, 2), fx(lv, 3), fx(la, 3)))
    a = assign_lines(D["E7F"], D["E5D"])
    say("  nearest pair for each measured wavelength (Lucas et al. 1998):")
    for lam, (best, second) in a.items():
        say("    %d nm : 7F%d -> 5D%d  (air %s nm; next candidate %s nm away)"
            % (lam, best[0], best[1], fx(best[4], 2), fx(abs(second[4] - lam), 1)))
    check("A1 five lines = 7F2-5D1, 7F0-5D1, 7F3-5D2, 7F1-5D2, 7F4-5D3 (unique, <0.5 nm)",
          check_assignment(D["E7F"], D["E5D"], EXPECTED_ASSIGN))
    shared = {1: [662, 628], 2: [611, 569], 3: [558]}
    ok = all(EXPECTED_ASSIGN[l][1] == Jp for Jp, ls in shared.items() for l in ls)
    check("A2 upper levels: 662 & 628 share 5D1; 611 & 569 share 5D2; all |dJ| = 1", ok and
          all(abs(EXPECTED_ASSIGN[l][0] - EXPECTED_ASSIGN[l][1]) == 1 for l in EXPECTED_ASSIGN))
    s701 = D["E5D"][0] - D["E7F"][1]
    check("A3 7F1 -> 5D0 at 14272.32 cm^-1 (701 nm) consistent with arXiv:2605.22318",
          s701 == Fr("14272.32"))


# ===========================================================================
# SECTION B.  J=0 -> J=0 (7F0 -> 5D0) in 147,149Sm: exact operator structure
# ===========================================================================
def section_B():
    say("=" * 78)
    say("SECTION B. Exact structure of the 7F0 -> 5D0 amplitude (I = 7/2)")
    say("=" * 78)
    I2 = D["I2"]
    I = Fr(I2, 2)
    # B1: reduced matrix element of I in the Edmonds convention
    J = spin_mats(I2)
    red = S.sqrt(I * (I + 1) * (2 * I + 1))
    ok = True
    for q2 in (2, 0, -2):
        for a, Mp in enumerate(J["Ms"]):
            for b, M in enumerate(J["Ms"]):
                lhs = J["sph"][q2][a][b]
                rhs = threej(I2, 2, I2, -Mp, q2, M) * red * (ph((I2 - Mp) // 2))
                ok &= (lhs - rhs).iszero()
    check("B1 <I M'|I_q|I M> = (-1)^(I-M') (I 1 I;-M' q M) sqrt(I(I+1)(2I+1)) for all M,M',q", ok)
    # B2: commutation relations (sanity of the exact spin matrices)
    comm = madd(mm(J["x"], J["y"]), msc(-1, mm(J["y"], J["x"])))
    check("B2 [I_x, I_y] = i I_z exactly (I = 7/2)", meq(comm, msc(S.i(1), J["z"])))
    # B3: the 6j factor of arXiv:2605.22318 Eq.(21)/(22)
    s6 = sixj(2, 0, 2, I2, I2, I2)
    pref = S.sqrt(I * (I + 1) * (2 * I + 1) ** 3) * s6 * s6
    ok3 = (s6 * s6).rat() == Fr(1, 3 * (2 * I + 1))
    ok3 &= (pref - S.sqrt(I * (I + 1) * (2 * I + 1)) / 3).iszero()
    ok3 &= (pref - S.sqrt(14)).iszero()
    check("B3 {1 0 1; I I I}^2 = 1/(3(2I+1)); Eq.(21) prefactor (1/3)sqrt(I(I+1)(2I+1)) = sqrt(14)", ok3)
    say("     6j{1 0 1;7/2 7/2 7/2} = %r ; prefactor = %r" % (s6, pref))
    # B4: numbers: amplitude per unit nuclear spin and stretched-state amplitude
    red_I = isqrt_iv(I * (I + 1) * (2 * I + 1))
    Dsp = Iv(D["NSD_red"]) / red_I
    stretched = Dsp * I
    say("     using |<5D0 I||d_NSD||7F0 I>| = 3e-13 kappa e a0 (arXiv:2605.22318, order of magnitude):")
    say("       D = <||d||>/sqrt(I(I+1)(2I+1)) = %s kappa e a0" % ivs(Dsp))
    say("       stretched component |<I,I|d_z|I,I>| = I*D = %s kappa e a0" % ivs(stretched))
    say("       published spread [2.25e-14, 3e-13] -> D in %s kappa e a0" % ivs(D["NSD_spread"] / red_I))
    check("B4 D = 2.673e-14, stretched = 9.354e-14 (kappa e a0), from 3e-13/sqrt(126)",
          Dsp.lo > Fr("2.672e-14") and Dsp.hi < Fr("2.674e-14") and stretched.lo > Fr("9.35e-14")
          and stretched.hi < Fr("9.36e-14"))
    # B5: selection rules for electronic operators between J=0 states
    ok5 = True
    for k in (1, 2, 3):
        for q in range(-k, k + 1):
            ok5 &= threej(0, 2 * k, 0, 0, 2 * q, 0).iszero()
    ok5 &= not threej(0, 0, 0, 0, 0, 0).iszero()
    check("B5 <J=0||T^k||J=0> = 0 for k=1,2,3 (no NSI-E1, M1, E2, vector/tensor Stark at zeroth order)", ok5)


# ===========================================================================
# SECTION C.  PV-Stark interference for J=0 -> J=0 (nuclear-spin space, I=7/2)
# ===========================================================================
def _vec(*xs):
    return [x if isinstance(x, S) else S.r(x) for x in xs]


def amp_operator(J, E, eps, k, a0, zeta, beta_hf, m1, betaB=None, Bhat=None, i_on_pv=True):
    """A = a0 (E.eps) 1 + i zeta (eps.I) + i beta_hf ((E x eps).I) + m1 ((k x eps).I)
           + i betaB ((E x eps).Bhat) 1"""
    n = len(J["Ms"])
    A = msc(a0 * dot(E, eps), mid(n))
    pv = S.i(zeta) if i_on_pv else S.r(zeta)
    A = madd(A, msc(pv, vdot_op(eps, J)))
    if beta_hf:
        A = madd(A, msc(S.i(beta_hf), vdot_op(cross(E, eps), J)))
    if m1:
        A = madd(A, msc(S.r(m1), vdot_op(cross(k, eps), J)))
    if betaB:
        A = madd(A, msc(S.i(betaB) * dot(cross(E, eps), Bhat), mid(n)))
    return A


def zeta_linear(fun):
    """(X(zeta=+1) - X(zeta=-1))/2 : exact first-order-in-zeta part."""
    Xp, Xm = fun(1), fun(-1)
    return msc(Fr(1, 2), madd(Xp, msc(-1, Xm)))


def photon_spin(eps):
    return [S.i(1) * x for x in cross(eps, vconj(eps))]


def linear_pump_oriented_rho_e(i_on_pv=True):
    """zeta-linear rho(5D0) for linear eps = (3/5, 4/5, 0), E = (1, 2, -1), and the oriented
    ground state rho_g = (1 + I_x/2)/(2I+1)."""
    J = spin_mats(D["I2"])
    n = len(J["Ms"])
    E = _vec(1, 2, -1)
    eps = _vec(Fr(3, 5), Fr(4, 5), 0)
    k = _vec(0, 0, 1)
    rho = msc(Fr(1, n), madd(mid(n), msc(Fr(1, 2), J["x"])))
    A = lambda z: amp_operator(J, E, eps, k, Fr(3), z, 0, 0, i_on_pv=i_on_pv)
    return zeta_linear(lambda z: mm(mm(A(z), rho), dag(A(z)))), J


def section_C(i_on_pv=True, quiet=False):
    if not quiet:
        say("=" * 78)
        say("SECTION C. PV-Stark interference on a J=0 -> J=0 line (exact, I = 7/2)")
        say("=" * 78)
    J = spin_mats(D["I2"])
    n = len(J["Ms"])
    a0 = Fr(3)
    E_list = [_vec(1, 2, -1), _vec(Fr(1, 2), 0, 3)]
    eps_list = [[S.r(Fr(3, 5)), S.i(Fr(4, 5)), S.r(0)],                 # elliptical
                [S.r(1) / 2 + S.i(Fr(1, 3)), S.r(Fr(-2, 3)), S.i(1)],      # generic complex
                _vec(Fr(3, 5), Fr(4, 5), 0)]                               # linear
    rho_list = []
    r1 = mzero(n)
    for a in range(n):
        for b in range(n):
            if a == b:
                r1[a][b] = S.r(Fr(a + 1, 7))
            elif a < b:
                r1[a][b] = S.r(Fr(a - b, 5)) + S.i(Fr(a + 2 * b, 11))
    for a in range(n):
        for b in range(a):
            r1[a][b] = r1[b][a].conj()
    rho_list.append(r1)
    rho_list.append(msc(Fr(1, n), mid(n)))
    k = _vec(0, 0, 1)
    ok1 = True
    ok_lin_rate = True
    for E in E_list:
        for eps in eps_list:
            s = photon_spin(eps)
            pred = msc(a0, vdot_op(cross(E, s), J))
            AtA = zeta_linear(lambda z: mm(dag(amp_operator(J, E, eps, k, a0, z, 0, 0, i_on_pv=i_on_pv)),
                                           amp_operator(J, E, eps, k, a0, z, 0, 0, i_on_pv=i_on_pv)))
            AAt = zeta_linear(lambda z: mm(amp_operator(J, E, eps, k, a0, z, 0, 0, i_on_pv=i_on_pv),
                                           dag(amp_operator(J, E, eps, k, a0, z, 0, 0, i_on_pv=i_on_pv))))
            ok1 &= meq(AtA, pred) and meq(AAt, pred)
            if all(x.is_rational() for x in eps):          # linear polarisation
                for rho in rho_list:
                    W = mtr(mm(rho, AtA))
                    ok_lin_rate &= W.iszero()
    res = {}
    res["C1"] = ok1
    res["C2"] = ok_lin_rate
    # C3: linear pump, unpolarised ground state -> no zeta-linear part in rho_e at all
    eps = eps_list[2]
    E = E_list[0]
    rho_e = zeta_linear(lambda z: mm(amp_operator(J, E, eps, k, a0, z, 0, 0, i_on_pv=i_on_pv),
                                     dag(amp_operator(J, E, eps, k, a0, z, 0, 0, i_on_pv=i_on_pv))))
    res["C3"] = mzero_q(rho_e)
    # C4: linear pump, polarised ground state -> zeta-linear rho_e = i a0 zeta (E.eps) [eps.I, rho_g]
    rho = rho_list[0]
    A = lambda z: amp_operator(J, E, eps, k, a0, z, 0, 0, i_on_pv=i_on_pv)
    rho_e1 = zeta_linear(lambda z: mm(mm(A(z), rho), dag(A(z))))
    Y = vdot_op(eps, J)
    pred = msc(S.i(a0) * dot(E, eps), madd(mm(Y, rho), msc(-1, mm(rho, Y))))
    res["C4"] = meq(rho_e1, pred) and mtr(rho_e1).iszero()
    # C9: scope of the "no PV signal with linear light" statement.  Linear pump, ground state
    #     ORIENTED along x: the zeta-linear rho_e is NONZERO (first-order PV rotation of the
    #     transferred orientation; here a 5D0 orientation along eps x x_hat ~ z), while the
    #     zeta-linear excitation rate is still zero.
    rho_e9, J9 = linear_pump_oriented_rho_e(i_on_pv=i_on_pv)
    res["C9"] = (not mzero_q(rho_e9)) and mtr(rho_e9).iszero() and not mtr(mm(rho_e9, J9["z"])).iszero()
    # C5: hyperfine-induced M1' (real m) x PV, linear eps perpendicular to k, |eps|=1:
    #     zeta-linear (A A^dag) = - zeta m (k.I) ; no zeta-linear rate.
    m1 = Fr(5, 7)
    A = lambda z: amp_operator(J, E, eps, k, 0, z, 0, m1, i_on_pv=i_on_pv)
    AAt = zeta_linear(lambda z: mm(A(z), dag(A(z))))
    AtA = zeta_linear(lambda z: mm(dag(A(z)), A(z)))
    res["C5"] = meq(AAt, msc(-m1, vdot_op(k, J))) and mtr(AtA).iszero()
    # and this rank-1 (orientation) term is invisible to any alignment probe (eps_pr.I)^2
    for pr in (_vec(1, 1, 1), _vec(2, -1, Fr(1, 3))):
        Z = vdot_op(pr, J)
        res["C5"] = res["C5"] and mtr(mm(AAt, mm(Z, Z))).iszero()
    # C6: circular light, unpolarised atoms: CD rate  Tr(zeta-linear A^dag A) = -(2/3) zeta m I(I+1)(2I+1) (k.s)
    epsc = [S.sqrt(Fr(1, 2)), S.i(1) * S.sqrt(Fr(1, 2)), S.r(0)]
    A = lambda z: amp_operator(J, E, epsc, k, 0, z, 0, m1, i_on_pv=i_on_pv)
    AtA = zeta_linear(lambda z: mm(dag(A(z)), A(z)))
    I = Fr(D["I2"], 2)
    ks = dot(k, photon_spin(epsc))
    res["C6"] = (mtr(AtA) - ks * (Fr(-2, 3) * m1 * I * (I + 1) * (2 * I + 1))).iszero() and not ks.iszero()
    # C7: hyperfine-induced vector polarisability beta' (linear pump, unpolarised atoms):
    #     zeta-linear rho_e = beta' zeta {(E x eps).I, eps.I}; an alignment probe sees
    #     Tr(rho_e (eps_pr.I)^2) proportional to (eps_p.eps_pr)((E x eps_p).eps_pr) = Eq.(4) invariant
    bp = Fr(2, 9)
    ratios = []
    ok7 = True
    E7 = _vec(1, -2, Fr(1, 2))
    probes = [_vec(1, 1, 1), _vec(2, -1, Fr(1, 3)), _vec(0, 1, 3), _vec(1, 0, 0)]
    pumps = [_vec(Fr(3, 5), Fr(4, 5), 0), _vec(1, 2, 2)]
    for ep in pumps:
        A = lambda z: amp_operator(J, E7, ep, k, 0, z, bp, 0, i_on_pv=i_on_pv)
        AAt = zeta_linear(lambda z: mm(A(z), dag(A(z))))
        X = vdot_op(cross(E7, ep), J)
        Y = vdot_op(ep, J)
        ok7 &= meq(AAt, msc(bp, madd(mm(X, Y), mm(Y, X))))
        for pr in probes:
            Z = vdot_op(pr, J)
            sig = mtr(mm(AAt, mm(Z, Z)))
            inv = dot(ep, pr) * dot(cross(E7, ep), pr)
            if inv.iszero():
                ok7 &= sig.iszero()
            else:
                ratios.append(s_ratio(sig, inv))
    ok7 &= len(ratios) >= 3 and all(r is not None and r == ratios[0] and r != 0 for r in ratios)
    res["C7"] = ok7
    res["C7const"] = ratios[0] if ratios else None
    # C8: Zeeman-induced electronic vector polarisability betaB: per-M rate in B frame
    #     zeta-linear part = 2 zeta betaB ((E x eps).Bhat) (eps.Bhat) M   (Eq.(3) invariant times M)
    bB = Fr(3, 11)
    Bhat = _vec(0, 0, 1)
    ok8 = True
    for ep in pumps:
        A = lambda z: amp_operator(J, E7, ep, k, 0, z, 0, 0, betaB=bB, Bhat=Bhat, i_on_pv=i_on_pv)
        AtA = zeta_linear(lambda z: mm(dag(A(z)), A(z)))
        for a, M in enumerate(J["Ms"]):
            pred = S.r(2 * bB * Fr(M, 2)) * dot(cross(E7, ep), Bhat) * dot(ep, Bhat)
            ok8 &= (AtA[a][a] - pred).iszero()
        ok8 &= mtr(AtA).iszero()
    res["C8"] = ok8
    if quiet:
        return res
    check("C1 zeta-linear part of A^dag A and A A^dag = a0 zeta (E x s).I, s = i eps x eps*", res["C1"])
    check("C2 linear polarisation: zeta-linear excitation rate vanishes for ANY ground density matrix", res["C2"])
    check("C3 linear pump + unpolarised ground state: no zeta-linear term anywhere in rho(5D0)", res["C3"])
    check("C4 linear pump + polarised ground state: zeta-linear rho_e = i a0 zeta (E.eps)[eps.I, rho_g]",
          res["C4"])
    check("C9 scope: linear pump + ORIENTED ground state gives a NONZERO first-order PV term in rho(5D0) "
          "(orientation along eps x <I>_g), with zero PV rate", res["C9"])
    check("C5 hfs-induced M1' x PV, linear light: rho_e gets -zeta m (k.I) (orientation along k; "
          "invisible to alignment probes)", res["C5"])
    check("C6 hfs-induced M1' x PV, circular light: CD = -(2/3) zeta m I(I+1)(2I+1)(k.s)", res["C6"])
    check("C7 Eq.(4) invariant (eps_p.eps_pr)((E x eps_p).eps_pr) appears only through beta' "
          "(J-mixing vector polarisability)", res["C7"])
    say("       (constant of proportionality for I=7/2, per unit zeta*beta': %s)" % res["C7const"])
    check("C8 Eq.(3) invariant (eps.B)(eps.E x B) appears only via Zeeman J-mixing betaB, and only x M",
          res["C8"])
    return res


# ===========================================================================
# SECTION D.  Hyperfine-induced weak-charge (NSI) leakage into 7F0 -> 5D0
# ===========================================================================
def _sph_ops_J1():
    return [2, 0, -2]   # doubled m for J = 1


def leakage_matrices(branch, d_red, t_red, dE, I2):
    """Explicit product-basis construction.  Returns {q2: 8x8 matrix} of the
    leakage amplitude, and the spin matrices.
    branch 'A': initial 7F0 mixes with J=1 state a by H_hfs = T.I; then NSI-E1 a -> 5D0.
    branch 'B': final 5D0 mixes with J=1 state b by H_hfs; NSI-E1 7F0 -> b."""
    J = spin_mats(I2)
    Isph = J["sph"]
    out = {}
    for q2 in (2, 0, -2):
        Mq = mzero(len(J["Ms"]))
        for m2 in _sph_ops_J1():
            for p2 in (2, 0, -2):
                if branch == "A":
                    # <0_f| d_q |1 m>  and  <1 m| T_p |0_i>
                    d_el = threej(0, 2, 2, 0, q2, m2) * d_red
                    t_el = threej(2, 2, 0, -m2, p2, 0) * t_red * (ph((2 - m2) // 2))
                    el = d_el * t_el
                else:
                    # <0_f| T_p |1 m>  and  <1 m| d_q |0_i>
                    t_el = threej(0, 2, 2, 0, p2, m2) * t_red
                    d_el = threej(2, 2, 0, -m2, q2, 0) * d_red * (ph((2 - m2) // 2))
                    el = t_el * d_el
                if el.iszero():
                    continue
                # H_hfs = sum_p (-1)^p T_p I_{-p}
                Mq = madd(Mq, msc(el * (ph(p2 // 2)) / dE, Isph[-p2]))
        out[q2] = Mq
    return out, J


def check_leakage_structure(branch, d_red, t_red, dE, I2, factor=Fr(1, 3)):
    L, J = leakage_matrices(branch, d_red, t_red, dE, I2)
    target = d_red * t_red / dE * factor
    c_found = None
    ok = True
    for q2 in (2, 0, -2):
        r = None
        for a in range(len(J["Ms"])):
            for b in range(len(J["Ms"])):
                if not J["sph"][q2][a][b].iszero():
                    r = s_ratio(L[q2][a][b], J["sph"][q2][a][b])
                    break
            if r is not None:
                break
        if r is None:
            return False, None
        ok &= meq(L[q2], msc(r, J["sph"][q2]))
        if c_found is None:
            c_found = r
        ok &= (r == c_found)
    ok &= abs(c_found) == abs(target.rat())
    return ok, c_found


def section_D():
    say("=" * 78)
    say("SECTION D. Hyperfine x weak-charge (NSI) leakage into the 0 -> 0 amplitude")
    say("=" * 78)
    d_red, t_red, dE = S.r(3), S.r(2), Fr(5)
    okA, cA = check_leakage_structure("A", d_red, t_red, dE, D["I2"])
    okB, cB = check_leakage_structure("B", d_red, t_red, dE, D["I2"])
    check("D1 branch A (7F1 admixture in 7F0): leakage = c (eps.I), |c| = (1/3)|d t/dE|, exact", okA)
    say("       explicit constant c/(d t/dE) = %s" % (cA / (Fr(6, 5)) if cA is not None else None))
    check("D2 branch B (5D1 admixture in 5D0): leakage = c (eps.I), |c| = (1/3)|t d/dE|, exact", okB)
    say("       explicit constant c/(t d/dE) = %s" % (cB / (Fr(6, 5)) if cB is not None else None))
    ok3 = all(threej(0, 2, 4, 0, q2, m2).iszero() for q2 in (2, 0, -2) for m2 in range(-4, 5, 2))
    ok3 &= all(threej(0, 2, 6, 0, q2, m2).iszero() for q2 in (2, 0, -2) for m2 in range(-6, 7, 2))
    check("D3 electric-quadrupole (J=2) and magnetic-octupole (J=3) admixtures give zero E1 to J=0", ok3)
    ok4 = True
    for I2 in (3, 5, 9):
        okI, _ = check_leakage_structure("A", d_red, t_red, dE, I2)
        ok4 &= okI
    check("D4 the (1/3)(eps.I) leakage law holds for I = 3/2, 5/2, 9/2 as well (I-independent)", ok4)


# ===========================================================================
# SECTION E.  Elliott-Stevens operator algebra for 4f6 7F and 5D terms (exact)
# ===========================================================================
class TermSpace:
    """Product space |L mL> x |S mS>, explicit vectors with exact entries."""

    def __init__(self, L2, S2):
        self.L2, self.S2 = L2, S2
        self.mL = list(range(L2, -L2 - 1, -2))
        self.mS = list(range(S2, -S2 - 1, -2))
        self.idx = {(a, b): i for i, (a, b) in enumerate((a, b) for a in self.mL for b in self.mS)}
        self.n = len(self.idx)

    def zero(self):
        return [S() for _ in range(self.n)]

    def _apply(self, v, which, op):
        out = self.zero()
        j2 = self.L2 if which == "L" else self.S2
        for (a, b), i in self.idx.items():
            if v[i].iszero():
                continue
            m = a if which == "L" else b
            if op == "z":
                out[i] = out[i] + v[i] * Fr(m, 2)
                continue
            dm = 2 if op == "+" else -2
            mn = m + dm
            if abs(mn) > j2:
                continue
            coef = S.sqrt(Fr(j2 * (j2 + 2), 4) - Fr(m * mn, 4))
            key = (mn, b) if which == "L" else (a, mn)
            out[self.idx[key]] = out[self.idx[key]] + v[i] * coef
        return out

    def L(self, v, op):
        return self._apply(v, "L", op)

    def Sop(self, v, op):
        return self._apply(v, "S", op)

    def LdotS(self, v):
        a = self.L(self.Sop(v, "z"), "z")
        b = self.L(self.Sop(v, "-"), "+")
        c = self.L(self.Sop(v, "+"), "-")
        return [a[i] + (b[i] + c[i]) / 2 for i in range(self.n)]

    def Xz(self, v, xi):
        """Elliott-Stevens spin-dipolar vector, z component:
           xi [ L(L+1) S_z - (3/2)( L_z (L.S) + (L.S) L_z ) ]"""
        LL = Fr(self.L2 * (self.L2 + 2), 4)
        t1 = self.Sop(v, "z")
        t2 = self.L(self.LdotS(v), "z")
        t3 = self.LdotS(self.L(v, "z"))
        return [(t1[i] * LL - (t2[i] + t3[i]) * Fr(3, 2)) * xi for i in range(self.n)]

    def state(self, J2, M2):
        v = self.zero()
        for a in self.mL:
            b = M2 - a
            if b in self.mS:
                c = cg(self.L2, a, self.S2, b, J2, M2)
                if not c.iszero():
                    v[self.idx[(a, b)]] = c
        return v

    @staticmethod
    def ip(u, v):
        t = S()
        for a, b in zip(u, v):
            if not a.iszero() and not b.iszero():
                t = t + a.conj() * b
        return t


def es_xi(l, Sspin, L):
    return Fr(2 * l + 1 - 4 * Sspin, Sspin * (2 * l - 1) * (2 * l + 3) * (2 * L - 1))


def stretched_sd_coefficient(l=3, nel=6):
    """Electron-level spin-dipolar operator -sqrt(10) sum_i (s_i C2_i)^(1)_z in the
    stretched Slater determinant of the maximal-spin term of f^nel (nel < 2l+1)."""
    ok = True
    vals = {}
    l2 = 2 * l
    redC = threej(l2, 4, l2, 0, 0, 0) * (ph(l) * (2 * l + 1))       # <l||C2||l>
    for m in range(-l, l + 1):
        me = threej(l2, 4, l2, -2 * m, 0, 2 * m) * redC * (ph(l - m))
        vals[m] = me
        ok &= (me - Fr(l * (l + 1) - 3 * m * m, (2 * l - 1) * (2 * l + 3))).iszero()
    occ = list(range(l, l - nel, -1))                  # maximal M_L for f^6 with all spins up
    tot = S()
    for m in occ:
        tot = tot + vals[m]
    sz_c2 = tot / 2                                     # sum s_z C2_0 = (1/2) sum_occ <C2_0>
    cg10 = cg(2, 0, 4, 0, 2, 0)                          # <1 0 2 0|1 0>
    coef = sz_c2 * cg10 * (-S.sqrt(10))
    return ok, sz_c2, cg10, coef


def section_E():
    say("=" * 78)
    say("SECTION E. Elliott-Stevens hyperfine algebra for 4f6 7F and 5D (exact)")
    say("=" * 78)
    xi = es_xi(3, 3, 3)
    ok, szc2, cg10, coef = stretched_sd_coefficient()
    Ls, Ss = 3, 3
    es_diag = xi * Ss * Ls * (1 - 2 * Ls)
    check("E1 <3m|C2_0|3m> = (12-3m^2)/45; stretched f6 7F: sum s_z C2_0 = 1/6; CG<10 20|10> = -sqrt(2/5)",
          ok and szc2 == S.r(Fr(1, 6)) and cg10 == -S.sqrt(Fr(2, 5)))
    check("E2 Elliott-Stevens xi(f6 7F) = -1/135 reproduces the electron-level stretched value 1/3",
          xi == Fr(-1, 135) and coef == S.r(es_diag) and es_diag == Fr(1, 3))
    T = TermSpace(6, 6)
    okd = True
    for Jv in range(1, 7):
        v = T.state(2 * Jv, 2 * Jv)
        nrm = T.ip(v, v)
        aL = T.ip(v, T.L(v, "z")).rat() / Jv
        aS = T.ip(v, T.Sop(v, "z")).rat() / Jv
        aX = T.ip(v, T.Xz(v, xi)).rat() / Jv
        okd &= nrm == S.r(1) and aL == Fr(1, 2) and aS == Fr(1, 2)
        okd &= aX == xi * (24 - Fr(3, 4) * Jv * (Jv + 1))
    check("E3 7F_J, J=1..6: A_J/P = 1/2 (orbit) + 1/2 (contact) + xi(24 - 3J(J+1)/4) (spin-dipolar)", okd)
    v0 = T.state(0, 0)
    v1 = T.state(2, 0)
    sz = T.ip(v1, T.Sop(v0, "z"))
    lz = T.ip(v1, T.L(v0, "z"))
    xz = T.ip(v1, T.Xz(v0, xi))
    oko = (lz + sz).iszero() and (xz - sz / 6).iszero() and (sz * sz) == S.r(4)
    check("E4 7F1<-7F0: <L> = -<S>, <X> = <S>/6, |<1||S||0>| = 2 sqrt(3); hence "
          "<7F1||T||7F0> = -P(5/6 + kcp) 2 sqrt(3)", oko)
    T2 = TermSpace(4, 4)
    w0 = T2.state(0, 0)
    w1 = T2.state(2, 0)
    sz2 = T2.ip(w1, T2.Sop(w0, "z"))
    lz2 = T2.ip(w1, T2.L(w0, "z"))
    check("E5 5D1<-5D0 (L=S=2): <L> = -<S>, |<1||S||0>| = sqrt(6)", (lz2 + sz2).iszero() and sz2 * sz2 == S.r(2))
    # Zeeman matrix elements (pure LS): |<1,0|mu_z|0,0>| = (gs-1)|<1,0|S_z|0,0>| mu_B
    return {"Sz10_7F": Fr(2), "Sz10_5D_sq": Fr(2)}


# ===========================================================================
# SECTION F.  Numbers: off-diagonal hyperfine, mixing, leakage coefficients
# ===========================================================================
def section_F():
    say("=" * 78)
    say("SECTION F. Semi-empirical numbers (rational interval arithmetic)")
    say("=" * 78)
    I = Fr(D["I2"], 2)
    MHz = C["MHz_per_cm"]
    # nuclear g ratio and A(7F1) of 149Sm; allow 1% hyperfine anomaly
    ratio = D["mu149"] / D["mu147"]
    A1_149 = Iv(D["A1_147"]) * ratio * Iv(Fr("0.99"), Fr("1.01"))
    say("  A(7F1, 149Sm) = A(147) mu149/mu147 (+-1%% anomaly) = %s MHz" % ivs(A1_149, 5))
    # P and the off-diagonal reduced element for kcp in [0, 1/4]; both monotone in kcp
    kcp = [Fr(0), Fr(1, 4)]

    def P_of(A1, k):
        return A1 / (Fr(1, 3) - k / 2)

    def offred_over_2r3(A1, k):     # |P| (5/6 + k)
        return (P_of(A1, k) * (Fr(5, 6) + k)).absv()

    lo = offred_over_2r3(A1_149, kcp[0])
    hi = offred_over_2r3(A1_149, kcp[1])
    PP = Iv(lo.lo, hi.hi)                                  # |P|(5/6+kcp)
    s12 = isqrt_iv(12)
    red149 = PP * s12                                      # |<7F1||T||7F0>| in MHz
    W149 = PP * isqrt_iv(I * (I + 1) * 4)                  # F-basis: sqrt(I(I+1)/3)*2sqrt3*|P|(5/6+k)
    dE1 = Iv(D["E7F"][1] * MHz)
    eta149 = W149 / dE1
    say("  |<7F1||T||7F0>| (149Sm, kcp in [0,1/4])         = %s MHz" % ivs(red149))
    say("  F=I matrix element W = sqrt(63)|P|(5/6+kcp)       = %s MHz" % ivs(W149))
    say("  admixture eta = W / dE(7F1-7F0), dE = 292.58 cm^-1 = %s" % ivs(eta149))
    # implied <r^-3>_eff: P = 2 mu0/4pi muB muN g_I <r^-3> / (h a0^3)
    unit = C["mu0_4pi"] * 2 * C["muB_SI"] * C["muN_SI"] / (C["h_SI"] * C["a0_SI"] ** 3) / 10 ** 6  # MHz
    g147 = (D["mu147"] / I).absv()
    rlo = (P_of(Iv(D["A1_147"]), kcp[0]).absv()) / (g147 * unit)
    rhi = (P_of(Iv(D["A1_147"]), kcp[1]).absv()) / (g147 * unit)
    say("  2(mu0/4pi) muB muN/(h a0^3) = %s MHz;  implied <r^-3>_eff(4f) in %s a0^-3"
        % (sci(unit, 6), ivs(Iv(rlo.lo, rhi.hi), 3)))
    check("F1 eta(149Sm) lies in [6.1e-5, 1.32e-4]; <r^-3>_eff bracket within [4.5, 7.4] a0^-3",
          eta149.lo > Fr("6.1e-5") and eta149.hi < Fr("1.32e-4") and rlo.lo > Fr("4.5") and rhi.hi < Fr("7.4"))
    # weak charges
    QW149 = QW(62, 87)
    QW147 = QW(62, 85)
    say("  Q_W(149Sm) = %s ; Q_W(147Sm) = %s (tree-level SM, C1u=-0.1887, C1d=0.3419)"
        % (fx(QW149, 3), fx(QW147, 3)))
    # branch-A leakage coefficient: kappa_leak^A = cA * (k701 / Sigma)
    # |D_leak^A| = (1/3) |Q_W k701| |<7F1||T||7F0>| / dE1
    cA149 = Iv(abs(QW149)) * red149 / dE1 / 3
    red147 = Iv(offred_over_2r3(Iv(D["A1_147"]), kcp[0]).lo, offred_over_2r3(Iv(D["A1_147"]), kcp[1]).hi) * s12
    cA147 = Iv(abs(QW147)) * red147 / dE1 / 3
    say("  branch-A leakage  kappa_leak^A = c_A (k_701/Sigma):")
    say("     c_A(149Sm) = %s ;  c_A(147Sm) = %s" % (ivs(cA149), ivs(cA147)))
    # FK short-range term of arXiv:2605.22318 Eq.(35): 2.5e-4 A^(2/3) mu
    A23_149 = root_iv(Fr(149 ** 2), 3)
    A23_147 = root_iv(Fr(147 ** 2), 3)
    kFK149 = Iv(Fr("2.5e-4")) * A23_149 * D["mu149"]
    kFK147 = Iv(Fr("2.5e-4")) * A23_147 * D["mu147"]
    say("  for comparison kappa_hf(FK, Eq.35) = %s (149) , %s (147)" % (ivs(kFK149), ivs(kFK147)))
    check("F2 c_A(149Sm) in [7e-4, 1.6e-3]: the 7F1 branch equals the FK term when k_701/Sigma ~ 3-7",
          cA149.lo > Fr("7e-4") and cA149.hi < Fr("1.6e-3"))
    # branch-B: bound from the measured R_628
    alpha = C["alpha"]
    muB_ea0 = alpha / 2
    R628 = D["R"][628]
    R628_95 = (abs(R628[0]) + Fr("1.96") * R628[1]) * Fr(1, 10 ** 8)
    E1_628 = Iv(0, R628_95) * D["M1_628"].hi * muB_ea0
    # |<5D0||T||5D1>| <= sqrt(6) |P|max (1 + kcp + s_sd), |s_sd| <= 1/2 (assumption)
    Pmax = P_of(A1_149, kcp[1]).absv().hi
    T5D = Iv(0, isqrt_iv(6).hi * Pmax * (1 + Fr(1, 4) + Fr(1, 2)))
    dEB = Iv((D["E5D"][1] - D["E5D"][0]) * MHz)
    DleakB = T5D * E1_628 / dEB / 3
    say("  branch-B (5D1 admixture), from R_628 = -7(16)e-8 (95%% |R| <= %s):" % sci(R628_95, 3))
    say("     |E1_PV(7F0->5D1)| <= %s e a0 ; |D_leak^B| <= %s e a0" % (sci(E1_628.hi, 3, "up"),
                                                                       sci(DleakB.hi, 3, "up")))
    ratioB = DleakB.hi / (D["NSD_spread"].lo / isqrt_iv(I * (I + 1) * (2 * I + 1)).hi)
    ratioBc = DleakB.hi / (D["NSD_red"] / isqrt_iv(I * (I + 1) * (2 * I + 1)).lo)
    say("     |kappa_leak^B| <= %s (central NSD value) ; <= %s (smallest published NSD value)"
        % (sci(ratioBc, 3, "up"), sci(ratioB, 3, "up")))
    check("F3 measured R_628 bounds the 5D1-branch leakage: |kappa_leak^B| < 0.04 (central NSD)",
          ratioBc < Fr("0.04"))
    # cross-checks against arXiv:2605.22318v3 Sec. .3, which evaluates the same two J=1 branches
    Cv3 = D["v3_C_per_mu"] * D["mu149"].absv()
    say("  arXiv:2605.22318v3 Eq.(46): |C(149Sm)| = 1.02e-4 |mu| = %s  (our eta = %s)" % (ivs(Cv3, 3), ivs(eta149, 3)))
    check("F8 the computed 7F1 mixing of arXiv:2605.22318v3, |C(149Sm)|, lies inside our Elliott-Stevens "
          "bracket for eta (independent cross-check)", eta149.lo < Cv3.lo and Cv3.hi < eta149.hi)
    v3red = isqrt_iv(3) * D["v3_dPV_7F0_5D1"] * D["v3_QWN"]     # reduced <= sqrt(3) x z-component (J=0 -> J=1)
    say("  v3 Eq.(52): |<7F0||d_PV||5D1>| ~ sqrt(3) x 9.30e-13 x 0.93 = %s e a0 ; our R_628 ceiling %s e a0 ;"
        " ceiling/v3 = %s" % (ivs(v3red, 3), sci(E1_628.hi, 3, "up"), ivs(Iv(E1_628.hi) / v3red, 3)))
    check("F9 the empirical R_628 ceiling is > 100x above the v3 computed 7F0->5D1 PV amplitude "
          "(consistent; the bound is model-independent but much weaker)", (Iv(E1_628.hi) / v3red).lo > 100)
    # hyperfine-induced M1' amplitude (coefficient of (k x eps).I), mu_B units
    mA = D["M1_701"] * red149 / dE1 / 3
    mB = Iv(0, T5D.hi * D["M1_628"].hi / dEB.lo / 3)
    m_tot = Iv(max(Fr(0), mA.lo - mB.hi), mA.hi + mB.hi)
    say("  hfs-induced M1' coefficient m (per unit I, 149Sm): 7F1 branch %s, 5D1 branch <= %s,"
        % (ivs(mA, 3), sci(mB.hi, 3, "up")))
    say("     total m in %s mu_B = %s e a0" % (ivs(m_tot, 3), ivs(m_tot * muB_ea0, 3)))
    Dsig = Iv(Fr("0.1")) * D["NSD_red"] / isqrt_iv(I * (I + 1) * (2 * I + 1))
    Reff = Dsig / (m_tot * muB_ea0)
    say("  effective R(0-0) = D/m for kappa = 0.1 and the central NSD value: %s" % ivs(Reff, 2))
    check("F4 m(149Sm) in [1e-6, 1e-5] mu_B (hyperfine-suppressed M1', quantified)",
          m_tot.lo > Fr("1e-6") and m_tot.hi < Fr("1e-5"))
    # reduced (F-basis) M1' versus the E2' estimate of arXiv:2605.22318 Eq.(27): 8e-10 (Q/b) e a0
    redI = isqrt_iv(I * (I + 1) * (2 * I + 1))
    M1red = m_tot * redI * muB_ea0
    E2red = Iv(Fr("8e-10")) * Iv(Fr("0.067"), Fr("0.083"))        # Q(149Sm) = +0.075(8) b
    say("  reduced M1' = m sqrt(I(I+1)(2I+1)) = %s e a0 ; E2' (arXiv:2605.22318, Q=0.075(8) b) = %s e a0"
        % (ivs(M1red, 3), ivs(E2red, 3)))
    say("  ratio M1'/E2' = %s" % ivs(M1red / E2red, 3))
    check("F6 the 7F1-mediated M1' exceeds the E2' background of arXiv:2605.22318 by > 500x (149Sm)",
          (M1red / E2red).lo > 500)
    # signal-to-hyperfine-background, per unit kappa, Sm (this M1') versus Cs (values quoted in arXiv:2605.22318)
    sb_Sm = Iv(D["NSD_red"]) / M1red
    sb_Cs = Fr("5e-13") / (Fr("4e-5") * muB_ea0)
    say("  NSD/M1'-background per kappa: Sm %s ; Cs %s ; Sm/Cs = %s"
        % (ivs(sb_Sm, 3), sci(sb_Cs, 3), ivs(sb_Sm / sb_Cs, 3)))
    check("F7 with M1' included, Sm NSD-to-hfs-background ratio is 0.3-1.4 x Cs (not 1e2-1e3 x)",
          (sb_Sm / sb_Cs).lo > Fr("0.3") and (sb_Sm / sb_Cs).hi < Fr("1.4"))
    # Zeeman J-mixing per tesla
    etaZ1 = 2 * (C["gs"] - 1) * C["muB_cm_per_T"] / D["E7F"][1]
    etaZ5 = isqrt_iv(2) * (C["gs"] - 1) * C["muB_cm_per_T"] / (D["E5D"][1] - D["E5D"][0])
    say("  Zeeman J-mixing per tesla: 7F1 into 7F0 %s ; 5D1 into 5D0 %s" % (sci(etaZ1, 4), ivs(etaZ5, 4)))
    check("F5 eta_Z(7F0) = 3.20e-3 per T, eta_Z(5D0) = 4.90e-4 per T",
          Fr("3.19e-3") < etaZ1 < Fr("3.21e-3") and etaZ5.lo > Fr("4.89e-4") and etaZ5.hi < Fr("4.91e-4"))
    return {"cA149": cA149, "cA147": cA147, "kFK149": kFK149, "kFK147": kFK147, "QW149": QW149,
            "QW147": QW147, "A23_149": A23_149, "A23_147": A23_147}


# ===========================================================================
# SECTION G.  The five measured lines: what the data constrain
# ===========================================================================
def section_G():
    say("=" * 78)
    say("SECTION G. Five optical-rotation lines: model-independent content")
    say("=" * 78)
    alpha = C["alpha"]
    muB = alpha / 2
    Nbar = sum(x * (A - 62) for A, x in D["abund"].items())
    QWbar = QW(62, Nbar)
    say("  natural Sm: <N> = %s ; isotope-averaged Q_W = %s" % (fx(Nbar, 4), fx(QWbar, 3)))
    # Cs 6s-7s: 0.8977e-11 (-Q_W/N) e a0 is the m = m' = 1/2 component <7s 1/2|d_z|6s 1/2>.
    # Like-for-like with the REDUCED k_l of Sm, convert it with the Edmonds Wigner-Eckart factor:
    #   <1/2 1/2|d_z|1/2 1/2> = (1/2 1 1/2; -1/2 0 1/2) <||d||>,  (3j)^2 = 1/6  ->  reduced = sqrt(6) x component.
    w3 = threej(1, 2, 1, -1, 0, 1)
    k_cs_comp = Fr("0.8977e-11") / 78       # per unit |Q_W| (|Q_W|/N normalisation, N = 78)
    k_cs_red = Iv(k_cs_comp) * isqrt_iv(6)  # reduced, Edmonds convention (same as k_662 and |M1| = 0.47 mu_B)
    say("  Cs 6s-7s per unit |Q_W|: m=1/2 component %s ; reduced (x sqrt 6) %s e a0"
        % (sci(k_cs_comp, 4), ivs(k_cs_red, 4)))
    out = {}
    for lam in (662, 628, 611, 569, 558):
        Rc, Rs = D["R"][lam]
        R95 = (abs(Rc) + Fr("1.96") * Rs) / 10 ** 8
        thr = 2 * Rs / 10 ** 8
        line = "  %d nm  7F%d->5D%d : |R|_95 <= %s" % (lam, EXPECTED_ASSIGN[lam][0], EXPECTED_ASSIGN[lam][1],
                                                     sci(R95, 3, "up"))
        if lam in (662, 628):
            M1 = D["M1_662"] if lam == 662 else D["M1_628"]
            E1 = R95 * M1.hi * muB
            kmax = E1 / abs(QWbar)
            kthr = thr * M1.lo * muB / abs(QWbar)
            line += " ; |E1_PV| <= %s e a0 ; |k| <= %s e a0/|Q_W| ; 2-sigma threshold k > %s" % (
                sci(E1, 3, "up"), sci(kmax, 3, "up"), sci(kthr, 3, "down"))
            say(line)
            say("        reduced/reduced vs Cs: bound = %s x Cs ; threshold = %s x Cs"
                % (ivs(kmax / k_cs_red, 3), ivs(kthr / k_cs_red, 3)))
            out[lam] = (E1, kmax, kthr)
        else:
            say(line)
    E1_662, k662, thr662 = out[662]
    check("G1 662 nm: |E1_PV| <= 9.66e-11 e a0 and |k| <= 1.17e-12 e a0 per |Q_W| (95%, natural Sm)",
          E1_662 <= Fr("9.66e-11") and k662 <= Fr("1.17e-12"))
    g2r = Iv(thr662) / k_cs_red
    check("G2 a 2-sigma detection of Q_W(SM) at 662 nm needs |k| > 7.4e-13 = 2.6x the Cs 6s-7s factor "
          "(reduced vs reduced, like for like)", thr662 > Fr("7.4e-13") and g2r.lo > Fr("2.5") and g2r.hi < Fr("2.7"))
    check("G3 Edmonds factor (1/2 1 1/2; -1/2 0 1/2)^2 = 1/6: Cs 6s-7s reduced = sqrt(6) x 1.151e-13 "
          "= 2.82e-13 e a0 per |Q_W|", w3 * w3 == S.r(Fr(1, 6)) and k_cs_red.lo > Fr("2.81e-13")
          and k_cs_red.hi < Fr("2.83e-13"))
    say("  conversion rule:  Q_W = R |M1| / k ;  with |k| below threshold, no Q_W constraint results.")


# ===========================================================================
# SECTION H.  Isotope ratio 147Sm/149Sm: error budget and anapole sensitivity
# ===========================================================================
def section_H(F):
    say("=" * 78)
    say("SECTION H. 147Sm/149Sm ratio: atomic-theory residuals and physics content")
    say("=" * 78)
    I = Fr(D["I2"], 2)
    # nuclear-size factor: Sigma ~ R^beta, beta = -0.235 +- 0.05 (Sm, R_rms convention, arXiv:2612.05092)
    beta = Iv(Fr("-0.285"), Fr("-0.185"))
    dR = (D["rrms147"] - D["rrms149"]) / D["rrms149"]
    size = beta * dR
    say("  dR/R (147 vs 149) = %s ; size factor beta*dR/R = %s" % (sci(dR, 4), ivs(size, 3)))
    check("H1 nuclear-size correction to Sigma(147)/Sigma(149) is +(0.9..1.4)e-3",
          size.lo > Fr("8.9e-4") and size.hi < Fr("1.4e-3"))
    # single-particle kappa model of arXiv:2605.22318 Eqs.(30)-(35), valence f7/2 neutron, K = -4
    K = -4
    gn = Fr("0.9")
    mun = Fr("-1.913")
    kA = lambda A23, g: Iv(Fr("1.15e-3")) * g * mun * A23 * Fr(K) / (I + 1)
    kax = Fr("0.05") * (Fr(1, 2) - K) / (I + 1)
    k149 = kA(F["A23_149"], gn) + kax + F["kFK149"]
    k147 = kA(F["A23_147"], gn) + kax + F["kFK147"]
    r = k147 / k149
    say("  single-particle kappa: kappa_A(149) = %s, kappa_ax = %s, kappa(149) = %s, kappa(147) = %s"
        % (ivs(kA(F["A23_149"], gn), 4), fx(kax, 4), ivs(k149, 4), ivs(k147, 4)))
    say("  ratio r_kappa = kappa(147)/kappa(149) = %s" % ivs(r, 5))
    # sensitivity of r to the anapole coupling g_n: compare g_n = 0.9 and g_n = 1.8
    k149b = kA(F["A23_149"], 2 * gn) + kax + F["kFK149"]
    k147b = kA(F["A23_147"], 2 * gn) + kax + F["kFK147"]
    rb = k147b / k149b
    dr = rb - r
    say("  doubling g_n changes r by %s (absolute)" % ivs(dr, 3))
    check("H2 the ratio is almost blind to the anapole coupling: |r(2g_n) - r(g_n)| < 4e-3",
          max(abs(dr.lo), abs(dr.hi)) < Fr("4e-3"))
    # leakage residual factor: delta r / r = (kappa_hf,long(149)/kappa(149)) * (rho - 1)
    rho = (D["mu147"] / D["mu149"]) * Fr(F["QW147"] / F["QW149"]) * (k149 / k147)
    say("  long-range hf leakage enters r as (kappa_hf^long/kappa)(149) x %s" % ivs(rho - 1, 3))
    check("H3 leakage residual factor (mu147 Q147 kappa149)/(mu149 Q149 kappa147) - 1 in [0.19, 0.21]",
          (rho - 1).lo > Fr("0.19") and (rho - 1).hi < Fr("0.21"))
    # with the close-level estimate of arXiv:2605.22318v3 (delta kappa_hfs ~ 0.004, kappa ~ 0.08):
    leak_r = (rho - 1) * (D["v3_dkappa_close"] / D["v3_kappa"])
    anap = max(abs(dr.lo), abs(dr.hi))
    say("  with v3 delta kappa_hfs = 0.004, kappa = 0.08: leakage residual in r = %s ; anapole-doubling shift <= %s"
        % (ivs(leak_r, 3), sci(anap, 3, "up")))
    check("H5 with the v3 close-level estimate the non-cancelling leakage residual in r (~1e-2) exceeds "
          "the anapole-doubling shift by > 4x", leak_r.lo > 4 * anap)
    # error propagation to the anapole term: kappa_A = kappa_eff - kappa_ax - kappa_hf, kappa_eff = D/Sigma
    amp = k149 / kA(F["A23_149"], gn)
    say("  d(kappa_A)/kappa_A = (kappa/kappa_A) d(Sigma)/Sigma with kappa/kappa_A = %s" % ivs(amp, 4))
    check("H4 kappa/kappa_A in [1.9, 1.95]: a 50% anapole determination needs Sigma to <= 26%",
          amp.lo > Fr("1.9") and amp.hi < Fr("1.95") and Fr(1, 2) / amp.hi > Fr("0.256"))


# ===========================================================================
# SECTION J.  Energy-denominator benchmark of the published CI
# ===========================================================================
def denom_signs(E5D0, oddJ1):
    return [e - E5D0 for e in oddJ1]


def section_J(E5D0_exp=None):
    say("=" * 78)
    say("SECTION J. Level-separation benchmark (experiment vs CI [9spdfg])")
    say("=" * 78)
    E5D0 = D["E5D"][0] if E5D0_exp is None else E5D0_exp
    ex = [e for _, e in D["oddJ1"]]
    dex = denom_signs(E5D0, ex)
    dci = denom_signs(D["CI_5D0"], D["CI_oddJ1"])
    say("  state   E_n-E(5D0) exp   CI      |  E_n-E(7F0) exp   CI     ratio CI/exp")
    flips = 0
    rat = []
    for (nm, e), a, b, eci in zip(D["oddJ1"], dex, dci, D["CI_oddJ1"]):
        flips += (a > 0) != (b > 0)
        rr = eci / e
        rat.append(rr)
        say("  %-6s %10s %9s     | %10s %8s   %s" % (nm, fx(a, 2), fx(b, 0), fx(e, 2), fx(eci, 0), fx(rr, 4)))
    say("  CI places 5D0 above all five J=1 intermediates; experiment places it between 9G1o and 9F1o.")
    say("  dominant R2 denominator (9F1o): exp %s cm^-1 vs CI %s cm^-1" % (fx(dex[1], 2), fx(dci[1], 0)))
    ok = flips == 4 and all(Fr("0.84") < x < Fr("0.87") for x in rat)
    check("J1 4 of 5 R2-term denominators change sign; R1 denominators are 13-16% too small in CI", ok)
    rel = D["E5D0_unc"] / abs(dex[1])
    check("J2 with experimental energies, denominator uncertainty < 1e-4 (relative): %s" % sci(rel, 2),
          rel < Fr("1e-4"))
    # E1 reduced matrix elements from oscillator strengths: |<n||d||7F0>|^2 = 3 f / (2 dE_au)
    for nm, f, e in (("9G1o", D["f_9G1"], D["oddJ1"][0][1]), ("9F1o", D["f_9F1"], D["oddJ1"][1][1])):
        d = isqrt_iv(3 * f * C["Eh_cm"] / (2 * e))
        say("  |<%s||d||7F0>| from f = %s : %s e a0" % (nm, f, ivs(d, 4)))
    return flips


# ===========================================================================
# SECTION K.  Spectator-core theorem: exact rotationally invariant model
# ===========================================================================
class CF:
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re, self.im = Fr(re), Fr(im)

    def __add__(a, b):
        return CF(a.re + b.re, a.im + b.im)

    def __sub__(a, b):
        return CF(a.re - b.re, a.im - b.im)

    def __mul__(a, b):
        return CF(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re)

    def __truediv__(a, b):
        d = b.re * b.re + b.im * b.im
        return CF((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d)

    def conj(a):
        return CF(a.re, -a.im)

    def iszero(a):
        return a.re == 0 and a.im == 0


EPS = {}
for _a in range(3):
    for _b in range(3):
        for _c in range(3):
            EPS[(_a, _b, _c)] = ((_a - _b) * (_b - _c) * (_c - _a)) // 2


def build_model(Vkind, params):
    """Core states: 0 c0(J=0), 1 d0(J=0), 2-4 c1(J=1), 5-7 d1(J=1).
    Valence odd: 0 p0 (J_v=0), 1-3 p1 (J_v=1).  Odd index = core*4 + v."""
    nC, nV = 8, 4
    n = nC * nV
    H = [[CF() for _ in range(n)] for _ in range(n)]
    ecore = [Fr(0), Fr(50), Fr(3), Fr(3), Fr(3), Fr(55), Fr(55), Fr(55)]
    ev = [Fr(100), Fr(104), Fr(104), Fr(104)]
    for c in range(nC):
        for v in range(nV):
            H[c * nV + v][c * nV + v] = CF(ecore[c] + ev[v])

    def add(i, j, z):
        H[i][j] = H[i][j] + z

    trip = {"c1": [2, 3, 4], "d1": [5, 6, 7]}
    lam, nu, nup, tau, mu, mup = params
    if "V1" in Vkind:
        # lam J_c . J_v  (J_k)_{ab} = -i eps_{kab}  on each core triplet and on p1
        for T in ("c1", "d1"):
            for k in range(3):
                for a in range(3):
                    for b in range(3):
                        jc = -EPS[(k, a, b)]
                        if not jc:
                            continue
                        for a2 in range(3):
                            for b2 in range(3):
                                jv = -EPS[(k, a2, b2)]
                                if jv:
                                    # (-i)(-i) = -1
                                    add(trip[T][a] * nV + 1 + a2, trip[T][b] * nV + 1 + b2, CF(-lam * jc * jv))
        for v in range(nV):          # nu (|d0><c0| + h.c.) x 1  ;  nu' (|d1a><c1a| + h.c.) x 1
            add(1 * nV + v, 0 * nV + v, CF(nu))
            add(0 * nV + v, 1 * nV + v, CF(nu))
            for a in range(3):
                add(trip["d1"][a] * nV + v, trip["c1"][a] * nV + v, CF(nup))
                add(trip["c1"][a] * nV + v, trip["d1"][a] * nV + v, CF(nup))
        # tau Y.J_v, Y_k = i(|c1 k><d0| - |d0><c1 k|), J_v on p1
        for k in range(3):
            for a2 in range(3):
                for b2 in range(3):
                    jv = -EPS[(k, a2, b2)]      # J_v = -i eps -> entry = -i*eps... handled as CF(0, jv)
                    if not jv:
                        continue
                    jvz = CF(0, jv)
                    add(trip["c1"][k] * nV + 1 + a2, 1 * nV + 1 + b2, CF(0, tau) * jvz)
                    add(1 * nV + 1 + a2, trip["c1"][k] * nV + 1 + b2, CF(0, -tau) * jvz)
    if "V2" in Vkind:
        # mu sum_k (|c1 k><c0| + h.c.) x (|p1 k><p0| + h.c.)  and  mu' with d1 <-> c0
        for (T, cpl) in (("c1", mu), ("d1", mup)):
            for k in range(3):
                ck, c0 = trip[T][k], 0
                for (x, y) in ((ck, c0), (c0, ck)):
                    for (u, w) in ((1 + k, 0), (0, 1 + k)):
                        add(x * nV + u, y * nV + w, CF(cpl))
    return H, nC, nV


def inverse(M):
    n = len(M)
    A = [row[:] + [CF(1 if i == j else 0) for j in range(n)] for i, row in enumerate(M)]
    for col in range(n):
        piv = next(r for r in range(col, n) if not A[r][col].iszero())
        A[col], A[piv] = A[piv], A[col]
        p = A[col][col]
        A[col] = [x / p for x in A[col]]
        for r in range(n):
            if r != col and not A[r][col].iszero():
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[col])]
    return [row[n:] for row in A]


def model_amplitudes(Vkind, params=(Fr(3, 2), Fr(2), Fr(1), Fr(5, 4), Fr(7, 3), Fr(-3, 2))):
    H, nC, nV = build_model(Vkind, params)
    n = nC * nV
    ecore = [Fr(0), Fr(50), Fr(3), Fr(3), Fr(3), Fr(55), Fr(55), Fr(55)]
    Gs = {}

    def G(E):
        if E not in Gs:
            Mx = [[(CF(E) if i == j else CF()) - H[i][j] for j in range(n)] for i in range(n)]
            Gs[E] = inverse(Mx)
        return Gs[E]

    def matvec(Mx, v):
        return [sum((Mx[i][j] * v[j] for j in range(n) if not v[j].iszero()), CF()) for i in range(n)]

    # even state c (x ss).  D_q: |c ss> -> |c p1_q>  (1) ; H_W: |c ss> -> |c p0> (i) ; K_k: |c ss> -> |c p1_k> (i)
    def Dket(c, q):
        v = [CF() for _ in range(n)]
        v[c * nV + 1 + q] = CF(1)
        return v

    def HWket(c):
        v = [CF() for _ in range(n)]
        v[c * nV + 0] = CF(0, 1)
        return v

    def Kket(c, k):
        v = [CF() for _ in range(n)]
        v[c * nV + 1 + k] = CF(0, 1)
        return v

    def bra(ket, w):
        return sum((ket[j].conj() * w[j] for j in range(n) if not ket[j].iszero()), CF())

    nsi = {}
    for i in range(nC):
        gi = matvec(G(ecore[i]), HWket(i))
        for f in range(nC):
            if f == i:
                continue
            for q in range(3):
                a1 = bra(Dket(f, q), gi)
                a2 = bra(HWket(f), matvec(G(ecore[f]), Dket(i, q)))
                nsi[(i, f, q)] = a1 + a2
    nsd = {}
    i, f = 0, 1
    for q in range(3):
        for k in range(3):
            a1 = bra(Dket(f, q), matvec(G(ecore[i]), Kket(i, k)))
            a2 = bra(Kket(f, k), matvec(G(ecore[f]), Dket(i, q)))
            nsd[(q, k)] = a1 + a2
    return nsi, nsd


def section_K():
    say("=" * 78)
    say("SECTION K. Spectator-core theorem: exact model (32 odd states)")
    say("=" * 78)
    nsi0, nsd0 = model_amplitudes("")
    ok1 = all(z.iszero() for z in nsi0.values()) and all(z.iszero() for z in nsd0.values())
    check("K1 no core-valence coupling: every NSI and NSD amplitude between 4f6 6s2-type states is 0", ok1)
    nsi1, nsd1 = model_amplitudes("V1")
    ok2 = all(z.iszero() for z in nsi1.values()) and any(not z.iszero() for z in nsd1.values())
    check("K2 J_v-conserving core-valence coupling: all NSI amplitudes 0, NSD 0->0 amplitude nonzero", ok2)
    nsi2, nsd2 = model_amplitudes("V1V2")
    ok3 = (not nsi2[(0, 5, 0)].iszero()) and (not nsi2[(0, 2, 0)].iszero())
    check("K3 J_v-breaking coupling switches on NSI 'F->D' (c0->d1) and 'F->F' (c0->c1) amplitudes", ok3)
    say("       example: NSI(c0 -> d1_x, q=x) = %s + %s i" % (nsi2[(0, 5, 0)].re, nsi2[(0, 5, 0)].im))
    return nsi2


# ===========================================================================
# SECTION N.  Negative controls (each mutation must make its target check fail)
# ===========================================================================
def negative_controls():
    say("=" * 78)
    say("SECTION N. Negative controls (deliberate mutations; each must FAIL)")
    say("=" * 78)
    fails = []

    def nc(name, still_passes):
        failed = not still_passes
        fails.append(failed)
        say("  [%s] %s" % ("FAILED as expected" if failed else "DID NOT FAIL (BAD)", name))

    # N1: wrong 5D1 energy (shifted by 300 cm^-1) breaks the line assignment
    E5 = dict(D["E5D"])
    E5[1] = E5[1] + 300
    nc("N1 5D1 energy shifted by +300 cm^-1 -> assignment check", check_assignment(D["E7F"], E5, EXPECTED_ASSIGN))
    # N2: drop the factor i on the PV amplitude (violates T-invariance phase)
    res = section_C(i_on_pv=False, quiet=True)
    nc("N2 PV amplitude given the Stark phase (no factor i) -> 'linear light gives no PV rate'", res["C2"])
    # N3: wrong sign of the Elliott-Stevens xi
    xi = -es_xi(3, 3, 3)
    ok, szc2, cg10, coef = stretched_sd_coefficient()
    nc("N3 xi -> +1/135 -> stretched spin-dipolar consistency", coef == S.r(xi * 3 * 3 * (1 - 6)))
    # N4: leakage factor 1/sqrt(3) instead of 1/3 is detected (use a factor that is rational: 1/2)
    okA, _ = check_leakage_structure("A", S.r(3), S.r(2), Fr(5), D["I2"], factor=Fr(1, 2))
    nc("N4 leakage law with factor 1/2 instead of 1/3 -> explicit construction", okA)
    # N5: claim that NSI vanishes with J_v-breaking coupling
    nsi2, _ = model_amplitudes("V1V2")
    nc("N5 'NSI = 0' asserted with J_v-breaking coupling -> spectator model", all(z.iszero() for z in nsi2.values()))
    # N6: use CI energy of 5D0 instead of experiment -> benchmark sign-flip count
    flips = sum(1 for a, b in zip(denom_signs(D["CI_5D0"], [e for _, e in D["oddJ1"]]),
                                  denom_signs(D["CI_5D0"], D["CI_oddJ1"])) if (a > 0) != (b > 0))
    nc("N6 CI 5D0 energy used as 'experiment' -> 4 sign flips expected", flips == 4)
    # N7: wrong 6j prefactor (drop one 6j)
    I = Fr(7, 2)
    s6 = sixj(2, 0, 2, 7, 7, 7)
    pref_bad = S.sqrt(I * (I + 1) * (2 * I + 1) ** 3) * s6
    nc("N7 Eq.(21) prefactor with a single 6j -> sqrt(14) check", (pref_bad - S.sqrt(14)).iszero())
    # N8: quadrupole admixture wrongly allowed to reach J=0 by E1 (use J=1 in place of J=2)
    nc("N8 rank-2 admixture replaced by rank-1 -> 'no E1 to J=0' check",
       all(threej(0, 2, 2, 0, q2, m2).iszero() for q2 in (2, 0, -2) for m2 in (2, 0, -2)))
    # N9: naive guess "off-diagonal hfs ~ diagonal A(7F1)" -> M1'/E2' > 500 claim
    I = Fr(7, 2)
    A1n = (Iv(D["A1_147"]) * (D["mu149"] / D["mu147"])).absv()
    m_naive = D["M1_701"] * A1n / Iv(D["E7F"][1] * C["MHz_per_cm"]) / 3
    M1n = m_naive * isqrt_iv(I * (I + 1) * (2 * I + 1)) * (C["alpha"] / 2)
    E2red = Iv(Fr("8e-10")) * Iv(Fr("0.067"), Fr("0.083"))
    nc("N9 off-diagonal hfs replaced by the diagonal |A(7F1)| -> 'M1'/E2' > 500' check",
       (M1n / E2red).lo > 500)
    # N10: the revision-1 mismatch -- reduced k_662 compared with the m=1/2 Cs COMPONENT
    Nbar = sum(x * (A - 62) for A, x in D["abund"].items())
    thr = 2 * D["R"][662][1] / 10 ** 8 * D["M1_662"].lo * (C["alpha"] / 2) / abs(QW(62, Nbar))
    g2_bad = Iv(thr) / Iv(Fr("0.8977e-11") / 78)
    nc("N10 reduced k_662 vs the m=1/2 Cs component (no sqrt 6) -> 'like-for-like ratio in [2.5, 2.7]' check",
       g2_bad.lo > Fr("2.5") and g2_bad.hi < Fr("2.7"))
    # N11: over-broad claim "linear light gives zero first-order PV signal for any ground state"
    rho_e9, _ = linear_pump_oriented_rho_e()
    nc("N11 'linear light: zero first-order PV term in rho(5D0)' extended to an oriented ground state "
       "-> exact construction", mzero_q(rho_e9))
    return fails


# ===========================================================================
def main():
    say("PC-4013 / PC-004013 partial-result verifier (exact + interval arithmetic)")
    say("Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver")
    say("")
    section_A()
    section_B()
    section_C()
    section_D()
    section_E()
    F = section_F()
    section_G()
    section_H(F)
    section_J()
    section_K()
    fails = negative_controls()
    npass = sum(1 for _, ok in RESULTS if ok)
    say("=" * 78)
    say("SUMMARY: %d/%d positive checks passed; %d/%d negative controls failed as expected."
        % (npass, len(RESULTS), sum(fails), len(fails)))
    allok = npass == len(RESULTS) and all(fails) and len(fails) >= 5
    say("OVERALL: %s" % ("ALL VERIFIED" if allok else "VERIFICATION FAILED"))
    sys.stdout.write("\n".join(OUT) + "\n")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
