#!/usr/bin/env python3
"""verify_all.py -- PC-3991 (PC-003991) partial result verifier.

Standalone. Python standard library only. No network. Single thread.
All checks use exact rational arithmetic (fractions.Fraction), exact
arithmetic in Q(sqrt 2), exact Laurent polynomials, Sturm sequences, or
outward-rounded rational interval arithmetic.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
Exit code 0 means: every positive check passed AND every negative-control
mutation was detected (its mutated claim failed).
"""
import sys
from fractions import Fraction as F
from math import isqrt, comb

FAILS = []
NPASS = [0]


def check(name, cond):
    if cond:
        NPASS[0] += 1
        print("  [PASS] " + name)
    else:
        FAILS.append(name)
        print("  [FAIL] " + name)


# ---------------------------------------------------------------------------
# Decimal formatting from exact rationals (deterministic, no floats)
# ---------------------------------------------------------------------------
def sci(x, digits=6, mode="near"):
    """Scientific notation string of a Fraction. mode: near/down/up."""
    x = F(x)
    if x == 0:
        return "0"
    sign = "-" if x < 0 else ""
    ax = -x if x < 0 else x
    e = 0
    while ax >= 10:
        ax /= 10
        e += 1
    while ax < 1:
        ax *= 10
        e -= 1
    scale = 10 ** (digits - 1)
    v = ax * scale
    fl = v.numerator // v.denominator
    if mode == "near":
        r = fl + (1 if (v - fl) * 2 >= 1 else 0)
    elif (mode == "up") != (sign == "-"):
        r = fl if v == fl else fl + 1
    else:
        r = fl
    if r >= 10 * scale:
        r //= 10
        e += 1
    s = str(r)
    mant = s[0] + ("." + s[1:] if len(s) > 1 else "")
    return "%s%se%+03d" % (sign, mant, e)


# ---------------------------------------------------------------------------
# Rational interval arithmetic
# ---------------------------------------------------------------------------
SQ = 10 ** 40


def sqrt_lo(q):
    q = F(q)
    assert q >= 0
    v = q * SQ * SQ
    return F(isqrt(v.numerator // v.denominator), SQ)


def sqrt_hi(q):
    q = F(q)
    assert q >= 0
    v = q * SQ * SQ
    c = -((-v.numerator) // v.denominator)
    r = isqrt(c)
    if r * r < c:
        r += 1
    return F(r, SQ)


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        self.lo = F(lo)
        self.hi = F(hi)
        assert self.lo <= self.hi

    @staticmethod
    def c(x):
        return x if isinstance(x, I) else I(x)

    def __add__(s, o):
        o = I.c(o)
        return I(s.lo + o.lo, s.hi + o.hi)

    __radd__ = __add__

    def __neg__(s):
        return I(-s.hi, -s.lo)

    def __sub__(s, o):
        return s + (-I.c(o))

    def __rsub__(s, o):
        return I.c(o) - s

    def __mul__(s, o):
        o = I.c(o)
        p = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]
        return I(min(p), max(p))

    __rmul__ = __mul__

    def inv(s):
        assert s.lo > 0 or s.hi < 0, "division by interval containing 0"
        return I(1 / s.hi, 1 / s.lo)

    def __truediv__(s, o):
        return s * I.c(o).inv()

    def __rtruediv__(s, o):
        return I.c(o) * s.inv()

    def __pow__(s, n):
        r = I(1)
        for _ in range(n):
            r = r * s
        if n % 2 == 0 and s.lo < 0 < s.hi:
            r = I(0, r.hi)
        return r

    def sqrt(s):
        assert s.lo >= 0
        return I(sqrt_lo(s.lo), sqrt_hi(s.hi))

    def cbrt(s):
        return I(_root_lo(s.lo, 3), _root_hi(s.hi, 3))

    def gt(s, o):
        return s.lo > I.c(o).hi

    def lt(s, o):
        return s.hi < I.c(o).lo

    def contains(s, x):
        return s.lo <= F(x) <= s.hi

    def fmt(s, d=6):
        return "[" + sci(s.lo, d, "down") + ", " + sci(s.hi, d, "up") + "]"


def _root_lo(q, n):
    q = F(q)
    lo, hi = F(0), max(F(1), q)
    for _ in range(200):
        mid = (lo + hi) / 2
        if mid ** n <= q:
            lo = mid
        else:
            hi = mid
    return lo


def _root_hi(q, n):
    q = F(q)
    lo, hi = F(0), max(F(1), q)
    for _ in range(200):
        mid = (lo + hi) / 2
        if mid ** n < q:
            lo = mid
        else:
            hi = mid
    return hi


def arctan_inv(n, tol):
    """Rigorous enclosure of arctan(1/n) by the alternating Gregory series."""
    s = F(0)
    k = 0
    while True:
        term = F(1, (2 * k + 1) * n ** (2 * k + 1))
        nxt = F(1, (2 * k + 3) * n ** (2 * k + 3))
        s += term if k % 2 == 0 else -term
        if nxt < tol:
            # the alternating tail lies between 0 and +-next term
            return I(min(s, s + (nxt if k % 2 == 1 else -nxt)),
                     max(s, s + (nxt if k % 2 == 1 else -nxt)))
        k += 1


PI = 16 * arctan_inv(5, F(1, 10 ** 45)) - 4 * arctan_inv(239, F(1, 10 ** 45))
SQRT2 = I(2).sqrt()


# ---------------------------------------------------------------------------
# Exact Laurent polynomials in z = exp(i k1 x) with rational coefficients
# ---------------------------------------------------------------------------
def lmul(p, q):
    r = {}
    for i, a in p.items():
        for j, b in q.items():
            r[i + j] = r.get(i + j, F(0)) + a * b
    return {k: v for k, v in r.items() if v != 0}


def ladd(p, q, cq=F(1)):
    r = dict(p)
    for j, b in q.items():
        r[j] = r.get(j, F(0)) + cq * b
    return {k: v for k, v in r.items() if v != 0}


def lconj(p):  # complex conjugate of a real-coefficient Laurent polynomial
    return {-k: v for k, v in p.items()}


def avg(p):
    return p.get(0, F(0))


def lps_energy_direct(t, r, k1, kr, W, nbar, g11, g22, g12, hd):
    """Energy per particle of the LPS ansatz computed from the GP functional.

    Units hbar^2/2m = 1, so E_r = kr^2. W = hbar*Omega, hd = hbar*delta.
    cos(theta), sin(theta) and C+, C- are rational (Pythagorean param.).
    Wavefunction amplitudes carry the factor sqrt(nbar) only through the
    interaction prefactor nbar (energy per particle).
    """
    ct = F(1 - t * t, 1 + t * t)
    st = F(2 * t, 1 + t * t)
    cp = F(1 - r * r, 1 + r * r)
    cm = F(2 * r, 1 + r * r)
    up = {1: cp * ct, -1: cm * st}            # psi_up / sqrt(nbar)
    dn = {1: -cp * st, -1: -cm * ct}          # psi_dn / sqrt(nbar)
    norm = sum(v * v for v in up.values()) + sum(v * v for v in dn.values())
    assert norm == 1
    kin = sum(v * v * (j * k1 - kr) ** 2 for j, v in up.items()) + \
        sum(v * v * (j * k1 + kr) ** 2 for j, v in dn.items())
    raman = W * sum(up.get(j, 0) * dn.get(j, 0) for j in (1, -1))
    nu = lmul(lconj(up), up)
    nd = lmul(lconj(dn), dn)
    inter = nbar * (g11 / 2 * avg(lmul(nu, nu)) + g22 / 2 * avg(lmul(nd, nd))
                    + g12 * avg(lmul(nu, nd)))
    det = hd / 2 * (avg(nu) - avg(nd))
    return kin + raman + inter + det


def lps_energy_closed(t, r, k1, kr, W, nbar, g11, g22, g12, hd,
                      mut_g1=F(1, 2), mut_kin=-2):
    ct = F(1 - t * t, 1 + t * t)
    st = F(2 * t, 1 + t * t)
    cp = F(1 - r * r, 1 + r * r)
    cm = F(2 * r, 1 + r * r)
    s = 2 * st * ct
    c = ct * ct - st * st
    u = 4 * cp * cp * cm * cm
    beta = cp * cp - cm * cm
    gbar = (g11 + g22) / 2
    G1 = nbar * (gbar + g12) / 4
    G2 = nbar * (gbar - g12) / 4
    Gd = nbar * (g11 - g22) / 4
    Er = kr * kr
    return (Er * ((k1 / kr) ** 2 + 1 + mut_kin * (k1 / kr) * c) - W / 2 * s
            + G1 * (1 + mut_g1 * u * s * s) + G2 * (1 - u) * c * c
            + Gd * beta * c + hd / 2 * beta * c)


LPS_SAMPLES = [
    (F(1, 3), F(1, 2), F(2, 3), F(1), F(3, 5), F(2), F(1), F(1), F(-11, 10), F(0)),
    (F(2, 7), F(1, 1), F(5, 4), F(3, 2), F(1, 7), F(1, 3), F(35), F(58), F(-53), F(1, 9)),
    (F(3, 5), F(1, 4), F(-1, 2), F(2), F(9, 4), F(7), F(3, 2), F(5, 2), F(-21, 10), F(-2, 3)),
    (F(1, 9), F(4, 9), F(7, 3), F(1, 2), F(1, 3), F(1, 50), F(46), F(46), F(-49), F(0)),
    (F(5, 6), F(2, 3), F(1, 5), F(3), F(11, 2), F(5, 2), F(2), F(1), F(-3, 2), F(3, 4)),
]


# ---------------------------------------------------------------------------
# Stripe averages A_p(s) = < (1 + s cos phi)^p >
# ---------------------------------------------------------------------------
def coef_direct(p, k):
    """C(p,2k) * C(2k,k) / 4^k for rational p."""
    num = F(1)
    for j in range(2 * k):
        num *= (p - j)
    gb = num
    for j in range(1, 2 * k + 1):
        gb /= j
    return gb * comb(2 * k, k) / F(4) ** k


def coefs(p, K):
    c = [F(1)]
    for k in range(K):
        c.append(c[-1] * (p - 2 * k) * (p - 2 * k - 1) / (4 * (k + 1) ** 2))
    return c


def A_interval(p, s, K=60):
    """Rigorous enclosure of A_p(s) for 0 <= s < 1 (geometric tail bound).

    Valid when the ratios |c_{k+1}/c_k| <= 1 for k >= K (true for p<=5/2, K>=3).
    """
    s = F(s)
    assert 0 <= s < 1
    c = coefs(p, K)
    S = sum(c[k] * s ** (2 * k) for k in range(K + 1))
    tail = abs(c[K]) * s ** (2 * K) * s * s / (1 - s * s)
    return I(S - tail, S + tail)


# ---------------------------------------------------------------------------
# Polynomials (rational) and Sturm sequences
# ---------------------------------------------------------------------------
def pmul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def padd(a, b, cb=F(1)):
    n = max(len(a), len(b))
    r = [F(0)] * n
    for i, x in enumerate(a):
        r[i] += x
    for i, y in enumerate(b):
        r[i] += cb * y
    return r


def ptrim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def peval(a, x):
    v = F(0)
    for cf in reversed(a):
        v = v * x + cf
    return v


def pderiv(a):
    return ptrim([i * a[i] for i in range(1, len(a))] or [F(0)])


def prem(a, b):
    a = ptrim(a)
    b = ptrim(b)
    while len(a) >= len(b) and any(a):
        cf = a[-1] / b[-1]
        sh = len(a) - len(b)
        for i, y in enumerate(b):
            a[i + sh] -= cf * y
        a = ptrim(a[:-1]) if a[-1] == 0 else ptrim(a)
        if len(a) < len(b):
            break
    return ptrim(a)


def sturm_roots(p, lo, hi):
    """Number of distinct real roots of p in (lo, hi]."""
    p = ptrim(p)
    seq = [p, pderiv(p)]
    while len(seq[-1]) > 1 or seq[-1][0] != 0:
        r = prem(seq[-2], seq[-1])
        r = [-x for x in r]
        if len(r) == 1 and r[0] == 0:
            break
        seq.append(r)
        if len(r) == 1:
            break

    def var(x):
        vals = [peval(q, x) for q in seq]
        vals = [v for v in vals if v != 0]
        return sum(1 for i in range(len(vals) - 1) if (vals[i] > 0) != (vals[i + 1] > 0))
    return var(lo) - var(hi)


def positive_on(p, lo, hi):
    """Exact proof that p > 0 on [lo, hi]."""
    return peval(p, lo) > 0 and peval(p, hi) > 0 and sturm_roots(p, lo, hi) == 0


def divide_by_y(p, times):
    for _ in range(times):
        assert p[0] == 0
        p = p[1:]
    return p


# ---------------------------------------------------------------------------
# Exact arithmetic in Q(sqrt 2):  a + b*sqrt2
# ---------------------------------------------------------------------------
class Q2:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = F(a)
        self.b = F(b)

    def __add__(s, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(s.a + o.a, s.b + o.b)

    __radd__ = __add__

    def __neg__(s):
        return Q2(-s.a, -s.b)

    def __sub__(s, o):
        return s + (-(o if isinstance(o, Q2) else Q2(o)))

    def __rsub__(s, o):
        return Q2(o) - s

    def __mul__(s, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(s.a * o.a + 2 * s.b * o.b, s.a * o.b + s.b * o.a)

    __rmul__ = __mul__

    def __eq__(s, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return s.a == o.a and s.b == o.b

    def sign(s):
        a, b = s.a, s.b
        if a >= 0 and b >= 0:
            return 0 if (a == 0 and b == 0) else 1
        if a <= 0 and b <= 0:
            return -1
        # mixed signs: compare a^2 with 2 b^2
        if a > 0:
            return 1 if a * a > 2 * b * b else (-1 if a * a < 2 * b * b else 0)
        return 1 if 2 * b * b > a * a else (-1 if 2 * b * b < a * a else 0)


R2 = Q2(0, 1)


def q2poly_mul(a, b):
    r = [Q2(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = r[i + j] + x * y
    return r


def q2poly_eval(a, x):
    v = Q2(0)
    for cf in reversed(a):
        v = v * x + cf
    return v


# ---------------------------------------------------------------------------
# Complex rationals for the Raman operator-norm lemma
# ---------------------------------------------------------------------------
class C:
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re = F(re)
        self.im = F(im)

    def __add__(s, o):
        o = o if isinstance(o, C) else C(o)
        return C(s.re + o.re, s.im + o.im)

    __radd__ = __add__

    def __sub__(s, o):
        o = o if isinstance(o, C) else C(o)
        return C(s.re - o.re, s.im - o.im)

    def __mul__(s, o):
        o = o if isinstance(o, C) else C(o)
        return C(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)

    __rmul__ = __mul__

    def conj(s):
        return C(s.re, -s.im)

    def abs2(s):
        return s.re * s.re + s.im * s.im

    def __eq__(s, o):
        o = o if isinstance(o, C) else C(o)
        return s.re == o.re and s.im == o.im


IU = C(0, 1)
SIG = [  # Pauli matrices
    [[C(0), C(1)], [C(1), C(0)]],
    [[C(0), C(0, -1)], [C(0, 1), C(0)]],
    [[C(1), C(0)], [C(0), C(-1)]],
]


def mat_wsig(w):
    M = [[C(0), C(0)], [C(0), C(0)]]
    for a in range(3):
        for i in range(2):
            for j in range(2):
                M[i][j] = M[i][j] + w[a] * SIG[a][i][j]
    return M


def mat_dag(M):
    return [[M[j][i].conj() for j in range(2)] for i in range(2)]


def mat_mul(A, B):
    return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)] for i in range(2)]


def cross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


# ---------------------------------------------------------------------------
# State-resolved light shift and photon scattering of a J = 1/2 ground state
# ---------------------------------------------------------------------------
# Space: (L=1 Cartesian index j) x (electron spin).  (L_k)_{ij} = -i eps_{kij}.
# P_{3/2} = (2 + L.sigma)/3 and P_{1/2} = (1 - L.sigma)/3 project on the D2 and D1
# upper fine-structure levels.  Rates below are in units K' Gamma / hbar, energies
# in units K' (these units absorb the factor 3).
EPS = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}
DELTA = [[C(1), C(0)], [C(0), C(1)]]


def fs_projectors():
    """6x6 matrices (3 P_{3/2}, 3 P_{1/2}); index = 2*j + spin (0 = up, 1 = down)."""
    P3 = [[C(0)] * 6 for _ in range(6)]
    P1 = [[C(0)] * 6 for _ in range(6)]
    for i in range(3):
        for j in range(3):
            for a in range(2):
                for b in range(2):
                    ls = C(0)
                    for k in range(3):
                        ls = ls + C(0, -EPS.get((k, i, j), 0)) * SIG[k][a][b]
                    one = C(1 if (i == j and a == b) else 0)
                    P3[2 * i + a][2 * j + b] = 2 * one + ls
                    P1[2 * i + a][2 * j + b] = one - ls
    return P3, P1


P3X3, P1X3 = fs_projectors()


def mm(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), C(0))
             for j in range(len(B[0]))] for i in range(len(A))]


def contract(P, e):
    """2x2 spin matrix <e| P |e> for a complex field vector e."""
    return [[sum((e[i].conj() * P[2 * i + a][2 * j + b] * e[j]
                  for i in range(3) for j in range(3)), C(0)) for b in range(2)] for a in range(2)]


def zeta(e, f=None):
    """zeta = -i e* x f; for e = f it is real, +z for sigma+ light (e^{-i omega t} convention)."""
    f = e if f is None else f
    return [C(0, -1) * x for x in cross([x.conj() for x in e], f)]


def norm2(e):
    return sum(x.abs2() for x in e)


def spin_op(e, c2, c1, sign=1):
    """(2 c2 + c1)|e|^2 + sign (c2 - c1) zeta.sigma  as a 2x2 matrix."""
    M = mat_wsig(zeta(e))
    return [[C((2 * c2 + c1) * norm2(e)) * DELTA[a][b] + C(sign * (c2 - c1)) * M[a][b]
             for b in range(2)] for a in range(2)]


def scatter_by_channels(e, D2, D1):
    """Sum over emitted polarisation q and final spin of |Kramers-Heisenberg amplitude|^2.

    The amplitude is <q, m'| (P_{3/2}/D2 + P_{1/2}/D1) |e, m>.  Factor 3: rate units."""
    amp = [[(P3X3[r][c] * C(1 / D2) + P1X3[r][c] * C(1 / D1)) * C(F(1, 3)) for c in range(6)]
           for r in range(6)]
    col = [[sum((amp[r][2 * j + b] * e[j] for j in range(3)), C(0)) for b in range(2)] for r in range(6)]
    return [[3 * sum((col[r][a].conj() * col[r][b] for r in range(6)), C(0)) for b in range(2)]
            for a in range(2)]


ROOTS4 = [C(1), C(0, 1), C(-1), C(0, -1)]


def dressed_direct(Ea, Eb, D2, D1, up, dn, hya, hyb):
    """Exact average over space and over the beat period of the TOTAL field.

    Atom: up(x)|a> + dn(x) e^{-i tau}|b>, with |a> = ca|+,-3/2> + sa|-,-1/2> and
    |b> = cb|+,-1/2> + sb|-,+1/2> in the |m_S, m_I> basis.  Light: Ea + Eb e^{-i tau}.
    Returns (scattering rate, light-shift energy) per particle, both from the projectors.
    All harmonics in x and tau have |order| <= 2, so 4-point averages are exact."""
    ca, sa = hya
    cb, sb = hyb
    rate = C(0)
    ener = C(0)
    for z in ROOTS4:
        A = sum((C(v) * (z if j == 1 else z.conj()) for j, v in up.items()), C(0))
        B0 = sum((C(v) * (z if j == 1 else z.conj()) for j, v in dn.items()), C(0))
        for q in ROOTS4:
            B = B0 * q
            E = [x + y * q for x, y in zip(Ea, Eb)]
            m3, m1 = contract(P3X3, E), contract(P1X3, E)
            for sp in ((A * C(ca), C(0)), (B * C(cb), A * C(sa)), (C(0), B * C(sb))):
                for i in range(2):
                    for j in range(2):
                        w = sp[i].conj() * sp[j]
                        rate = rate + w * (m3[i][j] * C(1 / D2 ** 2) + m1[i][j] * C(1 / D1 ** 2))
                        ener = ener + w * (m3[i][j] * C(1 / D2) + m1[i][j] * C(1 / D1))
    assert rate.im == 0 and ener.im == 0
    return rate.re / 16, ener.re / 16


def dressed_closed(Ea, Eb, D2, D1, up, dn, hya, hyb, vec=1, coh=1):
    """Closed form of Theorem 4(c). vec, coh = 1; other values are mutations."""
    ca, sa = hya
    cb, sb = hyb
    pa = sum(v * v for v in up.values())
    pb = sum(v * v for v in dn.values())
    sbar = pa * (ca * ca - sa * sa) + pb * (cb * cb - sb * sb)
    s = -2 * sum(up[j] * dn[j] for j in (1, -1))       # LPS contrast parameter, <sigma_x> = -s
    w = zeta(Ea, Eb)
    wm = w[0] - IU * w[1]
    X = -s * cb * sa * wm.re
    tot = (pa + pb) * (norm2(Ea) + norm2(Eb))          # pa + pb = norm of the atomic state
    zz = zeta(Ea)[2].re + zeta(Eb)[2].re
    raman = (1 / D2 - 1 / D1) * X                      # = -(hbar Omega/2) s
    rate = (2 / D2 ** 2 + 1 / D1 ** 2) * tot + vec * (1 / D2 ** 2 - 1 / D1 ** 2) * zz * sbar \
        + coh * (1 / D2 + 1 / D1) * raman
    ener = (2 / D2 + 1 / D1) * tot + (1 / D2 - 1 / D1) * zz * sbar + raman
    return rate, ener


def pyth(t):
    t = F(t)
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def lps_spinor(t, r):
    """r = None: balanced stripe C+ = C- = 1 (norm 2, keeps the amplitudes rational)."""
    ct, st = pyth(t)
    cp, cm = (F(1), F(1)) if r is None else pyth(r)
    return {1: cp * ct, -1: cm * st}, {1: -cp * st, -1: -cm * ct}


POLS = [  # complex rational field vectors (not normalised)
    [C(1), C(0, 1), C(0)], [C(1), C(0, -1), C(0)], [C(0), C(0), C(1)], [C(1), C(0), C(0)],
    [C(1, 2), C(F(-1, 3), 1), C(F(1, 2), -2)], [C(F(2, 7), -1), C(3, F(1, 4)), C(-1, F(5, 3))],
    [C(1), C(F(9, 10), F(1, 5)), C(F(1, 10))], [C(0, 1), C(1, F(1, 8)), C(F(3, 2), F(-1, 2))]]

DRESSED = [  # (Ea, Eb, D2, D1, theta-par, C-par, hyperfine-par a, hyperfine-par b)
    # cases 1, 2: tune-out, balanced stripe, pi + sigma^h beams (h = +1, -1) on the resonant sideband,
    # beam phase chosen so that the Raman energy is negative (lower band), I_pi = 1, I_sigma = 2.
    # Balanced cases have norm 2, so rate and energy are those of two atoms.
    (POLS[2], POLS[0], F(-2, 3), F(1, 3), F(1, 7), None, F(3, 5), F(2, 3)),
    ([C(-1), C(0, 1), C(0)], POLS[2], F(-2, 3), F(1, 3), F(1, 7), None, F(3, 5), F(2, 3)),
    # case 3: sigma- light on the wrong sideband (no resonant Raman coupling)
    (POLS[2], POLS[1], F(-2, 3), F(1, 3), F(1, 7), None, F(3, 5), F(2, 3)),
    (POLS[4], POLS[5], F(-3, 5), F(2, 5), F(2, 9), F(1, 3), F(1, 2), F(4, 7)),
    (POLS[5], POLS[7], F(5, 4), F(9, 4), F(1, 5), F(2, 3), F(3, 4), F(1, 3)),
    (POLS[6], POLS[4], F(-7, 2), F(-5, 2), F(1, 4), F(0), F(2, 5), F(5, 6))]


def dressed_case(cs, **kw):
    Ea, Eb, D2, D1, t, r, ha, hb = cs
    up, dn = lps_spinor(t, r)
    return dressed_direct(Ea, Eb, D2, D1, up, dn, pyth(ha), pyth(hb)), \
        dressed_closed(Ea, Eb, D2, D1, up, dn, pyth(ha), pyth(hb), **kw)


def weight(e, q):
    """|e0|^2 + (1+q)|e+|^2 + (1-q)|e-|^2 = |e|^2 + q zeta_z."""
    return norm2(e) + q * zeta(e)[2].re


# ---------------------------------------------------------------------------
# Breit-Rabi for the 39K ground state, F=1 lower manifold, m=-1 and m=0
# ---------------------------------------------------------------------------
# Sources (all opened and checked; see proof.md Sec. 10):
#  * ground hyperfine splitting 2A = 461.719700(5) MHz: Peper et al., PRA 100, 012501 (2019),
#    arXiv:1907.02776 (for J=1/2, I=3/2 the splitting is A(I+1/2) = 2A; checked in S6).
#  * mu_B/h = 1.39962449171e10 Hz/T (CODATA 2022, NIST) = 1.39962449171 MHz/G.
#  * 4s 2S1/2 Lande g_J = 2.002295 (NIST ASD K I levels; 7 digits -> interval).
#  * 39K nuclear g-factor 0.261 in nuclear magnetons (experimental value quoted by
#    D. F. Jackson Kimball, New J. Phys. 17, 073008 (2015), arXiv:1407.2671; 3 digits -> interval),
#    converted with m_e/m_p = 5.446170214889e-4 (CODATA 2022, NIST). In the convention
#    H = A I.J + mu_B B (g_J J_z + g_I I_z), a positive nuclear moment gives g_I < 0.
ME_MP = F("5.446170214889e-4")
A_HF = I(F("461.719695"), F("461.719705")) / 2     # MHz
MU_B = F("1.39962449171")                          # MHz/G
G_J = I(F("2.0022945"), F("2.0022955"))
G_I = -I(F("0.2605"), F("0.2615")) * ME_MP


def breit_rabi(B, m):
    """Return (D, o, R) interval data for the m-subspace {|+1/2,m-1/2>, |-1/2,m+1/2>}."""
    B = F(B)
    D = (A_HF * m + MU_B * B * (G_J - G_I)) / 2
    o2 = (A_HF / 2) ** 2 * (F(4) - m * m)      # ((I+1/2)^2 - m^2) with I = 3/2
    R = (D * D + o2).sqrt()
    return D, o2, R


def kappa_sq(B):
    """|<0_low| S_+ |-1_low>|^2 = w(-1 on |-1/2,-1/2>) * w(0 on |+1/2,-1/2>)."""
    Dm, _, Rm = breit_rabi(B, -1)
    D0, _, R0 = breit_rabi(B, 0)
    w_m = (Rm + Dm) / (2 * Rm)
    w_0 = (R0 - D0) / (2 * R0)
    return w_m * w_0


def sigma_z(B, m):
    """Exact <sigma_z> = 2 <S_z> of the lower Breit-Rabi state with quantum number m."""
    D, _, R = breit_rabi(B, m)
    return -D / R


def lower_energy(B, m):
    D, _, R = breit_rabi(B, m)
    return -A_HF / 4 + MU_B * F(B) * G_I * m - R


def lower_slope(B, m):
    D, _, R = breit_rabi(B, m)
    return MU_B * G_I * m - D * MU_B * (G_J - G_I) / (2 * R)


# ---------------------------------------------------------------------------
# Physical constants (exact SI definitions or CODATA 2022 / NIST values)
# ---------------------------------------------------------------------------
# CODATA 2022 (NIST, physics.nist.gov/cuu/Constants): h, c exact; u, a0 recommended values.
H_PL = F("6.62607015e-34")       # J s (exact)
C_L = F(299792458)               # m/s (exact)
AMU = F("1.66053906892e-27")     # kg  (CODATA 2022)
A0 = F("5.29177210544e-11")      # m   (CODATA 2022)
M39 = F("38.9637064864") * AMU   # kg  (NIST Atomic Weights and Isotopic Compositions, K-39)
# NIST ASD K I levels (Sansonetti 2008): 4p 2P3/2 = 13042.896027(4) cm^-1, 4p 2P1/2 = 12985.185724(2) cm^-1
NU_D2 = C_L * 100 * I(F("13042.896023"), F("13042.896031"))   # Hz
NU_D1 = C_L * 100 * I(F("12985.185722"), F("12985.185726"))   # Hz
# NIST ASD K I lines: A_ki(D2) = 3.779e7 s^-1 (grade AAA); Gamma = A_ki; stored as Gamma/2pi in Hz
GAM_D2 = I(F("3.7785e7"), F("3.7795e7")) / (2 * PI)
A_KI_D2 = F("3.779e7")           # s^-1, NIST ASD, nominal
A_KI_D1 = F("3.734e7")           # s^-1, NIST ASD, nominal
DFS = NU_D2 - NU_D1              # Hz, fine-structure splitting (/2pi)
K3_10 = F("7e-40")               # m^6/s, |1,0> three-body coefficient (Semeghini et al.)
HBAR = H_PL / (2 * PI)


def main():
    print("PC-3991 / PC-003991 verifier: SOC stripe droplets -- partial result")
    print("Exact rational, Q(sqrt2), Laurent-polynomial, Sturm and interval checks.")
    print("pi enclosure (Machin): " + PI.fmt(20))
    print()

    # ------------------------------------------------------------------ S1
    print("S1. LPS stripe ansatz: closed-form energy per particle (Lemma 1)")
    for idx, smp in enumerate(LPS_SAMPLES):
        d = lps_energy_direct(*smp)
        cf = lps_energy_closed(*smp)
        check("sample %d: direct GP average == closed form (exact)" % (idx + 1), d == cf)
    # band bottom: k1 = kr cos2theta gives E_r sin^2 2theta - (W/2) sin 2theta
    t, kr, W = F(2, 7), F(3, 2), F(1, 3)
    ct, st = F(1 - t * t, 1 + t * t), F(2 * t, 1 + t * t)
    s, c = 2 * st * ct, ct * ct - st * st
    e_opt = lps_energy_closed(t, F(0), kr * c, kr, W, F(0), F(0), F(0), F(0), F(0))
    check("k1 = kr*cos(2theta) gives E_r s^2 - (W/2) s", e_opt == kr * kr * s * s - W / 2 * s)
    # exact eigen-spinor check (delta g = 0, balanced): ansatz is an exact GP stationary state
    t = F(1, 3)
    ct, st = F(1 - t * t, 1 + t * t), F(2 * t, 1 + t * t)
    s, c = 2 * st * ct, ct * ct - st * st
    kr = F(1)
    k1 = kr * c
    W = 4 * kr * kr * s
    up = {1: ct, -1: st}
    dn = {1: -st, -1: -ct}

    def residual(g, g12):
        nu = lmul(lconj(up), up)
        nd = lmul(lconj(dn), dn)
        res_u = {}
        res_d = {}
        for j in (1, -1):
            res_u[j] = (j * k1 - kr) ** 2 * up[j] + W / 2 * dn[j]
            res_d[j] = (j * k1 + kr) ** 2 * dn[j] + W / 2 * up[j]
        nl_u = lmul(ladd({k: g * v for k, v in nu.items()}, {k: g12 * v for k, v in nd.items()}), up)
        nl_d = lmul(ladd({k: g * v for k, v in nd.items()}, {k: g12 * v for k, v in nu.items()}), dn)
        return ladd(res_u, nl_u), ladd(res_d, nl_d)
    ru, rd = residual(F(5), F(-5))
    lam = ru[1] / up[1]
    ok = all(ru.get(j, 0) == lam * up.get(j, 0) for j in (-3, -1, 1, 3)) and \
        all(rd.get(j, 0) == lam * dn.get(j, 0) for j in (-3, -1, 1, 3))
    check("delta g = 0: balanced LPS stripe is an exact GP eigenstate (no 3k1 harmonics)", ok)
    ru, rd = residual(F(5), F(-6))
    dg = F(5) + F(-6)
    # predicted 3k1 coefficient of psi_up residual: (dg/2) * (s/2) * a_{+1}   (n_bar = 2 here: C+=C-=1)
    pred3 = dg / 2 * (2 * s / 2) * up[1]
    check("delta g != 0: 3k1 residual coefficient = (dg/2) nbar (s/2) a_+1 (exact)", ru.get(3, 0) == pred3)
    NEG_RESID = (ru.get(3, 0) == 0)
    print()

    # ------------------------------------------------------------------ S2
    print("S2. Stripe average of the LHY term: A(s) = <(1+s cos phi)^(5/2)> (Lemma 2)")
    p = F(5, 2)
    for k in range(1, 9):
        ok = all(avg_cos_check(kk) for kk in [k])
        if not ok:
            break
    check("<cos^(2k)> = C(2k,k)/4^k for k=1..8 (exact Laurent expansion)", ok)
    cs = coefs(p, 40)
    check("recurrence c_{k+1}/c_k = (p-2k)(p-2k-1)/(4(k+1)^2) matches binomials, k<=40",
          all(cs[k] == coef_direct(p, k) for k in range(41)))
    check("c_1 = 15/16, c_2 = -15/1024, c_3 = -25/16384",
          cs[1] == F(15, 16) and cs[2] == F(-15, 1024) and cs[3] == F(-25, 16384))
    # identity (4k-5)(4k-3)(k+1)^2 = 16k^4 - 33k^2 - 2k + 15 (degree 4, check 6 points)
    check("(4k-5)(4k-3)(k+1)^2 == 16k^4-33k^2-2k+15 (polynomial identity)",
          all((4 * k - 5) * (4 * k - 3) * (k + 1) ** 2 == 16 * k ** 4 - 33 * k * k - 2 * k + 15
              for k in range(-2, 4)))
    check("33k^2+2k-15 > 0 for k>=1  =>  |c_{k+1}| <= |c_k| (k/(k+1))^4 for k>=2",
          33 + 2 - 15 > 0)
    check("ratio (4k-5)(4k-3)/(16(k+1)^2) > 0 for k>=2  =>  c_k < 0 for all k>=2",
          all(cs[k] < 0 for k in range(2, 41)) and (4 * 2 - 5) * (4 * 2 - 3) > 0)
    K = 400
    cK = coefs(p, K)
    SK = sum(cK)
    A1 = I(SK - abs(cK[K]) * K / 3, SK)
    print("  A(1) enclosure from series: " + A1.fmt(12))
    A1_closed = 64 * SQRT2 / (15 * PI)
    print("  64*sqrt2/(15*pi)        : " + A1_closed.fmt(12))
    check("series enclosure of A(1) overlaps closed form 64 sqrt2/(15 pi)",
          A1.lo <= A1_closed.hi and A1_closed.lo <= A1.hi)
    check("A(1) > 61/32  =>  A(s) >= 1 + 15s^2/16 - s^4/32 on [0,1]", A1.lo > F(61, 32))
    NEG_A1 = (A1.hi <= F(61, 32))
    # A'(1) = 4 sqrt2 / pi : sum k c_k * 2
    Ap1 = sum(2 * k * cK[k] for k in range(K + 1))
    print("  partial sum of A'(1) series (upper bound): " + sci(Ap1, 10))
    check("A'(1) partial sum >= 4 sqrt2/pi (all later terms negative)",
          Ap1 >= (4 * SQRT2 / PI).lo)
    print()

    # ------------------------------------------------------------------ S3
    print("S3. Polynomial bounds on R(s) = (1+s^2/2)^3 / A(s)^2, y = s^2 (Lemma 3)")
    U = [F(1), F(15, 16), F(-15, 1024)]        # upper bound for A
    L = [F(1), F(15, 16), F(-1, 32)]           # lower bound for A
    cube = pmul(pmul([F(1), F(1, 2)], [F(1), F(1, 2)]), [F(1), F(1, 2)])
    P1 = padd(pmul(L, L), cube, F(-1))
    q1 = divide_by_y(ptrim(P1), 1)
    print("  P1/y coefficients: " + ", ".join(str(x) for x in q1))
    check("L(y) > 0 on [0,1]", positive_on(L, F(0), F(1)))
    check("P1/y > 0 on [0,1]  =>  R(s) <= 1  (Sturm)", positive_on(q1, F(0), F(1)))
    P2 = padd(cube, pmul([F(1), F(-3, 8)], pmul(U, U)), F(-1))
    q2 = divide_by_y(ptrim(P2), 2)
    print("  P2/y^2 coefficients: " + ", ".join(str(x) for x in q2))
    check("U(y) > 0 on [0,1]", positive_on(U, F(0), F(1)))
    check("P2/y^2 > 0 on [0,1]  =>  R(s) >= 1 - 3 s^2/8  (Sturm)", positive_on(q2, F(0), F(1)))
    P2bad = padd(cube, pmul([F(1), F(-1, 4)], pmul(U, U)), F(-1))
    NEG_R = positive_on(divide_by_y(ptrim(P2bad), 1), F(0), F(1))
    print()

    # ------------------------------------------------------------------ S4
    print("S4. Bulk minimisation over density (Lemma 4) and Petrov consistency")
    ok = True
    for (al, be) in [(F(-3), F(2)), (F(-1, 7), F(5, 3)), (F(-11, 2), F(1, 9))]:
        tt = -2 * al / (3 * be)      # t = sqrt(n) at optimum
        e = al * tt ** 2 + be * tt ** 3
        de = 2 * al * tt + 3 * be * tt * tt
        ok &= (de == 0) and (e == 4 * al ** 3 / (27 * be ** 2))
        for fac in (F(11, 10), F(9, 10), F(1001, 1000), F(999, 1000), F(1, 2), F(3)):
            ok &= al * (tt * fac) ** 2 + be * (tt * fac) ** 3 > e
        ok &= tt > 0
    check("min_n (alpha n + beta n^(3/2)) = 4 alpha^3/(27 beta^2) at sqrt(n) = -2alpha/(3beta)", ok)
    ok = True
    okn = True
    bad = True
    for (Pp, hb, m, a, da) in [(F(22, 7), F(3, 2), F(5), F(7, 3), F(-1, 5)),
                               (F(355, 113), F(1, 3), F(2, 9), F(46), F(-3)),
                               (F(3), F(5), F(1, 2), F(1, 10), F(-1, 100))]:
        dgv = 4 * Pp * hb ** 2 * da / m
        B2 = 64 * (4 * Pp) ** 5 * hb ** 4 * a ** 5 / (225 * Pp ** 4 * m ** 2)  # B^2 (Petrov, symmetric)
        ED = abs(dgv) ** 3 / (432 * B2)
        n0 = dgv ** 2 / (36 * B2)
        ok &= ED == F(25, 49152) * Pp ** 2 * hb ** 2 * abs(da) ** 3 / (m * a ** 5)
        okn &= n0 == F(25, 16384) * Pp * da ** 2 / a ** 5
        bad &= ED == F(25, 768) * Pp ** 2 * hb ** 2 * abs(da) ** 3 / (m * a ** 5)
    check("E_D = |dg|^3/(432 B^2) = (25 pi^2/49152) hbar^2 |da|^3/(m a^5) (Lemma 4 + Petrov Eq. (5))", ok)
    check("n0 = (25 pi/16384) da^2/a^5 (total density)", okn)
    NEG_ED = bad
    # Petrov PRL 115, 155302, Eq. (7) (equal masses): n_i = (25 pi/1024) da^2/(a11 a22 sqrt(a_ii) (sqrt a11+sqrt a22)^5).
    # With a11 = a22 = q^2 (q rational): n_1 + n_2 must equal our n0.
    ok = True
    for (Pp, q, da) in [(F(22, 7), F(7), F(-3)), (F(355, 113), F(3, 2), F(-1, 5))]:
        a = q * q
        ni = F(25, 1024) * Pp * da ** 2 / (a * a * q * (2 * q) ** 5)
        ok &= 2 * ni == F(25, 16384) * Pp * da ** 2 / a ** 5
    check("our n0 == n_1 + n_2 of Petrov Eq. (7) at a11 = a22", ok)
    # Petrov equal-mass f(1, x, y) = sum_pm (1 + y pm sqrt((1-y)^2 + 4xy))^(5/2) / (4 sqrt2):
    # at x = 1 the root is exactly 1+y, the minus branch vanishes, and 2^(5/2) = 4 sqrt2, so f = (1+y)^(5/2).
    ok = all((1 - y) ** 2 + 4 * y == (1 + y) ** 2 for y in (F(0), F(1, 3), F(2), F(7, 5), F(9)))
    ok &= (Q2(4) * Q2(0, 1)) * (Q2(4) * Q2(0, 1)) == Q2(32)       # (4 sqrt2)^2 = 2^5
    check("Petrov Eq. (5) at g12^2 = g11 g22 (equal masses): f = (1+y)^(5/2), i.e. (g11 n1 + g22 n2)^(5/2)", ok)
    # Li-Pitaevskii-Stringari PRL 108, 225301, Eqs. (6), (7), (9), (11) (units hbar = m = 1, E_r = k0^2/2).
    ok = True
    for (t, k0, Om, n1, g, g12, uq) in [(F(1, 3), F(2), F(3, 2), F(1, 5), F(1), F(1, 2), F(1)),
                                        (F(2, 5), F(1), F(1, 3), F(1, 7), F(2), F(-5, 2), F(9, 25)),
                                        (F(1, 4), F(3, 2), F(2), F(1, 3), F(1), F(-11, 10), F(0))]:
        ct, st = F(1 - t * t, 1 + t * t), F(2 * t, 1 + t * t)
        s_, c_ = 2 * st * ct, ct * ct - st * st
        k1 = k0 * c_
        G1 = n1 * (g + g12) / 4
        G2 = n1 * (g - g12) / 4
        bL = uq / 4                                   # LPS beta = |C1|^2 |C2|^2 = u/4
        FL = (k0 * k0 - 2 * G2) + 4 * (G1 + 2 * G2) * bL
        sqrt_k = k0 * s_                              # sqrt(k0^2 - k1^2) = k0 s
        eq6 = k0 * k0 / 2 - Om / (2 * k0) * sqrt_k - FL * k1 * k1 / (2 * k0 * k0) + G1 * (1 + 2 * bL)
        Er = k0 * k0 / 2
        ours = Er * s_ * s_ - Om / 2 * s_ + G1 * (1 + uq * s_ * s_ / 2) + G2 * (1 - uq) * c_ * c_
        ok &= eq6 == ours
        # Eq. (9) branch minima and Eq. (11) transition
        eS = G1 - Om * Om / (8 * (k0 * k0 + G1))
        eP = G1 + G2 - Om * Om / (8 * (k0 * k0 - 2 * G2))
        ok &= eS == G1 - Om * Om / (16 * (Er + G1 / 2))      # our stripe minimum over s
        ok &= eP == G1 + G2 - Om * Om / (16 * (Er - G2))     # our plane-wave minimum over s
        if G1 + 2 * G2 != 0:
            Om2c = 4 * (k0 * k0 + G1) * (k0 * k0 - 2 * G2) * 2 * G2 / (G1 + 2 * G2)
            ok &= (G1 - Om2c / (8 * (k0 * k0 + G1))) == (G1 + G2 - Om2c / (8 * (k0 * k0 - 2 * G2)))
    check("Lemma 1 == LPS Eq. (6) with beta=u/4; branch minima == LPS Eq. (9); equal at LPS Eq. (11)", ok)
    # composition identity (Proposition 3(d))
    ok = True
    for (g11, g22, g12) in [(F(35), F(58), F(-53)), (F(2), F(7), F(-5)), (F(1), F(1), F(-3, 2))]:
        gb = (g11 + g22) / 2
        ok &= (gb + g12) * (gb - g12) - (g11 - g22) ** 2 / 4 == g11 * g22 - g12 * g12
    check("(gbar+g12)(gbar-g12) - (g11-g22)^2/4 == g11 g22 - g12^2 (exact)", ok)
    print()

    # ------------------------------------------------------------------ S5
    print("S5. Raman photon scattering: spin-averaged bound (Theorem 4(b))")
    # SOS identities in Q(sqrt2)
    N = [Q2(2), Q2(4), Q2(3)]                       # 3x^2 + 4x + 2
    xx1 = [Q2(0), Q2(1), Q2(1)]                     # x(x+1)
    lhs_out = [N[i] - 2 * R2 * xx1[i] for i in range(3)]
    sq_out = q2poly_mul([R2, R2 - 1], [R2, R2 - 1])  # ((sqrt2-1)x + sqrt2)^2
    check("3x^2+4x+2 - 2sqrt2 x(x+1) == ((sqrt2-1)x+sqrt2)^2", all(lhs_out[i] == sq_out[i] for i in range(3)))
    lhs_in = [N[i] + 2 * R2 * xx1[i] for i in range(3)]
    sq_in = q2poly_mul([R2, R2 + 1], [R2, R2 + 1])
    check("3x^2+4x+2 + 2sqrt2 x(x+1) == ((sqrt2+1)x+sqrt2)^2", all(lhs_in[i] == sq_in[i] for i in range(3)))
    for x0, lab in [(Q2(-2, -1), "-2-sqrt2"), (Q2(-2, 1), "-2+sqrt2")]:
        Nv = q2poly_eval(N, x0)
        Dv = q2poly_eval(xx1, x0)
        Dabs = Dv if Dv.sign() > 0 else -Dv
        check("g(%s) = 2 sqrt2 exactly" % lab, Nv == 2 * R2 * Dabs)
    xt = F(-2, 3)
    check("scalar tune-out at x=-2/3: 2/x + 1/(x+1) = 0", 2 / xt + 1 / (xt + 1) == 0)
    gt = (3 * xt * xt + 4 * xt + 2) / abs(xt * (xt + 1))
    check("g(-2/3) = 3 exactly (tune-out costs factor 3/(2 sqrt2) ~ 1.0607)", gt == 3)
    NEG_G3 = all((N[i] - 3 * xx1[i]).sign() >= 0 for i in range(3)) and \
        (q2poly_eval(N, Q2(-2, -1)) - 3 * q2poly_eval(xx1, Q2(-2, -1))).sign() >= 0
    xb = F(-1, 2)
    NEG_TUNE = (2 / xb + 1 / (xb + 1) == 0)
    # operator-norm lemma for w.sigma, complex w
    ok = True
    wsamp = [[C(1, 2), C(-3, 1), C(F(1, 2), -2)], [C(0, 1), C(1), C(0)],
             [C(F(2, 3), F(-1, 5)), C(F(7, 4), 3), C(-1, F(1, 9))]]
    for w in wsamp:
        M = mat_wsig(w)
        MM = mat_mul(mat_dag(M), M)
        wc = [x.conj() for x in w]
        v = cross(wc, w)
        iv = [IU * x for x in v]       # real vector i (w* x w)
        w2 = sum(x.abs2() for x in w)
        rhs = [[C(w2) + iv[2], iv[0] - IU * iv[1]], [iv[0] + IU * iv[1], C(w2) - iv[2]]]
        ok &= all(MM[i][j] == rhs[i][j] for i in range(2) for j in range(2))
        ok &= all(x.im == 0 for x in iv)
        ivn2 = sum(x.re * x.re for x in iv)
        ok &= ivn2 <= w2 * w2                       # |w* x w| <= |w|^2
        ok &= (M[0][1].abs2() <= 2 * w2)            # |w_x - i w_y|^2 <= 2|w|^2
    check("(w.s)^dag(w.s) = |w|^2 + i(w* x w).s, |i w* x w| <= |w|^2, |w_x-iw_y|^2<=2|w|^2", ok)
    # pi + sigma example attains the bound
    ea = [C(0), C(0), C(1)]
    eb = [C(1), C(0, 1), C(0)]          # sqrt2 * sigma polarisation; normalise via |eb|^2 = 2
    w = zeta(ea, eb)
    w2 = sum(x.abs2() for x in w)
    eb2 = sum(x.abs2() for x in eb)
    check("pi + sigma beams (90 deg): |w|^2 = |ea|^2|eb|^2 and |w_x-iw_y|^2 = 2|w|^2",
          w2 == eb2 and mat_wsig(w)[0][1].abs2() == 2 * w2)
    print()

    # ----------------------------------------------------------------- S5b
    print("S5b. State-resolved photon scattering (Theorem 4(a),(c),(d))")
    one6 = [[C(1 if i == j else 0) for j in range(6)] for i in range(6)]
    zero6 = [[C(0)] * 6 for _ in range(6)]
    ok = mm(P3X3, P3X3) == [[3 * x for x in r] for r in P3X3]
    ok &= mm(P1X3, P1X3) == [[3 * x for x in r] for r in P1X3]
    ok &= mm(P3X3, P1X3) == zero6
    ok &= all(P3X3[i][j] + P1X3[i][j] == 3 * one6[i][j] for i in range(6) for j in range(6))
    ok &= sum((P3X3[i][i] for i in range(6)), C(0)) == C(12) and sum((P1X3[i][i] for i in range(6)), C(0)) == C(6)
    check("P_{3/2} = (2+L.s)/3 and P_{1/2} = (1-L.s)/3 are orthogonal projectors of rank 4 and 2, sum = 1", ok)
    ok = okc = True
    mut_sign = mut_amp = True
    for e in POLS:
        for (D2, D1) in ((F(-2, 3), F(1, 3)), (F(3, 7), F(10, 7)), (F(-9, 4), F(-5, 4))):
            shift = [[contract(P3X3, e)[a][b] * C(1 / D2) + contract(P1X3, e)[a][b] * C(1 / D1)
                      for b in range(2)] for a in range(2)]
            ok &= shift == spin_op(e, 1 / D2, 1 / D1)
            mut_sign &= shift == spin_op(e, 1 / D2, 1 / D1, sign=-1)
            chan = scatter_by_channels(e, D2, D1)
            okc &= chan == spin_op(e, 1 / D2 ** 2, 1 / D1 ** 2)
            mut_amp &= (chan[0][0] + chan[1][1]).re / 2 == (2 / D2 + 1 / D1) ** 2 * norm2(e) / 3
    check("light shift from projectors == (2/D2+1/D1)|E|^2 + (1/D2-1/D1) zeta.s, zeta = -i E* x E", ok)
    check("sum over final states of |Kramers-Heisenberg amplitude|^2 == "
          "(2/D2^2+1/D1^2)|E|^2 + (1/D2^2-1/D1^2) zeta.s", okc)
    ok = True
    for h, e in ((1, POLS[0]), (-1, POLS[1])):          # |e|^2 = 2
        for a, sz in ((0, 1), (1, -1)):
            ok &= contract(P3X3, e)[a][a] == C(2 * (2 + h * sz))
            ok &= contract(P1X3, e)[a][a] == C(2 * (1 - h * sz))
    check("sigma^h light: D2, D1 line strengths (2 + h s_z)/3, (1 - h s_z)/3 (Grimm et al., Sec. II B)", ok)
    res = [dressed_case(cs) for cs in DRESSED]
    check("dressed atom, 6 cases: full-field average over x and beat period == closed form, "
          "rate and light shift (exact)", all(d == c for d, c in res))
    check("the coherence term is nonzero in cases 1,2,4,5,6 and zero in case 3 (wrong sideband)",
          [dressed_case(cs, coh=0)[1][0] == r[1][0] for cs, r in zip(DRESSED, res)]
          == [False, False, True, False, False, False])
    ok = True
    for h, cs, r in ((1, DRESSED[0], res[0]), (-1, DRESSED[1], res[1])):
        up_, dn_ = lps_spinor(cs[4], cs[5])
        (ca_, sa_h), (cb_, sb_h) = pyth(cs[6]), pyth(cs[7])
        s_ = -sum(up_[j] * dn_[j] for j in (1, -1))      # norm 2: s = -2 <up* dn> / 2
        sb_m = ((ca_ ** 2 - sa_h ** 2) + (cb_ ** 2 - sb_h ** 2)) / 2
        ok &= sum(v * v for v in up_.values()) == sum(v * v for v in dn_.values()) == 1 and s_ > 0
        # Gsc/Gbar = 1 - (h/2) f sbar - kappa s sqrt(I_pi I_sig)/(sqrt2 (I_pi+I_sig)), f = I_sig/(I_pi+I_sig) = 2/3
        ok &= r[0][0] / 2 / (F(27, 2) * 3) == 1 - F(h, 2) * F(2, 3) * sb_m - cb_ * sa_h * s_ / 3
    check("balanced stripe at tune-out, pi + sigma^h: formula used in S7 == direct dressed-atom average (I_sigma = 2 I_pi, exact)", ok)
    MUT_NOVEC = all(d[0] == dressed_case(cs, vec=0)[1][0] for cs, (d, _) in zip(DRESSED, res))
    MUT_VSIGN = mut_sign
    MUT_NOCOH = all(d[0] == dressed_case(cs, coh=0)[1][0] for cs, (d, _) in zip(DRESSED, res))
    MUT_CSIGN = all(d[0] == dressed_case(cs, coh=-1)[1][0] for cs, (d, _) in zip(DRESSED, res))
    MUT_AMP = mut_amp
    # v(x) = (2x+1)/(3x^2+4x+2), range [-1, 1/2]
    ok = True
    for x in (F(-2, 3), F(-1, 2), F(3), F(-5), F(1, 9)):
        vv = (1 / x ** 2 - 1 / (x + 1) ** 2) / (2 / x ** 2 + 1 / (x + 1) ** 2)
        ok &= vv == (2 * x + 1) / (3 * x * x + 4 * x + 2)
        ok &= 1 / x + 1 / (x + 1) == (2 * x + 1) / (x * (x + 1))
    for x in (F(-1), F(0), F(1)):                       # two quadratic identities, 3 points each
        ok &= (3 * x * x + 4 * x + 2) + (2 * x + 1) == 3 * (x + 1) ** 2
        ok &= (3 * x * x + 4 * x + 2) - 2 * (2 * x + 1) == 3 * x * x
    check("v(x) = (2x+1)/(3x^2+4x+2) with 1+v = 3(x+1)^2/N, 1-2v = 3x^2/N  =>  -1 <= v <= 1/2", ok)
    vt = (2 * xt + 1) / (3 * xt * xt + 4 * xt + 2)
    check("at tune-out: v = -1/2 and Delta_FS (1/D2 + 1/D1) = 3/2", vt == F(-1, 2) and 1 / xt + 1 / (xt + 1) == F(3, 2))
    # geometry optimum
    ok = okw = True
    for ea in POLS:
        for eb in POLS:
            wv = zeta(ea, eb)
            wm = (wv[0] - IU * wv[1]).abs2()
            bp = eb[0] - IU * eb[1]                     # sqrt2 * e_+ component of beam b
            am = ea[0] + IU * ea[1]                     # sqrt2 * e_- component of beam a
            okw &= wm == (eb[2] * am.conj() - ea[2].conj() * bp).abs2()
            for q in (F(0), F(1, 27), F(-1, 27), F(1, 6), F(-1, 2), F(9, 10)):
                ok &= 2 * weight(ea, q) * weight(eb, q) >= (1 - abs(q)) * wm
    check("|w_x - i w_y|^2 == 2 |b_0 a_-^* - a_0^* b_+|^2 (exact, 64 beam pairs)", okw)
    check("geometry lemma 2 Q_q(a) Q_q(b) >= (1-|q|) |w_x - i w_y|^2 (64 pairs x 6 values of q)", ok)
    ok = True
    for q in (F(1, 27), F(-1, 27), F(1, 6), F(-1, 2)):
        ea, eb = (POLS[1], POLS[2]) if q > 0 else (POLS[2], POLS[0])     # sigma- for q>0, sigma+ for q<0
        wv = zeta(ea, eb)
        ok &= 2 * weight(ea, q) * weight(eb, q) == (1 - abs(q)) * (wv[0] - IU * wv[1]).abs2()
    check("equality: pi + sigma beams with helicity h = -sign(q)", ok)
    # original claim: no geometry beats the spin-averaged optimum, i.e. 2 Q Q >= |w-|^2 also for q != 0
    MUT_GEOM = all(2 * weight(ea, q) * weight(eb, q) >= (zeta(ea, eb)[0] - IU * zeta(ea, eb)[1]).abs2()
                   for ea in POLS for eb in POLS for q in (F(1, 27), F(-1, 27)))
    print()

    # ------------------------------------------------------------------ S6
    print("S6. 39K data: model tune-out wavelength, Breit-Rabi kappa, Zeeman slopes")
    nu_t = NU_D2 + xt * DFS
    lam_t = C_L / nu_t
    print("  NIST D lines: nu_D2 in %s Hz ; nu_D1 in %s Hz ; Delta_FS in %s Hz ; Gamma/2pi in %s Hz"
          % (NU_D2.fmt(10), NU_D1.fmt(10), DFS.fmt(8), GAM_D2.fmt(5)))
    print("  model scalar tune-out (x=-2/3): lambda in %s nm" % (lam_t * 10 ** 9).fmt(9))
    dl = lam_t * 10 ** 9 - F("768.97")
    check("model tune-out within 0.01 nm of the ICFO value 768.97 nm",
          dl.gt(F(-1, 100)) and dl.lt(F(1, 100)))
    lam_o1 = C_L / (NU_D2 + (-2 + SQRT2) * DFS)
    lam_o2 = C_L / (NU_D2 + (-2 - SQRT2) * DFS)
    print("  optimal detunings: x=-2+sqrt2 -> lambda in %s m; x=-2-sqrt2 -> %s m"
          % (lam_o1.fmt(7), lam_o2.fmt(7)))
    Dz1, _, Rz1 = breit_rabi(F(0), 1)
    # zero field: F=2 stretched state energy 3A/4 versus F=1 lower-branch energy -A/4 - R(m=1)
    split = F(3, 4) * A_HF - (-A_HF / 4 - Rz1)
    check("Breit-Rabi at B=0 reproduces the hyperfine splitting 2A = 461.719700(5) MHz",
          split.lo >= F("461.719695") - F(1, 10 ** 6) and split.hi <= F("461.719705") + F(1, 10 ** 6))
    k0 = kappa_sq(F(0))
    check("kappa^2(B=0) = 1/8 exactly-enclosed (low-field |<1,0|S+|1,-1>|^2)", k0.contains(F(1, 8)))
    NEG_KAPPA = k0.contains(F(1, 4))
    for B in (F("56.0"), F("56.5"), F("57.3")):
        k2 = kappa_sq(B)
        kap = k2.sqrt()
        dE = lower_energy(B, 0) - lower_energy(B, -1)
        dEp = lower_energy(B, 1) - lower_energy(B, 0)
        sl = lower_slope(B, 0) - lower_slope(B, -1)
        print("  B=%s G: kappa in %s ; E(0)-E(-1) in %s MHz ; E(+1)-E(0) in %s MHz ; d(E0-E-1)/dB in %s MHz/G"
              % (sci(B, 4), kap.fmt(5), dE.fmt(6), dEp.fmt(6), sl.fmt(5)))
    kap565 = kappa_sq(F("56.5")).sqrt()
    slope565 = lower_slope(F("56.5"), 0) - lower_slope(F("56.5"), -1)
    qz = (lower_energy(F("56.5"), 1) - lower_energy(F("56.5"), 0)) - \
        (lower_energy(F("56.5"), 0) - lower_energy(F("56.5"), -1))
    check("kappa(56.5 G) in [0.37, 0.38]", kap565.gt(F("0.37")) and kap565.lt(F("0.38")))
    check("third level |1,+1> off-resonant: |quadratic Zeeman offset| > 5 MHz at 56.5 G",
          qz.gt(5) or qz.lt(-5))
    print("  quadratic-Zeeman offset of |1,+1> at 56.5 G: %s MHz" % qz.fmt(5))
    # electron-spin polarisation of the two states (reviewer point)
    check("<sigma_z>(B=0) = +1/2, 0, -1/2 for m = -1, 0, +1",
          sigma_z(F(0), -1).contains(F(1, 2)) and sigma_z(F(0), 0).contains(0) and sigma_z(F(0), 1).contains(F(-1, 2)))
    for B in (F("56.0"), F("56.5"), F("57.3")):
        sa_, sb_ = sigma_z(B, -1), sigma_z(B, 0)
        print("  B=%s G: <sigma_z> = 2<S_z>: |1,-1> in %s ; |1,0> in %s ; balanced mean in %s"
              % (sci(B, 4), sa_.fmt(5), sb_.fmt(5), ((sa_ + sb_) / 2).fmt(4)))
    sza, szb = sigma_z(F("56.5"), -1), sigma_z(F("56.5"), 0)
    szm = (sza + szb) / 2
    check("56.5 G: <sigma_z> is +0.178 for |1,-1>, -0.324 for |1,0>, mean -0.073 (each to 0.001)",
          sza.gt(F("0.177")) and sza.lt(F("0.179")) and szb.gt(F("-0.325")) and szb.lt(F("-0.323"))
          and szm.gt(F("-0.074")) and szm.lt(F("-0.072")))
    ok = True
    for m_, sz_ in ((-1, sza), (0, szb)):               # Hellmann-Feynman: dE/dB = mu_B (g_J <S_z> + g_I <I_z>)
        hB_ = F(1, 100)
        fd_ = (lower_energy(F("56.5") + hB_, m_) - lower_energy(F("56.5") - hB_, m_)) / (2 * hB_)
        sz2 = 2 * (fd_ / MU_B - G_I * m_) / (G_J - G_I)
        ok &= sz2.lo - F(1, 10 ** 3) <= sz_.hi and sz_.lo <= sz2.hi + F(1, 10 ** 3) and sz2.hi - sz2.lo < F(1, 10 ** 2)
    check("<sigma_z> agrees with the Hellmann-Feynman energy slope to 1e-3 (independent route)", ok)
    MUT_CANCEL = szm.contains(0)
    MUT_BARE0 = sza.contains(0) and szb.contains(0)
    # slope via finite difference consistency (exact enclosures)
    hB = F(1, 100)
    fd = ((lower_energy(F("56.5") + hB, 0) - lower_energy(F("56.5") + hB, -1)) -
          (lower_energy(F("56.5") - hB, 0) - lower_energy(F("56.5") - hB, -1))) / (2 * hB)
    check("analytic Zeeman slope agrees with centred difference to 1e-4 MHz/G",
          fd.lo - F(1, 10 ** 4) <= slope565.hi and slope565.lo <= fd.hi + F(1, 10 ** 4))
    print()

    # ------------------------------------------------------------------ S7
    print("S7. 39K design point (Theorem 1 hypotheses + feasibility numbers)")
    lam = lam_t                             # tune-out Raman wavelength
    ErH = H_PL / (4 * M39 * lam * lam)      # E_r/h for 90-degree beams, Hz
    d0 = lam / SQRT2                        # stripe period at Omega -> 0
    print("  Raman: lambda = tune-out, 90-degree pi+sigma geometry; E_r/h in %s Hz ; d0 = %s m"
          % (ErH.fmt(6), d0.fmt(6)))
    abar = F("46.5")
    dA = F("35.1") - F("57.9")             # a11 - a22 (Sanz et al., 56.000 G), illustrative
    s0 = F(3, 10)
    WE = 4 * s0                            # hbar*Omega / E_r
    ratio_min = 3 * GAM_D2 / (SQRT2 * kap565 * DFS)   # Gamma_sc/Omega_R at tune-out (optimal geometry)
    print("  Gamma_sc/Omega_R at tune-out with kappa(56.5G): %s" % ratio_min.fmt(5))
    print("  hbar*Omega = %s E_r ; target contrast s0 = %s" % (sci(WE, 3), sci(s0, 3)))
    OmR = WE * ErH * 2 * PI                 # rad/s
    Gsc = ratio_min * OmR
    print("  Raman Rabi frequency Omega_R = %s rad/s ; SPIN-AVERAGED photon scattering rate Gbar = %s 1/s"
          % (OmR.fmt(5), Gsc.fmt(5)))
    print("  state-resolved rates, pi + sigma^h beams of equal intensity at 90 deg, B = 56.5 G:")
    print("    rate/Gbar = 1 - (h/4)<sigma_z> - (sqrt2 kappa/4) s   (balanced stripe: <sigma_z> = mean)")
    cohf = SQRT2 * kap565 / 4
    print("    coherence coefficient sqrt2 kappa/4 = %s ; coherence term at s0: -%s" % (cohf.fmt(5), (cohf * s0).fmt(4)))
    rate = {}
    env = []
    for h in (1, -1):
        fa = 1 - F(h, 4) * sza
        fb = 1 - F(h, 4) * szb
        fm = 1 - F(h, 4) * szm
        fs = fm - cohf * s0
        rate[h] = (Gsc * fa, Gsc * fb, Gsc * fm, Gsc * fs)
        disc = (((fa - fb) / 2) ** 2 + cohf ** 2).sqrt()
        env.append((Gsc * (fm - disc), Gsc * (fm + disc)))
        lab = "sigma+" if h == 1 else "sigma-"
        print("    %s: |1,-1> %s ; |1,0> %s ; incoherent 50:50 %s ; stripe s0 %s 1/s"
              % (lab, rate[h][0].fmt(4), rate[h][1].fmt(4), rate[h][2].fmt(4), rate[h][3].fmt(4)))
        print("      stripe/Gbar %s ; stripe time %s s ; photons per stripe atom in 25 ms %s"
              % (fs.fmt(4), rate[h][3].inv().fmt(4), (rate[h][3] * F(25, 1000)).fmt(3)))
        print("      range over ALL pseudo-spin states: %s to %s 1/s"
              % (sci(env[-1][0].lo, 4, "down"), sci(env[-1][1].hi, 4, "up")))
    qst = vt * szm                                      # q = v(x) <sigma_z>, balanced stripe at tune-out
    gmin = Gsc * ((1 - qst).sqrt() - cohf * s0)         # q > 0, so |q| = q
    print("  exact minimum over all two-beam geometries at fixed Omega_R, stripe s0: %s 1/s -> time <= %s s"
          % (gmin.fmt(4), gmin.inv().fmt(4)))
    qmax = -szb / 2
    glow = Gsc * ((1 - qmax).sqrt() - cohf)
    print("  lower bound, any geometry and any pseudo-spin state at fixed Omega_R: %s 1/s -> time <= %s s"
          % (glow.fmt(4), glow.inv().fmt(4)))
    check("q = v <sigma_z> > 0 for the stripe: sigma- is the favourable helicity, stripe minimum < Gbar",
          qst.gt(0) and gmin.lt(Gsc) and rate[-1][3].lt(rate[1][3]) and gmin.lo <= rate[-1][3].hi)
    check("stripe rates: sigma+ in [0.632, 0.633], sigma- in [0.608, 0.610] 1/s; both differ from Gbar = 0.646",
          rate[1][3].gt(F("0.632")) and rate[1][3].lt(F("0.633")) and rate[-1][3].gt(F("0.608"))
          and rate[-1][3].lt(F("0.610")) and Gsc.gt(F("0.646")))
    gall = env[0][1]                                    # sigma+ envelope top is the largest
    check("every pseudo-spin state, either helicity: 0.54 < rate < 0.76 1/s; photons in 25 ms < 0.02",
          all(e[0].gt(F("0.54")) and e[1].lt(F("0.76")) and (e[1] * F(25, 1000)).lt(F(2, 100)) for e in env)
          and env[1][1].lt(gall))
    brk = (1 + szm).sqrt() - kap565 * s0 / SQRT2
    print("  all-detuning stripe bound: Gsc/Omega_R >= f * 2 Gamma/(kappa Delta_FS), f >= %s" % sci(brk.lo, 4, "down"))
    check("all-detuning state-resolved bound is positive: f > 0.88", brk.gt(F("0.88")))
    vls = WE * ErH * (sza - szb) / (2 * SQRT2 * kap565)
    print("  vector light shift of the Raman resonance, E(0)-E(-1), equal intensities: h * %s Hz" % vls.fmt(4))
    MUT_AVG = any(r[i].lo <= Gsc.hi and Gsc.lo <= r[i].hi for r in rate.values() for i in (0, 1, 3))
    MUT_LONGEST = Gsc.inv().hi >= rate[-1][3].inv().lo
    lsr = A_KI_D1 * NU_D2 ** 3 / (A_KI_D2 * NU_D1 ** 3)
    gfac = (NU_D2 + xt * DFS) ** 3 / NU_D2 ** 3
    print("  model error: D1:D2 dipole strength ratio per unit weight %s ; Gamma(omega_L)/Gamma(D2) = %s"
          % (lsr.fmt(5), gfac.fmt(5)))
    check("equal reduced dipole strengths for D1 and D2 hold to 0.2 percent (nominal NIST A_ki)",
          lsr.gt(F("0.998")) and lsr.lt(F("1.002")))
    print()
    print("  table (abar = 46.5 a0; da = abar + a12 is the balanced-stripe attraction):")
    print("  da/a0 | n0 [m^-3] | E_D/h [Hz] | E_D/E_r | r=sqrt(3E_D/8E_r) | s_PW | 3-body rate est. [1/s] | stripe Gsc sigma+ [1/s] | stripe Gsc sigma- [1/s] | 3-body/Gsc: stripe, any state")
    allok = True
    for da in (F(-1), F(-2), F(-3), F(-5)):
        a = abar * A0
        dal = da * A0
        a12 = da - abar
        n0 = F(25, 16384) * PI * dal * dal / a ** 5
        EDH = F(25) * H_PL / (196608 * M39) * abs(dal) ** 3 / a ** 5
        rho = EDH / ErH
        rr = (I(3) * rho / 8).sqrt()
        sPW2 = 1 - abs(da) / (abar - a12)
        sPW = I(sPW2).sqrt()
        hyp1 = rho.lt(F(8, 3))
        hyp2 = (s0 * (1 + rr)).lt(sPW)
        smax = s0 * (1 + rr)
        stab = ((abar - a12) * (1 - smax * smax)).gt(F(15, 16) * smax * smax * abs(da))
        g3 = K3_10 * (n0 / 2) ** 2
        smin = s0 * (1 - rr)
        gp, gm = [I((Gsc * (1 - F(h, 4) * szm - cohf * smax)).lo, (Gsc * (1 - F(h, 4) * szm - cohf * smin)).hi)
                  for h in (1, -1)]
        allok &= hyp1 and hyp2 and stab and gp.hi < g3.lo and gm.hi < g3.lo and gall.hi < g3.lo
        mst = I((g3 / gp).lo, (g3 / gm).hi)
        print("  %5s | %s | %s | %s | %s | %s | %s | %s | %s | %s, > %s" % (
            str(da), n0.fmt(3), sci(EDH, 3), rho.fmt(3), rr.fmt(3), sPW.fmt(4), g3.fmt(3), gp.fmt(3), gm.fmt(3),
            mst.fmt(3), sci((g3 / gall).lo, 3, "down")))
        if da == -3:
            ED3, rho3, rr3, n03, a123 = EDH, rho, rr, n0, a12
    check("Theorem 1 hypotheses (E_D<8E_r/3, s0(1+r)<s_PW), beta-curvature condition, and "
          "state-resolved Gsc (both helicities, whole s* window, and every pseudo-spin state) < 3-body estimate "
          "hold for da in {-1,-2,-3,-5} a0", allok)
    # contrast window and binding at da = -3 a0
    print("  at da = -3 a0: contrast s* in %s ; binding >= E_D(1-3s0^2/8) = %s Hz"
          % ((s0 * (1 - rr3)).fmt(4) + " .. " + (s0 * (1 + rr3)).fmt(4),
             sci(ED3 * (1 - F(3, 8) * s0 * s0), 4)))
    print("  spin-averaged photon-scattering time 1/Gbar in %s s" % Gsc.inv().fmt(4))
    # MF part of the compensating detuning and field tolerance (linear response, labelled estimate)
    G2H = n03 * (abar - a123) * A0 * H_PL / (4 * PI * M39)   # G2/h = n (abar-a12) a0 hbar/(2m h)
    dcH = -n03 * dA * A0 * H_PL / (2 * PI * M39)              # hbar delta_c/h (MF part) = -n(g11-g22)/(2h)
    print("  G2/h = %s Hz ; MF part of compensating detuning delta_c/2pi = %s Hz" % (G2H.fmt(4), dcH.fmt(4)))
    # linear response: beta = -(hbar d_eps/2) c / E''(0), E''(0) >= 2 G2 c^2 - (7/8) s^2 |G1|
    G1H = n03 * F(3) * A0 * H_PL / (4 * PI * M39)        # |G1|/h = n |da| a0 hbar/(2m h)
    cc = I(1 - s0 * s0).sqrt()
    Epp = 2 * G2H * cc * cc - F(7, 8) * s0 * s0 * G1H
    print("  |G1|/h = %s Hz ; lower bound on beta-curvature E''(0)/h = %s Hz" % (G1H.fmt(4), Epp.fmt(4)))
    tolH = F(2, 10) * Epp / cc             # |hbar d_eps| <= 0.2 E''/c keeps |beta| <= 0.1 (linear response)
    tolB = tolH / (-slope565 * 10 ** 6)
    print("  estimate: detuning error tolerance for |beta|<0.1 ~ %s Hz -> field stability ~ %s G"
          % (tolH.fmt(3), tolB.fmt(3)))
    # LHY part of the compensating detuning relative to the MF part (Prop. 3(b)):
    # ratio = (5/6)(|da|/abar)(1+s^2/2) A_{3/2}(s)/A(s), evaluated at s0
    A32 = A_interval(F(3, 2), s0)
    A52 = A_interval(F(5, 2), s0)
    lhy_ratio = F(5, 6) * F(3) / abar * (1 + s0 * s0 / 2) * A32 / A52
    print("  LHY/MF ratio of the compensating detuning at da=-3 a0, s0: %s" % lhy_ratio.fmt(4))
    check("LHY part of delta_c is a < 7 percent correction at the design point", lhy_ratio.lt(F(7, 100)))
    # asymmetric 39K example (Sanz et al., 56.000 G): a11=35.1, a22=57.9, a12=-53.5 (a0)
    a11, a22, a12s = F("35.1"), F("57.9"), F("-53.5")
    daP = a12s + I(a11 * a22).sqrt()
    dab = (a11 + a22) / 2 + a12s
    cost = (I(a11).sqrt() - I(a22).sqrt()) ** 2 / 2
    rr_ = a22 / a11
    print("  39K at 56.000 G: Petrov da = %s a0 ; balanced da_b = %s a0 ; cost (sqrt a11 - sqrt a22)^2/2 = %s a0"
          % (daP.fmt(5), sci(dab, 5), cost.fmt(5)))
    print("  minimal Petrov-line departure on balanced branch (r-1)^2/(4r), r=a22/a11: %s" % sci((rr_ - 1) ** 2 / (4 * rr_), 5))
    check("da_b - da_P == (sqrt a11 - sqrt a22)^2/2 (interval identity check)",
          (I(dab) - daP - cost).contains(0) or abs((I(dab) - daP - cost).hi) < F(1, 10 ** 30))
    NEG_BAL = (I(dab) - daP).lt(0)
    # number of stripes across a flat-top droplet of N = 5e4 atoms (estimate)
    Nat = F(5 * 10 ** 4)
    Rd = (3 * Nat / (4 * PI * n03)).cbrt()
    print("  estimate: N=5e4 flat-top droplet radius %s m ; stripes across diameter %s"
          % (Rd.fmt(3), (2 * Rd / d0).fmt(3)))
    PW_bound = (F(-3) / 4 + (abar - a123) * (1 - s0 * s0) / 4) < 0
    NEG_PW = PW_bound
    print()

    # ------------------------------------------------------------------ S8
    print("S8. Negative controls (each mutated claim must FAIL)")
    negs = []
    s1 = LPS_SAMPLES[0]
    negs.append(("NC1 G1 stripe factor (1+u s^2) instead of (1+u s^2/2)",
                 all(lps_energy_direct(*sm) == lps_energy_closed(*sm, mut_g1=F(1)) for sm in LPS_SAMPLES)))
    negs.append(("NC2 kinetic cross term sign flipped",
                 all(lps_energy_direct(*sm) == lps_energy_closed(*sm, mut_kin=2) for sm in LPS_SAMPLES)))
    negs.append(("NC3 c_2 = +15/1024", coef_direct(F(5, 2), 2) == F(15, 1024)))
    negs.append(("NC4 A(1) <= 61/32 (bounds swapped)", NEG_A1))
    negs.append(("NC5 R(s) >= 1 - s^2/4 (too strong)", NEG_R))
    negs.append(("NC6 g(x) >= 3 for all x (tune-out optimal)", NEG_G3))
    negs.append(("NC7 low-field kappa^2 = 1/4", NEG_KAPPA))
    negs.append(("NC8 E_D prefactor 25 pi^2/768 for the symmetric mixture", NEG_ED))
    negs.append(("NC9 scalar tune-out at x = -1/2", NEG_TUNE))
    negs.append(("NC10 plane-wave branch self-bound at s0 (alpha_P<0), da=-3", NEG_PW))
    negs.append(("NC11 delta g != 0 stripe has no 3k1 residual", NEG_RESID))
    negs.append(("NC12 balanced stripe needs less attraction than Petrov (da_b < da_P)", NEG_BAL))
    negs.append(("NC13 vector term cancels: dressed rate == scalar + coherence terms only", MUT_NOVEC))
    negs.append(("NC14 vector term with the sign of +i E* x E (sign in the first version)", MUT_VSIGN))
    negs.append(("NC15 no coherence cross term in the stripe", MUT_NOCOH))
    negs.append(("NC16 coherence cross term with opposite sign", MUT_CSIGN))
    negs.append(("NC17 coherent D1+D2 total rate ~ (2/D2+1/D1)^2 (would vanish at tune-out)", MUT_AMP))
    negs.append(("NC18 <sigma_z> = 0 for both bare states at 56.5 G", MUT_BARE0))
    negs.append(("NC19 <sigma_z> of the balanced stripe is zero at 56.5 G", MUT_CANCEL))
    negs.append(("NC20 spin-averaged rate equals the rate of |1,-1>, |1,0> or the stripe (any helicity)", MUT_AVG))
    negs.append(("NC21 geometry lemma without the factor (1-|q|)", MUT_GEOM))
    negs.append(("NC22 no geometry gives a longer time than 1/Gbar", MUT_LONGEST))
    for name, passed in negs:
        check(name + " -> mutation detected", not passed)
    print()
    print("SUMMARY: %d checks passed, %d failed, %d negative controls" % (NPASS[0], len(FAILS), len(negs)))
    if FAILS:
        print("FAILED: " + "; ".join(FAILS))
        return 1
    print("ALL CHECKS PASSED")
    return 0


def avg_cos_check(k):
    base = {1: F(1, 2), -1: F(1, 2)}
    p = {0: F(1)}
    for _ in range(2 * k):
        p = lmul(p, base)
    return avg(p) == F(comb(2 * k, k), 4 ** k)


if __name__ == "__main__":
    sys.exit(main())
