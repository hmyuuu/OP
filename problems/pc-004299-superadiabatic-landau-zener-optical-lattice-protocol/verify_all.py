#!/usr/bin/env python3
"""verify_all.py -- PC-4299 (PC-004299) verifier.

Readout of Berry's optimally truncated superadiabatic (SA) basis in an
optical-lattice Landau-Zener (LZ) sweep: exact and interval-arithmetic checks.

Standalone. Standard library only. No network. Single thread.
Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Rigour model
  * Polynomial algebra: exact rationals (fractions.Fraction).
  * Scalars (pi, sqrt, exp, log, asinh, erf): closed intervals with rational
    end points and rigorous series remainders, rounded outward.
  * Schroedinger evolution: Taylor series with exact rational Hamiltonian
    entries, fixed-point interval arithmetic (scale 2^-128, outward rounding),
    a rigorous geometric tail bound per step, and a ball radius that is
    propagated without growth because the exact propagator is unitary.
  * Plane-wave truncation: Duhamel bound from the boundary amplitudes.
  * Floating point is used ONLY to choose design numbers (pulse phases and
    durations). Every design number is then converted to an exact rational and
    the claimed property is verified rigorously for that rational design.
Every claim is a CHECK. Section N runs >= 5 mutated variants (negative
controls); each mutated variant must FAIL its check.

Revision 2 (pc-intake:revision-1): the depth-only no-go E1 holds only when the
reference sweep is halted at the zone edge. With the sweep running, depth-only
readout at the crossing exists (route pointed out by the reviewer): checks E3
(two-level, exact rationals), G5 (10 plane waves), H4 (quasimomentum spread),
negative controls N11, N12.
"""
import math
import sys
from fractions import Fraction as Fr
from math import isqrt

CHECKS = []          # (name, ok)
SILENT = [False]


def check(name, ok):
    ok = bool(ok)
    if not SILENT[0]:
        CHECKS.append((name, ok))
        print(("  PASS  " if ok else "  FAIL  ") + name)
    return ok


def hdr(s):
    print("")
    print("=" * 78)
    print(s)
    print("=" * 78)


# ---------------------------------------------------------------------------
# 0. Rational intervals
# ---------------------------------------------------------------------------
RB = 200
SC = 1 << RB


def _dn(x):
    return Fr((x.numerator * SC) // x.denominator, SC)


def _up(x):
    return Fr(-((-x.numerator * SC) // x.denominator), SC)


class I:
    """Closed interval [lo, hi] with Fraction end points."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = Fr(lo)
        hi = lo if hi is None else Fr(hi)
        if lo > hi:
            raise ValueError("bad interval")
        self.lo, self.hi = lo, hi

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
        o = I.c(o)
        return I(s.lo - o.hi, s.hi - o.lo)

    def __rsub__(s, o):
        return I.c(o) - s

    def __mul__(s, o):
        o = I.c(o)
        p = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi)
        return I(_dn(min(p)), _up(max(p)))
    __rmul__ = __mul__

    def inv(s):
        if s.lo <= 0 <= s.hi:
            raise ZeroDivisionError("interval contains 0")
        return I(_dn(1 / s.hi), _up(1 / s.lo))

    def __truediv__(s, o):
        return s * I.c(o).inv()

    def __rtruediv__(s, o):
        return I.c(o) * s.inv()

    def sq(s):
        if s.lo >= 0:
            return I(_dn(s.lo * s.lo), _up(s.hi * s.hi))
        if s.hi <= 0:
            return I(_dn(s.hi * s.hi), _up(s.lo * s.lo))
        return I(0, _up(max(s.lo * s.lo, s.hi * s.hi)))

    def __pow__(s, k):
        r = I(1)
        for _ in range(k):
            r = r * s
        return r

    def sqrt(s):
        if s.lo < 0:
            raise ValueError("sqrt of negative")
        return I(sqrt_dn(s.lo), sqrt_up(s.hi))

    def mag(s):
        return max(abs(s.lo), abs(s.hi))

    def mig(s):
        if s.lo <= 0 <= s.hi:
            return Fr(0)
        return min(abs(s.lo), abs(s.hi))

    def mid(s):
        return (s.lo + s.hi) / 2

    def hull(s, o):
        return I(min(s.lo, o.lo), max(s.hi, o.hi))

    def f(s):
        return float(s.mid())

    def __repr__(s):
        return "[%.9g, %.9g]" % (float(s.lo), float(s.hi))


def sqrt_dn(x):
    x = Fr(x)
    if x <= 0:
        return Fr(0)
    return Fr(isqrt((x.numerator * SC * SC) // x.denominator), SC)


def sqrt_up(x):
    x = Fr(x)
    if x <= 0:
        return Fr(0)
    n = -((-x.numerator * SC * SC) // x.denominator)
    r = isqrt(n)
    if r * r < n:
        r += 1
    return Fr(r, SC)


def sqrt0(x):
    """sqrt of an interval whose true value is known to be >= 0 (clamps rounding below 0)."""
    return I(sqrt_dn(max(Fr(0), x.lo)), sqrt_up(max(Fr(0), x.hi)))


def fmt(iv, d=6):
    return "[%.*f, %.*f]" % (d, float(iv.lo), d, float(iv.hi))


EPS_SER = Fr(1, 1 << 210)


def atan_small(x):
    """atan(x), 0<x<1 rational: alternating series, |error| <= first omitted term."""
    x = Fr(x)
    s, k, t = Fr(0), 0, x
    while True:
        s += t / (2 * k + 1) if k % 2 == 0 else -t / (2 * k + 1)
        k += 1
        t = t * x * x
        nxt = t / (2 * k + 1)
        if nxt < EPS_SER:
            return I(_dn(s - nxt), _up(s + nxt))


PI = I(16) * atan_small(Fr(1, 5)) - I(4) * atan_small(Fr(1, 239))


def exp_pt(x):
    x = Fr(x)
    m = 0
    y = x
    while abs(y) > Fr(1, 2):
        y /= 2
        m += 1
    s, t, k = Fr(1), Fr(1), 0
    while True:
        k += 1
        t = t * y / k
        s += t
        if abs(t) * abs(y) < EPS_SER:
            break
    rem = 2 * abs(t) * abs(y)          # |y|^(k+1)/(k+1)! * e^{1/2} < 2*|t|*|y|
    r = I(_dn(s - rem), _up(s + rem))
    for _ in range(m):
        r = r.sq()
    return r


CB = 1 << 96


def _cdn(x):
    return Fr((x.numerator * CB) // x.denominator, CB)


def _cup(x):
    return Fr(-((-x.numerator * CB) // x.denominator), CB)


def exp_iv(x):
    x = I.c(x)
    return I(exp_pt(_cdn(x.lo)).lo, exp_pt(_cup(x.hi)).hi)


def atanh_ser(z):
    z = Fr(z)
    s, k, t = Fr(0), 0, z
    while True:
        s += t / (2 * k + 1)
        k += 1
        t = t * z * z
        if abs(t) < EPS_SER:
            break
    rem = abs(t) / ((2 * k + 1) * (1 - z * z))
    return I(_dn(s - rem), _up(s + rem))


LN2 = I(2) * atanh_ser(Fr(1, 3))


def log_pt(y):
    y = Fr(y)
    if y <= 0:
        raise ValueError
    e = y.numerator.bit_length() - y.denominator.bit_length()
    m = y / Fr(2) ** e
    while m > Fr(4, 3):
        m /= 2
        e += 1
    while m < Fr(2, 3):
        m *= 2
        e -= 1
    return I(e) * LN2 + I(2) * atanh_ser((m - 1) / (m + 1))


def log_iv(x):
    x = I.c(x)
    return I(log_pt(max(_cdn(x.lo), x.lo / 2)).lo, log_pt(_cup(x.hi)).hi)


def asinh_pt(x):
    x = Fr(x)
    if x < 0:
        return -asinh_pt(-x)
    r = (I(x * x) + 1).sqrt() + x
    return log_iv(r)


def asinh_iv(x):
    x = I.c(x)
    return I(asinh_pt(_cdn(x.lo)).lo, asinh_pt(_cup(x.hi)).hi)


SQRTPI = PI.sqrt()


def erf_pt(x):
    x = Fr(x)
    if x < 0:
        return -erf_pt(-x)
    if x == 0:
        return I(0)
    if x > 6:
        ub = exp_iv(-x * x).hi / (x * SQRTPI.lo)
        return I(1 - ub, 1)
    s, n, t = Fr(0), 0, x          # t = x^(2n+1)/n!
    x2 = x * x
    while True:
        s += (t / (2 * n + 1)) if n % 2 == 0 else -(t / (2 * n + 1))
        n += 1
        t = t * x2 / n
        nxt = t / (2 * n + 1)
        if n > x2 + 1 and nxt < EPS_SER:
            break
    S = I(s - nxt, s + nxt)
    return I(2) * S / SQRTPI


def erf_iv(x):
    x = I.c(x)
    return I(erf_pt(_cdn(x.lo)).lo, erf_pt(_cup(x.hi)).hi)


# ---------------------------------------------------------------------------
# 1. Fixed-point interval Taylor integrator for  i psi' = H(t) psi
# ---------------------------------------------------------------------------
P = 128
ONE = 1 << P


def cdiv(a, q):
    return -((-a) // q)


def imul_rat(lo, hi, p, q):
    if p >= 0:
        return (lo * p) // q, cdiv(hi * p, q)
    return (hi * p) // q, cdiv(lo * p, q)


def fix_up(x):
    x = Fr(x)
    return cdiv(x.numerator * ONE, x.denominator)


def isqrt_up(n):
    if n <= 0:
        return 0
    r = isqrt(n)
    return r if r * r == n else r + 1


class RatMat:
    """Sparse complex matrix with exact rational entries {(i,j): (re, im)}."""

    def __init__(self, entries):
        self.e = [(i, j, Fr(re), Fr(im)) for (i, j), (re, im) in entries.items()
                  if re != 0 or im != 0]

    def scaled(self, s):
        s = Fr(s)
        return RatMat({(i, j): (re * s, im * s) for i, j, re, im in self.e})

    def frob_fix(self):
        s = sum(re * re + im * im for _, _, re, im in self.e)
        return isqrt_up(fix_up(s) * ONE)


def matvec_iv(M, v):
    out = [[0, 0, 0, 0] for _ in range(len(v))]
    for i, j, re, im in M.e:
        rlo, rhi, ilo, ihi = v[j]
        o = out[i]
        if re:
            p, q = re.numerator, re.denominator
            a, b = imul_rat(rlo, rhi, p, q)
            o[0] += a
            o[1] += b
            a, b = imul_rat(ilo, ihi, p, q)
            o[2] += a
            o[3] += b
        if im:
            p, q = im.numerator, im.denominator
            a, b = imul_rat(ilo, ihi, p, q)
            o[0] -= b
            o[1] -= a
            a, b = imul_rat(rlo, rhi, p, q)
            o[2] += a
            o[3] += b
    return out


def _cmag2(x):
    mr = max(abs(x[0]), abs(x[1]))
    mi = max(abs(x[2]), abs(x[3]))
    return mr * mr + mi * mi


def norm_fix(v):
    return isqrt_up(sum(_cmag2(x) for x in v))


def taylor_step(center, A, B, nA, nB, eps_fix, track):
    """One step. A = h*H0, B = h^2*H1 (or None). center: exact fixed-point point.
    Returns (interval sum, tail bound, per-tracked-index max-amplitude bounds)."""
    q = [[r, r, i, i] for r, i in center]
    qprev = None
    acc = [list(x) for x in q]
    norms = [norm_fix(q)]
    tb = [isqrt_up(_cmag2(q[j])) for j in track] if track else None
    k = 0
    while True:
        t = matvec_iv(A, q)
        if B is not None and qprev is not None:
            for x, y in zip(t, matvec_iv(B, qprev)):
                x[0] += y[0]
                x[1] += y[1]
                x[2] += y[2]
                x[3] += y[3]
        k += 1
        qn = [[x[2] // k, cdiv(x[3], k), (-x[1]) // k, cdiv(-x[0], k)] for x in t]
        qprev, q = q, qn
        for a, x in zip(acc, q):
            a[0] += x[0]
            a[1] += x[1]
            a[2] += x[2]
            a[3] += x[3]
        norms.append(norm_fix(q))
        if track:
            for ti, j in enumerate(track):
                tb[ti] += isqrt_up(_cmag2(q[j]))
        c_fix = cdiv(nA + nB, k + 1)
        E = max(norms[-1], norms[-2])
        if 2 * c_fix < ONE and E < eps_fix:
            tail = cdiv(2 * c_fix * E, ONE - c_fix) + 1
            break
    if track:
        tb = [x + tail for x in tb]
    return acc, tail, tb


def ball_from_iv(v):
    c, r2 = [], 0
    for rlo, rhi, ilo, ihi in v:
        cr = (rlo + rhi) // 2
        ci = (ilo + ihi) // 2
        dr = max(rhi - cr, cr - rlo)
        di = max(ihi - ci, ci - ilo)
        c.append((cr, ci))
        r2 += dr * dr + di * di
    return c, isqrt_up(r2)


def evolve(center, rho, Hfun, t0, t1, h, record=(), track=None, vcoup=None, eps_bits=110):
    """Evolve ball (center, rho) from t0 to t1 with steps <= h.
    Hfun(t) -> (H0, H1): H(t+s) = H0 + s*H1 (H1 may be None).
    Radius bookkeeping: rho_in (input ball) + rho_num (tails and rounding of the
    computed truncated trajectory) + rho_tr (Duhamel bound for the plane-wave
    truncation).  All three are transported without growth (unitarity).
    The Duhamel increment per step is vcoup*step*sqrt(sum_j (max|c_j| + rho_num)^2)
    over the boundary indices in `track`."""
    eps_fix = 1 << (P - eps_bits)
    t = Fr(t0)
    t1 = Fr(t1)
    h = Fr(h)
    rec = set(Fr(x) for x in record)
    out = {}
    rho_num = 0
    rho_tr = 0
    if t in rec:
        out[t] = (list(center), rho)
    while t < t1:
        hs = min(h, t1 - t)
        H0, H1 = Hfun(t)
        A = H0.scaled(hs)
        B = H1.scaled(hs * hs) if H1 is not None else None
        nA = A.frob_fix()
        nB = B.frob_fix() if B is not None else 0
        acc, tail, tb = taylor_step(center, A, B, nA, nB, eps_fix, track)
        center, rr = ball_from_iv(acc)
        if track:
            s = sum((x + rho_num) ** 2 for x in tb)
            rho_tr += cdiv(fix_up(Fr(vcoup) * hs) * isqrt_up(s), ONE) + 1
        rho_num = rho_num + tail + rr
        t += hs
        if t in rec:
            out[t] = (list(center), rho + rho_num + rho_tr)
    TRUNC[0] = rho_tr
    return center, rho + rho_num + rho_tr, out


TRUNC = [0]


def ball_from_ivec(v):
    """v: list of (I re, I im) -> (fixed center, fixed radius)."""
    c, r2 = [], Fr(0)
    for re, im in v:
        cr = round(re.mid() * ONE)
        ci = round(im.mid() * ONE)
        dr = max(abs(re.hi - Fr(cr, ONE)), abs(Fr(cr, ONE) - re.lo))
        di = max(abs(im.hi - Fr(ci, ONE)), abs(Fr(ci, ONE) - im.lo))
        c.append((cr, ci))
        r2 += dr * dr + di * di
    return c, fix_up(sqrt_up(r2)) + 1


def cabs_iv(re, im):
    lo2 = re.mig() ** 2 + im.mig() ** 2
    hi2 = re.mag() ** 2 + im.mag() ** 2
    return I(sqrt_dn(lo2), sqrt_up(hi2))


def amp_ball(center, rho, idx):
    """|psi_idx| enclosure for ball."""
    cr, ci = center[idx]
    m = cabs_iv(I(Fr(cr, ONE)), I(Fr(ci, ONE)))
    r = Fr(rho, ONE)
    return I(max(Fr(0), m.lo - r), m.hi + r)


def overlap_ball(phi, center, rho):
    """|<phi|psi>| enclosure; phi: list of (I,I) with norm <= 1+tiny."""
    sre, sim = I(0), I(0)
    for (pr, pi), (cr, ci) in zip(phi, center):
        a, b = I(Fr(cr, ONE)), I(Fr(ci, ONE))
        # conj(p) * c = (pr - i pi)(a + i b) = pr a + pi b + i (pr b - pi a)
        sre = sre + pr * a + pi * b
        sim = sim + pr * b - pi * a
    m = cabs_iv(sre, sim)
    nphi = sum((pr.mag() ** 2 + pi.mag() ** 2) for pr, pi in phi)
    r = Fr(rho, ONE) * sqrt_up(nphi)
    return I(max(Fr(0), m.lo - r), m.hi + r)


def pop_fix(center, rho, idxs):
    """Enclosure of sum_{j in idxs} |psi_j|^2 for the ball."""
    lo2 = Fr(0)
    hi2 = Fr(0)
    for j in idxs:
        a = amp_ball(center, rho, j)
        lo2 += a.lo ** 2
        hi2 += a.hi ** 2
    return I(lo2, hi2)


# ---------------------------------------------------------------------------
# 2. Exact superadiabatic polynomial algebra (LZ, universal in g)
#    B = (g, 0, u), u = g tan(theta), c = cos(theta), s = sin(theta).
#    f_0 = (c,0,s);  f_k = c^3 (f'_{k-1} x Bhat) + a_k Bhat,
#    a_k = -1/2 sum_{j=1}^{k-1} f_j . f_{k-j};   m_k(u) = g^(-2k) f_k(theta).
#    Polynomials: {(i,j): Fraction} for c^i s^j, j in {0,1} (s^2 -> 1-c^2).
# ---------------------------------------------------------------------------

def padd(a, b, sc=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + sc * v
        if r[k] == 0:
            del r[k]
    return r


def pmul(a, b):
    r = {}
    for (i1, j1), v1 in a.items():
        for (i2, j2), v2 in b.items():
            i, j, v = i1 + i2, j1 + j2, v1 * v2
            if j == 2:
                r[(i, 0)] = r.get((i, 0), 0) + v
                r[(i + 2, 0)] = r.get((i + 2, 0), 0) - v
            else:
                r[(i, j)] = r.get((i, j), 0) + v
    return {k: v for k, v in r.items() if v != 0}


def pder(a):
    r = {}
    for (i, j), v in a.items():
        if i > 0:
            if j == 0:
                r = padd(r, {(i - 1, 1): -i * v})
            else:
                r = padd(r, {(i - 1, 0): -i * v, (i + 1, 0): i * v})
        if j > 0:
            r = padd(r, {(i + 1, 0): j * v})
    return r


PC = {(1, 0): Fr(1)}
PS = {(0, 1): Fr(1)}
PC3 = {(3, 0): Fr(1)}
BH = (PC, {}, PS)


def vcross(a, b):
    return (padd(pmul(a[1], b[2]), pmul(a[2], b[1]), -1),
            padd(pmul(a[2], b[0]), pmul(a[0], b[2]), -1),
            padd(pmul(a[0], b[1]), pmul(a[1], b[0]), -1))


def vdot(a, b):
    r = {}
    for x, y in zip(a, b):
        r = padd(r, pmul(x, y))
    return r


def vder(a):
    return tuple(pder(x) for x in a)


def series(K, cross_sign=1, norm_coef=Fr(-1, 2)):
    f = [BH]
    for k in range(1, K + 1):
        cr = vcross(vder(f[k - 1]), BH)
        perp = tuple(pmul(PC3, x) for x in cr)
        if cross_sign != 1:
            perp = tuple({kk: -v for kk, v in x.items()} for x in perp)
        a = {}
        for j in range(1, k):
            a = padd(a, vdot(f[j], f[k - j]))
        a = {kk: norm_coef * v for kk, v in a.items()}
        f.append(tuple(padd(perp[i], pmul(a, BH[i])) for i in range(3)))
    return f


def peval_iv(a, c, s):
    r = I(0)
    for (i, j), v in a.items():
        t = I(v) * (c ** i)
        if j:
            t = t * s
        r = r + t
    return r


def peval_q(a, c, s):
    return sum(v * c ** i * s ** j for (i, j), v in a.items())


def cs_iv(g, u):
    g, u = Fr(g), Fr(u)
    r = I(g * g + u * u).sqrt()
    return I(g) / r, I(u) / r


_POW = {}


def M_iv(F, g, u, n):
    """unnormalised SA Bloch vector M_n(u) = sum_{k<=n} g^-2k f_k (intervals)."""
    key = (Fr(g), Fr(u))
    if key not in _POW:
        c, s = cs_iv(g, u)
        pw = [I(1)]
        for _ in range(3 * 40 + 4):
            pw.append(pw[-1] * c)
        _POW[key] = (pw, s)
    pw, s = _POW[key]
    out = [I(0), I(0), I(0)]
    for k in range(n + 1):
        w = Fr(1) / Fr(g) ** (2 * k)
        for comp in range(3):
            acc = I(0)
            for (i, j), v in F[k][comp].items():
                t = I(v) * pw[i]
                acc = acc + (t * s if j else t)
            out[comp] = out[comp] + I(w) * acc
    return out


def unit_iv(M):
    nrm = (M[0].sq() + M[1].sq() + M[2].sq()).sqrt()
    return [x / nrm for x in M]


def state_from_bloch(m):
    """two-level state (list of (I,I)) with Bloch vector m (intervals, |m|=1)."""
    mx, my, mz = m
    if mz.lo >= 0:
        N = (I(2) * (I(1) + mz)).sqrt()
        return [((I(1) + mz) / N, I(0)), (mx / N, my / N)]
    N = (I(2) * (I(1) - mz)).sqrt()
    return [(mx / N, -my / N), ((I(1) - mz) / N, I(0))]


def far_past_bound(F, g, u0, n0):
    """Rigorous upper bound of int_{-inf}^{u0} |dB_n0|/2 du (Lemma 2.3 of proof.md):
    (1/(2 min|M|)) g^(-2 n0) int_{-pi/2}^{theta0} |f'_n0| dtheta, using |c| <= c0 on the range,
    |s| <= 1, and arcsin(c0) <= (pi/2) c0."""
    g, u0 = Fr(g), Fr(u0)
    c0 = g / sqrt_dn(g * g + u0 * u0)
    dfn = vder(F[n0])
    sumf = sum(abs(v) * c0 ** i for comp in dfn for (i, j), v in comp.items())
    mlow = Fr(1)
    for k in range(1, n0 + 1):
        mlow -= sum(abs(v) * c0 ** i for comp in F[k] for (i, j), v in comp.items()) / g ** (2 * k)
    assert mlow > 0
    return Fr(1, 2) / mlow * sumf * c0 * Fr(1571, 1000) / g ** (2 * n0)


# ---------------------------------------------------------------------------
# helpers for floats (design only)
# ---------------------------------------------------------------------------

def rot_apply(n, ang, v):
    """rotate v about unit n by ang (right hand)."""
    c, s = math.cos(ang), math.sin(ang)
    d = n[0] * v[0] + n[1] * v[1] + n[2] * v[2]
    cx = (n[1] * v[2] - n[2] * v[1], n[2] * v[0] - n[0] * v[2], n[0] * v[1] - n[1] * v[0])
    return tuple(v[i] * c + cx[i] * s + n[i] * d * (1 - c) for i in range(3))


def ratapprox(x, den=10 ** 15):
    return Fr(x).limit_denominator(den)


def unimod(t):
    """exact unit complex number from rational t = tan(chi/2)."""
    t = Fr(t)
    d = 1 + t * t
    return ((1 - t * t) / d, 2 * t / d)


def H2_lattice(V, ephase, delta):
    """2-level Hamiltonian, gauge basis (|k>, -|k-2>), lattice units (E_rec, hbar=1):
    H = (1/2)[ (V/2)(cos chi sx - sin chi sy) + delta sz ];  ephase=(cos chi, sin chi)."""
    cr, ci = ephase
    V, delta = Fr(V), Fr(delta)
    return RatMat({(0, 0): (delta / 2, 0), (1, 1): (-delta / 2, 0),
                   (0, 1): (V / 4 * cr, V / 4 * ci), (1, 0): (V / 4 * cr, -V / 4 * ci)})


def apply_const(center, rho, H, T, h=Fr(1, 8)):
    c, r, _ = evolve(center, rho, lambda t: (H, None), Fr(0), Fr(T), h)
    return c, r



# ---------------------------------------------------------------------------
# Composite (first-order quasimomentum-insensitive) readout designer (floats;
# design only -- the resulting rational design is verified rigorously)
# ---------------------------------------------------------------------------

def mhat_f(F, g, u, n):
    th = math.atan2(u, g)
    c, s = math.cos(th), math.sin(th)
    v = [0.0, 0.0, 0.0]
    for k in range(n + 1):
        w = g ** (-2 * k)
        for i in range(3):
            v[i] += w * sum(float(a) * c ** p * s ** q for (p, q), a in F[k][i].items())
    nn = math.sqrt(sum(x * x for x in v))
    return [x / nn for x in v]


def st_f(m):
    mx, my, mz = m
    if mz >= 0:
        N_ = math.sqrt(2 * (1 + mz))
        return [complex(1 + mz) / N_, complex(mx, my) / N_]
    N_ = math.sqrt(2 * (1 - mz))
    return [complex(mx, -my) / N_, complex(1 - mz) / N_]


def su2_f(B, T):
    w = math.sqrt(B[0] ** 2 + B[1] ** 2 + B[2] ** 2)
    if w == 0 or T == 0:
        return [[1, 0], [0, 1]]
    c, s = math.cos(w * T / 2), math.sin(w * T / 2)
    nx, ny, nz = (b / w for b in B)
    return [[complex(c, -s * nz), -1j * s * complex(nx, -ny)],
            [-1j * s * complex(nx, ny), complex(c, s * nz)]]


def mv_f(U, v):
    return [U[0][0] * v[0] + U[0][1] * v[1], U[1][0] * v[0] + U[1][1] * v[1]]


def bl_f(v):
    a, b = v
    z = a.conjugate() * b
    return [2 * z.real, 2 * z.imag, abs(a) ** 2 - abs(b) ** 2]


def comp_plan(F, g, n, us, Om, phA, TA):
    """pulse A: B=Om(cos phA, sin phA, 0) for TA; pulse B: minimal resonant rotation of
    the A-rotated SA vector to the nearest pole."""
    m = mhat_f(F, g, us, n)
    BA = [Om * math.cos(phA), Om * math.sin(phA), 0.0]
    m1 = bl_f(mv_f(su2_f(BA, TA), st_f(m)))
    t = 1.0 if m1[2] >= 0 else -1.0
    ax = [m1[1] * t, -m1[0] * t, 0.0]
    s = math.hypot(ax[0], ax[1])
    ax = [x / s for x in ax]
    ang = math.atan2(s, m1[2] * t)
    return BA, TA, [Om * ax[0], Om * ax[1], 0.0], ang / Om, (0 if t > 0 else 1)


def comp_eta(F, g, n, us, plan, d, sa):
    BA, TA, BB, TB, ti = plan
    v = st_f([-x for x in mhat_f(F, g, us + d / sa, n)])
    v = mv_f(su2_f([BA[0], BA[1], d], TA), v)
    v = mv_f(su2_f([BB[0], BB[1], d], TB), v)
    return v[ti]


def comp_design(F, g, n, us, Om, sa, x0):
    """Newton solve of d eta / d delta = 0 (two real equations) for (phA, TA)."""
    def Fv(x, h=1e-6):
        p = comp_plan(F, g, n, us, Om, x[0], x[1])
        d = (comp_eta(F, g, n, us, p, h, sa) - comp_eta(F, g, n, us, p, -h, sa)) / (2 * h)
        return [d.real, d.imag]
    x = list(x0)
    for _ in range(80):
        f = Fv(x)
        nf = math.hypot(*f)
        if nf < 1e-11:
            break
        J = [[0.0, 0.0], [0.0, 0.0]]
        e = 1e-6
        for j in range(2):
            xp = list(x)
            xp[j] += e
            fp = Fv(xp)
            J[0][j] = (fp[0] - f[0]) / e
            J[1][j] = (fp[1] - f[1]) / e
        det = J[0][0] * J[1][1] - J[0][1] * J[1][0]
        dx = [(J[1][1] * f[0] - J[0][1] * f[1]) / det, (-J[1][0] * f[0] + J[0][0] * f[1]) / det]
        lam = 1.0
        while lam > 1e-4:
            xn = [x[0] - lam * dx[0], max(1e-3, x[1] - lam * dx[1])]
            if math.hypot(*Fv(xn)) < nf:
                break
            lam /= 2
        x = xn
    return x, math.hypot(*Fv(x))

# ---------------------------------------------------------------------------
# Physical constants (reporting only; floats)
# ---------------------------------------------------------------------------
H_PLANCK = 6.62607015e-34
AMU = 1.66053906660e-27
M_RB87 = 86.909180527 * AMU
LAMBDA = 842e-9
E_REC = H_PLANCK ** 2 / (2 * M_RB87 * LAMBDA ** 2)
EREC_HZ = E_REC / H_PLANCK
TU_US = 1e6 / (2 * math.pi * EREC_HZ)          # hbar/E_rec in microseconds
KL = 2 * math.pi / LAMBDA


def main(argv):
    hdr("PC-4299 verifier: SA-basis readout for optical-lattice Landau-Zener sweeps")
    print("Rb-87, lambda_L = 842 nm: E_rec/h = %.2f Hz, hbar/E_rec = %.3f us"
          % (EREC_HZ, TU_US))
    print("pi enclosure width < 1e-50: %s" % (PI.hi - PI.lo < Fr(1, 10 ** 50)))

    # ------------------------------------------------------------------ A
    hdr("A. Exact superadiabatic (SA) Bloch-vector recursion for LZ")
    K = 40
    F = series(K)
    ok_def = all(all(not x for x in padd_vec(vder(F[k - 1]), F[k])) for k in range(1, K + 1))
    check("A1 defining relation c^3 f'_{k-1} = Bhat x f_k holds exactly, k=1..%d" % K, ok_def)
    ok_solv = all(not vdot(BH, vder(F[k])) for k in range(0, K))
    check("A2 solvability Bhat . f'_k = 0 holds exactly, k=0..%d" % (K - 1), ok_solv)
    ok_norm = vdot(F[0], F[0]) == {(0, 0): Fr(1)}
    for k in range(1, K + 1):
        s = {}
        for j in range(0, k + 1):
            s = padd(s, vdot(F[j], F[k - j]))
        ok_norm = ok_norm and not s
    check("A3 normalisation sum_{j=0}^k f_j.f_{k-j} = delta_{k0} exactly, k<=%d" % K, ok_norm)
    ok_par = True
    ok_pow = True
    for k in range(K + 1):
        fx, fy, fz = F[k]
        if k % 2 == 1:
            ok_par = ok_par and not fx and not fz and bool(fy)
            ok_par = ok_par and all(j == 0 for (i, j) in fy)
            pw = sorted(i for (i, j) in fy)
            ok_pow = ok_pow and pw[0] == 2 * k + 1 and pw[-1] == 3 * k and all(i % 2 == 1 for i in pw)
        else:
            ok_par = ok_par and not fy and bool(fx)
            ok_par = ok_par and all(j == 0 for (i, j) in fx) and all(j == 1 for (i, j) in fz)
            px = sorted(i for (i, j) in fx)
            ok_pow = ok_pow and px[0] == 2 * k + 1 and px[-1] == 3 * k + 1
            if k > 0:
                pz = sorted(i for (i, j) in fz)
                ok_pow = ok_pow and pz[0] == 2 * k + 2 and pz[-1] == 3 * k
    check("A4 parity: f_odd = y-only; f_even in x-z plane; x,y even in s, z = s*(...)", ok_par)
    check("A5 c-power window: f_k = c^(2k+1) * poly(c^2); max power 3k (odd), 3k+1 (even)", ok_pow)
    cf = [(k, F[k]) for k in range(4)]
    ok_cf = (F[1] == ({}, {(3, 0): Fr(1)}, {})
             and F[2] == ({(5, 0): Fr(-3), (7, 0): Fr(5, 2)}, {}, {(6, 1): Fr(5, 2)})
             and F[3] == ({}, {(7, 0): Fr(-15), (9, 0): Fr(35, 2)}, {}))
    check("A6 closed forms f1=c^3 y; f2=(-3c^5+5/2 c^7, 0, 5/2 c^6 s); f3=(0, -15c^7+35/2 c^9, 0)", ok_cf)
    # crossing values and Dingle late-term ratio
    v0 = []
    for k in range(K + 1):
        comp = F[k][1] if k % 2 else F[k][0]
        v0.append(peval_q(comp, Fr(1), Fr(0)))
    print("  |f_k(theta=0)| for k=1..8:", ", ".join(str(abs(v0[k])) for k in range(1, 9)))
    ratios = []
    for k in range(20, K - 1):
        rr = I(v0[k + 2] / v0[k]) / (I(k * (k + 1)) * I(16) / PI.sq())
        ratios.append((k, rr))
    for k, rr in ratios[::6]:
        e = rr * I(Fr(k + 1, k)) - 1
        print("  late terms: f_{k+2}(0)/[f_k(0) (4/pi)^2 k^2] - 1 = e_k,  k=%d : k*e_k = %s" % (k, fmt(e * I(k), 4)))
    okd = True
    for k, rr in ratios:
        e = rr * I(Fr(k + 1, k)) - 1          # ratio relative to (16/pi^2) k^2
        ke = e * I(k)
        okd = okd and Fr(9, 10) <= ke.mig() and ke.mag() <= Fr(11, 10)
    check("A7 late terms: f_{k+2}(0)/f_k(0) = (16/pi^2) k^2 (1 + e_k), 0.9 <= k|e_k| <= 1.1 for "
          "k=20..%d: factorial/power growth with singulant pi g^2/4 = tau_i (Dingle)" % (K - 2), okd)
    # signs alternate in pairs (pole pattern)
    print("  sign pattern of f_k(0), k=1..12:", "".join("+" if v0[k] > 0 else "-" for k in range(1, 13)))

    # ------------------------------------------------------------------ B
    hdr("B. Rigorous LZ histories in the order-n SA basis (problem from u = -infinity)")
    G_LIST = [(Fr(3, 2), Fr(-24)), (Fr(2), Fr(-24))]
    N0 = 12
    H1LZ = RatMat({(0, 0): (Fr(1, 2), 0), (1, 1): (Fr(-1, 2), 0)})
    HSTEP = Fr(1, 16)
    UREC = [Fr(k, 16) for k in range(-64, 6 * 16 + 1)]
    LZ = {}
    for g, u0 in G_LIST:
        def Hlz(u, g=g):
            return RatMat({(0, 0): (u / 2, 0), (1, 1): (-u / 2, 0),
                           (0, 1): (g / 2, 0), (1, 0): (g / 2, 0)}), H1LZ
        fp = far_past_bound(F, g, u0, N0)
        M0 = M_iv(F, g, u0, N0)
        m0 = [-x for x in unit_iv(M0)]
        psi0 = state_from_bloch(m0)
        cen, rho = ball_from_ivec(psi0)
        rho += fix_up(fp) + 1
        cen, rho, rec = evolve(cen, rho, Hlz, u0, Fr(6), HSTEP, record=UREC)
        LZ[g] = rec
        print("  g=%s: start u0=%s in order-%d SA ground state; far-past bound %.2e; "
              "final ball radius %.2e" % (g, u0, N0, float(fp), rho / ONE))
        check("B1(g=%s) total enclosure radius < 1e-20" % g, rho < ONE // 10 ** 20)

    SAcache = {}

    def sa_states(g, u, n):
        key = (g, u, n)
        if key not in SAcache:
            m = unit_iv(M_iv(F, g, u, n))
            SAcache[key] = (m, state_from_bloch(m), state_from_bloch([-x for x in m]))
        return SAcache[key]

    def amp_SA(g, u, n):
        """enclosure of |<phi_+^(n)(u)|psi(u)>| (transition amplitude)."""
        cen, rho = LZ[g][Fr(u)]
        return overlap_ball(sa_states(g, u, n)[1], cen, rho)

    for g, _ in G_LIST:
        Pf = exp_iv(-PI * I(g * g) / 2)
        a6 = amp_SA(g, 6, 8)
        rel = a6.sq() / Pf
        print("  g=%s: P_8(u=6)/exp(-pi g^2/2) = %s" % (g, fmt(rel, 7)))
        check("B2(g=%s) late-time SA population equals LZ value exp(-pi g^2/2) within 1e-4 "
              "(relative)" % g, rel.lo > Fr(9999, 10000) and rel.hi < Fr(10001, 10000))

    # ------------------------------------------------------------------ C
    hdr("C. Comparison with Berry's universal error-function history")

    def berry_amp(g, u):
        g, u = Fr(g), Fr(u)
        ti = PI * I(g * g) / 4
        r = I(g * g + u * u).sqrt()
        tau = (I(u) * r + I(g * g) * asinh_iv(I(u) / I(g))) / 2
        sig = tau / (I(2) * ti).sqrt()
        return exp_iv(-ti) * (I(1) + erf_iv(sig)) / 2, ti

    UB = [Fr(k, 4) for k in range(-12, 25)]
    BERRY = {}
    for g, _ in G_LIST:
        for u in UB:
            BERRY[(g, u)] = berry_amp(g, u)[0]
    DEV = {}
    for g, _ in G_LIST:
        Af = exp_iv(-PI * I(g * g) / 4)
        nstar = int(round(math.pi * float(g) ** 2 / 4))
        print("  g=%s  tau_i = pi g^2/4 = %s  P_f = %s  n* = nint(tau_i) = %d"
              % (g, fmt(PI * I(g * g) / 4, 5), fmt(Af.sq(), 6), nstar))
        for n in range(0, 7):
            devs = []
            for u in UB:
                d = (amp_SA(g, u, n) - BERRY[(g, u)]) / Af
                devs.append((u, d))
            sup = I(max(d.mig() for u, d in devs), max(d.mag() for u, d in devs))
            DEV[(g, n)] = (sup, devs)
            print("    n=%d: sup_u |A_n - A_Berry| / A_f on u in [-3,6] step 1/4: %s"
                  % (n, fmt(sup, 4)))
        others = [DEV[(g, n)][0].lo for n in range(0, 7) if n != nstar]
        check("C1(g=%s) n*=%d gives the smallest sup deviation among n=0..6 (rigorous)"
              % (g, nstar), DEV[(g, nstar)][0].hi < min(others))
    s15 = DEV[(Fr(3, 2), 2)][0]
    s20 = DEV[(Fr(2), 3)][0]
    check("C2 g=3/2, n=2: 0.10 <= sup deviation <= 0.14  (finite-tau_i correction is O(1/sqrt(tau_i)))",
          s15.lo >= Fr(10, 100) and s15.hi <= Fr(14, 100))
    check("C3 g=2, n=3: 0.08 <= sup deviation <= 0.11", s20.lo >= Fr(8, 100) and s20.hi <= Fr(11, 100))
    # history table for g = 3/2, n = 2
    g = Fr(3, 2)
    Pf = exp_iv(-PI * I(g * g) / 2)
    print("  history table g=3/2 (P_f = %s):" % fmt(Pf, 6))
    print("     u    P_0/P_f       P_2/P_f (n*)   P_Berry/P_f")
    for u in [Fr(k, 2) for k in range(-4, 9)]:
        p0 = amp_SA(g, u, 0).sq() / Pf
        p2 = amp_SA(g, u, 2).sq() / Pf
        pb = BERRY[(g, u)].sq() / Pf
        print("  %5.1f  %s  %s  %s" % (float(u), fmt(p0, 4), fmt(p2, 4), fmt(pb, 4)))
    p2h = amp_SA(g, Fr(1, 2), 2).sq() / Pf
    pbh = BERRY[(g, Fr(1, 2))].sq() / Pf
    check("C4 non-universality at g=3/2: P_2(1/2)/P_f - P_Berry(1/2)/P_f >= 0.15 (resolvable)",
          (p2h - pbh).lo >= Fr(15, 100))
    # time-dependent optimal order n*(u) = nint |tau(u) - tau_c| (Dingle: least term at |F|)
    tic = PI * I(g * g) / 4
    okn = True
    print("  time-dependent optimal order n*(u) = nint|tau(u) - i tau_i| at g=3/2:")
    for u in [Fr(-1), Fr(0), Fr(1, 2), Fr(1)]:
        r = I(g * g + u * u).sqrt()
        tau = (I(u) * r + I(g * g) * asinh_iv(I(u) / I(g))) / 2
        F_abs = (tau.sq() + tic.sq()).sqrt()
        print("    u=%4.1f  |F| = %s" % (float(u), fmt(F_abs, 4)))
        okn = okn and F_abs.lo > Fr(3, 2) and F_abs.hi < Fr(5, 2)
    check("C6 |tau(u)-tau_c| in (1.5, 2.5) for u in {-1, 0, 1/2, 1}: the time-dependent rule also selects "
          "n = 2 there, so C4 does not depend on the optimal-order convention", okn)
    p20 = amp_SA(g, 0, 2).sq() / Pf
    check("C5 crossing value P_2(0)/P_f in [0.25, 0.26] (Berry: exactly 1/4)",
          p20.lo >= Fr(25, 100) and p20.hi <= Fr(26, 100))

    # ------------------------------------------------------------------ D
    hdr("D. Readout theorem: phase-controlled zone-edge Bragg pulse (two-level, exact rational designs)")
    US = [Fr(k, 2) for k in range(-4, 7)] + [Fr(4)]
    VP = Fr(1)
    alpha_sqrt = Fr(1, 3)        # V0 = 1 E_rec, F0 = pi/36  ->  sqrt(alpha) = 1/3, t = 3u
    DESIGN = {}

    def design_bragg(m):
        mx, my, mz = m
        Th = math.acos(max(-1.0, min(1.0, mz)))
        ph = math.atan2(my, mx)
        if mz >= 0:
            chi, area, tgt = math.pi / 2 - ph, Th, 0
        else:
            chi, area, tgt = -math.pi / 2 - ph, math.pi - Th, 1
        chi = (chi + math.pi) % (2 * math.pi) - math.pi
        return chi, area, tgt

    def bragg_check(g, u, n, chi_shift=0.0, area_factor=1.0, use_sign=1, verbose=True):
        m, php, phm = sa_states(g, u, n)
        chi, area, tgt = design_bragg([x.f() for x in m])
        chi = use_sign * chi + chi_shift
        tq = ratapprox(math.tan(chi / 2))
        ep = unimod(tq)
        T = ratapprox(2 * area / float(VP) * area_factor)
        H = H2_lattice(VP, ep, 0)
        cm, rm = ball_from_ivec(phm)
        cm, rm = apply_const(cm, rm, H, T)
        xt = amp_ball(cm, rm, tgt)
        cp, rp = ball_from_ivec(php)
        cp, rp = apply_const(cp, rp, H, T)
        hit = amp_ball(cp, rp, tgt)
        return chi, area, tgt, T, xt, hit, H

    print("  design (g=3/2, n*=2, V_p = 1 E_rec at zone-edge resonance; lab numbers for Rb-87, 842 nm,"
          " V0=1 E_rec, F0=pi/36):")
    print("   u_s   t_s[us]  step dnu[Hz]  chi[rad]  dx[nm]  T_p[us]  peak  crosstalk|<e|U phi_->|  "
          "P_meas/P_f")
    ok_all = True
    maxxt = Fr(0)
    for u in US:
        chi, area, tgt, T, xt, hit, H = bragg_check(g, u, 2)
        cen, rho = LZ[g][u]
        cr, rr = apply_const(cen, rho, H, T)
        pm = amp_ball(cr, rr, tgt).sq() / Pf
        p2 = amp_SA(g, u, 2).sq() / Pf
        DESIGN[u] = (chi, area, tgt, T, H)
        ok_all = ok_all and xt.hi < Fr(1, 10 ** 12) and hit.lo > 1 - Fr(1, 10 ** 12)
        ok_all = ok_all and (pm - p2).mag() < Fr(1, 10 ** 9)
        maxxt = max(maxxt, xt.hi)
        ts_us = 3 * float(u) * TU_US
        dnu = -float(alpha_sqrt * u) * EREC_HZ + 0.0
        dx_nm = chi / (2 * KL) * 1e9
        print("  %5.1f  %7.1f  %10.1f  %8.4f  %6.1f  %7.2f  %4s   %.1e           %s"
              % (float(u), ts_us, dnu, chi, dx_nm, float(T) * TU_US, "k" if tgt == 0 else "k-2",
                 float(xt.hi), fmt(pm, 4)))
    check("D1 every Bragg design maps phi_- off the target peak (|amp| < 1e-12) and phi_+ onto it "
          "(|amp| > 1-1e-12); readout = P_2 to 1e-9", ok_all)

    # composite (two-pulse) designs, continuation from u_s = 0 (seed is design data)
    print("  composite two-pulse Bragg readout (V_p = 1 E_rec), first-order insensitive to the")
    print("  quasimomentum offset (d eta/d delta = 0):")
    print("   u_s   chi_A[rad]  T_A[us]  chi_B[rad]  T_B[us]  total[us]  peak  |eta'| (float)  crosstalk(rig.)")
    COMP = {}
    xs = {}
    for u in US:
        best = None
        for ph0 in (4.8, 5.3, 5.8, 6.2):
            for ta0 in (1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0):
                x, nf = comp_design(F, 1.5, 2, float(u), 0.5, 1 / 3.0, [ph0, ta0])
                if nf < 1e-10:
                    p = comp_plan(F, 1.5, 2, float(u), 0.5, x[0], x[1])
                    tot = p[1] + p[3]
                    if best is None or tot < best[0] - 1e-9:
                        best = (tot, [x[0] % (2 * math.pi), x[1]], nf)
        xs[u] = (best[1], best[2])
    ok_c = True
    for u in US:
        x, nf = xs[u]
        BA, TA, BB, TB, tgt = comp_plan(F, 1.5, 2, float(u), 0.5, x[0], x[1])
        chiA = -math.atan2(BA[1], BA[0])
        chiB = -math.atan2(BB[1], BB[0])
        epA = unimod(ratapprox(math.tan(chiA / 2)))
        epB = unimod(ratapprox(math.tan(chiB / 2)))
        TAq, TBq = ratapprox(TA), ratapprox(TB)
        HA = H2_lattice(VP, epA, 0)
        HB = H2_lattice(VP, epB, 0)
        m, php, phm = sa_states(g, u, 2)
        cm, rm = ball_from_ivec(phm)
        cm, rm = apply_const(cm, rm, HA, TAq)
        cm, rm = apply_const(cm, rm, HB, TBq)
        xt = amp_ball(cm, rm, tgt)
        cen, rho = LZ[g][u]
        cr, rr = apply_const(cen, rho, HA, TAq)
        cr, rr = apply_const(cr, rr, HB, TBq)
        pm = amp_ball(cr, rr, tgt).sq() / Pf
        p2 = amp_SA(g, u, 2).sq() / Pf
        ok_c = ok_c and xt.hi < Fr(1, 10 ** 12) and (pm - p2).mag() < Fr(1, 10 ** 9) and nf < 1e-9
        COMP[u] = (epA, TAq, epB, TBq, tgt)
        print("  %5.1f  %9.4f  %7.2f  %9.4f  %7.2f  %8.1f  %4s   %.0e         %.1e"
              % (float(u), chiA, TA * TU_US, chiB, TB * TU_US, (TA + TB) * TU_US,
                 "k" if tgt == 0 else "k-2", nf, float(xt.hi)))
    check("D2 composite designs: |d eta/d delta| < 1e-9 (float design) and, rigorously, crosstalk "
          "< 1e-12 and readout = P_2 to 1e-9 at all 12 stop times", ok_c)

    # ------------------------------------------------------------------ E
    hdr("E. Depth-only readout: no-go at the crossing only if the sweep is halted at the zone edge; "
        "running-sweep design at the crossing; halted-sweep design elsewhere")
    ok_ng = True
    print("  sweep HALTED at the zone edge (delta = 0):")
    print("   n   m_x(u=0)          min crosstalk population of any x-rotation  (1-sqrt(1-m_x^2))/2")
    for n in range(0, 7):
        m = unit_iv(M_iv(F, g, 0, n))
        ok_ng = ok_ng and m[0].mig() > 0
        lb = (I(1) - sqrt0(I(1) - m[0].sq())) / 2
        print("   %d   %s   %s" % (n, fmt(m[0], 6), fmt(lb, 4)))
    m = unit_iv(M_iv(F, g, 0, 2))
    lb2 = (I(1) - sqrt0(I(1) - m[0].sq())) / 2
    check("E1 no-go, HYPOTHESIS: the reference sweep is halted at the zone edge (delta = 0, no ramp). "
          "Then at u_s = 0 depth-only pulses are rotations about x; m_x != 0 for n=0..6, so any such "
          "readout has crosstalk population >= (1-sqrt(1-m_x^2))/2; for n*=2 this is >= 0.25 "
          "(not valid for a running sweep: see E3)", ok_ng and lb2.lo >= Fr(1, 4))
    def depth_only(g, u, n, V2=Fr(2)):
        m, php, phm = sa_states(g, u, n)
        mf = [x.f() for x in m]
        d = float(alpha_sqrt * u)
        Om2 = math.hypot(float(V2) / 2, d)
        n2 = (float(V2) / 2 / Om2, 0.0, d / Om2)
        Th = math.acos(max(-1, min(1, mf[2])))
        ph = math.atan2(mf[1], mf[0])
        best = None
        for tz, tgt in ((1.0, 0), (-1.0, 1)):
            t = (0.0, 0.0, tz)
            num = n2[2] * tz - n2[2] * math.cos(Th)
            den = n2[0] * math.sin(Th)
            if abs(num) > abs(den):
                continue
            for sgn in (1, -1):
                php2 = sgn * math.acos(num / den)
                per = 2 * math.pi / abs(d)
                T1 = ((php2 - ph) / d) % per
                m1 = rot_apply((0.0, 0.0, 1.0 if d > 0 else -1.0), abs(d) * T1, mf)
                dm = sum(a * b for a, b in zip(n2, m1))
                a = [m1[i] - dm * n2[i] for i in range(3)]
                b = [t[i] - n2[2] * tz * n2[i] for i in range(3)]
                cx = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
                beta = math.atan2(sum(n2[i] * cx[i] for i in range(3)), sum(a[i] * b[i] for i in range(3)))
                T2 = (beta % (2 * math.pi)) / Om2
                if best is None or T1 + T2 < best[0] + best[1]:
                    best = (T1, T2, tgt)
        T1, T2, tgt = best
        T1q, T2q = ratapprox(T1), ratapprox(T2)
        Hf = H2_lattice(0, (Fr(1), Fr(0)), alpha_sqrt * u)
        Hd = H2_lattice(V2, (Fr(1), Fr(0)), alpha_sqrt * u)
        cm, rm = ball_from_ivec(phm)
        cm, rm = apply_const(cm, rm, Hf, T1q)
        cm, rm = apply_const(cm, rm, Hd, T2q)
        xt = amp_ball(cm, rm, tgt)
        return T1q, T2q, tgt, xt

    ok_do = True
    print("   u_s   T_free[us]  T_depth[us] (V=2 E_rec)   peak   crosstalk")
    for u in [Fr(-1), Fr(1), Fr(2), Fr(3)]:
        T1, T2, tgt, xt = depth_only(g, u, 2)
        ok_do = ok_do and xt.hi < Fr(1, 10 ** 10)
        print("  %5.1f  %9.1f  %9.1f                %4s   %.1e" % (float(u), float(T1) * TU_US,
              float(T2) * TU_US, "k" if tgt == 0 else "k-2", float(xt.hi)))
    check("E2 depth-only two-segment designs (lattice off, then depth 2 E_rec, sweep halted at delta_s = u_s/3) reach "
          "crosstalk < 1e-10 at u_s = -1, 1, 2, 3", ok_do)

    # Running-sweep depth-only readout at the crossing (route pointed out by the reviewer,
    # pc-intake:revision-1).  The reference sweep is NOT halted: the force stays on, so
    # B_z = u keeps growing.  Only the depth is switched: lattice off for du1, then depth V2
    # for du2, then sudden switch-off.  u-units: H = (1/2)(g(V) sx + u sz), g(V) = 3V/2.
    print("  running-sweep depth-only readout at u_s = 0 (sweep NOT halted; credit: reviewer,")
    print("  pc-intake:revision-1): lattice off for du1, then depth V2 for du2, then switch off")

    def H_run(g_, sgn=1):
        H1r = RatMat({(0, 0): (Fr(sgn, 2), 0), (1, 1): (Fr(-sgn, 2), 0)})
        return lambda u: (RatMat({(0, 0): (sgn * u / 2, 0), (1, 1): (-sgn * u / 2, 0),
                                  (0, 1): (g_ / 2, 0), (1, 0): (g_ / 2, 0)}), H1r)

    def run_readout(cen, rho, u_a, d1, V2, d2, sgn=1):
        g2 = Fr(3, 2) * Fr(V2)
        c_, r_, _ = evolve(cen, rho, H_run(Fr(0), sgn), u_a, u_a + d1, HSTEP)
        c_, r_, _ = evolve(c_, r_, H_run(g2, sgn), u_a + d1, u_a + d1 + d2, HSTEP)
        return c_, r_

    def run_eta_f(us, d1, V2, d2, tgt, nrk=2000):
        """float design model: exact z-phase for the dark segment, RK4 for the depth segment."""
        st = st_f([-x for x in mhat_f(F, 1.5, us, 2)])
        ph = ((us + d1) ** 2 - us ** 2) / 4
        p = [st[0] * complex(math.cos(ph), -math.sin(ph)), st[1] * complex(math.cos(ph), math.sin(ph))]
        g2 = 1.5 * V2
        h = d2 / nrk
        uu = us + d1

        def rr(u_, q):
            return [-0.5j * (u_ * q[0] + g2 * q[1]), -0.5j * (g2 * q[0] - u_ * q[1])]
        for _ in range(nrk):
            k1 = rr(uu, p)
            k2 = rr(uu + h / 2, [p[i] + h / 2 * k1[i] for i in range(2)])
            k3 = rr(uu + h / 2, [p[i] + h / 2 * k2[i] for i in range(2)])
            k4 = rr(uu + h, [p[i] + h * k3[i] for i in range(2)])
            p = [p[i] + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(2)]
            uu += h
        return p[tgt]

    def run_design(V2, seed):
        """float Newton for eta(du1, du2) = 0 at fixed V2 (two real equations, two unknowns)."""
        x = list(seed)
        for _ in range(30):
            e0 = run_eta_f(0.0, x[0], float(V2), x[1], 0)
            if abs(e0) < 1e-14:
                break
            Jr = [[0.0, 0.0], [0.0, 0.0]]
            for j in range(2):
                xp = list(x)
                xp[j] += 1e-7
                ep_ = run_eta_f(0.0, xp[0], float(V2), xp[1], 0)
                Jr[0][j] = (ep_.real - e0.real) / 1e-7
                Jr[1][j] = (ep_.imag - e0.imag) / 1e-7
            det = Jr[0][0] * Jr[1][1] - Jr[0][1] * Jr[1][0]
            x = [x[0] - (Jr[1][1] * e0.real - Jr[0][1] * e0.imag) / det,
                 x[1] - (-Jr[1][0] * e0.real + Jr[0][0] * e0.imag) / det]
        return ratapprox(x[0]), ratapprox(x[1])

    RUN_TGT = 0                     # readout peak |kappa> for both designs
    m0r, php0, phm0 = sa_states(g, Fr(0), 2)

    def run_amps(d1, V2, d2, sgn=1):
        cm, rm = ball_from_ivec(phm0)
        cm, rm = run_readout(cm, rm, Fr(0), d1, V2, d2, sgn)
        cp, rp = ball_from_ivec(php0)
        cp, rp = run_readout(cp, rp, Fr(0), d1, V2, d2, sgn)
        return amp_ball(cm, rm, RUN_TGT), amp_ball(cp, rp, RUN_TGT)

    # R1: the reviewer's design (V2 = 2.60 E_rec; seed = the reviewer's rounded du1, du2).
    # R2: on/off design: the lattice is switched off and back on at the sweep depth V2 = V0.
    RUN = {"R1": (Fr(13, 5), run_design(Fr(13, 5), (1.226, 0.41))),
           "R2": (Fr(1), run_design(Fr(1), (0.6725, 1.2121)))}
    p2_0 = amp_SA(g, Fr(0), 2).sq() / Pf
    ok_r = True
    RUNB = {}
    print("   P_2(0)/P_f = %s; readout peak k (no frequency step, no phase step, force kept on)"
          % fmt(p2_0, 10))
    print("   des  V2[E_rec]  du1           dark[us]  du2           at V2[us]  total[us]  kappa_end  "
          "|<k|U phi_->|  readout/P_f (true state)")
    for key in ("R1", "R2"):
        V2, (d1, d2) = RUN[key]
        xt_r, hit_r = run_amps(d1, V2, d2)
        cen, rho = LZ[g][Fr(0)]
        cr_, rr_ = run_readout(cen, rho, Fr(0), d1, V2, d2)
        pm_r = amp_ball(cr_, rr_, RUN_TGT).sq() / Pf
        ok_r = ok_r and xt_r.hi < Fr(1, 10 ** 12) and hit_r.lo > 1 - Fr(1, 10 ** 12)
        ok_r = ok_r and (pm_r - p2_0).mag() < Fr(1, 10 ** 9)
        print("   %s   %-9s  %.10f  %7.2f   %.10f  %7.2f    %7.2f    %.4f     %.1e        %s"
              % (key, V2, float(d1), 3 * float(d1) * TU_US, float(d2), 3 * float(d2) * TU_US,
                 3 * float(d1 + d2) * TU_US, 1 + float(d1 + d2) / 12, float(xt_r.hi), fmt(pm_r, 10)))
    # the reviewer's rounded numbers, as given (information only)
    xt_rv, _ = run_amps(Fr(1226, 1000), Fr(13, 5), Fr(41, 100))
    print("   R1 with the reviewer's rounded values (du1 = 1.226, du2 = 0.41): crosstalk population in %s"
          % fmt(xt_rv.sq(), 9))
    check("E3 running-sweep depth-only readout at the crossing u_s = 0 (g=3/2, n=2; sweep NOT halted; "
          "lattice off for du1, then depth V2 for du2; exact rationals), R1: V2 = 13/5 E_rec (reviewer), "
          "R2: V2 = V0 = 1 E_rec (on/off): crosstalk |amp| < 1e-12, |<k|U phi_+>| > 1-1e-12, "
          "readout of the true state = P_2(0) to 1e-9", ok_r)
    for key in ("R1", "R2"):
        V2, (d1, d2) = RUN[key]
        # timing tolerance (float, design information)
        sens = []
        for dv in ([1e-6, 0, 0], [0, 0, 1e-6], [0, 1e-6, 0]):
            ep_ = run_eta_f(0.0, float(d1) + dv[0], float(V2) + dv[1], float(d2) + dv[2], 0)
            sens.append(abs(ep_) / 1e-6)
        print("   %s sensitivity (float): |d eta/d du1| = %.3f, |d eta/d du2| = %.3f, "
              "|d eta/d V2| = %.3f per E_rec" % ((key,) + tuple(sens)))
        # quasimomentum spread: an offset du shifts the whole running readout in u
        for nb in (4, 16):
            wts = [Fr(math.comb(nb, i), 2 ** nb) for i in range(nb + 1)]
            offs = [Fr(i - nb // 2, 16) for i in range(nb + 1)]
            ar, as_ = I(0), I(0)
            for wgt, du in zip(wts, offs):
                cen, rho = LZ[g][du]
                c2, r2 = run_readout(cen, rho, du, d1, V2, d2)
                ar = ar + I(wgt) * amp_ball(c2, r2, RUN_TGT).sq()
                as_ = as_ + I(wgt) * amp_SA(g, du, 2).sq()
            RUNB[(key, nb)] = (ar - as_) / Pf
            print("   %s quasimomentum spread B(%2d), sigma_k = %.4f: readout bias at u_s=0 = %s P_f"
                  % (key, nb, math.sqrt(nb / 4) / 16 / 12, fmt(RUNB[(key, nb)], 4)))

    # ------------------------------------------------------------------ F
    hdr("F. Multi-band Bragg pulse at the zone edge: parity reduction and rigorous leakage")
    # exact symmetry lemma: at kappa'=1 diagonal 4j k + 4j^2 is invariant under j -> -1-j
    def diag_mb(kap, j):
        return 4 * j * Fr(kap) + 4 * j * j
    sym_ok = all(diag_mb(1, j) == diag_mb(1, -1 - j) for j in range(-8, 8))
    check("F1 at kappa'=1 the plane-wave energies are symmetric under j -> -1-j (exact); the pair "
          "block of any zone-edge pulse is a*1 + b*swap (equal light shifts to all orders)", sym_ok)

    def sector_lambda(V, T, sigma, J=7, h=Fr(1, 64)):
        V = Fr(V)
        ent = {(0, 0): (-sigma * V / 4, 0)}
        for j in range(1, J + 1):
            ent[(j, j)] = (Fr(4 * j + 4 * j * j), 0)
        for j in range(0, J):
            ent[(j, j + 1)] = (-V / 4, 0)
            ent[(j + 1, j)] = (-V / 4, 0)
        H = RatMat(ent)
        cen = [(ONE, 0)] + [(0, 0)] * J
        c, r, _ = evolve(cen, 0, lambda t: (H, None), Fr(0), Fr(T), h, track=[J], vcoup=V / 4)
        lam = (I(Fr(c[0][0], ONE)), I(Fr(c[0][1], ONE)))
        return lam, Fr(r, ONE)

    print("  V_p  T_p(nominal pi/V_p)  |lam+|^2          |lam-|^2          leak bound  "
          "angle_eff/(pi/2)")
    FRES = {}
    for V in [Fr(1), Fr(2), Fr(4)]:
        T = ratapprox(math.pi / float(V))
        lp, rp = sector_lambda(V, T, 1)
        lm, rm = sector_lambda(V, T, -1)
        ap = cabs_iv(*lp)
        am = cabs_iv(*lm)
        ap = I(max(Fr(0), ap.lo - rp), ap.hi + rp)
        am = I(max(Fr(0), am.lo - rm), am.hi + rm)
        # effective rotation angle arg(lam+ conj(lam-)) (float of centres; enclosure width tiny)
        zp = complex(lp[0].f(), lp[1].f())
        zm = complex(lm[0].f(), lm[1].f())
        ang = math.atan2((zp * zm.conjugate()).imag, (zp * zm.conjugate()).real)
        leak = max((I(1) - ap.sq()).hi, (I(1) - am.sq()).hi)
        FRES[V] = (ap, am, ang, leak)
        print("  %3s  %18.6f  %s  %s  %.2e   %.5f" % (V, float(T), fmt(ap.sq(), 7), fmt(am.sq(), 7),
              float(leak), ang / (math.pi / 2)))
    check("F2 leakage out of the momentum pair after a pi/2 Bragg pulse: <= 1e-3 (V_p=1), <= 3e-3 "
          "(V_p=2), <= 1e-2 (V_p=4)",
          FRES[Fr(1)][3] <= Fr(1, 1000) and FRES[Fr(2)][3] <= Fr(3, 1000) and FRES[Fr(4)][3] <= Fr(1, 100))
    check("F3 leakage is not zero: lower bound 1 - |lam|^2 >= 1e-4 for V_p = 1 (genuine multi-band effect)",
          min((I(1) - FRES[Fr(1)][0].sq()).lo, (I(1) - FRES[Fr(1)][1].sq()).lo) >= Fr(1, 10 ** 4))

    # ------------------------------------------------------------------ G
    hdr("G. Full plane-wave protocol (sweep + Bragg readout), V0 = 1 E_rec, F0 = pi/36, g = 3/2")
    JMIN, JMAX = -5, 4
    D = JMAX - JMIN + 1
    idx = {j: j - JMIN for j in range(JMIN, JMAX + 1)}
    KDOT = Fr(1, 36)
    V0 = Fr(1)

    def H_mb(kap0, kdot, V, ep):
        ent0, ent1 = {}, {}
        for j in range(JMIN, JMAX + 1):
            ent0[(idx[j], idx[j])] = (4 * j * kap0 + 4 * j * j, 0)
            if kdot:
                ent1[(idx[j], idx[j])] = (4 * j * kdot, 0)
        cr, ci = ep
        for j in range(JMIN, JMAX):
            ent0[(idx[j + 1], idx[j])] = (-V / 4 * cr, -V / 4 * ci)
            ent0[(idx[j], idx[j + 1])] = (-V / 4 * cr, V / 4 * ci)
        return RatMat(ent0), (RatMat(ent1) if kdot else None)

    # initial state: lowest Bloch state at kappa = 0 (float inverse iteration, then rational)
    dg = [4.0 * j * j for j in range(JMIN, JMAX + 1)]
    off = -0.25
    v = [1.0 if j == 0 else 0.0 for j in range(JMIN, JMAX + 1)]
    for _ in range(40):
        a = [x + 0.5 for x in dg]           # (H + 0.5) x = v  (H >= -0.1 here)
        cp, dp = [0.0] * D, [0.0] * D
        cp[0] = off / a[0]
        dp[0] = v[0] / a[0]
        for i in range(1, D):
            den = a[i] - off * cp[i - 1]
            cp[i] = off / den
            dp[i] = (v[i] - off * dp[i - 1]) / den
        x = [0.0] * D
        x[-1] = dp[-1]
        for i in range(D - 2, -1, -1):
            x[i] = dp[i] - cp[i] * x[i + 1]
        nn = math.sqrt(sum(y * y for y in x))
        v = [y / nn for y in x]
    vq = [ratapprox(x, 10 ** 30) for x in v]
    nq2 = sum(x * x for x in vq)
    Hq = [[Fr(0)] * D for _ in range(D)]
    for j in range(JMIN, JMAX + 1):
        Hq[idx[j]][idx[j]] = Fr(4 * j * j)
    for j in range(JMIN, JMAX):
        Hq[idx[j + 1]][idx[j]] = Hq[idx[j]][idx[j + 1]] = Fr(-1, 4)
    Hv = [sum(Hq[a_][b_] * vq[b_] for b_ in range(D)) for a_ in range(D)]
    E0 = sum(vq[a_] * Hv[a_] for a_ in range(D)) / nq2
    res = sqrt_up(sum((Hv[a_] - E0 * vq[a_]) ** 2 for a_ in range(D)) / nq2)
    psi0 = [(I(x) / I(nq2).sqrt(), I(0)) for x in vq]
    cen, rho = ball_from_ivec(psi0)
    print("  initial Bloch state at kappa=0: eigen-residual ||(H-E)psi0|| <= %.1e (E = %.6f E_rec)"
          % (float(res), float(E0)))
    t0 = Fr(-36)
    TS = [3 * u for u in US]

    def Hsweep(t):
        return H_mb(1 + KDOT * t, KDOT, V0, (Fr(1), Fr(0)))
    cen, rho, recs = evolve(cen, rho, Hsweep, t0, max(TS), Fr(1, 64), record=TS,
                            track=[idx[JMIN], idx[JMAX]], vcoup=V0 / 4)
    print("  sweep enclosure radius at end: %.2e (of which plane-wave truncation bound %.2e)"
          % (rho / ONE, TRUNC[0] / ONE))
    check("G1 multi-band sweep enclosure radius (incl. Duhamel bound for truncation to j=-5..4) < 1e-6",
          rho < ONE // 10 ** 6)
    devs, devc, wnorms = [], [], []
    print("   u_s   out-of-pair pop    P_meas/P_f plain     P_meas/P_f composite   P_2/P_f (2-level)")

    def mb_readout(c, r, pulses, tgt):
        for ep, T in pulses:
            Hp, _ = H_mb(Fr(1), 0, VP, ep)
            c, r, _ = evolve(c, r, lambda t, Hp=Hp: (Hp, None), Fr(0), T, Fr(1, 64),
                             track=[idx[JMIN], idx[JMAX]], vcoup=VP / 4)
        pair = pop_fix(c, r, [idx[0], idx[-1]])
        tj = idx[0] if tgt == 0 else idx[-1]
        return amp_ball(c, r, tj).sq() / pair / Pf, I(1) - pair
    LEAKS = []
    for u, ts in zip(US, TS):
        c, r = recs[ts]
        w2 = pop_fix(c, r, [idx[j] for j in range(JMIN, JMAX + 1) if j not in (0, -1)])
        wnorms.append(w2.hi)
        chi, area, tgt, T, H = DESIGN[u]
        ep = unimod(ratapprox(math.tan(chi / 2)))
        pmeas, lk1 = mb_readout(c, r, [(ep, T)], tgt)
        epA, TAq, epB, TBq, tgtc = COMP[u]
        pcomp, lk2 = mb_readout(c, r, [(epA, TAq), (epB, TBq)], tgtc)
        LEAKS.append((lk1.hi, lk2.hi))
        p2 = amp_SA(g, u, 2).sq() / Pf
        devs.append((pmeas - p2).mag())
        devc.append((pcomp - p2).mag())
        print("  %5.1f  %s  %s   %s     %s" % (float(u), fmt(w2, 6), fmt(pmeas, 4), fmt(pcomp, 4), fmt(p2, 4)))
    check("G2 out-of-pair (higher-band) population during the sweep <= 2e-3 at all stop times",
          max(wnorms) <= Fr(2, 1000))
    check("G3 full plane-wave protocol, plain Bragg readout: |P_meas - P_2| <= 0.035 P_f at all 12 stop times",
          max(devs) <= Fr(35, 1000))
    check("G4 full plane-wave protocol, composite readout: |P_meas - P_2| <= 0.035 P_f at all 12 stop times",
          max(devc) <= Fr(35, 1000))
    print("  max |P_meas - P_2|/P_f: plain %.4f, composite %.4f; max population outside the pair after "
          "readout (side peaks k+2, k-4): plain %.2e, composite %.2e"
          % (float(max(devs)), float(max(devc)), float(max(x[0] for x in LEAKS)),
             float(max(x[1] for x in LEAKS))))
    # running-sweep depth-only readouts (E3 designs R1, R2) in the same 10-plane-wave model: the
    # force stays on (kappa = 1 + t/36 keeps growing); lattice off for 3*du1, then V2 for 3*du2.
    p2_0 = amp_SA(g, Fr(0), 2).sq() / Pf
    bragg0 = devs[US.index(Fr(0))]
    RUNMB = {}
    for key in ("R1", "R2"):
        V2, (d1, d2) = RUN[key]
        c, r = recs[Fr(0)]
        t_a = Fr(0)
        for Vseg, dseg in ((Fr(0), d1), (V2, d2)):
            def Hrun_mb(t, Vseg=Vseg):
                return H_mb(1 + KDOT * t, KDOT, Vseg, (Fr(1), Fr(0)))
            c, r, _ = evolve(c, r, Hrun_mb, t_a, t_a + 3 * dseg, Fr(1, 64),
                             track=[idx[JMIN], idx[JMAX]], vcoup=Vseg / 4)
            t_a += 3 * dseg
        pair_r = pop_fix(c, r, [idx[0], idx[-1]])
        prun = amp_ball(c, r, idx[0]).sq() / pair_r / Pf
        RUNMB[key] = ((prun - p2_0).mag(), (prun - p2_0).mig(), (I(1) - pair_r).hi)
        print("  running-sweep depth-only readout %s (V2 = %s E_rec) at u_s = 0, 10 plane waves: "
              "P_meas/P_f = %s (P_2(0)/P_f = %s)" % (key, V2, fmt(prun, 4), fmt(p2_0, 4)))
        print("    |P_meas - P_2|/P_f in [%.4f, %.4f] (plain Bragg at u_s=0: %.4f); side peaks after "
              "readout: %s; enclosure radius %.2e"
              % (float(RUNMB[key][1]), float(RUNMB[key][0]), float(bragg0), fmt(I(1) - pair_r, 6), r / ONE))
    check("G5 full plane-wave protocol (j=-5..4, Duhamel bound), running-sweep depth-only readouts at "
          "u_s = 0: R2 (V2 = V0) |P_meas - P_2(0)| <= 0.035 P_f (G3 tolerance), side peaks <= 1e-2; "
          "R1 (V2 = 2.6, reviewer) 0.05 P_f <= |P_meas - P_2(0)| <= 0.06 P_f, side peaks <= 3e-2",
          RUNMB["R2"][0] <= Fr(35, 1000) and RUNMB["R2"][2] <= Fr(1, 100)
          and Fr(5, 100) <= RUNMB["R1"][1] and RUNMB["R1"][0] <= Fr(6, 100) and RUNMB["R1"][2] <= Fr(3, 100))

    # ------------------------------------------------------------------ H
    hdr("H. Finite resolution: quasimomentum spread (two-level, exact binomial kernels)")
    # An atom with offset dk sees u -> u + du with du = 12 dk (these parameters) and a readout
    # detuning delta = 4 dk = du/3 (lattice units).  Kernels: binomial B(nb) on the 1/16 grid.
    print("   kernel sigma_k   u_s  <P_meas>/P_f plain   <P_meas>/P_f comp.   <P_2>/P_f (target)   "
          "<P_Berry>/P_f")
    HB = {}
    for nb in (4, 16):
        wts = [Fr(math.comb(nb, i), 2 ** nb) for i in range(nb + 1)]
        offs = [Fr(i - nb // 2, 16) for i in range(nb + 1)]
        su = math.sqrt(nb / 4) / 16
        for u in [Fr(0), Fr(1, 2), Fr(1)]:
            chi, area, tgt, T, H = DESIGN[u]
            ep = unimod(ratapprox(math.tan(chi / 2)))
            epA, TAq, epB, TBq, tgtc = COMP[u]
            am, ac, as_, ab = I(0), I(0), I(0), I(0)
            for wgt, du in zip(wts, offs):
                cen, rho = LZ[g][u + du]
                dl = alpha_sqrt * du
                c2, r2 = apply_const(cen, rho, H2_lattice(VP, ep, dl), T)
                am = am + I(wgt) * amp_ball(c2, r2, tgt).sq()
                c3, r3 = apply_const(cen, rho, H2_lattice(VP, epA, dl), TAq)
                c3, r3 = apply_const(c3, r3, H2_lattice(VP, epB, dl), TBq)
                ac = ac + I(wgt) * amp_ball(c3, r3, tgtc).sq()
                as_ = as_ + I(wgt) * amp_SA(g, u + du, 2).sq()
                ab = ab + I(wgt) * berry_amp(g, u + du)[0].sq()
            HB[(nb, u)] = (am / Pf, ac / Pf, as_ / Pf, ab / Pf)
            print("   B(%2d)  %.4f  %4.1f  %s     %s     %s     %s" % (nb, su / 12, float(u),
                  fmt(am / Pf, 4), fmt(ac / Pf, 4), fmt(as_ / Pf, 4), fmt(ab / Pf, 4)))
    bp4 = min((HB[(4, u)][0] - HB[(4, u)][2]).mig() for u in [Fr(0), Fr(1, 2), Fr(1)])
    bc4 = max((HB[(4, u)][1] - HB[(4, u)][2]).mag() for u in [Fr(0), Fr(1, 2), Fr(1)])
    bp16 = min((HB[(16, u)][0] - HB[(16, u)][2]).mig() for u in [Fr(0), Fr(1, 2), Fr(1)])
    bc16 = max((HB[(16, u)][1] - HB[(16, u)][2]).mag() for u in [Fr(0), Fr(1, 2), Fr(1)])
    print("  plain-readout bias >= %.4f (sigma_k=0.0052), >= %.4f (sigma_k=0.0104); "
          "composite bias <= %.4f, <= %.4f   [units of P_f]" % (float(bp4), float(bp16), float(bc4), float(bc16)))
    check("H1 plain Bragg readout is biased by quasimomentum spread: bias >= 0.015 P_f at sigma_k=0.0052 "
          "and >= 0.06 P_f at sigma_k=0.0104 (u_s = 0, 1/2, 1)", bp4 >= Fr(15, 1000) and bp16 >= Fr(6, 100))
    ratio_ok = all((HB[(nb, u)][0] - HB[(nb, u)][2]).mig() >= 3 * (HB[(nb, u)][1] - HB[(nb, u)][2]).mag()
                   for nb in (4, 16) for u in [Fr(0), Fr(1, 2), Fr(1)])
    check("H2 composite readout removes the first-order bias: |bias| <= 0.007 P_f at sigma_k=0.0052, "
          "<= 0.03 P_f at sigma_k=0.0104, and >= 3x smaller than the plain bias at every point",
          bc4 <= Fr(7, 1000) and bc16 <= Fr(3, 100) and ratio_ok)
    dres = (HB[(16, Fr(1, 2))][2] - HB[(16, Fr(1, 2))][3])
    bch = (HB[(16, Fr(1, 2))][1] - HB[(16, Fr(1, 2))][2]).mag()
    check("H3 after smoothing (sigma_k=0.0104) the SA history exceeds Berry's erf at u_s=1/2 by "
          ">= 0.12 P_f, more than 6x the composite readout bias at that point",
          dres.lo >= Fr(12, 100) and dres.lo > 6 * bch)
    # running-sweep depth-only readouts (E3) against the zone-edge Bragg pulse at u_s = 0
    okh4 = True
    for nb, lo in ((4, Fr(8, 100)), (16, Fr(3, 10))):
        bpl = (HB[(nb, Fr(0))][0] - HB[(nb, Fr(0))][2]).mag()
        for key in ("R1", "R2"):
            okh4 = okh4 and RUNB[(key, nb)].mig() >= lo and RUNB[(key, nb)].mig() >= 2 * bpl
        print("  u_s = 0, B(%2d): bias plain %.4f, composite %.4f, running R1 %.4f, running R2 %.4f  [P_f]"
              % (nb, float(bpl), float((HB[(nb, Fr(0))][1] - HB[(nb, Fr(0))][2]).mag()),
                 float(RUNB[("R1", nb)].mag()), float(RUNB[("R2", nb)].mag())))
    check("H4 the running-sweep depth-only readouts R1, R2 at u_s = 0 are MORE sensitive to quasimomentum "
          "spread than the plain Bragg pulse: bias >= 0.08 P_f (sigma_k=0.0052), >= 0.3 P_f "
          "(sigma_k=0.0104), and >= 2x the plain bias", okh4)

    # ------------------------------------------------------------------ I
    hdr("I. Transitionless (TD) reference sweep and amplitude-level reconstruction lemma")
    # exact identity check at Pythagorean points: (B + dB) x mhat = d mhat/du with
    # dB = M x mdot_n / |M|^2 ; verified in the cleared form (rational).
    okI = True
    pyth = [(Fr(3, 2), Fr(2)), (Fr(3, 2), Fr(9, 8)), (Fr(3, 2), Fr(-9, 8)), (Fr(2), Fr(3, 2)),
            (Fr(3, 2), Fr(-2)), (Fr(2), Fr(-21, 10))]
    for g_, u_ in pyth:
        r_ = Fr(isqrt((g_ * g_ + u_ * u_).numerator), isqrt((g_ * g_ + u_ * u_).denominator))
        assert r_ * r_ == g_ * g_ + u_ * u_
        c_, s_ = g_ / r_, u_ / r_
        for n in range(1, 7):
            M = [sum(peval_q(F[k][i], c_, s_) / g_ ** (2 * k) for k in range(n + 1)) for i in range(3)]
            Md = [sum(peval_q(pder(F[k][i]), c_, s_) * c_ * c_ / g_ / g_ ** (2 * k)
                      for k in range(n + 1)) for i in range(3)]
            mn = [peval_q(pder(F[n][i]), c_, s_) * c_ * c_ / g_ / g_ ** (2 * n) for i in range(3)]
            B = [g_, Fr(0), u_]
            BxM = [B[1] * M[2] - B[2] * M[1], B[2] * M[0] - B[0] * M[2], B[0] * M[1] - B[1] * M[0]]
            res_ok = all(Md[i] - BxM[i] - mn[i] == 0 for i in range(3))
            M2 = sum(x * x for x in M)
            Mxm = [M[1] * mn[2] - M[2] * mn[1], M[2] * mn[0] - M[0] * mn[2], M[0] * mn[1] - M[1] * mn[0]]
            dB = [x / M2 for x in Mxm]
            BB = [B[i] + dB[i] for i in range(3)]
            lhs = [BB[1] * M[2] - BB[2] * M[1], BB[2] * M[0] - BB[0] * M[2], BB[0] * M[1] - BB[1] * M[0]]
            MdM = sum(M[i] * Md[i] for i in range(3))
            rhs = [Md[i] - M[i] * MdM / M2 for i in range(3)]
            okI = okI and res_ok and all(lhs[i] == rhs[i] for i in range(3))
    check("I1 exact: dM_n/du - B x M_n = dm_n/du, and the TD field B + M x m_n'/|M|^2 transports "
          "mhat_n exactly (6 rational points, n=1..6)", okI)
    # size of the TD modulation for g=3/2, n=2 over the grid (u-units; lattice units x 1/3)
    mx = 0.0
    for u in [k / 8 for k in range(-40, 49)]:
        th = math.atan2(u, 1.5)
        c_, s_ = math.cos(th), math.sin(th)
        M = [sum(float(peval_q(F[k][i], c_, s_)) / 1.5 ** (2 * k) for k in range(3)) for i in range(3)]
        mn = [float(peval_q(pder(F[2][i]), c_, s_)) * c_ * c_ / 1.5 / 1.5 ** 4 for i in range(3)]
        M2 = sum(x * x for x in M)
        dB = [(M[1] * mn[2] - M[2] * mn[1]) / M2, (M[2] * mn[0] - M[0] * mn[2]) / M2,
              (M[0] * mn[1] - M[1] * mn[0]) / M2]
        mx = max(mx, math.sqrt(sum(x * x for x in dB)) / math.hypot(1.5, u))
    print("  TD reference (g=3/2, n=2): max_u |dB|/|B| = %.4f (float, design information)" % mx)
    # reconstruction lemma on exact random-free examples: |sqrt(Pm) - a sqrt(P)| <= |eta|
    okL = True
    # generic two-level unitary family with exact rationals: U = [[a, -b*],[b, a*]], |a|^2+|b|^2=1
    for (ta, tb) in [(Fr(1, 7), Fr(2, 9)), (Fr(-3, 11), Fr(5, 13)), (Fr(1, 50), Fr(1, 40))]:
        for (cpr, cmr) in [(Fr(3, 25), Fr(4, 25)), (Fr(1, 10), Fr(0))]:
            a = unimod(ta)
            b_ = unimod(tb)
            eta = Fr(1, 100)
            # U phi_+ -> (sqrt(1-eta^2) a, ...) ; build amplitudes exactly with rational eta
            aa = I(1 - eta * eta).sqrt()
            cp_ = I(cpr)
            cm_ = (I(1) - cp_.sq()).sqrt()
            # A = cp * aa * a + cm * eta * b
            Are = cp_ * aa * I(a[0]) + cm_ * I(eta) * I(b_[0])
            Aim = cp_ * aa * I(a[1]) + cm_ * I(eta) * I(b_[1])
            Am = cabs_iv(Are, Aim)
            okL = okL and (Am - aa * cp_).mag() <= eta * cm_.hi + Fr(1, 10 ** 40)
    check("I2 reconstruction lemma |sqrt(P_meas) - a sqrt(P_SA)| <= |eta| sqrt(1-P_SA) holds on "
          "exact test instances", okL)

    # ------------------------------------------------------------------ J
    hdr("J. Depth-calibration sensitivity: nominal designs (g=3/2) applied at g_true = g(1 +- 1%)")
    print("  (depth error at fixed force: u-axis unchanged, g proportional to V0)")
    print("   g_true    u_s   P_meas/P_f(g_true) plain   composite          P_2(g_true)/P_f(g_true)")
    jdev = []
    for gt in (Fr(297, 200), Fr(303, 200)):
        def Hlz(u, g=gt):
            return RatMat({(0, 0): (u / 2, 0), (1, 1): (-u / 2, 0),
                           (0, 1): (g / 2, 0), (1, 0): (g / 2, 0)}), H1LZ
        u0 = Fr(-24)
        M0 = M_iv(F, gt, u0, N0)
        psi0 = state_from_bloch([-x for x in unit_iv(M0)])
        cen, rho = ball_from_ivec(psi0)
        rho += fix_up(far_past_bound(F, gt, u0, N0)) + 1
        cen, rho, recj = evolve(cen, rho, Hlz, u0, Fr(1), HSTEP, record=[Fr(0), Fr(1, 2), Fr(1)])
        Pft = exp_iv(-PI * I(gt * gt) / 2)
        for u in [Fr(0), Fr(1, 2), Fr(1)]:
            c0_, r0_ = recj[u]
            chi, area, tgt, T, H = DESIGN[u]
            c1_, r1_ = apply_const(c0_, r0_, H, T)
            pm = amp_ball(c1_, r1_, tgt).sq() / Pft
            epA, TAq, epB, TBq, tgtc = COMP[u]
            c2_, r2_ = apply_const(c0_, r0_, H2_lattice(VP, epA, 0), TAq)
            c2_, r2_ = apply_const(c2_, r2_, H2_lattice(VP, epB, 0), TBq)
            pc = amp_ball(c2_, r2_, tgtc).sq() / Pft
            php = state_from_bloch(unit_iv(M_iv(F, gt, u, 2)))
            pt = overlap_ball(php, c0_, r0_).sq() / Pft
            jdev.append(max((pm - pt).mag(), (pc - pt).mag()))
            print("   %.3f  %5.1f  %s       %s   %s" % (float(gt), float(u), fmt(pm, 4), fmt(pc, 4), fmt(pt, 4)))
    print("  max |P_meas - P_2(g_true)| / P_f(g_true) = %.4f" % float(max(jdev)))
    check("J1 a 1% depth miscalibration (g -> g(1 +- 0.01)) biases the readout by <= 0.02 P_f at "
          "u_s = 0, 1/2, 1 (plain and composite identical: both project on the nominal SA basis)",
          max(jdev) <= Fr(2, 100))

    # ------------------------------------------------------------------ N
    hdr("N. Negative controls (each mutated claim must FAIL)")
    SILENT[0] = True
    nc = []
    # N1 wrong cross-product sign in the recursion -> defining relation fails
    Fm = series(6, cross_sign=-1)
    nc.append(("N1 recursion with flipped cross product satisfies A1",
               all(all(not x for x in padd_vec(vder(Fm[k - 1]), Fm[k])) for k in range(1, 7))))
    # N2 wrong normalisation coefficient -> A3 fails
    Fm = series(6, norm_coef=Fr(-1, 4))
    okn = True
    for k in range(1, 7):
        s = {}
        for j in range(0, k + 1):
            s = padd(s, vdot(Fm[j], Fm[k - j]))
        okn = okn and not s
    nc.append(("N2 recursion with a_k = -1/4 sum satisfies A3", okn))
    # N3 Berry width sqrt(tau_i) instead of sqrt(2 tau_i) -> C2 bound fails
    g = Fr(3, 2)
    Af = exp_iv(-PI * I(g * g) / 4)
    ti = PI * I(g * g) / 4
    sup = Fr(0)
    for u in UB:
        r = I(g * g + u * u).sqrt()
        tau = (I(u) * r + I(g * g) * asinh_iv(I(u) / I(g))) / 2
        bw = exp_iv(-ti) * (I(1) + erf_iv(tau / ti.sqrt())) / 2
        sup = max(sup, ((amp_SA(g, u, 2) - bw) / Af).mag())
    nc.append(("N3 Berry history with width sqrt(tau_i) obeys C2 (sup <= 0.14)", sup <= Fr(14, 100)))
    # N4 LZ exponent pi g^2/4 instead of pi g^2/2 -> B2 fails
    Pw = exp_iv(-PI * I(g * g) / 4)
    rel = amp_SA(g, 6, 8).sq() / Pw
    nc.append(("N4 late-time population equals exp(-pi g^2/4)",
               rel.lo > Fr(9999, 10000) and rel.hi < Fr(10001, 10000)))
    # N5 Bragg phase with wrong sign -> D1 crosstalk fails
    _, _, _, _, xt, _, _ = bragg_check(g, Fr(1), 2, use_sign=-1)
    nc.append(("N5 Bragg design with chi -> -chi has crosstalk < 1e-12", xt.hi < Fr(1, 10 ** 12)))
    # N6 Rabi frequency V_p instead of V_p/2 (pulse half as long) -> crosstalk fails
    _, _, _, _, xt, _, _ = bragg_check(g, Fr(1), 2, area_factor=0.5)
    nc.append(("N6 Bragg design with Rabi frequency V_p (T halved) has crosstalk < 1e-12",
               xt.hi < Fr(1, 10 ** 12)))
    # N7 design for the wrong order (n=0 adiabatic basis) used to read the n*=2 SA state
    _, _, tgt, T, _, _, H = bragg_check(g, Fr(1, 2), 0)
    m2, php2, phm2 = sa_states(g, Fr(1, 2), 2)
    cm, rm = ball_from_ivec(phm2)
    cm, rm = apply_const(cm, rm, H, T)
    nc.append(("N7 adiabatic-basis (n=0) readout has crosstalk < 1e-3 on the n=2 SA state at u=1/2",
               amp_ball(cm, rm, tgt).hi < Fr(1, 1000)))
    # N8 zone-edge symmetry at kappa' = 1.05 -> F1 fails
    nc.append(("N8 plane-wave energies symmetric under j -> -1-j at kappa'=1.05",
               all(diag_mb(Fr(105, 100), j) == diag_mb(Fr(105, 100), -1 - j) for j in range(-8, 8))))
    # N9 depth-only at the crossing: claim m_x < 0.9 for n=2 (needed for x-rotation access) -> fails
    m = unit_iv(M_iv(F, g, 0, 2))
    nc.append(("N9 depth-only (x-rotation) readout at the crossing, sweep halted, reaches crosstalk population < 0.25",
               ((I(1) - sqrt0(I(1) - m[0].sq())) / 2).hi < Fr(1, 4)))
    # N10 wrong optimal order: claim n=1 beats n*=2 at g=3/2
    nc.append(("N10 n=1 gives a smaller sup deviation than n*=2 at g=3/2",
               DEV[(Fr(3, 2), 1)][0].hi < min(DEV[(Fr(3, 2), k)][0].lo for k in range(7) if k != 1)))
    # N11 the E3 depth schedule with the sweep HALTED at the zone edge (B_z = 0 throughout):
    #     Theorem 4(a) forbids it, so the crosstalk population stays >= 0.2789
    V2r, (d1r, d2r) = RUN["R1"]
    cm, rm = ball_from_ivec(phm0)
    cm, rm = apply_const(cm, rm, H2_lattice(0, (Fr(1), Fr(0)), 0), 3 * d1r)
    cm, rm = apply_const(cm, rm, H2_lattice(V2r, (Fr(1), Fr(0)), 0), 3 * d2r)
    nc.append(("N11 E3 depth schedule R1 with the sweep halted at the zone edge has crosstalk population < 0.25",
               amp_ball(cm, rm, RUN_TGT).sq().hi < Fr(1, 4)))
    # N12 the E3 on/off schedule R2 with the running sweep reversed (B_z = -u) -> E3 crosstalk fails
    V2r, (d1r, d2r) = RUN["R2"]
    xt_m, _ = run_amps(d1r, V2r, d2r, sgn=-1)
    nc.append(("N12 E3 depth schedule R2 with the sweep direction reversed has crosstalk < 1e-12",
               xt_m.hi < Fr(1, 10 ** 12)))
    SILENT[0] = False
    nfail = 0
    for name, res in nc:
        print(("  FAILS as expected   " if not res else "  !! DID NOT FAIL    ") + name)
        nfail += (not res)
    check("N  all %d negative controls fail" % len(nc), nfail == len(nc) and len(nc) >= 5)

    # ------------------------------------------------------------------ summary
    hdr("SUMMARY")
    npass = sum(1 for _, ok in CHECKS if ok)
    print("checks passed: %d / %d" % (npass, len(CHECKS)))
    print("ALL CHECKS PASSED" if npass == len(CHECKS) else "SOME CHECKS FAILED")
    return 0 if npass == len(CHECKS) else 1


def padd_vec(df, fk):
    """c^3 f'_{k-1} - Bhat x f_k, componentwise (zero iff relation A1 holds)."""
    lhs = tuple(pmul(PC3, x) for x in df)
    rhs = vcross(BH, fk)
    return tuple(padd(a, b, -1) for a, b in zip(lhs, rhs))


if __name__ == "__main__":
    sys.exit(main(sys.argv))
