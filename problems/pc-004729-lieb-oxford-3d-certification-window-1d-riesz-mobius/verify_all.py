#!/usr/bin/env python3
"""
verify_all.py -- standalone verifier for the PC-4729 Partial Result.

Card   : PC-4729 (PC-004729) "Does the uniform electron gas saturate the
         three-dimensional Lieb-Oxford inequality?"
Author : Huai-Ming Yu (Independent researcher, https://github.com/hmyuuu)

Run    : OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Design
------
* Python standard library only (fractions, sys).  No network, no threads,
  no floating point in any decision.  Every real number is an interval
  [lo, hi] of exact rationals whose denominators are powers of two
  (outward rounding to a 2^-PREC grid).
* Transcendental functions (pi, sqrt, cube root, sin, cos, log, exp, Gamma)
  are evaluated with explicit, proved truncation bounds:
    - pi      : Machin formula, alternating series (partial sums bracket).
    - sin/cos : Taylor series with Lagrange remainder |x|^(n+1)/(n+1)!,
                interval argument handled by the Lipschitz-1 bound.
    - log     : 2*artanh((m-1)/(m+1)) with geometric tail bound.
    - exp     : Taylor on x/2^j with remainder bound, then repeated squaring.
    - Gamma   : Stirling series (DLMF 5.11.1); for real z>0 the remainder is
                bounded by the first neglected term (DLMF 5.11(ii)).
    - zeta(s) : Euler-Maclaurin with one Bernoulli term; |remainder| <=
                (1/12) * int_M^inf |f''| = s M^(-s-1)/12 for f(x)=x^(-s).
* Section N runs >= 8 negative-control mutations.  Each mutation changes one
  claimed identity/inequality; the corresponding check MUST fail.
* Exit code 0 iff every check passes and every mutation is detected.
"""
import sys
from fractions import Fraction as Fr

PREC = 320                      # bits of the dyadic grid
ONE = 1 << PREC


# ----------------------------------------------------------------------------
# Outward-rounded dyadic interval arithmetic
# ----------------------------------------------------------------------------
def _floor_grid(x):
    x = Fr(x)
    n = (x.numerator * ONE) // x.denominator
    return Fr(n, ONE)


def _ceil_grid(x):
    x = Fr(x)
    n = -((-x.numerator * ONE) // x.denominator)
    return Fr(n, ONE)


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        lo, hi = Fr(lo), Fr(hi)
        if lo > hi:
            raise ValueError("empty interval")
        self.lo = _floor_grid(lo)
        self.hi = _ceil_grid(hi)

    @staticmethod
    def c(x):
        return x if isinstance(x, Iv) else Iv(x)

    def __add__(a, b):
        b = Iv.c(b)
        return Iv(a.lo + b.lo, a.hi + b.hi)
    __radd__ = __add__

    def __neg__(a):
        return Iv(-a.hi, -a.lo)

    def __sub__(a, b):
        b = Iv.c(b)
        return Iv(a.lo - b.hi, a.hi - b.lo)

    def __rsub__(a, b):
        return Iv.c(b) - a

    def __mul__(a, b):
        b = Iv.c(b)
        p = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
        return Iv(min(p), max(p))
    __rmul__ = __mul__

    def __truediv__(a, b):
        b = Iv.c(b)
        if b.lo <= 0 <= b.hi:
            raise ZeroDivisionError("divisor interval contains 0")
        return a * Iv(1 / b.hi, 1 / b.lo)

    def __rtruediv__(a, b):
        return Iv.c(b) / a

    def width(self):
        return self.hi - self.lo

    def lt(self, other):          # certified  self < other
        return self.hi < Iv.c(other).lo

    def gt(self, other):          # certified  self > other
        return self.lo > Iv.c(other).hi

    def contains(self, x):
        x = Fr(x)
        return self.lo <= x <= self.hi

    def dec(self, digits=12):
        def f(q):
            s = "-" if q < 0 else ""
            q = abs(q)
            ip = q.numerator // q.denominator
            fp = q - ip
            ds = []
            for _ in range(digits):
                fp *= 10
                d = fp.numerator // fp.denominator
                ds.append(str(d))
                fp -= d
            return s + str(ip) + "." + "".join(ds)
        return "[" + f(self.lo) + ", " + f(self.hi) + "]"


def ipow(a, n):
    r = Iv(1)
    for _ in range(n):
        r = r * a
    return r


# ---- sqrt and cube root (exact integer roots, outward) ---------------------
def _isqrt(n):
    if n < 0:
        raise ValueError
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def _icbrt(n):
    if n < 0:
        raise ValueError
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 2) // 3)
    while True:
        y = (2 * x + n // (x * x)) // 3
        if y >= x:
            break
        x = y
    while x * x * x > n:
        x -= 1
    while (x + 1) ** 3 <= n:
        x += 1
    return x


def sqrt_iv(a):
    a = Iv.c(a)
    if a.lo < 0:
        raise ValueError("sqrt of negative")
    lo_n = (a.lo.numerator * ONE * ONE) // a.lo.denominator
    hi_n = -((-a.hi.numerator * ONE * ONE) // a.hi.denominator)
    lo = Fr(_isqrt(lo_n), ONE)
    r = _isqrt(hi_n)
    if r * r < hi_n:
        r += 1
    return Iv(lo, Fr(r, ONE))


def cbrt_iv(a):
    a = Iv.c(a)
    if a.lo < 0:
        raise ValueError("cbrt of negative")
    lo_n = (a.lo.numerator * ONE ** 3) // a.lo.denominator
    hi_n = -((-a.hi.numerator * ONE ** 3) // a.hi.denominator)
    lo = Fr(_icbrt(lo_n), ONE)
    r = _icbrt(hi_n)
    if r ** 3 < hi_n:
        r += 1
    return Iv(lo, Fr(r, ONE))


# ---- pi (Machin) ------------------------------------------------------------
def _arctan_inv_bracket(k, terms):
    """Bracket arctan(1/k) by consecutive partial sums of an alternating,
    strictly decreasing series."""
    s = Fr(0)
    prev = None
    for n in range(terms + 1):
        t = Fr((-1) ** n, (2 * n + 1) * k ** (2 * n + 1))
        prev = s
        s += t
    return (min(prev, s), max(prev, s))


def _pi_iv():
    a = _arctan_inv_bracket(5, 150)
    b = _arctan_inv_bracket(239, 60)
    return Iv(16 * a[0] - 4 * b[1], 16 * a[1] - 4 * b[0])


PI = _pi_iv()


# ---- sin / cos ---------------------------------------------------------------
def _taylor_point(x, kind):
    """sin or cos of a dyadic rational x as an Iv.  The series is summed in
    outward-rounded interval arithmetic; the truncation error after the last
    included degree n is bounded by the Lagrange remainder |x|^(n+2)/(n+2)!,
    which equals the magnitude of the next (computed, enclosed) term."""
    X = Iv(x)
    X2 = X * X
    ax = abs(Fr(x))
    tol = Fr(1, 1 << (PREC - 16))
    if kind == "sin":
        term, n = X, 1
    else:
        term, n = Iv(1), 0
    s = Iv(0)
    sign = 1
    while True:
        s = s + term if sign > 0 else s - term
        term = term * X2 / ((n + 1) * (n + 2))
        n += 2
        sign = -sign
        mag = max(abs(term.lo), abs(term.hi))
        if mag < tol and ax * ax < (n + 1) * (n + 2):
            return s + Iv(-mag, mag)


def sin_iv(a):
    a = Iv.c(a)
    mid = (a.lo + a.hi) / 2
    rad = (a.hi - a.lo) / 2
    v = _taylor_point(mid, "sin")
    return Iv(max(Fr(-1), v.lo - rad), min(Fr(1), v.hi + rad))


def cos_iv(a):
    a = Iv.c(a)
    mid = (a.lo + a.hi) / 2
    rad = (a.hi - a.lo) / 2
    v = _taylor_point(mid, "cos")
    return Iv(max(Fr(-1), v.lo - rad), min(Fr(1), v.hi + rad))


_TRIG_CACHE = {}


def trig_pi(q, kind):
    """sin or cos of pi*q for rational q, reduced mod 2 first (exact), memoized."""
    q = Fr(q) % 2
    key = (q, kind)
    if key not in _TRIG_CACHE:
        arg = PI * q
        _TRIG_CACHE[key] = sin_iv(arg) if kind == "sin" else cos_iv(arg)
    return _TRIG_CACHE[key]


# ---- log / exp ---------------------------------------------------------------
def _artanh_bracket(t, terms):
    """artanh(t), 0 <= t < 1/2 rational: interval partial sum of positive terms
    plus the geometric tail bound t^(2n+1)/((2n+1)(1-t^2))."""
    T = Iv(t)
    T2 = T * T
    pw = T
    s = Iv(0)
    for k in range(terms):
        s = s + pw / (2 * k + 1)
        pw = pw * T2
    th = T.hi
    tail = pw.hi / ((2 * terms + 1) * (1 - th * th))
    return s.lo, s.hi + tail


_L2 = _artanh_bracket(Fr(1, 3), 330)
LOG2 = Iv(2 * _L2[0], 2 * _L2[1])


def _log_point(x):
    x = Fr(x)
    if x <= 0:
        raise ValueError("log of nonpositive")
    e = 0
    while x >= 2:
        x /= 2
        e += 1
    while x < 1:
        x *= 2
        e -= 1
    t = (x - 1) / (x + 1)                      # 0 <= t < 1/3
    lo, hi = _artanh_bracket(t, 330)
    return Iv(2 * lo, 2 * hi) + LOG2 * e


def log_iv(a):
    a = Iv.c(a)
    return Iv(_log_point(a.lo).lo, _log_point(a.hi).hi)


def _exp_point(x):
    """exp of a dyadic rational x: Taylor series of x/2^j (|x/2^j|<=1/16) in
    interval arithmetic, remainder <= 2|next term|, then j squarings."""
    x = Fr(x)
    j = 0
    while abs(x) > Fr(1, 16):
        x /= 2
        j += 1
    X = Iv(x)
    s = Iv(0)
    term = Iv(1)
    n = 0
    tol = Fr(1, 1 << (PREC - 16))
    while True:
        s = s + term
        n += 1
        term = term * X / n
        mag = max(abs(term.lo), abs(term.hi))
        if mag < tol:
            break
    r = s + Iv(-2 * mag, 2 * mag)
    for _ in range(j):
        r = r * r
    return r


def exp_iv(a):
    a = Iv.c(a)
    return Iv(_exp_point(a.lo).lo, _exp_point(a.hi).hi)


# ---- Bernoulli numbers (exact) and Gamma via Stirling (DLMF 5.11.1/5.11(ii))
def bernoulli(nmax):
    B = [Fr(0)] * (nmax + 1)
    B[0] = Fr(1)
    from math import comb
    for m in range(1, nmax + 1):
        B[m] = -sum(comb(m + 1, k) * B[k] for k in range(m)) / Fr(m + 1)
    return B


BERN = bernoulli(40)


def loggamma_iv(z, shift=40, K=12):
    """log Gamma(z) for rational z>0: Stirling at z+shift, then recurrence."""
    z = Fr(z)
    w = z + shift
    W = Iv(w)
    s = (W - Fr(1, 2)) * log_iv(W) - W + Fr(1, 2) * log_iv(2 * PI)
    for k in range(1, K + 1):
        s = s + Iv(BERN[2 * k] / (2 * k * (2 * k - 1) * w ** (2 * k - 1)))
    rem = abs(BERN[2 * K + 2]) / ((2 * K + 2) * (2 * K + 1) * w ** (2 * K + 1))
    s = s + Iv(-rem, rem)
    prod = Fr(1)
    for j in range(shift):
        prod *= (z + j)
    return s - log_iv(Iv(prod))


def gamma_iv(z):
    return exp_iv(loggamma_iv(z))


# ---- zeta(s) by Euler-Maclaurin, s = 1/2 (all powers are square roots) -----
def zeta_half_iv(M=4096):
    """zeta(1/2) = sum_{n<M} n^{-1/2} + M^{1/2}/(1/2-1) + M^{-1/2}/2
                   + (1/2) M^{-3/2}/12 + R,  |R| <= (1/2) M^{-3/2}/12."""
    s = Iv(0)
    for n in range(1, M):
        s = s + 1 / sqrt_iv(Iv(n))
    sm = sqrt_iv(Iv(M))
    s = s - 2 * sm + 1 / (2 * sm) + 1 / (24 * sm * M)
    r = 1 / (24 * sm * M)
    return s + Iv(-r.hi, r.hi)


# ----------------------------------------------------------------------------
# Bookkeeping
# ----------------------------------------------------------------------------
RESULTS = []


def record(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    print(("PASS " if ok else "FAIL ") + name + ((" :: " + detail) if detail else ""))


# ============================================================================
# SECTION A.  3D constants quoted in the Partial Result (consistency checks)
# ============================================================================
def check_A(mut=None):
    out = {}
    four_pi_3 = 4 * PI / 3
    inv_rs = cbrt_iv(four_pi_3)                   # 1/r_s at unit density
    C0 = Fr(9, 10) * inv_rs                       # ion-sphere value
    if mut == "A_C0_below_bcc":
        C0 = Iv(Fr(14442, 10000))
    # bcc Wigner crystal: energy excess over ion sphere 4.071e-3 / r_s
    # (Palsson 2026, rounded to 4 significant digits => +-5e-7)
    excess = Iv(Fr(40705, 10 ** 7), Fr(40715, 10 ** 7))
    bcc = (Fr(9, 10) - excess) * inv_rs          # = -zeta_BCC(1)
    A3 = Fr(3, 4) * cbrt_iv(3 / PI)               # Dirac/LDA exchange const
    out["C0"] = C0
    out["bcc"] = bcc
    ok1 = C0.gt(Fr(145079, 100000)) and C0.lt(Fr(145081, 100000))
    ok2 = bcc.gt(Fr(14442, 10000)) and bcc.lt(Fr(144424, 100000)) and \
        bcc.gt(Fr(144422, 100000))
    gap = C0 - bcc                                # window for C_LO and -e_UEG
    ok3 = gap.lt(Fr(657, 100000)) and gap.gt(Fr(656, 100000))
    rel = (C0 - bcc) / bcc
    ok4 = rel.lt(Fr(46, 10000)) and rel.gt(Fr(44, 10000))
    ok5 = (C0 / A3).lt(Fr(19644, 10000)) and (bcc / A3).gt(Fr(19554, 10000))
    ok6 = (Fr(191175, 100000) * A3).gt(Fr(14119, 10000)) and \
        A3.gt(Fr(7385, 10000)) and A3.lt(Fr(7386, 10000))
    # Lieb-Narnhofer form (3/5)(9pi/2)^(1/3) equals (9/10)(4pi/3)^(1/3):
    # cube both sides and divide by pi: (3/5)^3 (9/2) == (9/10)^3 (4/3)
    lhs7 = Fr(3, 5) ** 3 * Fr(9, 2)
    rhs7 = Fr(9, 10) ** 3 * Fr(4, 3)
    if mut == "A_LN_form":
        lhs7 = Fr(3, 5) ** 3 * Fr(9, 1)
    ok7 = (lhs7 == rhs7)
    # Certification window (Prop. A.4): best proven lower bound on e_UEG is
    # e_UEG > -W, W = 1.44810608529710981 (community result, issue #687).
    W = Fr(144810608529710981, 10 ** 17)
    if mut == "A_window_empty":
        W = Fr(14509, 10000)
    win = C0 - W                                   # room for a certifying trial
    relW = (W - bcc) / bcc
    ok8 = win.gt(Fr(2686, 10 ** 6)) and win.lt(Fr(2688, 10 ** 6)) and \
        relW.gt(Fr(2682, 10 ** 6)) and relW.lt(Fr(2685, 10 ** 6)) and \
        (W - Fr(14119, 10000)) > Fr(362, 10 ** 4)
    return [("A1 ion-sphere C0=(9/10)(4pi/3)^(1/3) in (1.45079,1.45081)", ok1, C0.dec(8)),
            ("A2 bcc value (0.9-0.004071)(4pi/3)^(1/3) in (1.44422,1.44424), >1.4442", ok2, bcc.dec(8)),
            ("A3 width C0-(-zeta_BCC(1)) of the 3D window in (0.00656,0.00657)", ok3, gap.dec(8)),
            ("A4 relative excess (C0-bcc)/bcc in (0.44%,0.46%)", ok4, rel.dec(6)),
            ("A5 lambda-units: C0/A3<1.9644 and bcc/A3>1.9554 (Palsson's numbers)", ok5, (C0 / A3).dec(6)),
            ("A6 A3=(3/4)(3/pi)^(1/3) in (0.7385,0.7386); 1.91175*A3>1.4119 (Seidl et al.)", ok6, A3.dec(6)),
            ("A7 (3/5)(9pi/2)^(1/3) == (9/10)(4pi/3)^(1/3) exactly (both = (243 pi/250)^(1/3))", ok7, ""),
            ("A8 certification window C0-1.448106085297 in (0.002686,0.002688); "
             "(W-bcc)/bcc in (0.2682%,0.2685%); SVG16 trial 1.4119 short by >0.0362", ok8, win.dec(8))]


# ============================================================================
# SECTION B.  Exact algebra of the 1D Mobius/Cauchy construction
# ============================================================================
def _lcg(seed):
    x = seed
    while True:
        x = (6364136223846793005 * x + 1442695040888963407) % (1 << 64)
        yield x


def check_B1(mut=None):
    """Mobius identity (phi(a)-phi(b))^2 = (a-b)^2 phi'(a) phi'(b), exact."""
    g = _lcg(4729)
    ok = True
    count = 0
    while count < 300:
        al, be, ga = [Fr((next(g) % 2001) - 1000, (next(g) % 97) + 1) for _ in range(3)]
        if al == 0:
            continue
        de = (1 + be * ga) / al                    # alpha*delta - beta*gamma = 1
        a = Fr((next(g) % 4001) - 2000, (next(g) % 89) + 1)
        b = Fr((next(g) % 4001) - 2000, (next(g) % 89) + 1)
        if a == b or ga * a + de == 0 or ga * b + de == 0:
            continue
        phi = lambda x: (al * x + be) / (ga * x + de)
        dphi = lambda x: 1 / (ga * x + de) ** 2
        lhs = (phi(a) - phi(b)) ** 2
        rhs = (a - b) ** 2 * dphi(a) * dphi(b)
        if mut == "B1_wrong_weight":
            rhs = (a - b) ** 2 * dphi(a)
        ok = ok and (lhs == rhs) and (al * de - be * ga == 1)
        count += 1
    # covariance bookkeeping: coefficient of int log(phi'(x)) rho(x) dx
    ok2 = True
    for N in range(1, 301):
        lhs_c = Fr(N - 1, 2)                       # from E sum_{j<k} log|x_j-x_k|
        rhs_c = Fr(N, 2) - Fr(1, 2)                # (1/2)double int  -  (1/2)entropy
        if mut == "B1_wrong_entropy_factor":
            rhs_c = Fr(N, 2) - Fr(1)
        ok2 = ok2 and lhs_c == rhs_c
    return [("B1 Mobius identity exact on 300 random rational maps/points", ok, ""),
            ("B1' Mobius covariance bookkeeping (N-1)/2 = N/2-1/2, N<=300", ok2, "")]


# formal log-vectors: dict symbol->Fraction, symbols 'p' (prime p), 'pi', 'gamma'
def _lv(**kw):
    return {k: Fr(v) for k, v in kw.items() if v != 0}


def _lv_add(*vs):
    r = {}
    for v in vs:
        for k, c in v.items():
            r[k] = r.get(k, Fr(0)) + c
    return {k: c for k, c in r.items() if c != 0}


def _lv_scale(v, a):
    return {k: c * Fr(a) for k, c in v.items() if c * Fr(a) != 0}


def _log_int(n):
    """log n as a formal vector over primes."""
    v = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            v[str(d)] = v.get(str(d), Fr(0)) + 1
            n //= d
        d += 1
    if n > 1:
        v[str(n)] = v.get(str(n), Fr(0)) + 1
    return v


LOG2V = {"2": Fr(1)}
LOGPIV = {"pi": Fr(1)}


def check_B2(mut=None):
    """First-order coefficient of the Cauchy/circle family equals (1/2)log(2pi)
    for every N (exact bookkeeping over formal logarithms).
    Ingredients (proved in proof.md, Lemma 3):
      D'(0) = -(N^2/2) log 2
      V'(0) = -(N/2) log N - (N(N-1)/2) log 2
      I'(0) =  N (log N - log pi - 2 log 2)
      R'(0) = (D'(0)-V'(0))/N - (1/2) I'(0)/N
    """
    target = _lv_scale(_lv_add(LOG2V, LOGPIV), Fr(1, 2))
    if mut == "B2_target_logpi":
        target = _lv_scale(LOGPIV, Fr(1, 2))
    ok = True
    for N in range(1, 401):
        LN = _log_int(N)
        Dp = _lv_scale(LOG2V, Fr(-N * N, 2))
        Vp = _lv_add(_lv_scale(LN, Fr(-N, 2)), _lv_scale(LOG2V, Fr(-N * (N - 1), 2)))
        Ip = _lv_scale(_lv_add(LN, _lv_scale(LOGPIV, -1), _lv_scale(LOG2V, -2)), N)
        ent = Fr(1, 2)
        if mut == "B2_entropy_factor_one":
            ent = Fr(1)
        Rp = _lv_add(_lv_scale(_lv_add(Dp, _lv_scale(Vp, -1)), Fr(1, N)),
                     _lv_scale(Ip, -ent / N))
        ok = ok and (Rp == target)
    return [("B2 Cauchy/circle first-order coefficient = (1/2)log(2pi), all N<=400", ok, "")]


def check_B3(mut=None):
    """Chord product prod_{m=1}^{N-1} 2 sin(pi m/N) = N (interval)."""
    ok = True
    worst = Fr(0)
    for N in range(2, 41):
        p = Iv(1)
        for m in range(1, N):
            p = p * (2 * trig_pi(Fr(m, N), "sin"))
        claim = N + (1 if mut == "B3_product_N_plus_1" else 0)
        ok = ok and p.contains(claim) and p.width() < Fr(1, 10 ** 60)
        worst = max(worst, p.width())
    return [("B3 prod_{m<N} 2sin(pi m/N) = N for 2<=N<=40 (interval width<1e-60)", ok, "")]


def check_B4(mut=None):
    """Roots-of-unity sums and the Fejer sum used in the Hessian (interval)."""
    ok = True
    for N in range(2, 19):
        cosv = {}
        for j in range(0, 3 * N + 1):
            s = Iv(0)
            for m in range(1, N):
                s = s + trig_pi(Fr(2 * j * m, N), "cos")
            expect = (N - 1) if j % N == 0 else -1
            ok = ok and s.contains(expect)
        for k in range(1, 3 * N + 1):
            S = Iv(0)
            for m in range(1, N):
                num = 1 - trig_pi(Fr(2 * k * m, N), "cos")
                den = 1 - trig_pi(Fr(2 * m, N), "cos")
                S = S + num / den
            r = k % N
            expect = r * (N - r)
            if mut == "B4_no_mod_reduction":
                expect = k * (N - k)
            ok = ok and S.contains(expect)
    return [("B4 sum_m cos(2pi jm/N) = N[N|j]-1 and Fejer sum = r(N-r), N<=18, k<=3N", ok, "")]


def _cheb(nmax):
    """Chebyshev T_j as integer coefficient lists in c = cos x."""
    T = [[1], [0, 1]]
    for j in range(2, nmax + 1):
        a = [0] + [2 * c for c in T[j - 1]]
        b = T[j - 2] + [0] * (len(a) - len(T[j - 2]))
        T.append([x - y for x, y in zip(a, b)])
    return T


def _padd(p, q):
    n = max(len(p), len(q))
    p = p + [0] * (n - len(p))
    q = q + [0] * (n - len(q))
    return [x + y for x, y in zip(p, q)]


def _pmul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return r


def _ptrim(p):
    while len(p) > 1 and p[-1] == 0:
        p = p[:-1]
    return p


def check_B5(mut=None):
    """Fejer identity 1 - T_k = (1 - T_1)(k + 2 sum_{j<k}(k-j)T_j), exact,
    hence (1/2pi) int_0^{2pi} (1-cos kx)/(1-cos x) dx = k and
    int_0^{2pi} (1-cos kx)/(4 sin^2(x/2)) dx = pi k."""
    T = _cheb(60)
    ok = True
    for k in range(1, 51):
        lhs = _padd([1], [-c for c in T[k]])
        F = [k]
        for j in range(1, k):
            F = _padd(F, [2 * (k - j) * c for c in T[j]])
        rhs = _pmul([1, -1], F)
        ok = ok and _ptrim(lhs) == _ptrim(rhs)
        # circle mean of F(cos x): (1/2pi) int cos^n x dx = C(n,n/2)/2^n (n even)
        from math import comb
        mean = sum(Fr(c * comb(n, n // 2), 2 ** n) for n, c in enumerate(F) if n % 2 == 0)
        claim = k if mut != "B5_fejer_mean_2k" else 2 * k
        ok = ok and mean == claim
    return [("B5 Fejer polynomial identity exact in Chebyshev basis, k<=50; mean=k", ok, "")]


def hessian(N, k, mut=None):
    """Second variation of F at the uniform circle state, mode k (proof.md, Thm 5):
       H = (N/8)[ -r(N-r) + N^2 k/N - k^2 ],  r = k mod N
       Term1 = -(N/8) r(N-r), Term2 = +N^2 k/8, Term3 = -N k^2/8."""
    r = k % N
    t1 = Fr(-N * r * (N - r), 8)
    t2 = Fr(N * N * k, 8)
    t3 = Fr(-N * k * k, 8)
    if mut == "B6_term3_factor":
        t3 = Fr(-N * k * k, 4)
    return t1 + t2 + t3


def check_B6(mut=None):
    ok = True
    for N in range(1, 201):
        for k in range(1, 10 * N + 1):
            H = hessian(N, k, mut)
            r = k % N
            closed = Fr(N, 8) * (k * (N - k) - r * (N - r))
            ok = ok and (H == closed)
            if k <= N:
                ok = ok and H == 0
            else:
                ok = ok and H < 0
    return [("B6 Hessian H_N(k)=(N/8)[k(N-k)-r(N-r)]: =0 for 1<=k<=N, <0 for k>N (N<=200,k<=10N)", ok, "")]


# ============================================================================
# SECTION C.  1D Riesz numbers at s = 1/2 (rigorous intervals)
# ============================================================================
ZETA_HALF = zeta_half_iv()


def check_C(mut=None):
    out = []
    z = ZETA_HALF
    if mut == "C_zeta_positive":
        z = -z
    okz = z.lt(Fr(-146035, 100000)) and z.gt(Fr(-146036, 100000))
    out.append(("C1 zeta(1/2) in (-1.46036,-1.46035) [Euler-Maclaurin, rigorous tail]", okz, z.dec(9)))
    # zeta(0) by the same formula: sum_{n<M} 1 + M/(0-1) + 1/2, remainder 0
    M = 4096
    z0 = (M - 1) - M + Fr(1, 2)
    out.append(("C2 Euler-Maclaurin gives zeta(0) = -1/2 exactly (f''=0)", z0 == Fr(-1, 2), ""))
    mz = -z
    # Cauchy N=1 trial: R_1^C(1/2) = pi^{3/2}/4
    R1 = PI * sqrt_iv(PI) / 4
    # direct evaluation of the general formula at s=1/2 for cross-check:
    # R_1^C(s) = (1/2) 2^{-s} pi^{1+s} Gamma(1+s) / (cos(pi s/2) sqrt(pi) Gamma(1/2+s))
    g32 = gamma_iv(Fr(3, 2))
    g1 = gamma_iv(Fr(1))
    R1b = Fr(1, 2) / sqrt_iv(Iv(2)) * PI * sqrt_iv(PI) * g32 / (cos_iv(PI / 4) * sqrt_iv(PI) * g1)
    okR = (R1 - R1b).contains(0) and R1.lt(mz)
    if mut == "C_cauchy_beats_ueg":
        okR = (R1 - R1b).contains(0) and R1.gt(mz)
    out.append(("C3 R_1^C(1/2)=pi^(3/2)/4 (two evaluations agree) and < -zeta(1/2)", okR, R1.dec(9)))
    # HLS upper bound U_1(s) = (1/2) pi^{s-1/2} Gamma((1-s)/2)/Gamma(1-s/2); s=1/2
    g14 = gamma_iv(Fr(1, 4))
    g34 = gamma_iv(Fr(3, 4))
    refl = g14 * g34 - PI * sqrt_iv(Iv(2))          # Gamma(1/4)Gamma(3/4)=pi sqrt2
    U1 = Fr(1, 2) * g14 / g34
    okU = refl.contains(0) and refl.width() < Fr(1, 10 ** 30) and U1.gt(mz) and \
        U1.gt(Fr(14793, 10000)) and U1.lt(Fr(14794, 10000))
    out.append(("C4 U_1(1/2)=Gamma(1/4)/(2Gamma(3/4)) in (1.4793,1.4794) > -zeta(1/2); reflection check",
                okU, U1.dec(9)))
    # first-order expansions: d/ds log at s=0 (formal logs with symbol gamma)
    # log R_1^C: -log2 + log pi + psi(1) - psi(1/2);  psi(1)=-g, psi(1/2)=-g-2log2
    psi1 = _lv(gamma=-1)
    psih = _lv_add(_lv(gamma=-1), _lv_scale(LOG2V, -2))
    dR = _lv_add(_lv_scale(LOG2V, -1), LOGPIV, psi1, _lv_scale(psih, -1))
    # log U_1: (s-1/2)log pi + logGamma((1-s)/2) - logGamma(1-s/2): derivative
    dU = _lv_add(LOGPIV, _lv_scale(psih, Fr(-1, 2)), _lv_scale(psi1, Fr(1, 2)))
    target = _lv_add(LOG2V, LOGPIV)
    if mut == "C_hls_slope_logpi":
        target = LOGPIV
    okd = (dR == target) and (dU == target)
    out.append(("C5 d/ds log R_1^C and d/ds log U_1 at s=0 both equal log(2pi)", okd, ""))
    # floating lattice on [0,N] (uniform density): trial ratio at s=1/2
    #   R_unif(N) = (4/3) N^{1/2} - (1/N) sum_{m=1}^{N-1} (N-m) m^{-1/2}
    okl = True
    prev = None
    for N in range(1, 65):
        S = Iv(0)
        for m in range(1, N):
            S = S + (N - m) / sqrt_iv(Iv(m))
        R = Fr(4, 3) * sqrt_iv(Iv(N)) - S / N
        if mut == "C_lattice_above_ueg":
            okl = okl and R.gt(mz)
        else:
            okl = okl and R.lt(mz)
        if prev is not None:
            okl = okl and R.gt(prev)
        prev = R
    out.append(("C6 uniform-interval floating-lattice ratios (s=1/2) increase in N and stay < -zeta(1/2), N<=64",
                okl, "R(64) in " + prev.dec(6)))
    return out


# ============================================================================
# MAIN
# ============================================================================
CHECKS = [("A", check_A), ("B1", check_B1), ("B2", check_B2), ("B3", check_B3),
          ("B4", check_B4), ("B5", check_B5), ("B6", check_B6), ("C", check_C)]
CHECK_FN = dict(CHECKS)


def run_all(mut=None):
    rows = []
    for _, fn in CHECKS:
        rows += fn(mut)
    return rows


# (mutation name, check function to re-run, row-name prefix that must fail)
MUTATIONS = [
    ("A_C0_below_bcc", "A", "A1"),
    ("A_LN_form", "A", "A7"),
    ("A_window_empty", "A", "A8"),
    ("B1_wrong_weight", "B1", "B1 "),
    ("B1_wrong_entropy_factor", "B1", "B1'"),
    ("B2_target_logpi", "B2", "B2"),
    ("B2_entropy_factor_one", "B2", "B2"),
    ("B3_product_N_plus_1", "B3", "B3"),
    ("B4_no_mod_reduction", "B4", "B4"),
    ("B5_fejer_mean_2k", "B5", "B5"),
    ("B6_term3_factor", "B6", "B6"),
    ("C_zeta_positive", "C", "C1"),
    ("C_cauchy_beats_ueg", "C", "C3"),
    ("C_hls_slope_logpi", "C", "C5"),
    ("C_lattice_above_ueg", "C", "C6"),
]


def main():
    print("PC-4729 partial-result verifier (stdlib, dyadic interval arithmetic, PREC=%d bits)" % PREC)
    print("pi in " + PI.dec(30))
    print("log 2 in " + LOG2.dec(30))
    print("")
    print("=== main checks ===")
    for name, ok, det in run_all(None):
        record(name, ok, det)
    print("")
    print("=== negative controls (each mutated claim must FAIL) ===")
    detected = 0
    for mname, fkey, prefix in MUTATIONS:
        rows = CHECK_FN[fkey](mname)
        target = [ok for (n, ok, d) in rows if n.startswith(prefix)]
        caught = (len(target) > 0) and (not all(target))
        detected += 1 if caught else 0
        record("mutation %-26s -> check %-4s %s" % (mname, prefix.strip(),
               "FAILED as required" if caught else "NOT DETECTED"), caught)
    print("")
    n_ok = sum(1 for _, ok in RESULTS if ok)
    print("summary: %d/%d records pass; %d/%d mutations detected" %
          (n_ok, len(RESULTS), detected, len(MUTATIONS)))
    allok = all(ok for _, ok in RESULTS) and detected == len(MUTATIONS) and detected >= 8
    print("OVERALL: " + ("ALL CHECKS PASSED" if allok else "FAILURE"))
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
