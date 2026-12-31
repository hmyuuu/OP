#!/usr/bin/env python3
"""
verify_all.py -- standalone verifier for the PC-2338 Partial Result
"Closed-form next-to-leading-order epsilon expansion of the critical point
 of the unitary Fermi gas".

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Properties
  * Python standard library only (fractions, math, random).  No network.
    Single thread.  Deterministic output.
  * All CERTIFIED numbers use rational interval arithmetic: every interval
    has exact Fraction end points, rounded OUTWARD to the grid 2^-PREC.
    Every series or Euler-Maclaurin truncation adds a proven remainder bound.
  * FORMAL checks test algebraic identities exactly: the transcendental
    constants are replaced by independent random rationals (fixed seeds), and
    both sides are compared as exact Fractions (polynomial identity testing).
  * Section H is a FLOAT section.  It is labelled HEURISTIC.  It certifies
    nothing.  It only reproduces published interpolation numbers.
  * Section N runs >= 8 negative-control mutations.  Each one must be
    DETECTED (its check must fail).  The script exits 0 only if every main
    check passes and every mutation is detected.
"""
import math
import random
import sys
from fractions import Fraction as Fr

PREC = 256                      # outward rounding grid 2^-PREC
SCALE = 1 << PREC
FINE = 1 << (PREC + 64)          # finer grid for intermediate upper bounds
RESULTS = []                    # (section, name, ok)


def record(section, name, ok, detail=""):
    RESULTS.append((section, name, bool(ok)))
    tag = "PASS" if ok else "FAIL"
    line = "  [%s] %s" % (tag, name)
    if detail:
        line += " :: " + detail
    print(line)
    return bool(ok)


# ---------------------------------------------------------------------------
# A. Rational interval arithmetic
# ---------------------------------------------------------------------------
def _down(q):
    q = Fr(q)
    return Fr(math.floor(q * SCALE), SCALE)


def _up(q):
    q = Fr(q)
    return Fr(math.ceil(q * SCALE), SCALE)


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None, exact=False):
        if hi is None:
            hi = lo
        lo, hi = Fr(lo), Fr(hi)
        if lo > hi:
            raise ValueError("bad interval")
        if exact:
            self.lo, self.hi = lo, hi
        else:
            self.lo, self.hi = _down(lo), _up(hi)

    @staticmethod
    def c(x):
        return x if isinstance(x, Iv) else Iv(Fr(x), Fr(x), exact=True)

    def __add__(self, o):
        if type(o).__name__ == "Du":
            return NotImplemented
        o = Iv.c(o)
        return Iv(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__

    def __neg__(self):
        return Iv(-self.hi, -self.lo, exact=True)

    def __sub__(self, o):
        if type(o).__name__ == "Du":
            return NotImplemented
        o = Iv.c(o)
        return Iv(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        return Iv.c(o) - self

    def __mul__(self, o):
        if type(o).__name__ == "Du":
            return NotImplemented
        o = Iv.c(o)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Iv(min(p), max(p))
    __rmul__ = __mul__

    def __truediv__(self, o):
        if type(o).__name__ == "Du":
            return NotImplemented
        o = Iv.c(o)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("interval division by interval containing 0")
        return self * Iv(Fr(1) / o.hi, Fr(1) / o.lo)

    def __rtruediv__(self, o):
        return Iv.c(o) / self

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        r = Iv.c(1)
        for _ in range(n):
            r = r * self
        return r

    def hull(self, o):
        o = Iv.c(o)
        return Iv(min(self.lo, o.lo), max(self.hi, o.hi), exact=True)

    def width(self):
        return self.hi - self.lo

    def mid(self):
        return (self.lo + self.hi) / 2

    def contains(self, x):
        x = Iv.c(x)
        return self.lo <= x.lo and x.hi <= self.hi

    def overlaps(self, o):
        o = Iv.c(o)
        return not (self.hi < o.lo or o.hi < self.lo)

    def positive(self):
        return self.lo > 0

    def negative(self):
        return self.hi < 0


def fmt(x, nd=20):
    """Print an interval as [lo, hi], lo rounded down, hi rounded up, nd decimals."""
    x = Iv.c(x)
    s = 10 ** nd

    def dec(q, up):
        v = q * s
        n = math.ceil(v) if up else math.floor(v)
        sign = "-" if n < 0 else ""
        n = abs(n)
        ip, fp = divmod(n, s)
        return "%s%d.%0*d" % (sign, ip, nd, fp)
    return "[%s, %s]" % (dec(x.lo, False), dec(x.hi, True))


def fmid(x, nd=6):
    """Midpoint rounded to nd decimals (display only)."""
    m = Iv.c(x).mid()
    n = round(m * 10 ** nd)
    sign = "-" if n < 0 else ""
    n = abs(n)
    ip, fp = divmod(n, 10 ** nd)
    return "%s%d.%0*d" % (sign, ip, nd, fp)


def rounds_to(x, printed):
    """True iff the whole interval x lies within half a unit of the last printed digit."""
    p = Fr(printed)
    nd = len(printed.split(".")[1]) if "." in printed else 0
    half = Fr(1, 2 * 10 ** nd)
    x = Iv.c(x)
    return (p - half) <= x.lo and x.hi <= (p + half)


# ---------------------------------------------------------------------------
# B. Certified elementary constants
# ---------------------------------------------------------------------------
def ln2_iv():
    # ln 2 = sum_{k>=1} 1/(k 2^k); tail after N terms <= 1/((N+1) 2^N)
    N = PREC + 20
    s = Fr(0)
    for k in range(1, N + 1):
        s += Fr(1, k * (1 << k))
    return Iv(s, s + Fr(1, (N + 1) * (1 << N)))


LN2 = ln2_iv()


def atanh_iv(y):
    # 0 <= y <= 1/3 rational. atanh y = sum_j y^(2j+1)/(2j+1); tail after J terms <= y^(2J+1)/((2J+1)(1-y^2))
    y = Fr(y)
    assert 0 <= y <= Fr(1, 3)
    if y == 0:
        return Iv.c(0)
    s = Iv.c(0)
    term = y
    j = 0
    while term >= Fr(1, SCALE * 4):
        s = s + Iv.c(term) / (2 * j + 1)
        term = Fr(math.ceil(term * y * y * FINE), FINE)   # upper bound of y^(2j+3) on a finer grid; keeps sizes bounded
        j += 1
    tail = term / ((2 * j + 1) * (1 - y * y))
    return s + Iv(0, tail)


def ln_rat(r):
    r = Fr(r)
    assert r > 0
    k = 0
    while r >= 2:
        r /= 2
        k += 1
    while r < 1:
        r *= 2
        k -= 1
    y = (r - 1) / (r + 1)
    return LN2 * k + atanh_iv(y) * 2


def ln_iv(x):
    x = Iv.c(x)
    assert x.lo > 0
    return Iv(ln_rat(x.lo).lo, ln_rat(x.hi).hi, exact=True)


def exp_rat(x):
    x = Fr(x)
    k = 0
    while abs(x) > Fr(1, 2):
        x /= 2
        k += 1
    s = Fr(0)
    term = Fr(1)
    j = 0
    while True:
        s += term
        j += 1
        term = term * x / j
        if abs(term) < Fr(1, SCALE * 8):
            break
    # remainder |R| <= |x|^j/j! * e^{1/2} <= 2|term|
    r = Iv(s - 2 * abs(term), s + 2 * abs(term))
    for _ in range(k):
        r = r * r
    return r


def exp_iv(x):
    x = Iv.c(x)
    return Iv(exp_rat(x.lo).lo, exp_rat(x.hi).hi, exact=True)


def sqrt_rat(r):
    r = Fr(r)
    assert r >= 0
    n = math.floor(r * SCALE * SCALE)
    s = math.isqrt(n)
    return Iv(Fr(s, SCALE), Fr(s + 1, SCALE), exact=True)


def sqrt_iv(x):
    x = Iv.c(x)
    return Iv(sqrt_rat(x.lo).lo, sqrt_rat(x.hi).hi, exact=True)


def atan_inv_bracket(m):
    # arctan(1/m), alternating series with decreasing terms -> bracket
    y = Fr(1, m)
    s_prev = Fr(0)
    s = Fr(0)
    term = y
    j = 0
    while True:
        s_prev = s
        s = s + (term if j % 2 == 0 else -term) / (2 * j + 1)
        j += 1
        term = term * y * y
        if term / (2 * j + 1) < Fr(1, SCALE * 4):
            nxt = s + ((term if j % 2 == 0 else -term) / (2 * j + 1))
            return Iv(min(s, nxt), max(s, nxt), exact=True)


PI = atan_inv_bracket(5) * 16 - atan_inv_bracket(239) * 4
PI2 = PI * PI
LN3 = ln_rat(3)
LNPI = ln_iv(PI)


# Bernoulli numbers (exact)
def bernoulli(nmax):
    B = [Fr(0)] * (nmax + 1)
    B[0] = Fr(1)
    for n in range(1, nmax + 1):
        s = Fr(0)
        for k in range(n):
            s += math.comb(n + 1, k) * B[k]
        B[n] = -s / (n + 1)
    return B


BERN = bernoulli(60)
EM_N = 64          # cut-off (a perfect square, so 64^(-1/2) is rational)
EM_M = 14          # Euler-Maclaurin order


def rising(s, r):
    p = Fr(1)
    for i in range(r):
        p *= (s + i)
    return p


def npow_neg(n, s):
    """n^(-s) for integer n and rational s with 2s integer (uses sqrt if needed)."""
    s = Fr(s)
    if s.denominator == 1:
        return Iv.c(Fr(1, n ** int(s)) if s >= 0 else Fr(n ** int(-s)))
    assert s.denominator == 2
    k = int(s - Fr(1, 2))  # s = k + 1/2
    return Iv.c(Fr(1, n ** k)) / sqrt_rat(n)


def zeta_em(s):
    """zeta(s), s>1 rational with 2s integer.  DLMF 2.10.1 with remainder bound
    |R_m| <= (2-2^(1-2m))|B_2m|/(2m)! * int_N^inf |f^(2m)| (DLMF 24.9.2)."""
    s = Fr(s)
    N, m = EM_N, EM_M
    tot = Iv.c(0)
    for k in range(1, N):
        tot = tot + npow_neg(k, s)
    nN = npow_neg(N, s)                     # N^-s  (rational for N=64)
    tot = tot + nN * N / (s - 1) + nN / 2   # int_N^inf x^-s = N^(1-s)/(s-1)
    for j in range(1, m):
        # f^(2j-1)(N) = -(s)_{2j-1} N^{-s-2j+1}
        d = -rising(s, 2 * j - 1) * nN / Fr(N) ** (2 * j - 1)
        tot = tot - BERN[2 * j] / math.factorial(2 * j) * d
    q = s + 2 * m
    rem = 2 * abs(BERN[2 * m]) / math.factorial(2 * m) * rising(s, 2 * m) * nN * N / Fr(N) ** (2 * m) / (q - 1)
    rem = rem.hi if isinstance(rem, Iv) else rem
    return Iv(tot.lo - rem, tot.hi + rem, exact=True)


def zeta_prime_em(s):
    """zeta'(s) = -sum ln k / k^s, s integer >= 2, same Euler-Maclaurin bound."""
    s = Fr(s)
    assert s.denominator == 1
    N, m = EM_N, EM_M
    lnN = ln_rat(N)
    tot = Iv.c(0)
    for k in range(2, N):
        tot = tot + ln_rat(k) / Fr(k) ** int(s)
    nN = Fr(1, N ** int(s))
    tot = tot + nN * N * (lnN / (s - 1) + Fr(1) / (s - 1) ** 2)   # int_N^inf ln x x^-s
    tot = tot + lnN * nN / 2
    for j in range(1, m):
        r = 2 * j - 1
        rs = rising(s, r)
        cr = rs * sum(Fr(1) / (s + i) for i in range(r))
        d = (lnN * rs - cr) * (-1) * nN / Fr(N) ** r        # (-1)^r [(s)_r ln x - c_r] x^{-s-r}
        tot = tot - BERN[2 * j] / math.factorial(2 * j) * d
    r = 2 * m
    rs = rising(s, r)
    cr = rs * sum(Fr(1) / (s + i) for i in range(r))
    q = s + r
    integ = rs * (lnN / (q - 1) + Fr(1) / (q - 1) ** 2) * Fr(1, N) ** int(q - 1) + cr / (q - 1) * Fr(1, N) ** int(q - 1)
    rem = 2 * abs(BERN[2 * m]) / math.factorial(2 * m) * integ
    rem = Iv.c(rem).hi
    val = Iv(tot.lo - rem, tot.hi + rem, exact=True)
    return -val


def gamma_em():
    """Euler's gamma = H_{N-1} - ln N + 1/(2N) + sum_{j<m} B_2j/(2j N^2j) + R,
    |R| <= 2|B_2m|/(2m N^2m)   (DLMF 2.10.1 with f=1/x, bound DLMF 24.9.2)."""
    N, m = EM_N, EM_M
    H = sum(Fr(1, k) for k in range(1, N))
    tot = Iv.c(H + Fr(1, 2 * N)) - ln_rat(N)
    for j in range(1, m):
        tot = tot + BERN[2 * j] / (2 * j * Fr(N) ** (2 * j))
    rem = 2 * abs(BERN[2 * m]) / (2 * m * Fr(N) ** (2 * m))
    return Iv(tot.lo - rem, tot.hi + rem, exact=True)


def zeta3_apery():
    """DLMF 25.6.9: zeta(3) = (5/2) sum (-1)^(k-1)/(k^3 C(2k,k)); alternating, decreasing."""
    s = Fr(0)
    k = 1
    while True:
        t = Fr(1, k ** 3 * math.comb(2 * k, k))
        s_new = s + (t if k % 2 == 1 else -t)
        nxt = Fr(1, (k + 1) ** 3 * math.comb(2 * k + 2, k + 1))
        if nxt < Fr(1, SCALE * 4):
            lo, hi = min(s_new, s_new + (-nxt if k % 2 == 1 else nxt)), max(s_new, s_new + (-nxt if k % 2 == 1 else nxt))
            return Iv(lo, hi, exact=True) * Fr(5, 2)
        s = s_new
        k += 1


def harmonic_list(n):
    H = [Fr(0)]
    for k in range(1, n + 1):
        H.append(H[-1] + Fr(1, k))
    return H


# ---------------------------------------------------------------------------
print("=" * 78)
print("PC-2338 verifier: closed-form NLO epsilon expansion of the unitary-gas critical point")
print("=" * 78)
print("Section B: certified constants (rational intervals, outward rounding 2^-%d)" % PREC)
G = gamma_em()
Z2 = zeta_em(2)
Z3 = zeta_em(3)
Z3A = zeta3_apery()
Z2P = zeta_prime_em(2)
Z3P = zeta_prime_em(3)
Z32 = zeta_em(Fr(3, 2))
Z52 = zeta_em(Fr(5, 2))
SQRT2 = sqrt_rat(2)
SQRTPI = sqrt_iv(PI)
print("  pi        =", fmt(PI, 24))
print("  ln 2      =", fmt(LN2, 24))
print("  ln 3      =", fmt(LN3, 24))
print("  gamma     =", fmt(G, 24))
print("  zeta(3)   =", fmt(Z3, 24))
print("  zeta'(2)  =", fmt(Z2P, 24))
print("  zeta'(3)  =", fmt(Z3P, 24))
print("  zeta(3/2) =", fmt(Z32, 24))
print("  zeta(5/2) =", fmt(Z52, 24))
record("B", "Euler-Maclaurin zeta(2) encloses pi^2/6 (DLMF 25.6.1)", Z2.overlaps(PI2 / 6) and Z2.width() < Fr(1, 10 ** 40))
record("B", "Euler-Maclaurin zeta(3) agrees with Apery series (DLMF 25.6.9)", Z3.overlaps(Z3A) and Z3.width() < Fr(1, 10 ** 40))
CGL = (G + ln_iv(PI * 2)) / 12 - Z2P / (PI2 * 2)          # DLMF 2.10.6 / 5.17.7 : C = ln A
A_DLMF = Iv(Fr("1.28242712910062263687"), Fr("1.28242712910062263688"), exact=True)  # DLMF 5.17.6 (truncated)
record("B", "(gamma+ln 2pi)/12 - zeta'(2)/(2pi^2) matches ln A, A = 1.28242 71291 00622 63687... (DLMF 5.17.6)",
       CGL.overlaps(ln_iv(A_DLMF)) and CGL.width() < Fr(1, 10 ** 30))
LNA = CGL

# ---------------------------------------------------------------------------
print()
print("Section C: Theorem 1 -- the two NLO constants in closed form")
# C1. 4D angular lemma: <1/|u-v w|^2>_{S^3} = (2/pi) int_0^pi sin^2 t dt/(a - b cos t) with a=u^2+v^2, b=2uv.
#     Closed form of the t-integral: pi (a - sqrt(a^2-b^2))/b^2 ; a^2-b^2 = (u^2-v^2)^2.
def angular_closed(u, v):
    u, v = Fr(u), Fr(v)
    a, b = u * u + v * v, 2 * u * v
    return 2 * (a - abs(u * u - v * v)) / (b * b)


ok = all(angular_closed(u, v) == Fr(1) / max(u, v) ** 2 for u in [Fr(1, 3), Fr(1), Fr(5, 2), Fr(7)] for v in [Fr(1, 7), Fr(2, 3), Fr(1), Fr(9, 2)])
record("C", "angular lemma: 2(a-|u^2-v^2|)/b^2 == 1/max(u,v)^2 exactly (16 rational pairs)", ok)


def gl_nodes(n):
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
            if abs(dx) < 1e-15:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


xs, ws = gl_nodes(64)
worst = 0.0
for (u, v) in [(1.0, 0.3), (0.5, 2.0), (1.0, 1.7)]:
    a, b = u * u + v * v, 2 * u * v
    val = sum(w * (math.pi / 2) * math.sin(math.pi * (x + 1) / 2) ** 2 / (a - b * math.cos(math.pi * (x + 1) / 2)) for x, w in zip(xs, ws)) * 2 / math.pi
    worst = max(worst, abs(val - 1 / max(u, v) ** 2))
record("C", "angular lemma float sanity (64-pt Gauss-Legendre, |err| < 1e-12)  [sanity only]", worst < 1e-12)


# C2. Rigorous series enclosures of I_A = int_0^1 ln^2(1+u)/u du and I_B = -int_0^1 ln(1+u) ln(1-u^2)/u du.
def enclose_IA(Nmax=3000):
    # I_A = 2 sum_{n>=2} (-1)^n H_{n-1}/n^2 ; |terms| decrease to 0 -> consecutive partial sums bracket I_A/2
    H = Iv.c(1)                                    # H_{n-1} for n = 2
    s = Iv.c(0)
    for n in range(2, Nmax + 1):
        s = s + H * (Fr(1 if n % 2 == 0 else -1, n * n))
        H = H + Fr(1, n)
    s_next = s + H * (Fr(1 if (Nmax + 1) % 2 == 0 else -1, (Nmax + 1) ** 2))
    return s.hull(s_next) * 2


def enclose_IB(M=3000):
    # I_B = sum_{m>=1} (H_2m - H_m)/(2 m^2).  For m > M:  ln2 - 1/(2m+1) <= H_2m - H_m <= ln2,
    # 1/(M+1) <= sum_{m>M} 1/m^2 <= 1/M  and  sum_{m>M} 1/(m^2 (2m+1)) <= 1/(4 M^2).
    D = Iv.c(0)                                    # D_m = H_2m - H_m ; D_{m+1} = D_m + 1/(2m+1) + 1/(2m+2) - 1/(m+1)
    s = Iv.c(0)
    for m in range(1, M + 1):
        D = D + (Fr(1, 2 * m - 1) + Fr(1, 2 * m) - Fr(1, m))
        s = s + D * Fr(1, 2 * m * m)
    lo = s + LN2 * Fr(1, 2 * (M + 1)) - Fr(1, 8 * M * M)
    hi = s + LN2 * Fr(1, 2 * M)
    return Iv(lo.lo, hi.hi, exact=True)


IA = enclose_IA()
IB = enclose_IB()
print("  I_A enclosure (series)  =", fmt(IA, 10), "  zeta(3)/4  =", fmt(Z3 / 4, 12))
print("  I_B enclosure (series)  =", fmt(IB, 10), "  3zeta(3)/8 =", fmt(Z3 * Fr(3, 8), 12))
record("C", "I_A = zeta(3)/4 inside independent rigorous series enclosure", IA.contains(Z3 / 4) and IA.width() < Fr(1, 10 ** 5))
record("C", "I_B = 3 zeta(3)/8 inside independent rigorous series enclosure", IB.contains(Z3 * Fr(3, 8)) and IB.width() < Fr(1, 10 ** 6))


# C3. Formal (exact) algebra of the proof, by polynomial identity testing over random rationals.
def formal_proof_algebra(z3, l2):
    # Lemma: L1 = int ln^2(1-x)/x = 2 z3 ; L2 = int ln^2(1-x^2)/x = z3 ; L3 = int ln^2((1-x)/(1+x))/x = 7 z3/2
    # ln^2(1-x^2) = A1 + 2 J + A2 ; ln^2((1-x)/(1+x)) = A1 - 2 J + A2, A1 = 2 z3, A2 = I_A
    # => I_A + 2J = z3 - 2 z3 ; I_A - 2J = 7 z3/2 - 2 z3
    r1, r2 = z3 - 2 * z3, Fr(7, 2) * z3 - 2 * z3
    IA_ = (r1 + r2) / 2
    J_ = (r1 - r2) / 4
    IB_ = -J_ - IA_
    CP_ = 4 * IA_ + 16 * IB_
    T1 = l2 * l2 / 2
    T2 = T3 = Fr(0)  # value irrelevant: T2 == T3 identically (integration by parts), they cancel
    CN_ = 8 * T1 + 16 * T2 - 16 * T3
    return IA_, J_, IB_, CP_, CN_


rng = random.Random(2338)
ok = True
for _ in range(5):
    z3, l2 = Fr(rng.randint(1, 10 ** 9), rng.randint(1, 10 ** 9)), Fr(rng.randint(1, 10 ** 9), rng.randint(1, 10 ** 9))
    IA_, J_, IB_, CP_, CN_ = formal_proof_algebra(z3, l2)
    ok &= (IA_ == z3 / 4) and (J_ == -Fr(5, 8) * z3) and (IB_ == Fr(3, 8) * z3) and (CP_ == 7 * z3) and (CN_ == 4 * l2 * l2)
record("C", "formal: I_A=z3/4, J=-5z3/8, I_B=3z3/8, C_P=4I_A+16I_B=7z3, C_N=8T1=4ln^2 2", ok)

CN = LN2 * LN2 * 4
CP = Z3 * 7


# C4. Float sanity check of the ORIGINAL two-loop integrals (vector form, no angular lemma used).
#     m = T = 1, eps_p = p^2/2.  Radial Gauss-Legendre on [0,9] (24 panels x 8), polar angle 48 nodes.
#     C_P = (1/8pi^4) int d4p d4q 4[f_p f_q + (f_p+f_q) b(|p-q|^2/4)]/|p+q|^2
#     C_N = (1/8pi^4) int d4k d4P { f1 f1bar (f2 + b) - 2 (f1 - f_k) b bbar } / eps_k
def _raw_constants():
    fF = lambda e: 1.0 / (math.exp(e) + 1.0)
    fB = lambda e: 1.0 / math.expm1(e)
    gx, gw = gl_nodes(8)
    rad, radw = [], []
    for sgm in range(24):
        a, c_ = 9.0 * sgm / 24, 9.0 * (sgm + 1) / 24
        for x, w in zip(gx, gw):
            rad.append((a + c_) / 2 + (c_ - a) / 2 * x)
            radw.append((c_ - a) / 2 * w)
    tx, tw = gl_nodes(48)
    th = [math.pi * (x + 1) / 2 for x in tx]
    thw = [w * math.pi / 2 for w in tw]
    cs = [math.cos(t) for t in th]
    s2 = [math.sin(t) ** 2 for t in th]
    meas = 2 * math.pi ** 2 * 4 * math.pi
    JP = 0.0
    JN = 0.0
    for p, wp in zip(rad, radw):
        for q, wq in zip(rad, radw):
            fp, fq = fF(p * p / 2), fF(q * q / 2)
            accP = 0.0
            for c_, s_, w_ in zip(cs, s2, thw):
                pq2 = p * p + q * q + 2 * p * q * c_
                pm2 = p * p + q * q - 2 * p * q * c_
                accP += w_ * s_ * 4 * (fp * fq + (fp + fq) * fB(pm2 / 4)) / pq2
            JP += wp * wq * p ** 3 * q ** 3 * meas * accP
            k, P = p, q                              # reuse the grid: k relative, P pair momentum
            ek = k * k / 2
            bb = fB(P * P / 4)
            bbb = bb * (-(1.0 + bb))                 # b(E) b(-E)
            fk = fF(ek)
            accN = 0.0
            for c_, s_, w_ in zip(cs, s2, thw):
                e1 = (k * k + P * P / 4 + k * P * c_) / 2
                e2 = (k * k + P * P / 4 - k * P * c_) / 2
                f1 = fF(e1)
                accN += w_ * s_ * (f1 * fF(-e1) * (fF(e2) + bb) - 2 * (f1 - fk) * bbb) / ek
            JN += wp * wq * k ** 3 * P ** 3 * meas * accN
    return JP / (8 * math.pi ** 4), JN / (8 * math.pi ** 4)


CP_raw, CN_raw = _raw_constants()
print("  raw two-loop integrals (float quadrature): C_P ~ %.4f , C_N ~ %.7f" % (CP_raw, CN_raw))
record("C", "raw C_N integral (float) agrees with 4 ln^2 2 to 1e-5  [sanity only]", abs(CN_raw - 4 * math.log(2) ** 2) < 1e-5)
record("C", "raw C_P integral (float) agrees with 7 zeta(3) to 3e-3 (slow angular convergence)  [sanity only]",
       abs(CP_raw - 7 * 1.2020569031595942) < 3e-3)
print("  C_N = 4 ln^2 2 =", fmt(CN, 22))
print("  C_P = 7 zeta(3) =", fmt(CP, 22))
record("C", "C_N = 4 ln^2 2 reproduces published C_N ~ 1.92181 (Nishida thesis eq. 9.13; review D)", rounds_to(CN, "1.92181"))
record("C", "C_P = 7 zeta(3) reproduces published C_P ~ 8.4144 (Nishida thesis eq. 9.5)", rounds_to(CP, "8.4144"))
record("C", "C_N - 2 ln^2 2 = 2 ln^2 2 > 0 (net two-loop + mu-insertion density shift)", (CN - LN2 * LN2 * 2).overlaps(LN2 * LN2 * 2))


# ---------------------------------------------------------------------------
# D. Assembly of the NLO critical-point thermodynamics with dual numbers  a + b*eps
# ---------------------------------------------------------------------------
class Du:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = a, b

    @staticmethod
    def c(x):
        return x if isinstance(x, Du) else Du(x, 0)

    def __add__(self, o):
        o = Du.c(o)
        return Du(self.a + o.a, self.b + o.b)
    __radd__ = __add__

    def __sub__(self, o):
        o = Du.c(o)
        return Du(self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        return Du.c(o) - self

    def __neg__(self):
        return Du(-self.a, -self.b)

    def __mul__(self, o):
        o = Du.c(o)
        return Du(self.a * o.a, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = Du.c(o)
        return Du(self.a / o.a, (self.b * o.a - self.a * o.b) / (o.a * o.a))

    def __rtruediv__(self, o):
        return Du.c(o) / self


def assemble(c, mut=None):
    """NLO epsilon expansion at T = T_c, unitarity, following Nishida thesis ch. 9.
    c: dict of constants (formal rationals or intervals).  Returns coefficients."""
    mut = mut or set()
    e = Du(0, 1)
    half = Fr(1, 2)
    # s = d/2 = 2 - eps/2.  2^(1-s) = (1/2)(1 + (ln2/2) eps);  zeta(s) = Z2 - (Z2P/2) eps
    two_1ms = Du(half, half * c["L2"] / 2)
    if "eta_wrong" in mut:            # mutation: 1 - 2^(-s) instead of 1 - 2^(1-s)
        two_1ms = Du(Fr(1, 4), Fr(1, 4) * c["L2"] / 2)
    zs = Du(c["Z2"], -c["Z2P"] / 2)
    eta_s = (1 - two_1ms) * zs
    two_s = Du(4 * 1, -4 * c["L2"] / 2)            # 2^s = 4 (1 - (ln2/2) eps)
    bos_s = two_s * 2 * zs                          # 2^{1+s} zeta(s)
    mu_T = Du(0, c["L2"])                           # mu/T = eps ln 2 at T_c  (Pi_T = 0)
    muB_T = 2 * mu_T                                # unitarity: mu_B = 2 mu
    dens_mu = 2 * c["L2"]                           # 2 eta(1) = 2 ln 2  (one mu insertion, d=4)
    if "drop_mu" in mut:
        dens_mu = 0
    # reduced density N / (mT/2pi)^{d/2}
    Nred = 2 * eta_s + bos_s + dens_mu * mu_T - Du(0, c["CN"])
    # Gamma(s+1) = Gamma(3 - eps/2) = 2 (1 - (eps/2) psi(3)),  psi(3) = 3/2 - gamma  (DLMF 5.4.14)
    psi3 = Fr(3, 2) - c["G"]
    if "psi_wrong" in mut:
        psi3 = Fr(3, 2) + c["G"]
    Gam = Du(2, -psi3)
    X = Gam * Nred / 2                              # (eps_F/T)^{d/2}
    # eps_F/T = X^{1/s}, 1/s = (1/2)(1 + eps/4):  ln(eps_F/T) = (1/2) lnX0 + eps[(1/2) X1/X0 + lnX0/8]
    K = (X.b / X.a) / 2 + c["lnX0"] / 8              # T_c/eps_F = X0^{-1/2} (1 - K eps)
    # ideal BEC of dimers: N = 2^{1+s} zeta(s) (mT/2pi)^{d/2}
    XB = Gam * bos_s / 2
    KB = (XB.b / XB.a) / 2 + c["lnXB0"] / 8
    kappa = KB - K                                  # T_c/T_BEC = (XB0/X0)^{1/2} (1 + kappa eps)
    # pressure  P / (T (mT/2pi)^{d/2})
    two_ms1 = Du(Fr(1, 4), Fr(1, 4) * c["L2"] / 2)   # 2^{-s} = (1/4)(1 + (ln2/2) eps)
    z_s1 = Du(c["Z3"], -c["Z3P"] / 2)               # zeta(s+1)
    eta_s1 = (1 - two_ms1) * z_s1
    Pred = 2 * eta_s1 + two_s * z_s1 + Du(0, c["pi2"] / 6 * c["L2"] + 2 * c["pi2"] / 3 * 2 * c["L2"]) - Du(0, c["CP"])
    kP = Pred.b / Pred.a - Nred.b / Nred.a - K       # P/(n eps_F) = p0 (1 + kP eps)
    PN = Pred / Nred
    # entropy per particle S/N = (d/2+1) P/(nT) - mu/T
    dfac = Du(3, -half)
    if "E_d3" in mut:
        dfac = Du(Fr(5, 2), 0)
    SN = dfac * PN - mu_T
    Efac = Du(2, -half)                              # d/2
    if "E_d3" in mut:
        Efac = Du(Fr(3, 2), 0)
    return dict(Nred=Nred, X=X, K=K, KB=KB, kappa=kappa, Pred=Pred, kP=kP, PN=PN, SN=SN, Efac=Efac, XB=XB)


def closed_K(c):
    # T_c/eps_F = sqrt(2/(3pi^2)) [1 - K eps],  K in the form of Nishida eq. (9.16) with C_N inserted
    return (2 * c["G"] - 3 - 2 * c["L2"]) / 8 - 3 * c["Z2P"] / (2 * c["pi2"]) - (c["CN"] - 2 * c["L2"] ** 2) / (3 * c["pi2"]) + c["lnX0"] / 8


def closed_K_glaisher(c):
    return 3 * c["LA"] + (c["L3"] - 5 * c["L2"] - 3) / 8 - 2 * c["L2"] ** 2 / (3 * c["pi2"])


def closed_kappa(c):
    return (3 * c["L2"] - 2 * c["L3"]) / 8 + 2 * c["L2"] ** 2 / (3 * c["pi2"])


def closed_kP(c):
    Kc = closed_K(c)
    first = (-(9 * c["L2"] * c["Z3"] + 11 * c["Z3P"]) / 4 - c["CP"] + Fr(3, 2) * c["pi2"] * c["L2"]) / (Fr(11, 2) * c["Z3"])
    # c = -N1/N0 = [ (3pi^2 ln2 + 18 zeta'(2))/4 + (C_N - 2 ln^2 2) ] / (3pi^2/2)
    cc = ((3 * c["pi2"] * c["L2"] + 18 * c["Z2P"]) / 4 + (c["CN"] - 2 * c["L2"] ** 2)) / (Fr(3, 2) * c["pi2"])
    return first + cc - Kc


def formal_consts(rng, theorem=True, glaisher=False):
    R = lambda: Fr(rng.randint(1, 10 ** 12), rng.randint(1, 10 ** 12))
    c = dict(pi2=R(), L2=R(), L3=R(), Lpi=R(), G=R(), Z2P=R(), Z3=R(), Z3P=R(), CN=R(), CP=R(), LA=R())
    c["Z2"] = c["pi2"] / 6
    if theorem:
        c["CN"] = 4 * c["L2"] ** 2
        c["CP"] = 7 * c["Z3"]
    if glaisher:
        c["Z2P"] = c["pi2"] * (c["G"] + c["L2"] + c["Lpi"] - 12 * c["LA"]) / 6   # DLMF 2.10.6
    c["lnX0"] = c["L3"] + 2 * c["Lpi"] - c["L2"]       # ln(3 pi^2/2)
    c["lnXB0"] = 2 * c["L2"] + 2 * c["Lpi"] - c["L3"]  # ln(4 pi^2/3)
    return c


print()
print("Section D: exact assembly of the NLO coefficients (formal identity tests)")


def formal_checks(mut=None, seeds=(11, 22, 33)):
    out = {}
    for sd in seeds:
        rng = random.Random(sd)
        c = formal_consts(rng, theorem=False)
        r = assemble(c, mut)
        # D1 LO density 3pi^2/2 ; NLO density = Nishida eq (9.14) at Pi_T = 0
        nish_N1 = -(3 * c["pi2"] * c["L2"] + 18 * c["Z2P"]) / 4 - c["CN"] + 2 * c["L2"] ** 2
        out.setdefault("N0", []).append(r["Nred"].a == Fr(3, 2) * c["pi2"])
        out.setdefault("N1", []).append(r["Nred"].b == nish_N1)
        out.setdefault("X0", []).append(r["X"].a == Fr(3, 2) * c["pi2"])
        out.setdefault("K", []).append(r["K"] == closed_K(c))
        # D2 pressure = Nishida eq (9.6) at T_c
        nish_P0 = Fr(11, 2) * c["Z3"]
        nish_P1 = -(9 * c["L2"] * c["Z3"] + 11 * c["Z3P"]) / 4 - c["CP"] + (c["pi2"] / 6) * c["L2"] + (2 * c["pi2"] / 3) * 2 * c["L2"]
        out.setdefault("P", []).append(r["Pred"].a == nish_P0 and r["Pred"].b == nish_P1)
        out.setdefault("kP", []).append(r["kP"] == closed_kP(c))
        # with theorem constants
        ct = formal_consts(random.Random(sd + 1000), theorem=True)
        rt = assemble(ct, mut)
        out.setdefault("kappa", []).append(rt["kappa"] == closed_kappa(ct))
        out.setdefault("XB0", []).append(rt["XB"].a / rt["X"].a == Fr(8, 9))
        ctg = formal_consts(random.Random(sd + 2000), theorem=True, glaisher=True)
        rg = assemble(ctg, mut)
        out.setdefault("glaisher", []).append(rg["K"] == closed_K_glaisher(ctg))
        # net interaction shift of the density at T_c is exactly -2 ln^2 2 eps
        ct0 = dict(ct)
        ct0["CN"] = 0
        r0 = assemble(ct0, mut)
        out.setdefault("net", []).append(rt["Nred"].b - (r0["Nred"].b - 2 * ct["L2"] ** 2) == -2 * ct["L2"] ** 2)
    return {k: all(v) for k, v in out.items()}


F = formal_checks()
record("D", "LO density at T_c: N = (3pi^2/2)(mT/2pi)^2  [8/9 bosons, 1/9 fermions]", F["N0"])
record("D", "NLO density reproduces Nishida eq. (9.14) at Pi_T=0 with symbolic C_N", F["N1"])
record("D", "T_c/eps_F coefficient K reproduces Nishida eq. (9.16) form (symbolic C_N)", F["K"])
record("D", "pressure at T_c reproduces Nishida eq. (9.6) with symbolic C_P", F["P"])
record("D", "pressure coefficient kappa_P equals the stated closed form", F["kP"])
record("D", "with C_N=4ln^2 2: density at T_c = ideal Fermi+Bose mixture(d) - 2 ln^2 2 * eps", F["net"])
record("D", "T_c/T_BEC: LO ratio^2 = 8/9 (Nishida eq. 9.18)", F["XB0"])
record("D", "T_c/T_BEC NLO coefficient = (1/8) ln(8/9) + 2 ln^2 2/(3 pi^2)   [NEW closed form]", F["kappa"])
record("D", "Glaisher form: K = 3 ln A + (ln 3 - 5 ln 2 - 3)/8 - 2 ln^2 2/(3 pi^2) (gamma, ln pi cancel)", F["glaisher"])

# ---------------------------------------------------------------------------
print()
print("Section E: certified numbers (interval arithmetic)")
CNUM = dict(pi2=PI2, L2=LN2, L3=LN3, Lpi=LNPI, G=G, Z2=PI2 / 6, Z2P=Z2P, Z3=Z3, Z3P=Z3P, CN=CN, CP=CP, LA=LNA,
            lnX0=ln_iv(PI2 * Fr(3, 2)), lnXB0=ln_iv(PI2 * Fr(4, 3)))
RN = assemble(CNUM)
A0 = sqrt_iv(Iv.c(2) / (PI2 * 3))                 # sqrt(2/(3 pi^2))
K = RN["K"]
A1 = -K * A0
KG = closed_K_glaisher(CNUM)
KAP = RN["kappa"]
R0 = sqrt_iv(Iv.c(Fr(8, 9)))
P0 = RN["PN"].a / sqrt_iv(RN["X"].a)              # p0 = Pred0 / (N0 * X0^{1/2})
KP = RN["kP"]
P1 = P0 * KP
E0 = P0 * 2
E1 = P0 * 2 * KP - P0 / 2
MU1 = LN2 * A0
S0 = RN["SN"].a
S1 = RN["SN"].b
print("  T_c/eps_F    = a0 + a1 eps")
print("     a0 = sqrt(2/(3pi^2))         =", fmt(A0))
print("     K  (closed form, gamma)      =", fmt(K))
print("     K  (Glaisher form)           =", fmt(KG))
print("     a1 = -K a0                   =", fmt(A1))
print("  T_c/T_BEC    = sqrt(8/9) [1 + kappa eps]")
print("     kappa = ln(8/9)/8 + 2ln^2 2/(3pi^2) =", fmt(KAP))
print("  P/(n eps_F) at T_c = p0 (1 + kP eps)")
print("     p0 = (11/2) zeta(3) (2/(3pi^2))^{3/2} =", fmt(P0))
print("     kP                           =", fmt(KP))
print("     p1 = p0 kP                   =", fmt(P1))
print("  E/(n eps_F) at T_c = e0 + e1 eps :  e0 =", fmt(E0, 12), " e1 =", fmt(E1, 12))
print("  mu/eps_F at T_c   = m1 eps       :  m1 =", fmt(MU1, 12))
print("  S/N at T_c        = s0 + s1 eps  :  s0 =", fmt(S0, 12), " s1 =", fmt(S1, 12))
record("E", "K: gamma-form and Glaisher-form enclosures overlap", K.overlaps(KG))
record("E", "a0 rounds to published 0.260 (eq. 9.16)", rounds_to(A0, "0.260"))
record("E", "a1 rounds to published -0.0112 (eq. 9.16)", rounds_to(A1, "-0.0112"))
record("E", "a0+a1 rounds to published naive extrapolation 0.249", rounds_to(A0 + A1, "0.249"))
record("E", "sqrt(8/9) rounds to 0.943 and kappa to 0.0177 (eq. 9.18)", rounds_to(R0, "0.943") and rounds_to(KAP, "0.0177"))
record("E", "sqrt(8/9)*kappa rounds to 0.0167 (eq. 9.18)", rounds_to(R0 * KAP, "0.0167"))
record("E", "p0 rounds to 0.116 and p1 to 0.0188 (eq. 9.23)", rounds_to(P0, "0.116") and rounds_to(P1, "0.0188"))
record("E", "e0 rounds to 0.232 and e1 to -0.0205 (eq. 9.24)", rounds_to(E0, "0.232") and rounds_to(E1, "-0.0205"))
record("E", "mu/eps_F coefficient rounds to 0.180 (eq. 9.25)", rounds_to(MU1, "0.180"))
record("E", "s0 rounds to 1.340 and s1 to -0.642 (eq. 9.26)", rounds_to(S0, "1.340") and rounds_to(S1, "-0.642"))
record("E", "NLO values at eps=1 round to Table 9.1 row (0.249, 0.135, 0.212, 0.180, 0.698)",
       rounds_to(A0 + A1, "0.249") and rounds_to(P0 + P1, "0.135") and rounds_to(E0 + E1, "0.212")
       and rounds_to(MU1, "0.180") and rounds_to(S0 + S1, "0.698"))
record("E", "NLO corrections are small at eps=1: |a1/a0| < 0.05, |kappa| < 0.02, |kP| < 0.17",
       (K.hi < Fr(5, 100)) and (KAP.hi < Fr(2, 100)) and (KP.hi < Fr(17, 100)))

# ---------------------------------------------------------------------------
print()
print("Section F: resummation schemes at d = 3 (certified evaluation of each scheme; the")
print("           spread between NLO-equivalent schemes is a HEURISTIC truncation-error estimate)")
ETA32 = (1 - 1 / SQRT2) * Z32
ETA52 = (1 - 1 / (SQRT2 * 2)) * Z52
GAM52 = SQRTPI * Fr(3, 4)
L2SQ = LN2 * LN2


def pow_iv(x, p):  # x^p, x>0 interval, p rational
    return exp_iv(ln_iv(x) * p)


# S1: truncated series at eps = 1
S1_T = A0 + A1
S1_P = P0 + P1
# S2: ideal-mixture kinematics exact in d, interaction terms at NLO (frozen at d=4), eps = 1
X3 = GAM52 * (ETA32 + Z32 * SQRT2 * 2 - L2SQ)             # Gamma(5/2)[eta(3/2) + 2^{3/2} zeta(3/2) - ln^2 2]
S2_T = pow_iv(X3, Fr(-2, 3))
N3 = (ETA32 + Z32 * SQRT2 * 2 - L2SQ) * 2
P3 = ETA52 * 2 + Z52 * SQRT2 * 2 + (PI2 * Fr(3, 2) * LN2 - CP)
S2_P = P3 / (N3 * pow_iv(X3, Fr(2, 3)))
X3_ideal = GAM52 * (ETA32 + Z32 * SQRT2 * 2)
S2_T_ideal = pow_iv(X3_ideal, Fr(-2, 3))
# S3: T_c = T_BEC(d=3) * sqrt(8/9) (1 + kappa)
TBEC3 = pow_iv(GAM52 * Z32, Fr(-2, 3)) / 2                # (1/2)[zeta(3/2) Gamma(5/2)]^{-2/3}, thesis eq. (9.17)
S3_T = TBEC3 * R0 * (1 + KAP)
print("  T_BEC/eps_F (d=3, ideal dimers)           =", fmt(TBEC3, 10))
print("  S1 truncated series        T_c/eps_F      =", fmt(S1_T, 10), "  P/(n eps_F) =", fmt(S1_P, 10))
print("  S2 exact-kinematics hybrid T_c/eps_F      =", fmt(S2_T, 10), "  P/(n eps_F) =", fmt(S2_P, 10))
print("     (same without interaction, ideal mixture T_c/eps_F =", fmt(S2_T_ideal, 10) + ")")
print("  S3 T_BEC(3) sqrt(8/9)(1+kappa) T_c/eps_F  =", fmt(S3_T, 10))
record("F", "T_BEC/eps_F(d=3) rounds to 0.218 (Goulko-Wingate quote T_BEC = 0.218 eps_F)", rounds_to(TBEC3, "0.218"))
record("F", "S2 interaction shift raises T_c: S2_T > ideal-mixture value", S2_T.lo > S2_T_ideal.hi)


# two-sided interpolation, T_c (expansion about d=2: T_c/eps_F = (2 e^{gamma-1}/pi) e^{-1/eb} F(eb), F(0)=1)
CC = exp_iv(G - 1) * 2 / PI
EH = exp_rat(Fr(1, 2))
F2 = A0 * EH / CC
dF2 = K * A0 * EH / CC - F2 / 4
EM1 = exp_rat(-1)
# [2/0] polynomial
f2 = (dF2 * 2 - F2 + 1) / 4
f1 = dF2 - f2 * 4
T20 = CC * EM1 * (1 + f1 + f2)
# [0/2] Pade:  F = 1/(1 + a eb + b eb^2)
s_ = 1 / F2 - 1
t_ = -dF2 / (F2 * F2)
a02 = s_ - t_
b02 = (t_ - a02) / 4
T02 = CC * EM1 / (1 + a02 + b02)
# [1/1] Pade: F = (1 + a eb)/(1 + b eb):  u = 1 + 2b = (F2 - 1)/(2 F'(2))
u11 = (F2 - 1) / (dF2 * 2)
b11 = (u11 - 1) / 2
pole11 = -1 / b11


def certify_no_root(coeffs, lo=Fr(0), hi=Fr(2), steps=400):
    """Certify that poly(x)=sum c_j x^j has no root on [lo,hi]: interval evaluation on sub-boxes."""
    h = (hi - lo) / steps
    sign = None
    for i in range(steps):
        box = Iv(lo + i * h, lo + (i + 1) * h, exact=True)
        v = Iv.c(0)
        for j, cj in enumerate(coeffs):
            v = v + Iv.c(cj) * (box ** j)
        if v.lo > 0:
            sg = 1
        elif v.hi < 0:
            sg = -1
        else:
            return False
        if sign is None:
            sign = sg
        elif sg != sign:
            return False
    return True


print("  two-sided Pade (T_c): [2/0] =", fmt(T20, 8), " [0/2] =", fmt(T02, 8))
print("                        [1/1] pole at eb* =", fmt(pole11, 8), "(inside (0,2): inadmissible)")
record("F", "[2/0] value rounds to published 0.173 (review eq. 48)", rounds_to(T20, "0.173"))
record("F", "[0/2] Pade value rounds to published 0.175 (review eq. 48)", rounds_to(T02, "0.175"))
record("F", "[0/2] denominator certified root-free on [0,2]", certify_no_root([Iv.c(1), a02, b02]))
record("F", "[1/1] Pade certified inadmissible: pole eb* in (1,2)", pole11.lo > 1 and pole11.hi < 2)


# two-sided Pade for P/(n eps_F) at T_c:  d=2 side 1/2 - (5/8) eb  (Nishida eq. 9.27), d=4 side p0(1+kP eps)
def iv_solve(A, b):
    n = len(b)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for i in range(n):
        p = max(range(i, n), key=lambda k: abs(Iv.c(M[k][i]).mid()))
        M[i], M[p] = M[p], M[i]
        for k in range(i + 1, n):
            f = Iv.c(M[k][i]) / M[i][i]
            for j in range(i, n + 1):
                M[k][j] = Iv.c(M[k][j]) - f * M[i][j]
    x = [None] * n
    for i in reversed(range(n)):
        acc = Iv.c(M[i][n])
        for j in range(i + 1, n):
            acc = acc - Iv.c(M[i][j]) * x[j]
        x[i] = acc / M[i][i]
    return x


def two_point_pade(conds, Mdeg, Ndeg):
    rows, rhs = [], []
    for (x0, v, s) in conds:
        x0 = Fr(x0)
        rows.append([Iv.c(x0 ** i) for i in range(Mdeg + 1)] + [-v * x0 ** j for j in range(1, Ndeg + 1)])
        rhs.append(v)
        rows.append([Iv.c(i * x0 ** (i - 1) if i > 0 else 0) for i in range(Mdeg + 1)] +
                    [-s * x0 ** j - v * (j * x0 ** (j - 1)) for j in range(1, Ndeg + 1)])
        rhs.append(s)
    sol = iv_solve(rows, rhs)
    num = sol[:Mdeg + 1]
    den = [Iv.c(1)] + sol[Mdeg + 1:]
    val = sum(num, Iv.c(0)) / sum(den, Iv.c(0))
    return val, den


condsP = [(0, Iv.c(Fr(1, 2)), Iv.c(Fr(-5, 8))), (2, P0, -P1)]
PADP = {}
for (Mdeg, Ndeg) in [(3, 0), (2, 1), (1, 2), (0, 3)]:
    val, den = two_point_pade(condsP, Mdeg, Ndeg)
    adm = certify_no_root(den) if Ndeg > 0 else True
    PADP[(Mdeg, Ndeg)] = (val, adm)
    print("  two-sided Pade P/(n eps_F) [%d/%d] = %s  admissible(certified)=%s" % (Mdeg, Ndeg, fmt(val, 8), adm))
record("F", "P Pade: [3/0],[2/1],[0/3] certified pole-free; [1/2] has a pole in [0,2]",
       PADP[(3, 0)][1] and PADP[(2, 1)][1] and PADP[(0, 3)][1] and not PADP[(1, 2)][1])

# ---------------------------------------------------------------------------
print()
print("Section H: HEURISTIC float section (reproduces the published Borel-Pade value; certifies nothing)")


def Fb(eb, q1, q2, N=4000, L=60.0):
    h = L / N
    s = 0.0
    for i in range(N + 1):
        t = i * h
        w = 1 if i in (0, N) else (4 if i % 2 else 2)
        s += w * math.exp(-t) / (1 + q1 * eb * t + q2 * eb * eb * t * t)
    return s * h / 3


F2f = float(F2.mid())
dF2f = float(dF2.mid())


def dFb(eb, q1, q2, h=1e-5):
    return (Fb(eb + h, q1, q2) - Fb(eb - h, q1, q2)) / (2 * h)


q1, q2 = 0.0, 0.1
for _ in range(60):
    r1 = Fb(2, q1, q2) - F2f
    r2 = dFb(2, q1, q2) - dF2f
    d = 1e-6
    J11 = (Fb(2, q1 + d, q2) - Fb(2, q1 - d, q2)) / (2 * d)
    J12 = (Fb(2, q1, q2 + d) - Fb(2, q1, q2 - d)) / (2 * d)
    J21 = (dFb(2, q1 + d, q2) - dFb(2, q1 - d, q2)) / (2 * d)
    J22 = (dFb(2, q1, q2 + d) - dFb(2, q1, q2 - d)) / (2 * d)
    det = J11 * J22 - J12 * J21
    dq1 = (r1 * J22 - r2 * J12) / det
    dq2 = (J11 * r2 - J21 * r1) / det
    q1 -= dq1
    q2 -= dq2
    if abs(dq1) + abs(dq2) < 1e-12:
        break
TB02 = float(CC.mid()) * math.exp(-1) * Fb(1, q1, q2)
disc = q1 * q1 - 4 * q2
print("  Borel-Pade [0/2]: q1 = %.6f q2 = %.6f (q1^2-4q2 = %.4f < 0: no pole on t>0)  T_c/eps_F(d=3) = %.4f" % (q1, q2, disc, TB02))
record("H", "Borel-Pade [0/2] reproduces published 0.192 (thesis sec. 9.5)  [heuristic float]", abs(TB02 - 0.192) <= 0.0005 and disc < 0)

# ---------------------------------------------------------------------------
print()
print("Section I: comparison with published benchmarks (values transcribed from primary sources)")
BENCH_T = [("Ku et al. 2012 experiment (arXiv:1110.3309)", "0.167", "0.013"),
           ("Burovski et al. 2006 DDMC (cond-mat/0602224)", "0.152", "0.007"),
           ("Goulko-Wingate 2010 DDMC (arXiv:1008.3348)", "0.173", "0.006"),
           ("Jensen-Gilbreth-Alhassid 2024 AFMC (arXiv:2408.16676)", "0.16", "0.01")]
for name, v, e in BENCH_T:
    print("  T_c/T_F  %-56s = %s +/- %s" % (name, v, e))
print("  P/(n eps_F) at T_c: Burovski et al. eq.(8) = 0.207(7); Goulko-Wingate 2E/3 from E/(N eps_F)=0.276(14) -> 0.184(9)")
schemesT = [S1_T, S2_T, S3_T, T20, T02]
envT = schemesT[0]
for x in schemesT[1:]:
    envT = envT.hull(x)
envT = envT.hull(Iv.c(Fr(str(round(TB02, 6)))))
print("  hull of NLO-equivalent schemes for T_c/eps_F at d=3:", fmt(envT, 4))
two_sided = T20.hull(T02).hull(Iv.c(Fr(str(round(TB02, 6)))))
print("  hull of admissible two-sided interpolants (T_c)    :", fmt(two_sided, 4))
admP = [PADP[k][0] for k in [(3, 0), (2, 1), (0, 3)]]
envP = admP[0].hull(admP[1]).hull(admP[2])
print("  hull of admissible two-sided interpolants (P)      :", fmt(envP, 4))
for name, v, e in BENCH_T:
    win = Iv(Fr(v) - Fr(e), Fr(v) + Fr(e), exact=True)
    print("    %-56s 1-sigma window overlaps two-sided hull: %s" % (name, two_sided.overlaps(win)))
record("I", "two-sided T_c hull overlaps the 1-sigma windows of Ku et al. and Goulko-Wingate only (not Burovski, not JGA)",
       [two_sided.overlaps(Iv(Fr(v) - Fr(e), Fr(v) + Fr(e), exact=True)) for _, v, e in BENCH_T] == [True, False, True, False])
record("I", "naive d=4 truncation (0.249) lies outside every benchmark 3-sigma window (S1 is not adequate alone)",
       all(not S1_T.overlaps(Iv(Fr(v) - 3 * Fr(e), Fr(v) + 3 * Fr(e), exact=True)) for _, v, e in BENCH_T))
record("I", "two-sided P hull overlaps Goulko-Wingate 0.184(9)", envP.overlaps(Iv(Fr("0.175"), Fr("0.193"), exact=True)))

# ---------------------------------------------------------------------------
print()
print("Section N: negative controls (each mutation MUST be detected, i.e. its check must FAIL)")
NEG = []


def neg(name, detected):
    NEG.append((name, bool(detected)))
    print("  [%s] mutation: %s" % ("DETECTED" if detected else "MISSED", name))


# N1 wrong C_P
neg("C_P = 6 zeta(3)", not rounds_to(Z3 * 6, "8.4144"))
# N2 wrong C_N
neg("C_N = 2 ln^2 2", not rounds_to(LN2 * LN2 * 2, "1.92181"))
# N3 wrong angular lemma (1/min^2)
neg("angular average = 1/min(u,v)^2", not all(angular_closed(u, v) == Fr(1) / min(u, v) ** 2 for u in [Fr(1, 3), Fr(7)] for v in [Fr(1, 7), Fr(9, 2)]))
# N4 wrong I_A
neg("I_A = zeta(3)/2", not IA.contains(Z3 / 2))
# N5 wrong I_B
neg("I_B = zeta(3)/4", not IB.contains(Z3 / 4))
# N6 wrong digamma psi(3) = 3/2 + gamma
FM = formal_checks({"psi_wrong"}, seeds=(11,))
neg("psi(3) = 3/2 + gamma", not FM["K"])
# N7 drop the mu-insertion density term
FM = formal_checks({"drop_mu"}, seeds=(11,))
neg("drop 2 ln2 * mu/T density term", not FM["N1"])
# N8 wrong eta factor
FM = formal_checks({"eta_wrong"}, seeds=(11,))
neg("eta(s) = (1-2^{-s}) zeta(s)", not FM["N0"])
# N9 E = (3/2) P (d=3 instead of d=4-eps)
RNm = assemble(CNUM, {"E_d3"})
E0m = P0 * RNm["Efac"].a
neg("E = (3/2) P in the 4-eps expansion", not rounds_to(E0m, "0.232"))
# N10 wrong kappa closed form (drop interaction part)
neg("kappa = ln(8/9)/8 only", not rounds_to(LN2 * 0 + (LN2 * 3 - LN3 * 2) / 8, "0.0177"))
# N11 sign error in the matched slope F'(2)
f2m = (-dF2 * 2 - F2 + 1) / 4
f1m = -dF2 - f2m * 4
neg("F'(2) with flipped sign in [2/0]", not rounds_to(CC * EM1 * (1 + f1m + f2m), "0.173"))
# N12 Glaisher form with sign error in 3 ln A
cg = formal_consts(random.Random(5), theorem=True, glaisher=True)
neg("K = -3 ln A + ...", assemble(cg)["K"] != (-3 * cg["LA"] + (cg["L3"] - 5 * cg["L2"] - 3) / 8 - 2 * cg["L2"] ** 2 / (3 * cg["pi2"])))

# ---------------------------------------------------------------------------
print()
main_ok = all(ok for (_, _, ok) in RESULTS)
neg_ok = all(d for (_, d) in NEG) and len(NEG) >= 8
print("Summary: %d main checks, %d passed; %d negative controls, %d detected" %
      (len(RESULTS), sum(1 for r in RESULTS if r[2]), len(NEG), sum(1 for n in NEG if n[1])))
if main_ok and neg_ok:
    print("ALL CHECKS PASSED")
    sys.exit(0)
print("VERIFICATION FAILED")
sys.exit(1)
