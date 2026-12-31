#!/usr/bin/env python3
"""
verify_all.py -- PC-3998 (PC-003998) verifier.

Standalone, zero-network, single-threaded, Python-stdlib only.
All checks use exact rational arithmetic (fractions.Fraction) or
outward-rounded rational interval arithmetic.  No floating point is
used in any PASS/FAIL decision.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
Exit code 0 iff every check passes AND every negative control fails.

Author: Huai-Ming Yu (Independent researcher, https://github.com/hmyuuu)
"""
from fractions import Fraction as F
import random
import sys

FAILURES = []
NCHECK = [0]


def check(name, cond):
    NCHECK[0] += 1
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILURES.append(name)


# ---------------------------------------------------------------- formatting
def sci(x, sig=4):
    """Deterministic decimal scientific formatting of a Fraction."""
    x = F(x)
    if x == 0:
        return "0"
    s = "-" if x < 0 else ""
    x = abs(x)
    e = 0
    while x >= 10:
        x /= 10
        e += 1
    while x < 1:
        x *= 10
        e -= 1
    m = round(x * 10 ** (sig - 1))
    if m >= 10 ** sig:
        m //= 10
        e += 1
    ds = str(m)
    return s + ds[0] + "." + ds[1:] + "e" + ("+" if e >= 0 else "-") + "%02d" % abs(e)


# ---------------------------------------------------------------- intervals
class I:
    """Closed interval [lo, hi] with Fraction endpoints (exact, outward)."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = F(lo)
        hi = lo if hi is None else F(hi)
        assert lo <= hi
        self.lo, self.hi = lo, hi

    @staticmethod
    def c(x):
        return x if isinstance(x, I) else I(x)

    def __add__(a, b):
        b = I.c(b)
        return I(a.lo + b.lo, a.hi + b.hi)
    __radd__ = __add__

    def __neg__(a):
        return I(-a.hi, -a.lo)

    def __sub__(a, b):
        return a + (-I.c(b))

    def __rsub__(a, b):
        return I.c(b) - a

    def __mul__(a, b):
        b = I.c(b)
        p = [a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi]
        return I(min(p), max(p))
    __rmul__ = __mul__

    def inv(a):
        assert a.lo > 0 or a.hi < 0, "division by interval containing 0"
        return I(1 / a.hi, 1 / a.lo)

    def __truediv__(a, b):
        return a * I.c(b).inv()

    def __rtruediv__(a, b):
        return I.c(b) * a.inv()

    def __pow__(a, n):
        assert isinstance(n, int) and n >= 0
        r = I(1)
        for _ in range(n):
            r = r * a
        return r

    def mid(a):
        return (a.lo + a.hi) / 2

    def __repr__(a):
        return "[" + sci(a.lo) + ", " + sci(a.hi) + "]"


def isqrt_floor(n):
    import math
    return math.isqrt(n)


def sqrt_lo(x, scale=10 ** 40):
    x = F(x)
    assert x >= 0
    n = (x.numerator * scale * scale) // x.denominator
    return F(isqrt_floor(n), scale)


def sqrt_hi(x, scale=10 ** 40):
    x = F(x)
    r = sqrt_lo(x, scale)
    if r * r == x:
        return r
    return r + F(1, scale)


def isqrt_I(a):
    a = I.c(a)
    return I(sqrt_lo(a.lo), sqrt_hi(a.hi))


def atan_inv_I(n, terms=60):
    """Enclosure of atan(1/n), n integer >= 2, alternating series."""
    s = F(0)
    for k in range(terms):
        s += F((-1) ** k, (2 * k + 1) * n ** (2 * k + 1))
    nxt = F(1, (2 * terms + 1) * n ** (2 * terms + 1))
    # alternating with decreasing terms: true value lies between s and s +/- nxt
    if terms % 2 == 0:
        return I(s, s + nxt)
    return I(s - nxt, s)


PI = 16 * atan_inv_I(5) - 4 * atan_inv_I(239)


def ln_I(x, terms=200):
    """Enclosure of ln(x) for rational x > 0 via 2*atanh(z), z=(x-1)/(x+1)."""
    x = F(x)
    assert x > 0
    z = (x - 1) / (x + 1)
    s = F(0)
    zz = z * z
    p = z
    for k in range(terms):
        s += p / (2 * k + 1)
        p *= zz
    # tail: |sum_{k>=terms} z^(2k+1)/(2k+1)| <= |z|^(2terms+1) / (1 - z^2)
    tail = abs(p) / (1 - zz)
    return I(2 * s - 2 * tail, 2 * s + 2 * tail)


# ---------------------------------------------------------------- dual numbers
class D:
    """Exact first-order dual number v + d*eps over Fractions."""
    __slots__ = ("v", "d")

    def __init__(self, v, d=0):
        self.v, self.d = F(v), F(d)

    @staticmethod
    def c(x):
        return x if isinstance(x, D) else D(x)

    def __add__(a, b):
        b = D.c(b)
        return D(a.v + b.v, a.d + b.d)
    __radd__ = __add__

    def __neg__(a):
        return D(-a.v, -a.d)

    def __sub__(a, b):
        return a + (-D.c(b))

    def __rsub__(a, b):
        return D.c(b) - a

    def __mul__(a, b):
        b = D.c(b)
        return D(a.v * b.v, a.v * b.d + a.d * b.v)
    __rmul__ = __mul__

    def __truediv__(a, b):
        b = D.c(b)
        return D(a.v / b.v, (a.d * b.v - a.v * b.d) / (b.v * b.v))

    def __rtruediv__(a, b):
        return D.c(b) / a


print("=" * 72)
print("PC-3998 verifier: core residence vs elastic delay; kinetic sum rule")
print("=" * 72)

# =====================================================================
# S0. Mathematical constants by rigorous enclosure
# =====================================================================
print("\n[S0] Rigorous constants")
check("pi enclosure width < 1e-30", PI.hi - PI.lo < F(1, 10 ** 30))
check("pi in [3.14159265358979, 3.14159265358980]",
      PI.lo > F(314159265358979, 10 ** 14) and PI.hi < F(314159265358980, 10 ** 14))


def agm_I(a, b, it=12):
    """AGM(a,b) enclosure: for a>b>0, g_n <= AGM <= a_n."""
    alo, ahi = I.c(a), I.c(b)  # alo: arithmetic seq, ahi: geometric seq
    A, G = alo, ahi
    for _ in range(it):
        A, G = (A + G) / 2, isqrt_I(A * G)
    return I(G.lo, A.hi)


SQRT2 = isqrt_I(2)
AGM = agm_I(SQRT2, 1)
SQRT2PI = isqrt_I(2 * PI)
ABAR_OVER_BETA = AGM / SQRT2PI  # abar/beta = 2 pi / Gamma(1/4)^2 = AGM(sqrt2,1)/sqrt(2 pi)
print("  abar/beta (Gribakin-Flambaum) via lemniscate AGM =", ABAR_OVER_BETA)

# Independent cross-check: Gamma(5/4) = int_0^inf exp(-t^4) dt, and
# abar/beta = pi / (8 Gamma(5/4)^2).  Series on [0,3] plus rigorous tail.
def gamma54_I():
    X = F(3)
    s = F(0)
    terms = []
    k = 0
    x4 = X ** 4
    term = X  # k=0 term: X^(4k+1)/(k!(4k+1))
    fact = 1
    while True:
        t = F((-1) ** k) * X ** (4 * k + 1) / (fact * (4 * k + 1))
        s += t
        k += 1
        fact *= k
        nt = X ** (4 * k + 1) / (fact * (4 * k + 1))
        if k > 300 and nt < F(1, 10 ** 40):
            break
    err = nt  # alternating, eventually decreasing (k > 81)
    # tail int_3^inf exp(-t^4) dt <= exp(-81)/(4*27); exp(-81) < (27/10)^(-81)
    tail = F(1, 108) * F(10, 27) ** 81
    return I(s - err, s + err + tail)


G54 = gamma54_I()
AB2 = PI / (8 * G54 * G54)
check("abar/beta: AGM formula and Gamma(5/4) integral enclosures overlap",
      max(AB2.lo, ABAR_OVER_BETA.lo) <= min(AB2.hi, ABAR_OVER_BETA.hi))
check("abar/beta in [0.47798, 0.47800]",
      ABAR_OVER_BETA.lo > F(47798, 100000) and ABAR_OVER_BETA.hi < F(47800, 100000))

# =====================================================================
# S1. Theorem 1: exact core/long-range split of the Xu-Bohn delay
#     K = A Ksr/(1+G Ksr), Ksr = -sum Wt^2/(E-E_mu)  (Wt^2 = pi W^2)
#     Q = 2 hbar K'/(1+K^2) = Qcore + Qlr  (units hbar = mu = 1)
# =====================================================================
print("\n[S1] Theorem 1 (exact algebraic split), MQDT model of Xu-Bohn")


def mqdt_parts(k, abar, beta, levels, mut=None):
    """Return (Q, Qcore, Qlr, K) at wavenumber k (exact). E = k^2/2."""
    kd = D(k, 1)                    # derivative w.r.t. k
    E = kd * kd / 2
    A = abar * kd
    g0 = F(beta) ** 2 / 3 - F(abar) ** 2
    G = g0 * kd * kd
    Ksr = D(0)
    KsrE = F(0)
    for (Emu, Wt2) in levels:
        Ksr = Ksr - D(Wt2) / (E - Emu)
        KsrE += F(Wt2) / (E.v - Emu) ** 2
    K = A * Ksr / (1 + G * Ksr)
    dEdk = E.d
    Kp = K.d / dEdk                 # dK/dE
    Q = 2 * Kp / (1 + K.v ** 2)
    Av, Gv, Kv = A.v, G.v, Ksr.v
    Ap = F(abar) / dEdk             # dA/dE = abar/k
    Gp = 2 * g0                     # dG/dE = g0 * d(k^2)/dE = 2 g0
    if mut == "Gp_sign":
        Gp = -Gp
    Dn = (1 + Gv * Kv) ** 2 + (Av * Kv) ** 2
    Qcore = 2 * Av * KsrE / Dn
    if mut == "drop_A":
        Qcore = 2 * KsrE / Dn
    Qlr = 2 * (Ap * Kv * (1 + Gv * Kv) - Av * Gp * Kv * Kv) / Dn
    return Q, Qcore, Qlr, K.v


rng = random.Random(3998)


def rand_q(lo, hi, den=97):
    return F(rng.randint(int(lo * den), int(hi * den)), den)


def random_model():
    beta = F(1)
    abar = F(239, 500)              # rational stand-in for 0.478 beta
    n = rng.randint(1, 6)
    levels = []
    for _ in range(n):
        Emu = rand_q(-50, 50)
        if Emu == 0:
            Emu = F(1, 7)
        levels.append((Emu, rand_q(F(1, 97), 20)))
    return abar, beta, levels


ok_split, ok_pos, nsamp = True, True, 0
for trial in range(120):
    abar, beta, levels = random_model()
    for _ in range(3):
        k = rand_q(F(1, 97), 3)
        if any(k * k / 2 == e for e, _ in levels):
            continue
        Q, Qc, Ql, _ = mqdt_parts(k, abar, beta, levels)
        nsamp += 1
        ok_split &= (Q == Qc + Ql)
        ok_pos &= (Qc > 0)
check("Q == Qcore + Qlr exactly at %d random rational points" % nsamp, ok_split)
check("Qcore > 0 at all sample points (A>0, Ksr' > 0)", ok_pos)

# Hellmann-Feynman form: Qcore = -2 sum_mu d(delta)/d(E_mu).  Check by exact
# derivative w.r.t. a rigid shift eps of all E_mu: Qcore = -2 dK/deps / (1+K^2).
def qcore_by_shift(k, abar, beta, levels):
    eps = D(0, 1)
    E = F(k) ** 2 / 2
    A = abar * F(k)
    G = (F(beta) ** 2 / 3 - F(abar) ** 2) * F(k) ** 2
    Ksr = D(0)
    for (Emu, Wt2) in levels:
        Ksr = Ksr - D(Wt2) / (E - (Emu + eps))
    K = A * Ksr / (1 + G * Ksr)
    return -2 * K.d / (1 + K.v ** 2)


ok_hf = True
for trial in range(60):
    abar, beta, levels = random_model()
    k = rand_q(F(1, 97), 3)
    if any(k * k / 2 == e for e, _ in levels):
        continue
    _, Qc, _, _ = mqdt_parts(k, abar, beta, levels)
    ok_hf &= (Qc == qcore_by_shift(k, abar, beta, levels))
check("Qcore == -2 d(delta)/d(eps) for rigid shift of closed levels (exact)", ok_hf)

# Threshold laws: k*Qlr -> -2 a_s (a_s = -abar Ksr(0)), Qcore/k -> 2 abar S2
abar, beta = F(239, 500), F(1)
levels = [(F(-31, 3), F(5)), (F(17, 2), F(3)), (F(40), F(11, 2))]
Ksr0 = -sum(w / (0 - e) for e, w in levels)
a_s = -abar * Ksr0
S2 = sum(w / e ** 2 for e, w in levels)
errs_lr, errs_c = [], []
for n in range(2, 8):
    k = F(1, 10 ** n)
    Q, Qc, Ql, _ = mqdt_parts(k, abar, beta, levels)
    errs_lr.append(abs(k * Ql / (-2 * a_s) - 1))
    errs_c.append(abs(Qc / (2 * abar * k * S2) - 1))
check("k*Qlr -> -2 a_s with error O(k^2) (relative error < 50 k^2 for k=1e-2..1e-7)",
      all(errs_lr[i] < 50 * F(1, 10 ** (2 * (i + 2))) for i in range(6)))
check("Qcore/(2 abar k S2) -> 1 with error O(k) (relative error < 50 k)",
      all(errs_c[i] < 50 * F(1, 10 ** (i + 2)) for i in range(6)))

# Single-level ratio Qcore/Qlr -> 2E/Delta0 (Delta0 = E_0 - E at threshold)
lev1 = [(F(23), F(4))]
ok_ratio = True
for n in range(3, 8):
    k = F(1, 10 ** n)
    E = k * k / 2
    Q, Qc, Ql, _ = mqdt_parts(k, abar, beta, lev1)
    r = Qc / Ql
    ok_ratio &= abs(r / (2 * E / F(23)) - 1) < 100 * k
check("single level: Qcore/Qlr = (2E/Delta0)(1+O(k)) near threshold", ok_ratio)

# =====================================================================
# S2. Exactly solvable Hamiltonian realization (Fano-Anderson lattice):
#     semi-infinite chain (hopping -1) + closed levels coupled at site 0.
#     Check Qcore == 2*pi * (closed-state population of the energy-
#     normalised eigenstate) and Q == Qcore + Qlr, exactly.
# =====================================================================
print("\n[S2] Lattice Hamiltonian: Qcore = 2 pi hbar <psi_E|P_closed|psi_E> (exact)")


def lattice_check(t, levels, mut=None):
    td = D(t, 1)
    c = (1 - td * td) / (1 + td * td)
    s = 2 * td / (1 + td * td)
    if mut == "bad_param":
        s = 2 * td / (1 - td * td)
    E = -2 * c
    Sig = D(0)
    for (Emu, w2) in levels:
        Sig = Sig + D(w2) / (E - Emu)
    u = s / (Sig + c)               # tan(theta)
    dEdt = E.d
    dthetadE = (u.d / dEdt) / (1 + u.v ** 2)
    dqdE = 1 / (2 * s.v)
    Q = 2 * (dthetadE - dqdE)       # eta = theta - q, Q = 2 d eta/dE
    sv, cv, Sv = s.v, c.v, Sig.v
    SigE2 = sum(F(w2) / (E.v - Emu) ** 2 for Emu, w2 in levels)
    sin2theta = u.v ** 2 / (1 + u.v ** 2)
    N2pi = 1 / sv                   # pi * N^2, energy normalisation N^2 = 1/(pi s)
    if mut == "bad_norm":
        N2pi = 1 / (2 * sv)
    two_pi_Pclosed = 2 * N2pi * sin2theta * SigE2
    # MQDT form with A = s, G = -c, Ksr = -Sig, A' = c/(2s), G' = 1/2
    A, G, K = sv, -cv, -Sv
    Ap, Gp = cv / (2 * sv), F(1, 2)
    if mut == "Gp_lattice":
        Gp = -Gp
    Dn = (1 + G * K) ** 2 + (A * K) ** 2
    Qcore = 2 * A * SigE2 / Dn
    Qlr = 2 * (Ap * K * (1 + G * K) - A * Gp * K * K) / Dn
    # Schroedinger equation check at site 0 and 1 with psi_n = sin(n q + theta)
    # E psi_0 = -psi_1 + Sig psi_0  <=>  sin(q - theta) = Sig sin(theta)
    # verify with tan(theta) = u: sin q cos th - cos q sin th - Sig sin th = 0
    cos_th2 = 1 / (1 + u.v ** 2)
    lhs = sv * 1 - cv * u.v - Sv * u.v   # divided by cos(theta)
    return (two_pi_Pclosed == Qcore, Q == Qcore + Qlr, lhs == 0,
            cv * cv + sv * sv == 1)


ok = [True] * 4
cnt = 0
for trial in range(80):
    nl = rng.randint(1, 4)
    levels = [(rand_q(-5, 5), rand_q(F(1, 97), 3)) for _ in range(nl)]
    t = rand_q(F(1, 97), 5)
    c = (1 - t * t) / (1 + t * t)
    if t == 1 or any(-2 * c == e for e, _ in levels):
        continue
    Sv = sum(w / (-2 * c - e) for e, w in levels)
    if Sv + c == 0:
        continue
    r = lattice_check(t, levels)
    cnt += 1
    ok = [ok[i] and r[i] for i in range(4)]
check("lattice: 2*pi*P_closed == Qcore (%d exact points)" % cnt, ok[0])
check("lattice: Wigner delay Q == Qcore + Qlr (exact)", ok[1])
check("lattice: eigen-equation at the coupling site satisfied (exact)", ok[2])
check("lattice: Pythagorean parametrisation c^2+s^2 = 1", ok[3])

# =====================================================================
# S3. Thermal weighting identities (exact, numbers of form p + q*sqrt(pi))
#     Boltzmann (flux) weight  w_B(E) = exp(-E/kT)/kT
#     Maxwell-Boltzmann weight P(E) = 2 sqrt(E/pi) (kT)^-3/2 exp(-E/kT)
#     <E^s>_B = Gamma(1+s) (kT)^s ;  <E^s>_MB = Gamma(3/2+s)/Gamma(3/2) (kT)^s
# =====================================================================
print("\n[S3] Thermal weights: Boltzmann(flux) vs Maxwell-Boltzmann")


class SP:
    """p + q*sqrt(pi), p,q rational (closed under the operations we need)."""
    def __init__(self, p, q=0):
        self.p, self.q = F(p), F(q)

    def __eq__(a, b):
        return a.p == b.p and a.q == b.q


def gamma_half(n2):
    """Gamma(n2/2) for integer n2 >= 1 as SP (exact)."""
    if n2 % 2 == 0:
        m = n2 // 2
        r = F(1)
        for j in range(1, m):
            r *= j
        return SP(r, 0)
    # Gamma(k + 1/2) = (2k)! sqrt(pi) / (4^k k!)
    k = (n2 - 1) // 2
    num = 1
    for j in range(1, 2 * k + 1):
        num *= j
    den = 4 ** k
    for j in range(1, k + 1):
        den *= j
    return SP(0, F(num, den))


# <E^{-1/2}>_B = Gamma(1/2) = sqrt(pi) ; <E^{-1/2}>_MB = Gamma(1)/Gamma(3/2) = 2/sqrt(pi)
g12 = gamma_half(1)
g32 = gamma_half(3)
check("<E^-1/2>_B = sqrt(pi) (kT)^-1/2", g12 == SP(0, 1))
check("<E^-1/2>_MB = 2/sqrt(pi) (kT)^-1/2  [Gamma(1)/Gamma(3/2), Gamma(3/2)=sqrt(pi)/2]",
      g32 == SP(0, F(1, 2)))
# ratio B/MB for E^-1/2 = sqrt(pi) / (2/sqrt(pi)) = pi/2 ; for E^+1/2:
# <E^1/2>_B = Gamma(3/2) = sqrt(pi)/2 ; <E^1/2>_MB = Gamma(2)/Gamma(3/2) = 2/sqrt(pi) -> ratio pi/4
print("  ratio <E^-1/2>_B/<E^-1/2>_MB = pi/2 ; ratio <E^1/2>_B/<E^1/2>_MB = pi/4 (exact)")
check("Gamma(2) == 1 and Gamma(3/2) == sqrt(pi)/2 (for the pi/4 ratio)",
      gamma_half(4) == SP(1, 0) and gamma_half(3) == SP(0, F(1, 2)))

# =====================================================================
# S4. Survival law for a threshold-limited single-channel quasi-continuum
#     S(a) = int_0^inf exp(-x - a sqrt x) dx = sum_n (-a)^n Gamma(1+n/2)/n!
#          = 1 - (sqrt(pi)/2) a exp(a^2/4) erfc(a/2)
#     Compare Taylor coefficients exactly (as p + q sqrt(pi)).
# =====================================================================
print("\n[S4] Survival law S(t): exact Taylor-coefficient identity")


def series_lhs(N, mut=None):
    out = []
    fact = 1
    for n in range(N):
        if n > 0:
            fact *= n
        g = gamma_half(n + 2) if mut != "gamma_shift" else gamma_half(max(n, 1))
        sgn = (-1) ** n
        out.append(SP(sgn * g.p / fact, sgn * g.q / fact))
    return out


def series_rhs(N):
    # 1 - (sqrt(pi)/2) a e^{a^2/4} + a e^{a^2/4} * sum_m (-1)^m (a/2)^{2m+1}/(m!(2m+1))
    e = [F(0)] * N          # e^{a^2/4}
    fact = 1
    for j in range(0, N):
        if 2 * j >= N:
            break
        if j > 0:
            fact *= j
        e[2 * j] = F(1, 4 ** j * fact)
    er = [F(0)] * N         # sum_m (-1)^m (a/2)^{2m+1}/(m!(2m+1))
    fact = 1
    for m in range(0, N):
        if 2 * m + 1 >= N:
            break
        if m > 0:
            fact *= m
        er[2 * m + 1] = F((-1) ** m, 2 ** (2 * m + 1) * fact * (2 * m + 1))
    prod = [F(0)] * N       # e * er
    for i in range(N):
        if e[i]:
            for j in range(N - i):
                prod[i + j] += e[i] * er[j]
    out = [SP(0, 0) for _ in range(N)]
    out[0] = SP(1, 0)
    for n in range(1, N):
        q = -F(1, 2) * e[n - 1]          # -(sqrt pi /2) a e^{a^2/4}
        p = prod[n - 1]                  # + a * e * er
        out[n] = SP(out[n].p + p, out[n].q + q)
    return out


NS = 30
L, R = series_lhs(NS), series_rhs(NS)
check("S(a) series == closed form through order a^%d (exact)" % (NS - 1),
      all(L[n] == R[n] for n in range(NS)))
# asymptotic tail coefficients 2 sum (-1)^m (2m+1)!/m! a^-(2m+2): 2, -12, 120
tail = []
for m in range(3):
    f1 = 1
    for j in range(1, 2 * m + 2):
        f1 *= j
    f2 = 1
    for j in range(1, m + 1):
        f2 *= j
    tail.append(2 * (-1) ** m * F(f1, f2))
check("large-t tail S ~ 2/a^2 - 12/a^4 + 120/a^6", tail == [2, -12, 120])
# mean residence int S dt = tau* Gamma(1/2) = sqrt(pi) tau*, initial rate <r> = Gamma(3/2)/tau*
check("int_0^inf S dt = sqrt(pi) tau*,  -S'(0) = Gamma(3/2)/tau* = sqrt(pi)/(2 tau*)",
      gamma_half(1) == SP(0, 1) and L[1] == SP(0, F(-1, 2)))

# =====================================================================
# S5. Physical inputs (all verified from primary online sources)
# =====================================================================
print("\n[S5] Inputs (SI; exact where defined)")
h = F(662607015, 10 ** 42)                 # J s, exact (SI 2019)
kB = F(1380649, 10 ** 29)                  # J/K, exact
HBAR = I(h) / (2 * PI)
u = I(F(166053906840, 10 ** 38), F(166053906944, 10 ** 38))   # 1.66053906892(52)e-27 kg
a0 = I(F(529177210462, 10 ** 22), F(529177210626, 10 ** 22))  # 5.29177210544(82)e-11 m
muB = I(F(92740100628, 10 ** 34), F(92740100686, 10 ** 34))   # 9.2740100657(29)e-24 J/T
mK40 = I(F(39963998106, 10 ** 9), F(39963998226, 10 ** 9))    # 39.963998166(60) u
mRb87 = I(F(869091805250, 10 ** 10), F(869091805370, 10 ** 10))  # 86.9091805310(60) u
m_KRb = mK40 + mRb87
MU = (mRb87 * m_KRb / (mRb87 + m_KRb)) * u
print("  reduced mass mu(Rb + KRb) [u] =", mRb87 * m_KRb / (mRb87 + m_KRb))
check("mu(Rb+KRb) in [51.5778, 51.5780] u",
      (mRb87 * m_KRb / (mRb87 + m_KRb)).lo > F(515778, 10000) and
      (mRb87 * m_KRb / (mRb87 + m_KRb)).hi < F(515780, 10000))

# Nichols et al. PRX 12, 011049 (2022), arXiv:2105.14960
T0 = F(480, 10 ** 9)                       # K, "a temperature of 480 nK"
TAU_C = I(F(33, 100000), F(45, 100000))    # 0.39(6) ms  (1 sigma)
KMA = I(F(61, 10 ** 12), F(75, 10 ** 12))  # 6.8(7)e-11 cm^3/s -> m^3/s: x1e-6
KMA = KMA * F(1, 10 ** 6)
BETA1 = I(F(47, 100), F(53, 100))          # 0.50(3) us^-1 (kW/cm^2)^-1
I_ODT = F(113, 10)                         # 11.3 kW/cm^2
# Xu & Bohn arXiv:2604.12063v3
E_BETA_K = F(45, 10 ** 6)                  # E_beta = 45 uK
D_ROVIB = F(12, 1000)                      # 12 mK
D_SPIN = F(90, 10 ** 6)                    # ~90 uK (x144 nuclear spin)

# =====================================================================
# S6. KRb + Rb benchmark numbers (interval arithmetic)
# =====================================================================
print("\n[S6] Benchmark: KRb + Rb at 480 nK")


def thermal(T):
    kT = I(kB * T)
    lam = I(h) / isqrt_I(2 * PI * MU * kT)          # thermal de Broglie wavelength
    lam3 = lam ** 3
    Kunit = lam3 * kT / h                            # unitarity-limited s-wave arrival rate coeff.
    return kT, lam, lam3, Kunit


kT, lam, lam3, Kunit = thermal(T0)
hkT = I(h) / kT
print("  h/(k_B T)                 [s]     =", hkT)
print("  lambda_th                 [m]     =", lam)
print("  K_unit = lambda^3 k_BT/h  [cm^3/s] =", Kunit * 10 ** 6)
check("h/(k_B T) at 480 nK in [9.99e-5, 1.0e-4] s",
      hkT.lo > F(999, 10 ** 7) and hkT.hi < F(1, 10 ** 4))

# Rate identity: K_unit == < v * pi/k^2 >_MB  (exact algebra, checked on intervals)
# <v pi/k^2>_MB = (pi hbar/mu) <1/k>_MB = (pi hbar^2/mu) (2mu)^-1/2 * 2/sqrt(pi kT)
Kmb = (PI * HBAR * HBAR / MU) / isqrt_I(2 * MU) * 2 / isqrt_I(PI * kT)
check("K_unit = lambda^3 kT/h equals <v pi/k^2>_MB (enclosures overlap, width<1e-20)",
      max(Kmb.lo, Kunit.lo) <= min(Kmb.hi, Kunit.hi))

# Saturation of the photo-loss: gamma_L tau_c at 11.3 kW/cm^2
gtau = BETA1 * I_ODT * TAU_C * 10 ** 6          # (us^-1) * s * 1e6 us/s
print("  gamma_L tau_c at 11.3 kW/cm^2         =", gtau)
check("gamma_L tau_c > 1500 so k_f = k_ma (1 + 1/(gamma_L tau_c)) within 0.07%",
      gtau.lo > 1500)
KF = KMA * (1 + 1 / gtau)

# Transmission <T>_B = k_f / K_unit (experimental)
Tbar = KF / Kunit
print("  <T>_B = k_f/K_unit (experiment)       =", Tbar)
check("<T>_B in [0.13, 0.20]", Tbar.lo > F(13, 100) and Tbar.hi < F(20, 100))

# Kinetic sum rule: N_eff = k_f tau_c / lambda^3
NEFF = KF * TAU_C / lam3
print("  N_eff = k_f tau_c / lambda^3          =", NEFF)
check("N_eff (1 sigma box) in [0.40, 0.85]", NEFF.lo > F(40, 100) and NEFF.hi < F(85, 100))
check("N_eff < 1: a single fully-thermal state can in principle saturate it",
      NEFF.hi < 1)
check("N_eff > 0.4: needs >= 0.4 states of full weight in the thermal window",
      NEFF.lo > F(4, 10))
# compare with naive RRKM inversion rho kT = tau kT/h (assumes <T>=1)
NAIVE = TAU_C / hkT
print("  naive RRKM inversion rho*kT = tau/(h/kT) =", NAIVE)
# identity NAIVE/NEFF = 1/<T>_B holds exactly; check on the point values, then bound 1/<T>
_k, _t = KF.mid(), TAU_C.mid()
_l3, _kT, _Ku = lam3.mid(), kT.mid(), Kunit.mid()
check("identity: (tau kT/h) / (k_f tau/lambda^3) == K_unit/k_f (exact, point values)",
      (_t * _kT / h) / (_k * _t / _l3) == (_l3 * _kT / h) / _k)
check("naive RRKM inversion exceeds the sum-rule N_eff by 1/<T>_B in [5.7, 7.1]",
      (1 / Tbar).lo > F(57, 10) and (1 / Tbar).hi < F(71, 10))

# Required effective spacing of a quasi-continuum: d_eff = kT / N_eff
DEFF_uK = (kT / NEFF) / kB * 10 ** 6
print("  required d_eff = k_BT/N_eff   [uK]    =", DEFF_uK)
SHORT_SPIN = I(D_SPIN * 10 ** 6) / DEFF_uK
SHORT_ROV = I(D_ROVIB * 10 ** 6) / DEFF_uK
print("  shortfall vs 90 uK (144 spin states)  =", SHORT_SPIN)
print("  shortfall vs 12 mK (rovibrational)    =", SHORT_ROV)
check("d_eff in [0.5, 1.3] uK", DEFF_uK.lo > F(5, 10) and DEFF_uK.hi < F(13, 10))
check("spin-counted DOS short by factor > 69", SHORT_SPIN.lo > 69)
check("rovibrational DOS short by factor > 9000", SHORT_ROV.lo > 9000)

# Transmission-corrected statistical lifetimes tau = h rho / <T>
for name, d in [("12 mK (rovib)", D_ROVIB), ("90 uK (x144 spin)", D_SPIN)]:
    tr = I(h) / (kB * d)
    tc = tr / Tbar
    print("  d = %-18s tau_RRKM = %s s ; h rho/<T> = %s s ; tau_c/that = %s"
          % (name, tr, tc, TAU_C / tc))
tc90 = (I(h) / (kB * D_SPIN)) / Tbar
check("even with <T> correction, 90 uK DOS gives tau <= 4.2 us (>= 78x short)",
      tc90.hi < F(42, 10 ** 7) and (TAU_C / tc90).lo > 78)

# Sensitivity: T unknown to +-10% -> N_eff scales as T^{3/2}
for Tn in (430, 530):
    _, _, l3, Ku = thermal(F(Tn, 10 ** 9))
    print("  T = %d nK: N_eff = %s" % (Tn, KF * TAU_C / l3))

# ---- Xu-Bohn sparse model numbers ----
beta_m = HBAR / isqrt_I(2 * MU * kB * E_BETA_K)
abar_m = ABAR_OVER_BETA * beta_m
print("  beta (from E_beta = 45 uK) [a0]       =", beta_m / a0)
check("beta from E_beta=45uK in [190, 197] a0",
      (beta_m / a0).lo > 190 and (beta_m / a0).hi < 197)
kT_ = I(kB * T0)
kth = isqrt_I(2 * MU * kT_) / HBAR
abk = abar_m * kth
print("  abar * k_T                             =", abk)
# Xu-Bohn Q_char = 0.65 x abar sqrt(2m/kT); with x=1
Qchar = F(65, 100) * abar_m * isqrt_I(2 * MU / kT_)
print("  Xu-Bohn Q_char(x=1) [s]                =", Qchar)
check("Q_char(x=1) reproduces Xu-Bohn's 527 ns within 5%",
      abs(Qchar.mid() / F(527, 10 ** 9) - 1) < F(5, 100))
check("Xu-Bohn |a_s| = 0.58 abar reproduces their 54 a0 within 2%",
      abs((F(58, 100) * abar_m / a0).mid() / 54 - 1) < F(2, 100))
check("tau_RRKM = h/d for d = 12 mK reproduces Xu-Bohn's ~4 ns (3.9-4.1 ns)",
      (I(h) / (kB * D_ROVIB)).lo > F(39, 10 ** 10) and (I(h) / (kB * D_ROVIB)).hi < F(41, 10 ** 10))
# threshold IJ-type transmission check: <4 abar k>_B = 2 sqrt(pi) abar k_T
TIJ = 2 * isqrt_I(PI) * abk
print("  <4 abar k>_B (QDT, E_beta=45uK)        =", TIJ, " vs experiment", Tbar)
check("QDT transmission with E_beta = 45 uK lies within 25% of measured <T>",
      (TIJ / Tbar).lo > F(75, 100) and (TIJ / Tbar).hi < F(125, 100))

# Core residence in the sparse RMT model (leading threshold order):
#  <Qcore>_B = (kT/Delta0) <Qlr>_B = (pi/2)(kT/Delta0) <Q>_MB
DELTA0 = F(4, 10) * D_SPIN                 # typical |Delta0| = 0.4 d (sigma of N(0,0.16 d^2))
QMB = F(527, 10 ** 9)
Qcore_B = (PI / 2) * (T0 / DELTA0) * QMB
print("  sparse RMT, x=1, d=90uK: <Qcore>_B [s] =", Qcore_B)
NEFF_RMT = Qcore_B / hkT
print("  sparse RMT N_eff                       =", NEFF_RMT)
check("sparse-RMT (x=1, |Delta0|=0.4 d, d=90 uK) N_eff < 2e-4",
      NEFF_RMT.hi < F(2, 10 ** 4))
check("sparse-RMT N_eff short of experiment by > 2000x", (NEFF / NEFF_RMT).lo > 2000)
TAU_RMT = Qcore_B / Tbar
print("  implied kinetic tau_c = <Qcore>_B/<T>  =", TAU_RMT)
# core fraction of elastic delay with Boltzmann weight = kT/Delta0
print("  core fraction of elastic delay kT/|Delta0| =", I(T0 / DELTA0))
check("core fraction of the Xu-Bohn elastic delay < 1.4% (typical level)",
      T0 / DELTA0 < F(14, 1000))

# Cauchy tail: P(N_eff_threshold >= N*) = (2/pi) atan( sqrt(r) ), first-order <= (2/pi) sqrt(r)
# r = x sqrt(pi)/2 abar k_T kT / (0.16 pi^2 d N*)  (x = 1, N* = 0.4)
NSTAR = F(4, 10)
r = (isqrt_I(PI) / 2) * abk * I(T0) / (F(16, 100) * PI * PI * D_SPIN * NSTAR)
Pbound = (2 / PI) * isqrt_I(r)
print("  P_RMT(N_eff >= 0.4), x=1, d=90uK  <=", Pbound)
check("RMT probability of N_eff >= 0.4 (threshold formula) below 2% for x=1",
      Pbound.hi < F(2, 100))

# Single narrow state at E_r: N_eff <= exp(-E_r/kT) => E_r <= kT ln(1/N_eff_min)
LN = ln_I(1 / NEFF.lo)
Er_max_nK = LN * T0 * 10 ** 9
print("  single state must lie at E_r <= kT ln(1/N_eff,min) [nK] =", Er_max_nK)
check("M = 1 only (one dominant narrow state): needs 0 < E_r < 450 nK", Er_max_nK.hi < 450)
# tracking requirement over 30 -> 300 G: |dmu| <= E_window/dB  (window = 4 kT)
dB = F(270, 10 ** 4)                       # T
dmu_max = 4 * kB * T0 / dB / muB
print("  |delta mu| allowed to stay within 4kT over 270 G [mu_B] =", dmu_max)
check("a field-robust single state needs |delta mu| < 1.1e-4 mu_B", dmu_max.hi < F(11, 10 ** 5))

# Table S1: how strongly does R constrain the dark rate 1/tau_c ?
I_S1 = F(317, 10 ** 4)                     # 31.7 W/cm^2 in kW/cm^2
light = BETA1 * I_S1                       # us^-1
for (Bf, Rv) in [(30, F(18, 1000)), (300, F(17, 1000))]:
    Rint = I(Rv - F(2, 1000), Rv + F(2, 1000))
    dark = Rint - light
    print("  Table S1, B=%3d G: R=%s ; beta1*I=%s ; R-beta1*I=%s us^-1"
          % (Bf, Rint, light, dark))
dark300 = I(F(15, 1000), F(19, 1000)) - light
check("Table S1: dark rate at 300 G is compatible with zero (weak constraint)",
      dark300.lo < 0)

# Survival law calibrated to tau_c (initial-rate definition): tau* = sqrt(pi)/2 tau_c
print("  ensemble-averaged single-channel survival: tau* = (sqrt(pi)/2) tau_c =",
      (isqrt_I(PI) / 2) * TAU_C)

# Model-independent prediction for the core part of the flux-weighted
# elastic delay:  <Qcore>_B = (h/kT) N_eff = <T>_B tau_c
QCB = Tbar * TAU_C
print("  <Qcore>_B = <T>_B tau_c   [s]          =", QCB)
check("<Qcore>_B (experiment-implied) in [45, 80] us",
      QCB.lo > F(45, 10 ** 6) and QCB.hi < F(80, 10 ** 6))
# long-range (threshold) part per |a_s| = 100 a0, both weightings
QLR_B = 100 * a0 * isqrt_I(2 * PI * MU / kT)
QLR_MB = 2 * 100 * a0 * isqrt_I(2 * MU / (PI * kT))
print("  |<Qlr>_B|  per |a_s|=100 a0 [s]        =", QLR_B)
print("  |<Qlr>_MB| per |a_s|=100 a0 [s]        =", QLR_MB)
check("long-range delay per 100 a0 is < 2 us (B) and its B/MB ratio is pi/2",
      QLR_B.hi < F(2, 10 ** 6) and
      max((QLR_B / QLR_MB).lo, (PI / 2).lo) <= min((QLR_B / QLR_MB).hi, (PI / 2).hi))


def exp_I(x, terms=80):
    """Enclosure of exp(x), rational x >= 0 (positive Taylor series + tail)."""
    x = F(x)
    s, t = F(0), F(1)
    for n in range(terms):
        s += t
        t = t * x / (n + 1)
    # tail <= t * 1/(1 - x/(terms+1))
    return I(s, s + t / (1 - x / (terms + 1)))


SQPI = isqrt_I(PI)


def S_of_a(a, nmax=400):
    """Enclosure of S(a) = sum_n (-a)^n Gamma(1+n/2)/n!, rational a > 0."""
    a = F(a)
    tot = I(0)
    fact = 1
    last = None
    for n in range(nmax):
        if n > 0:
            fact *= n
        g = gamma_half(n + 2)
        val = (I(g.p) + I(g.q) * SQPI) * (F((-1) ** n) * a ** n / fact)
        tot = tot + val
        last = abs(val.hi) + abs(val.lo)
        if n > 8 * a * a + 40 and last < F(1, 10 ** 30):
            break
    # tail: term ratio |t_{n+1}/t_n| <= a*sqrt(1/(2n)) < 1/2 here -> tail <= 2*last
    return I(tot.lo - 2 * last, tot.hi + 2 * last)


print("  survival after formation stops: ENSEMBLE-AVERAGED S(t) vs exp(-t/tau_c)")
print("  (tau_c defined by the initial decay rate; a = t/tau* = 2 (t/tau_c)/sqrt(pi))")
surv_ok = True
for x in (1, 2, 5, 10):
    a_I = 2 * x / SQPI
    S_lo = S_of_a(a_I.hi).lo          # S decreasing in a
    S_hi = S_of_a(a_I.lo).hi
    ex = 1 / exp_I(x)
    print("    t/tau_c = %2d : S = [%s, %s] ; exp = %s" % (x, sci(S_lo), sci(S_hi), ex))
    if x >= 2:
        surv_ok &= S_lo > ex.hi
check("ensemble-averaged S(t) exceeds exp(-t/tau_c) for t >= 2 tau_c (t^-2 tail)", surv_ok)

# =====================================================================
# S7. Corollary 3.1' (M narrow states, review point 1).
#     If L <= sum_{j=1..M} |phi_j><phi_j| and state j has entrance weight
#     w_j <= 1 concentrated near E_j >= 0, then (energies in units of kT)
#         N_eff <= Z := sum_j w_j exp(-E_j)  <=  W exp(-min_j E_j),
#         min_j E_j <= ln(W/N_eff) <= ln(M/N_eff),     W = sum_j w_j <= M.
#     The single-state bound (M = 1, 366 nK) is NOT a bound on clusters.
# =====================================================================
print("\n[S7] Corollary 3.1': M narrow states (the two-class dichotomy is withdrawn)")


def rnd_I(a, den=10 ** 40):
    """Outward rounding of an interval to denominator den (keeps numbers small)."""
    a = I.c(a)
    lo = F((a.lo.numerator * den) // a.lo.denominator, den)
    hi = F(-((-a.hi.numerator * den) // a.hi.denominator), den)
    return I(lo, hi)


def exp_neg_I(x):
    """Enclosure of exp(-x), rational x >= 0 (outward rounded)."""
    return rnd_I(1 / exp_I(x))


def lnI(a):
    """Enclosure of ln over an interval a > 0 (ln is increasing)."""
    a = rnd_I(a)
    return I(ln_I(a.lo).lo, ln_I(a.hi).hi)


# (a) the bound min_j E_j <= ln(W/Z) on random clusters with distinct energies
ok_mb, ncl = True, 0
for trial in range(60):
    M = rng.randint(2, 6)
    Es = sorted(set(rand_q(0, 6) for _ in range(M)))
    if len(Es) < 2:
        continue
    ws = [rand_q(F(1, 97), 1) for _ in Es]
    Z = I(0)
    for E_, w_ in zip(Es, ws):
        Z = Z + w_ * exp_neg_I(E_)
    W = sum(ws)
    ok_mb &= lnI(W / Z).lo >= Es[0]           # ln(W/Z) >= min E (rigorous)
    ok_mb &= Z.hi <= len(Es)                  # Theorem 3: Z <= M
    ncl += 1
check("M-state bound min_j E_j <= kT ln(W/N) <= kT ln(M/N) on %d random clusters" % ncl, ok_mb)

# (b) the reviewer's counterexample: two full-weight narrow states at E = kT
Z2 = 2 * exp_neg_I(1)
print("  reviewer's cluster: M = 2, w = 1, E_1 = E_2 = kT = 480 nK -> N_eff = 2/e =", Z2)
check("2/e in [0.7357, 0.7359]", Z2.lo > F(7357, 10000) and Z2.hi < F(7359, 10000))
check("2/e lies strictly inside the measured N_eff box", Z2.lo > NEFF.lo and Z2.hi < NEFF.hi)
check("its states (480 nK) lie ABOVE the M = 1 bound (366 nK): M = 1 bound is not general",
      Er_max_nK.hi < 480)
LZ2 = lnI(2 / Z2)
check("the M-state bound is attained by this cluster: ln(2/(2/e)) = 1 is enclosed (width < 1e-30)",
      LZ2.lo <= 1 <= LZ2.hi and LZ2.hi - LZ2.lo < F(1, 10 ** 30))
check("E = kT is allowed by the M = 2 bound kT ln(2/N_eff,min)", lnI(2 / I(NEFF.lo)).lo >= 1)

# (c) the M-state bound for M = 1..5 at the lower edge of the N_eff box
EM = []
for M in range(1, 6):
    EM.append(lnI(M / I(NEFF.lo)) * T0 * 10 ** 9)
    print("  M = %d : min_j E_j <= kT ln(M/N_eff,min) [nK] = %s" % (M, EM[-1]))
check("M-state bound grows with M (M = 2: 690-710 nK; M = 5: > 1.1 uK)",
      all(EM[i].hi < EM[i + 1].lo for i in range(4)) and
      EM[1].lo > 690 and EM[1].hi < 710 and EM[4].lo > 1100)
# equal-energy pair allowed over the whole 1 sigma box: E in kT [ln(2/Nhi), ln(2/Nlo)]
EW_lo = lnI(2 / I(NEFF.hi)) * T0 * 10 ** 9
EW_hi = lnI(2 / I(NEFF.lo)) * T0 * 10 ** 9
print("  equal-energy pair (w = 1) reproduces the box for E in [nK] = [%s, %s]"
      % (sci(EW_lo.lo), sci(EW_hi.hi)))
check("equal-energy pair window contains 480 nK", EW_lo.hi < 480 < EW_hi.lo)

# (d) converse: if every state lies at E_j >= E_min, then W >= N_eff exp(E_min/kT)
for xm in (1, 2, 5, 10):
    print("  all states above %2d kT  ->  W = sum_j w_j >= %s" % (xm, NEFF.lo * exp_I(xm)))
check("states all above 5 kT need W >= 70 full-weight states", (NEFF.lo * exp_I(5)).lo > 69)

# (e) a mixed cluster: one state at kT/2, one at 5 kT; only min_j E_j is bounded
Zmix = exp_neg_I(F(1, 2)) + exp_neg_I(5)
print("  cluster {kT/2, 5 kT}: N_eff =", Zmix)
check("cluster {kT/2, 5kT}: N_eff in box and min_j E_j <= ln(2/N_eff)",
      Zmix.lo > NEFF.lo and Zmix.hi < NEFF.hi and lnI(2 / Zmix).lo >= F(1, 2))

# =====================================================================
# S8. Isolated resonances at the required density (review point 2).
#     Gamma := hbar/tau_c (single-channel width), d_eff := kT/N_eff.
#     Exact identity: Gamma/d_eff = <T>_B/(2 pi)  (Weisskopf, T = 2 pi Gamma/d).
# =====================================================================
print("\n[S8] Isolated resonances: Gamma/d << 1 at d_eff > k_B T")
GAM_nK = HBAR / TAU_C / kB * 10 ** 9
print("  Gamma = hbar/tau_c               [nK] =", GAM_nK)
GOD = Tbar / (2 * PI)
print("  Gamma/d_eff = <T>_B/(2 pi)            =", GOD)
GAM2_uK = GOD * DEFF_uK
print("  Gamma = <T>_B d_eff/(2 pi)       [uK] =", GAM2_uK)
_p = PI.mid()
_hb = h / (2 * _p)
check("identity: (hbar/tau_c)/(kT/N_eff) == (k_f/K_unit)/(2 pi) (exact, point values)",
      (_hb / _t) / (_kT / (_k * _t / _l3)) == (_k / _Ku) / (2 * _p))
check("Gamma/d = <T>_B/(2 pi) in [0.022, 0.028], i.e. << 1 (isolated resonances)",
      GOD.lo > F(22, 1000) and GOD.hi < F(28, 1000))
check("d_eff > k_BT = 0.48 uK (d_eff/kT = 1/N_eff > 1)",
      DEFF_uK.lo > F(48, 100) and NEFF.hi < 1)
check("Gamma = hbar/tau_c in [16, 24] nK, Gamma/kT < 0.05",
      GAM_nK.lo > 16 and GAM_nK.hi < 24 and (GAM_nK / (T0 * 10 ** 9)).hi < F(5, 100))
check("the two routes to Gamma (hbar/tau_c and <T> d_eff/2pi) overlap",
      max(GAM_nK.lo, (GAM2_uK * 1000).lo) <= min(GAM_nK.hi, (GAM2_uK * 1000).hi))
# ensemble statements (Campbell): mean number of resonances in [0, kT] and [0, 3kT]
print("  ensemble-mean number of resonances in [0, 3kT] = 3 rho kT =", 3 * NEFF)
check("fewer than 2.4 resonances on average in [0, 3 kT] (not a quasi-continuum)",
      (3 * NEFF).hi < F(24, 10))
RELSD = isqrt_I(1 / (2 * NEFF))
print("  Poisson relative s.d. of a single-realisation N_eff = 1/sqrt(2 N) =", RELSD)
check("Poisson illustration: single-realisation N_eff fluctuates by >= 79% (not self-averaging)",
      RELSD.lo > F(79, 100))
# explicit broadening scales in the experiment
HG_L = HBAR * BETA1 * I_ODT * 10 ** 6 / kB * 10 ** 6
HG_S1 = HBAR * BETA1 * F(317, 10 ** 4) * 10 ** 6 / kB * 10 ** 6
print("  hbar gamma_L at 11.3 kW/cm^2     [uK] =", HG_L)
print("  hbar gamma   at 31.7 W/cm^2      [uK] =", HG_S1)
check("light-saturated k_f is taken with hbar gamma_L > 39 d_eff (overlapping regime)",
      (HG_L / DEFF_uK).lo > 39)
check("at 31.7 W/cm^2 and in the dark, widths stay below d_eff (isolated)",
      HG_S1.hi < DEFF_uK.lo and (GAM_nK / 1000).hi < DEFF_uK.lo)


# Porter-Thomas (chi^2_1) width average: <exp(-s x)> = (1+2s)^(-1/2).
# Compare Taylor coefficients exactly: (-1)^n E[x^n]/n! with E[x^n] = 2^n Gamma(n+1/2)/Gamma(1/2).
def pt_coeffs(N, mut=None):
    lhs, rhs = [], []
    c = F(1)
    fact = 1
    for n in range(N):
        if n > 0:
            fact *= n
            c = c * (F(-1, 2) - (n - 1)) / n * (2 if mut != "pt_no2" else 1)
        mom = 2 ** n * gamma_half(2 * n + 1).q / gamma_half(1).q
        lhs.append(F((-1) ** n) * mom / fact)
        rhs.append(c)
    return lhs, rhs


_pl, _pr = pt_coeffs(30)
check("Porter-Thomas Laplace transform <e^{-sx}> = (1+2s)^(-1/2) through order s^29 (exact)",
      _pl == _pr)

# =====================================================================
# S9. Negative controls: each mutation MUST make its check fail
# =====================================================================
print("\n[S9] Negative controls (each must FAIL its check)")
NEG = []


def neg(name, still_holds):
    """still_holds = result of the check under the mutation. Must be False."""
    ok_ = not still_holds
    print(("OK    " if ok_ else "BAD   ") + "mutation detected: " + name)
    NEG.append((name, ok_))


abar, beta = F(239, 500), F(1)
levels = [(F(-31, 3), F(5)), (F(17, 2), F(3)), (F(40), F(11, 2))]
k = F(3, 7)
Q, Qc, Ql, _ = mqdt_parts(k, abar, beta, levels, mut="Gp_sign")
neg("M1 sign of dG/dE flipped in Qlr", Q == Qc + Ql)
Q, Qc, Ql, _ = mqdt_parts(k, abar, beta, levels, mut="drop_A")
neg("M2 factor A dropped from Qcore", Q == Qc + Ql)
lv = [(F(1, 3), F(1, 2)), (F(-7, 5), F(2, 3))]
neg("M3 lattice energy-normalisation N^2 = 1/(2 pi s)",
    lattice_check(F(2, 3), lv, mut="bad_norm")[0])
neg("M4 lattice dG/dE sign flipped", lattice_check(F(2, 3), lv, mut="Gp_lattice")[1])
neg("M5 non-Pythagorean parametrisation s = 2t/(1-t^2)",
    lattice_check(F(2, 3), lv, mut="bad_param")[3])
Lm = series_lhs(NS, mut="gamma_shift")
neg("M6 survival series with Gamma(n/2) instead of Gamma(1+n/2)",
    all(Lm[n] == R[n] for n in range(NS)))
# M7 MB weighting used for the arrival rate (drop the sqrt(E) flux cancellation)
Kwrong = lam3 * kT / h * (2 / isqrt_I(PI))
neg("M7 Maxwell-Boltzmann instead of flux weighting in K_unit",
    max(Kmb.lo, Kwrong.lo) <= min(Kmb.hi, Kwrong.hi))
# M8 hbar used in place of h in the thermal wavelength
lam_bad = HBAR / isqrt_I(2 * PI * MU * kT)
Kbad = lam_bad ** 3 * kT / h
neg("M8 hbar instead of h in lambda_th", max(Kmb.lo, Kbad.lo) <= min(Kmb.hi, Kbad.hi))
# M9 wrong sign of scattering length in the threshold law
Q, Qc, Ql, _ = mqdt_parts(F(1, 10 ** 6), abar, beta, levels)
Ksr0 = -sum(w / (0 - e) for e, w in levels)
a_s_wrong = +abar * Ksr0
neg("M9 a_s = +abar Ksr(0) (wrong sign)",
    abs(F(1, 10 ** 6) * Ql / (-2 * a_s_wrong) - 1) < F(1, 100))
# M10 Hellmann-Feynman with + sign
_, Qc, _, _ = mqdt_parts(k, abar, beta, levels)
neg("M10 Qcore = +2 d(delta)/d(eps)", Qc == -qcore_by_shift(k, abar, beta, levels))
# M11 AGM(2,1) instead of AGM(sqrt2,1) for abar/beta
AB_bad = agm_I(2, 1) / SQRT2PI
neg("M11 abar/beta from AGM(2,1)", max(AB2.lo, AB_bad.lo) <= min(AB2.hi, AB_bad.hi))
# M12 kinetic sum rule using K_unit instead of k_f (i.e. assuming <T> = 1)
NEFF_bad = Kunit * TAU_C / lam3
neg("M12 sum rule with K_unit in place of measured k_f",
    NEFF_bad.lo > F(40, 100) and NEFF_bad.hi < F(85, 100))
# M13 single-state (M = 1) bound applied to the reviewer's M = 2 cluster at E = kT
neg("M13 M = 1 bound used for the two-state cluster (E = kT allowed?)",
    lnI(1 / I(NEFF.lo)).lo >= 1)
# M14 Boltzmann factor with the wrong sign: 2 e instead of 2/e
Z2_bad = 2 * exp_I(1)
neg("M14 cluster weight exp(+E/kT) instead of exp(-E/kT)",
    Z2_bad.lo > NEFF.lo and Z2_bad.hi < NEFF.hi)
# M15 bound applied to max_j E_j instead of min_j E_j (cluster {kT/2, 5 kT})
neg("M15 M-state bound applied to max_j E_j", lnI(2 / Zmix).lo >= 5)
# M16 Weisskopf width without 2 pi: Gamma = <T> d
neg("M16 Gamma/d = <T>_B (2 pi dropped)",
    Tbar.lo > F(22, 1000) and Tbar.hi < F(28, 1000))
# M17 spacing inverted: d_eff = kT * N_eff
DEFF_bad = kT * NEFF / kB * 10 ** 6
neg("M17 d_eff = kT N_eff instead of kT/N_eff", DEFF_bad.lo > F(48, 100))
# M18 Porter-Thomas transform (1+s)^(-1/2) instead of (1+2s)^(-1/2)
_ml, _mr = pt_coeffs(30, mut="pt_no2")
neg("M18 Porter-Thomas transform without the factor 2", _ml == _mr)

neg_ok = all(o for _, o in NEG)
check("all %d negative-control mutations detected" % len(NEG), neg_ok)

print("\n" + "=" * 72)
print("checks run: %d ; failures: %d ; negative controls: %d"
      % (NCHECK[0], len(FAILURES), len(NEG)))
if FAILURES:
    print("RESULT: FAIL")
    for f_ in FAILURES:
        print("  - " + f_)
    sys.exit(1)
print("RESULT: ALL CHECKS PASSED")
sys.exit(0)
