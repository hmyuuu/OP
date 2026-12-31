#!/usr/bin/env python3
"""verify_all.py -- PC-3999 (PC-003999) partial result verifier.

Standalone, zero-network, single-threaded, Python-stdlib only.
All checks use exact rational / Gaussian-rational arithmetic (fractions.Fraction)
or rigorous interval arithmetic with Fraction endpoints and outward rounding.
No floating point is used in any decision.  Floats appear only in printed
decimal summaries, which are derived from certified interval endpoints.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
Exit code 0 iff every positive check passes AND every negative-control
mutation is detected (fails).
"""
import sys
from fractions import Fraction as Q
from math import isqrt, floor, ceil

PREC = 120               # outward-rounding grid 2**-PREC
SCALE = 1 << PREC

FAILURES = []
NPASS = [0]


def check(name, cond):
    if cond:
        NPASS[0] += 1
        print("PASS  " + name)
    else:
        FAILURES.append(name)
        print("FAIL  " + name)


# ----------------------------------------------------------------------------
# 1. Interval arithmetic with Fraction endpoints
# ----------------------------------------------------------------------------
def _dn(x):
    return Q(floor(x * SCALE), SCALE)


def _up(x):
    return Q(ceil(x * SCALE), SCALE)


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None, exact=False):
        lo = Q(lo)
        hi = lo if hi is None else Q(hi)
        assert lo <= hi
        if exact:
            self.lo, self.hi = lo, hi
        else:
            self.lo, self.hi = _dn(lo), _up(hi)

    @staticmethod
    def c(x):
        return x if isinstance(x, I) else I(x, x, exact=True)

    def __add__(a, b):
        b = I.c(b)
        return I(a.lo + b.lo, a.hi + b.hi)
    __radd__ = __add__

    def __neg__(a):
        return I(-a.hi, -a.lo, exact=True)

    def __sub__(a, b):
        return a + (-I.c(b))

    def __rsub__(a, b):
        return I.c(b) - a

    def __mul__(a, b):
        b = I.c(b)
        p = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
        return I(min(p), max(p))
    __rmul__ = __mul__

    def inv(a):
        assert a.lo > 0 or a.hi < 0, "division by interval containing 0"
        return I(1 / a.hi, 1 / a.lo)

    def __truediv__(a, b):
        return a * I.c(b).inv()

    def __rtruediv__(a, b):
        return I.c(b) * a.inv()

    def sq(a):
        if a.lo >= 0:
            return I(a.lo * a.lo, a.hi * a.hi)
        if a.hi <= 0:
            return I(a.hi * a.hi, a.lo * a.lo)
        return I(0, max(a.lo * a.lo, a.hi * a.hi))

    def mid(a):
        return (a.lo + a.hi) / 2

    def rad(a):
        return (a.hi - a.lo) / 2

    def __repr__(a):
        return "[%.12g, %.12g]" % (float(a.lo), float(a.hi))


def lt(a, b):      # certified a < b
    return I.c(a).hi < I.c(b).lo


def le(a, b):      # certified a <= b
    return I.c(a).hi <= I.c(b).lo


def atan_small(x, eps=Q(1, 1 << 130)):
    """atan(x) for rational 0 < x <= 1/2, alternating series enclosure."""
    x = Q(x)
    s = Q(0)
    k = 0
    p = x
    x2 = x * x
    while True:
        term = p / (2 * k + 1)
        s_next = s + term if k % 2 == 0 else s - term
        if term < eps:
            lo, hi = min(s, s_next), max(s, s_next)
            return I(lo, hi)
        s = s_next
        p *= x2
        k += 1


PI = 16 * atan_small(Q(1, 5)) - 4 * atan_small(Q(1, 239))   # Machin


def ln2():
    s = Q(0)
    n = 1
    while True:
        s += Q(1, n * (1 << n))
        tail = Q(1, (n + 1) * (1 << n))
        if tail < Q(1, 1 << 130):
            return I(s, s + tail)
        n += 1


LN2 = ln2()


def exp_rat(x):
    """exp(x) for rational x: Taylor on x/2^r with remainder, then squaring."""
    x = Q(x)
    r = 0
    while abs(x) / (1 << r) > Q(1, 2):
        r += 1
    y = x / (1 << r)
    s = Q(0)
    t = Q(1)
    n = 0
    while True:
        s += t
        n += 1
        t = t * y / n
        if abs(t) < Q(1, 1 << 140):
            rem = 2 * abs(t)               # |y|<=1/2: tail <= 2|next term|
            e = I(s - rem, s + rem)
            break
    for _ in range(r):
        e = e.sq()
    return e


def exp_I(a):
    a = I.c(a)
    return I(exp_rat(a.lo).lo, exp_rat(a.hi).hi, exact=True)


def _sincos_rat(x):
    x = Q(x)
    ax = abs(x)
    s = Q(0)
    c = Q(0)
    t = Q(1)             # x^n / n!
    n = 0
    while True:
        if n % 4 == 0:
            c += t
        elif n % 4 == 1:
            s += t
        elif n % 4 == 2:
            c -= t
        else:
            s -= t
        n += 1
        t = t * x / n
        if n > ax + 2 and abs(t) < Q(1, 1 << 140):
            rem = abs(t)  # Lagrange remainder bound |x|^n/n! (|sin^(n)|<=1)
            return I(s - rem, s + rem), I(c - rem, c + rem)


def sin_I(a):
    a = I.c(a)
    m, r = a.mid(), a.rad()
    s, _ = _sincos_rat(m)
    out = I(s.lo - r, s.hi + r)
    return I(max(out.lo, Q(-1)), min(out.hi, Q(1)), exact=True)


def cos_I(a):
    a = I.c(a)
    m, r = a.mid(), a.rad()
    _, c = _sincos_rat(m)
    out = I(c.lo - r, c.hi + r)
    return I(max(out.lo, Q(-1)), min(out.hi, Q(1)), exact=True)


def sqrt_I(a):
    a = I.c(a)
    assert a.lo >= 0
    L = 4 * PREC
    lo_n = isqrt(floor(a.lo * (1 << L)))
    hi_n = isqrt(ceil(a.hi * (1 << L))) + 1
    return I(Q(lo_n, 1 << (L // 2)), Q(hi_n, 1 << (L // 2)))


# ----------------------------------------------------------------------------
# 2. Exact Gaussian-rational complex numbers and matrices
# ----------------------------------------------------------------------------
class C:
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re, self.im = Q(re), Q(im)

    @staticmethod
    def c(x):
        return x if isinstance(x, C) else C(x)

    def __add__(a, b):
        b = C.c(b)
        return C(a.re + b.re, a.im + b.im)
    __radd__ = __add__

    def __sub__(a, b):
        b = C.c(b)
        return C(a.re - b.re, a.im - b.im)

    def __rsub__(a, b):
        return C.c(b) - a

    def __neg__(a):
        return C(-a.re, -a.im)

    def __mul__(a, b):
        b = C.c(b)
        return C(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re)
    __rmul__ = __mul__

    def conj(a):
        return C(a.re, -a.im)

    def abs2(a):
        return a.re * a.re + a.im * a.im

    def inv(a):
        n = a.abs2()
        return C(a.re / n, -a.im / n)

    def __truediv__(a, b):
        return a * C.c(b).inv()

    def __pow__(a, n):
        if n < 0:
            return a.inv() ** (-n)
        r = C(1)
        b = a
        while n:
            if n & 1:
                r = r * b
            b = b * b
            n >>= 1
        return r

    def __eq__(a, b):
        b = C.c(b)
        return a.re == b.re and a.im == b.im

    def __hash__(a):
        return hash((a.re, a.im))


def zeros(n, m):
    return [[C(0) for _ in range(m)] for _ in range(n)]


def eye(n):
    M = zeros(n, n)
    for i in range(n):
        M[i][i] = C(1)
    return M


def mm(A, B):
    n, k, m = len(A), len(B), len(B[0])
    R = zeros(n, m)
    for i in range(n):
        Ai = A[i]
        Ri = R[i]
        for t in range(k):
            a = Ai[t]
            if a.re == 0 and a.im == 0:
                continue
            Bt = B[t]
            for j in range(m):
                Ri[j] = Ri[j] + a * Bt[j]
    return R


def dag(A):
    return [[A[j][i].conj() for j in range(len(A))] for i in range(len(A[0]))]


def madd(A, B, s=1):
    return [[A[i][j] + s * B[i][j] for j in range(len(A[0]))]
            for i in range(len(A))]


def minv(A):
    n = len(A)
    M = [row[:] + e[:] for row, e in zip(A, eye(n))]
    for col in range(n):
        piv = next(r for r in range(col, n) if not M[r][col] == C(0))
        M[col], M[piv] = M[piv], M[col]
        p = M[col][col].inv()
        M[col] = [x * p for x in M[col]]
        for r in range(n):
            if r != col and not M[r][col] == C(0):
                f = M[r][col]
                M[r] = [x - f * y for x, y in zip(M[r], M[col])]
    return [row[n:] for row in M]


def tr(A):
    s = C(0)
    for i in range(len(A)):
        s = s + A[i][i]
    return s


def meq(A, B):
    return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A[0])))


def purity_norm(R):
    """Tr(R^2)/(Tr R)^2 for Hermitian R, exact rational."""
    t = tr(R)
    t2 = tr(mm(R, R))
    assert t.im == 0 and t2.im == 0
    return t2.re / (t.re * t.re)


# ----------------------------------------------------------------------------
# Section A: Theorem 1 (causal-truncation identity) and Theorem 2 (Hadamard
# form) in an exactly solvable discrete emission-time model.
# ----------------------------------------------------------------------------
print("=" * 72)
print("PC-3999 verifier: transient ion-photoelectron entanglement from")
print("asymptotic photoelectron RDMs (flat-dipole, first-order model)")
print("=" * 72)
print("[A] Theorem 1 (rho_e(t) = P_t rho_inf P_t) and Theorem 2 (Hadamard form)")

NT = 6                                  # emission-time bins j = 0..NT-1
NA = 2                                  # electron angular/spin index nu
# ion levels: unit-modulus Gaussian rationals z_k = exp(-i eps_k * dt)
Z = [C(1), C(Q(3, 5), Q(4, 5)), C(Q(5, 13), Q(12, 13))]
NK = len(Z)
# real pulse envelope amplitudes f_j (rational) and intensities f_j^2
F_AMP = [Q(1, 2), Q(1), Q(2), Q(3, 2), Q(1), Q(1, 3)]
# dipole matrix elements d_{k,nu} (Gaussian rationals, generic)
DIP = [[C(1), C(Q(1, 2), Q(1, 3))],
       [C(Q(2, 3), Q(-1, 4)), C(Q(1, 5))],
       [C(Q(1, 7)), C(Q(3, 4), Q(1, 2))]]

# Cayley transform: exact rational unitary U = (1 - iH)(1 + iH)^-1
H = zeros(NT, NT)
for i in range(NT):
    H[i][i] = C(Q(i + 1, 3) - 1)
    for j in range(i + 1, NT):
        v = C(Q(((i * 7 + j * 3) % 5) - 2, 4), Q(((i + 2 * j) % 3) - 1, 5))
        H[i][j] = v
        H[j][i] = v.conj()
iH = [[C(0, 1) * x for x in row] for row in H]
U = mm(madd(eye(NT), iH, -1), minv(madd(eye(NT), iH, 1)))
check("A0 Cayley matrix U is exactly unitary", meq(mm(U, dag(U)), eye(NT)))


def joint_time(tcut):
    """Joint (ion k) x (electron nu, time-bin j) amplitudes, truncated j<=tcut."""
    psi = {}
    for k in range(NK):
        for nu in range(NA):
            col = []
            for j in range(NT):
                if j <= tcut:
                    col.append(DIP[k][nu] * F_AMP[j] * (Z[k] ** j))
                else:
                    col.append(C(0))
            psi[(k, nu)] = col
    return psi


def to_energy(col):
    return [sum((U[e][j] * col[j] for j in range(NT)), C(0)) for e in range(NT)]


def electron_rdm(psi_time, energy=True):
    """rho_e[(nu,e),(nu',e')] = sum_k psi_k(nu,e) conj(psi_k(nu',e'))."""
    dim = NA * NT
    R = zeros(dim, dim)
    for k in range(NK):
        vec = []
        for nu in range(NA):
            col = psi_time[(k, nu)]
            vec.extend(to_energy(col) if energy else col)
        for a in range(dim):
            if vec[a] == C(0):
                continue
            for b in range(dim):
                R[a][b] = R[a][b] + vec[a] * vec[b].conj()
    return R


def ion_rdm(psi_time):
    R = zeros(NK, NK)
    for k in range(NK):
        for l in range(NK):
            s = C(0)
            for nu in range(NA):
                a, b = psi_time[(k, nu)], psi_time[(l, nu)]
                for j in range(NT):
                    s = s + a[j] * b[j].conj()
            R[k][l] = s
    return R


RHO_INF = electron_rdm(joint_time(NT))
UD = dag(U)


def P_energy(tcut):
    Th = zeros(NT, NT)
    for j in range(NT):
        if j <= tcut:
            Th[j][j] = C(1)
    Pt = mm(mm(U, Th), UD)
    P = zeros(NA * NT, NA * NT)
    for nu in range(NA):
        for a in range(NT):
            for b in range(NT):
                P[nu * NT + a][nu * NT + b] = Pt[a][b]
    return P


Dm = [[sum((DIP[k][nu] * DIP[l][nu].conj() for nu in range(NA)), C(0))
       for l in range(NK)] for k in range(NK)]
TRD = sum((Dm[k][k].re for k in range(NK)), Q(0))


def G_matrix(tcut, w=None):
    w = [f * f for f in F_AMP] if w is None else w
    Ft = sum(w[j] for j in range(NT) if j <= tcut)
    return [[sum(((Z[k] * Z[l].conj()) ** j * w[j] for j in range(NT) if j <= tcut), C(0)) / Ft
             for l in range(NK)] for k in range(NK)]


def hadamard_purity(tcut, D=Dm):
    G = G_matrix(tcut)
    return sum((D[k][l].abs2() * G[k][l].abs2() for k in range(NK) for l in range(NK)), Q(0)) / (TRD * TRD)


ok1 = ok2 = ok3 = ok4 = True
purities = []
for tcut in range(NT):
    psi_t = joint_time(tcut)
    rho_t = electron_rdm(psi_t)
    P = P_energy(tcut)
    rec = mm(mm(P, RHO_INF), P)
    ok1 &= meq(rho_t, rec)
    p_e = purity_norm(rho_t)
    p_ion = purity_norm(ion_rdm(psi_t))
    p_had = hadamard_purity(tcut)
    ok2 &= (p_e == p_ion)
    ok3 &= (p_e == p_had)
    # Theorem 1(b): transient state == asymptotic state of truncated pulse,
    # i.e. time-domain RDM restricted to bins <= t
    rt = electron_rdm(psi_t, energy=False)
    full_t = electron_rdm(joint_time(NT), energy=False)
    ok4 &= all(rt[a][b] == (full_t[a][b] if (a % NT) <= tcut and (b % NT) <= tcut else C(0))
               for a in range(NA * NT) for b in range(NA * NT))
    purities.append(p_e)
check("A1 rho_e(t) == P_t rho_inf P_t exactly for all 6 truncation times", ok1)
check("A2 Tr rho_e(t)^2 == Tr rho_ion(t)^2 (Schmidt) exactly", ok2)
check("A3 purity == sum |Dhat_kl|^2 |G_kl(t)|^2 (Hadamard form) exactly", ok3)
check("A4 time-domain RDM at t == truncation of asymptotic time-domain RDM", ok4)
check("A5 at first bin purity equals static value sum|Dhat|^2 (|G|=1)",
      purities[0] == sum((Dm[k][l].abs2() for k in range(NK) for l in range(NK)), Q(0)) / TRD ** 2)

# Lemma M (mixtures / jitter): linearity of P_t . P_t
psi_shift = {}
for k in range(NK):
    for nu in range(NA):
        col = [C(0)] + [DIP[k][nu] * F_AMP[j] * (Z[k] ** (j + 1)) for j in range(NT - 1)]
        psi_shift[(k, nu)] = col           # same pulse delayed by one bin
okm = True
w1, w2 = Q(2, 3), Q(1, 3)


def scale(R, s):
    return [[x * s for x in row] for row in R]


RHO_INF_MIX = madd(scale(RHO_INF, w1), scale(electron_rdm(psi_shift), w2))
for tcut in range(NT):
    pa = joint_time(tcut)
    pb = {key: [v if j <= tcut else C(0) for j, v in enumerate(col)] for key, col in psi_shift.items()}
    rho_mix_t = madd(scale(electron_rdm(pa), w1), scale(electron_rdm(pb), w2))
    P = P_energy(tcut)
    okm &= meq(rho_mix_t, mm(mm(P, RHO_INF_MIX), P))
check("A6 Lemma M: truncation identity holds for a timing-jitter mixture", okm)

# ----------------------------------------------------------------------------
# Section B: exact identity 1-|G|^2 = 2 E sin^2(Delta(X-X')/2) (discrete),
# and the time-energy bound (Theorem 3) with certified angles.
# ----------------------------------------------------------------------------
print("[B] Theorem 2 identity and Theorem 3 (time-energy entanglement bound)")
W = [f * f for f in F_AMP]
okB = True
for k in range(NK):
    for l in range(NK):
        zz = Z[k] * Z[l].conj()
        for tcut in range(NT):
            Ft = sum(W[:tcut + 1])
            G = sum(((zz ** j) * W[j] for j in range(tcut + 1)), C(0)) / Ft
            rhs = sum((W[a] * W[b] * (1 - (zz ** (a - b)).re)
                       for a in range(tcut + 1) for b in range(tcut + 1)), Q(0)) / (Ft * Ft)
            okB &= (1 - G.abs2() == rhs)
check("B1 1-|G_kl(t)|^2 == E[1-cos(Delta_kl (X-X'))] exactly (all k,l,t)", okB)

# certified angles theta_k with z_k = exp(i theta_k):
#   atan(4/3) = pi/2 - 2 atan(1/3);  atan(12/5) = pi/2 - 2 atan(1/5)
TH = [I(0), PI / 2 - 2 * atan_small(Q(1, 3)), PI / 2 - 2 * atan_small(Q(1, 5))]
okang = all(le(abs(cos_I(TH[k]).lo - Z[k].re), Q(1, 10 ** 25)) and
            le(abs(sin_I(TH[k]).lo - Z[k].im), Q(1, 10 ** 25)) for k in range(NK))
check("B2 certified angles reproduce z_k = exp(i theta_k) to 1e-25", okang)

okU = okL = True
gaps = []
for tcut in range(NT):
    Ft = sum(W[:tcut + 1])
    mean = sum(W[j] * j for j in range(tcut + 1)) / Ft
    var = sum(W[j] * (j - mean) ** 2 for j in range(tcut + 1)) / Ft
    Lt = tcut                                   # support length of X
    G = G_matrix(tcut)
    dyn = sum((Dm[k][l].abs2() * (1 - G[k][l].abs2())
               for k in range(NK) for l in range(NK) if k != l), Q(0)) / TRD ** 2
    Ub = I(0)
    Lb = I(0)
    for k in range(NK):
        for l in range(NK):
            if k == l:
                continue
            d2 = (TH[k] - TH[l]).sq()
            wkl = Dm[k][l].abs2() / TRD ** 2
            Ub = Ub + wkl * d2 * var
            Lb = Lb + wkl * d2 * var * (1 - d2 * Q(Lt * Lt, 12))
    okU &= le(dyn, Ub)
    okL &= le(Lb, dyn)
    gaps.append((tcut, dyn, Ub))
    # also the coarser bound with branching ratios: 2 Var_p(eps) sigma^2
p = [Dm[k][k].re / TRD for k in range(NK)]
check("B3 S_L(t)-S_L^0 <= sigma_t^2 sum_{k!=l}|Dhat_kl|^2 Delta_kl^2 (all t)", okU)
check("B4 S_L(t)-S_L^0 >= same * (1 - Delta^2 L_t^2/12) (all t)", okL)
okV = True
for tcut, dyn, Ub in gaps:
    Ft = sum(W[:tcut + 1])
    mean = sum(W[j] * j for j in range(tcut + 1)) / Ft
    var = sum(W[j] * (j - mean) ** 2 for j in range(tcut + 1)) / Ft
    mu = sum((p[k] * TH[k] for k in range(NK)), I(0))
    vareps = sum(((TH[k] - mu).sq() * p[k] for k in range(NK)), I(0))
    okV &= le(dyn, 2 * vareps * var)
check("B5 coarse bound S_L(t)-S_L^0 <= 2 Var_p(eps) sigma_t^2 (all t)", okV)

# ----------------------------------------------------------------------------
# Section C: rectangular (flat-top) pulse -- closed form, non-monotone buildup
# ----------------------------------------------------------------------------
print("[C] Proposition 4: flat-top pulse, closed form and non-monotone buildup")


def one_minus_sinc2(x):          # x = Delta t / 2 (interval)
    x = I.c(x)
    return 1 - sin_I(x).sq() / x.sq()


x_pi = PI
val_pi = 1 - sin_I(x_pi).sq() / x_pi.sq()
check("C1 at Delta t = 2 pi: 1-|G|^2 = 1 up to 1e-30 (sin(pi)=0)",
      le(1 - val_pi.lo, Q(1, 10 ** 30)) and val_pi.hi >= 1)
v45 = one_minus_sinc2(Q(9, 2))
check("C2 at Delta t = 9: 1-|G|^2 < 0.96 (certified drop after the maximum)", lt(v45, Q(96, 100)))
print("      1-|G|^2 at Delta t=9 in %r" % (v45,))
okR = True
okRL = True
for n in range(1, 61):
    x = Q(n, 10)                 # x = Delta t/2 in (0, 6]
    v = one_minus_sinc2(x)
    U2 = I.c(x).sq() / 3         # Delta^2 sigma^2 with sigma^2=t^2/12
    okR &= le(v, U2)
    okRL &= le(U2 * (1 - I.c(x).sq() / 3), v)
check("C3 rectangle: 1-sinc^2(x) <= x^2/3 on grid x=0.1..6 (Thm 3 upper)", okR)
check("C4 rectangle: 1-sinc^2(x) >= (x^2/3)(1-x^2/3) on grid (Thm 3 lower)", okRL)

# ----------------------------------------------------------------------------
# Section D: non-identifiability from spectra/purity (time reversal)
# ----------------------------------------------------------------------------
print("[D] Proposition 5: asymptotic purity does not fix the buildup")
# piecewise-constant intensity, breakpoints at half-integers, Delta = pi
# int_a^b e^{i pi s} ds = (i^{2b} - i^{2a}) / (i pi); we keep numerator*pi.


def ipow(m):
    return C(0, 1) ** m


def G_pc(segments, t):
    """segments: list of (a, b, I) with a,b half-integers; returns (pi*num, den)."""
    num = C(0)
    den = Q(0)
    for a, b, inten in segments:
        bb = min(b, t)
        if bb <= a:
            continue
        num = num + inten * (ipow(int(2 * bb)) - ipow(int(2 * a))) / C(0, 1)
        den += inten * (bb - a)
    return num, den


FWD = [(Q(0), Q(1), Q(1)), (Q(1), Q(2), Q(2))]
REV = [(Q(0), Q(1), Q(2)), (Q(1), Q(2), Q(1))]
nf, df = G_pc(FWD, Q(2))
nr, dr = G_pc(REV, Q(2))
check("D1 asymptotic |G|^2 identical (pi^2|G|^2 = 4/9 both)",
      nf.abs2() / df ** 2 == nr.abs2() / dr ** 2 == Q(4, 9))
nf, df = G_pc(FWD, Q(3, 2))
nr, dr = G_pc(REV, Q(3, 2))
check("D2 at t=3/2: pi^2|G|^2 = 1 (forward) vs 8/5 (reversed): traces differ",
      nf.abs2() / df ** 2 == 1 and nr.abs2() / dr ** 2 == Q(8, 5))
# time-domain diagonal of rho_inf (emission-time distribution) differs:
check("D3 the time-domain diagonal of rho_inf distinguishes them (I_f != I_r)",
      [s[2] for s in FWD] != [s[2] for s in REV])

# ----------------------------------------------------------------------------
# Section E: purity-based separability witness (Theorem 6)
# ----------------------------------------------------------------------------
print("[E] Theorem 6: separable => Tr rho_AB^2 <= min(Tr rho_A^2, Tr rho_B^2)")


def kron(A, B):
    n, m = len(A), len(B)
    R = zeros(n * m, n * m)
    for i in range(n):
        for j in range(n):
            for k in range(m):
                for l in range(m):
                    R[i * m + k][j * m + l] = A[i][j] * B[k][l]
    return R


def ptrace_B(R, dA, dB):
    out = zeros(dA, dA)
    for i in range(dA):
        for j in range(dA):
            s = C(0)
            for k in range(dB):
                s = s + R[i * dB + k][j * dB + k]
            out[i][j] = s
    return out


def ptrace_A(R, dA, dB):
    out = zeros(dB, dB)
    for k in range(dB):
        for l in range(dB):
            s = C(0)
            for i in range(dA):
                s = s + R[i * dB + k][i * dB + l]
            out[k][l] = s
    return out


def proj(v):
    n = sum((x.abs2() for x in v), Q(0))
    return [[v[i] * v[j].conj() / n for j in range(len(v))] for i in range(len(v))]


def P2(R):
    return tr(mm(R, R)).re


vecsA = [[C(1), C(0)], [C(1), C(1)], [C(1), C(0, 1)], [C(2), C(-1, 1)], [C(0), C(1)]]
vecsB = [[C(1), C(2), C(0)], [C(0), C(1), C(0, 1)], [C(1), C(-1), C(1)], [C(3), C(0), C(1, -2)]]
okS = True
for trial in range(12):
    R = zeros(6, 6)
    tot = Q(0)
    for m in range(4):
        wgt = Q(1 + (trial * 3 + m * 5) % 7)
        A = proj(vecsA[(trial + m) % 5])
        B = proj(vecsB[(trial * 2 + m) % 4])
        R = madd(R, scale(kron(A, B), wgt))
        tot += wgt
    R = scale(R, 1 / tot)
    okS &= P2(R) <= P2(ptrace_B(R, 2, 3)) and P2(R) <= P2(ptrace_A(R, 2, 3))
check("E1 12 exact separable 2x3 mixtures obey the purity criterion", okS)
# Werner state p Phi+ + (1-p) 1/4: detected iff p^2 > 1/3
bell = proj([C(1), C(0), C(0), C(1)])


def werner(pp):
    return madd(scale(bell, pp), scale(eye(4), (1 - pp) / 4))


Wd = werner(Q(3, 5))
Wn = werner(Q(1, 2))
check("E2 Werner p=3/5 entangled and witnessed: Tr rho_A^2 < Tr rho_AB^2",
      P2(ptrace_B(Wd, 2, 2)) < P2(Wd))
check("E3 Werner p=1/2 (entangled, p>1/3) not witnessed: criterion is sufficient only",
      not (P2(ptrace_B(Wn, 2, 2)) < P2(Wn)))

# ----------------------------------------------------------------------------
# Section F: robustness lemma constant (Theorem 7 ingredient)
# |Tr rho_A^2 - Tr sigma_A^2| <= 4 ||psi - phi||   (unit vectors)
# ----------------------------------------------------------------------------
print("[F] Theorem 7 ingredient: purity is 4-Lipschitz in the joint state")
okF = True
maxratio = Q(0)
cands = [[C(1), C(0), C(0), C(0)], [C(3), C(0), C(0), C(4)], [C(1), C(1), C(1), C(1)],
         [C(1), C(0, 1), C(-1), C(2)], [C(5), C(1), C(0), C(-2, 1)], [C(1), C(0), C(0), C(1)],
         [C(2), C(1, 1), C(0, -1), C(1)], [C(0), C(1), C(1), C(0)],
         [C(2), C(1), C(2), C(0)], [C(1), C(2), C(2), C(4)], [C(2, 1), C(0), C(0, 2), C(0)],
         [C(1), C(1), C(1), C(0, 1)], [C(0), C(3), C(0, 4), C(0)], [C(0), C(0), C(0), C(1)]]


def nrm2(v):
    return sum((x.abs2() for x in v), Q(0))


for a in cands:
    for b in cands:
        # rescale to unit vectors: use exact norms only via squares
        na, nb = nrm2(a), nrm2(b)
        # choose rational unit vectors: only test pairs whose norms are squares
        sa, sb = isqrt(na.numerator), isqrt(nb.numerator)
        if sa * sa != na or sb * sb != nb:
            continue
        ua = [x / sa for x in a]
        ub = [x / sb for x in b]
        ra = ptrace_B(proj(ua), 2, 2)
        rb = ptrace_B(proj(ub), 2, 2)
        dP = P2(ra) - P2(rb)
        d2 = nrm2([x - y for x, y in zip(ua, ub)])
        okF &= dP * dP <= 16 * d2
        if d2 > 0:
            maxratio = max(maxratio, dP * dP / d2)
check("F1 (Delta purity)^2 <= 16 ||psi-phi||^2 on exact unit-vector pairs", okF)

# ----------------------------------------------------------------------------
# Section G: certified numbers for specified preparations
# ----------------------------------------------------------------------------
print("[G] Certified design numbers (Gaussian intensity, flat dipoles)")
C_CM_PER_FS = Q(299792458, 10 ** 13)          # c in cm/fs, exact (SI)
# Level energies (cm^-1) above the ion ground level, copied verbatim from the
# NIST Atomic Spectra Database, ver. 5.12 (Kramida, Ralchenko, Reader and NIST
# ASD Team 2024, https://doi.org/10.18434/T4W30F), energy-level queries
# retrieved 2026-12-31 from
#   https://physics.nist.gov/cgi-bin/ASD/energy1.pl?de=0&spectrum=<Ar+II|Kr+II|Xe+II|He+II>&units=0&format=3
#   &output=0&page_size=15&multiplet_ordered=0&conf_out=on&term_out=on&level_out=on&unc_out=1&j_out=on&submit=Retrieve+Data
# Ground levels: Ar II 3s2.3p5 2P*3/2, Kr II 4s2.4p5 2P*3/2, Xe II 5s2.5p5 2P*3/2,
# He II 1s 2S1/2, each listed by ASD at 0.
#   Ar II 3s2.3p5 2P*1/2   1431.5831       unc 0.0008      ref L15349
#   Ar II 3s.3p6  2S 1/2   108721.537      unc 0.012       ref L15349
#   Kr II 4s2.4p5 2P*1/2   5370.10         (no unc listed)  (ground ref L12196)
#   Xe II 5s2.5p5 2P*1/2   10537.01        (no unc listed)  ref L6925
#   He II 2s      2S 1/2   (329179.762313) unc 0.000009    ref L19200
#     (ASD parentheses = energy from ab-initio calculation; He II 2p 2P*1/2 is
#      (329179.2939406), 0.468 cm^-1 lower, which does not change any check)
NIST_ASD = {
    "Ar II 3s2.3p5 2P*1/2": Q("1431.5831"),
    "Ar II 3s.3p6 2S1/2": Q("108721.537"),
    "Kr II 4s2.4p5 2P*1/2": Q("5370.10"),
    "Xe II 5s2.5p5 2P*1/2": Q("10537.01"),
    "He II 2s 2S1/2": Q("329179.762313"),
}
LEVELS = [  # (label, wavenumber of splitting in cm^-1 from NIST_ASD)
    ("Ar+ 3p^-1 2P3/2-2P1/2", NIST_ASD["Ar II 3s2.3p5 2P*1/2"]),
    ("Kr+ 4p^-1 2P3/2-2P1/2", NIST_ASD["Kr II 4s2.4p5 2P*1/2"]),
    ("Xe+ 5p^-1 2P3/2-2P1/2", NIST_ASD["Xe II 5s2.5p5 2P*1/2"]),
    ("Ar+ 3p^-1(2P3/2)-3s^-1(2S1/2)", NIST_ASD["Ar II 3s.3p6 2S1/2"]),
    ("He+ 1s-2s (shake-up n=2)", NIST_ASD["He II 2s 2S1/2"]),
]
FWHM_AS = [Q(100), Q(200), Q(500), Q(2000)]
EIGHT_LN2 = 8 * LN2
rows = []
okG = True
for label, nu in LEVELS:
    Dlt = 2 * PI * C_CM_PER_FS * nu                     # rad/fs
    Tb = I.c(1 / (C_CM_PER_FS * nu) * 1000)             # beat period, as (exact)
    vals = []
    for T in FWHM_AS:
        Tfs = T / 1000
        x = Dlt.sq() * Tfs * Tfs / EIGHT_LN2            # Delta^2 sigma^2
        Cinf = 1 - exp_I(-x)
        okG &= le(Cinf, x) and le(0, Cinf.lo)            # Thm 3 consistency
        vals.append((T, Cinf, x))
    rows.append((label, Dlt, Tb, vals))
for label, Dlt, Tb, vals in rows:
    print("  %-30s Delta=%.6f rad/fs  beat period=%.2f as" % (label, float(Dlt.mid()), float(Tb.mid())))
    for T, Cinf, x in vals:
        print("      FWHM %5d as: C_inf=1-|G_inf|^2 in [%.6f, %.6f]  (bound Delta^2 sigma^2=%.6f)"
              % (int(T), float(Cinf.lo), float(Cinf.hi), float(x.mid())))
check("G1 Gaussian C_inf = 1-exp(-Delta^2 sigma^2) <= Delta^2 sigma^2 for all rows", okG)
# Key certified claims
ar = rows[3]
kr = rows[1]
c_ar_200 = ar[3][1][1]
c_kr_200 = kr[3][1][1]
check("G2 Ar 3s/3p, 200 as FWHM: C_inf > 0.9 (buildup completes within the pulse)",
      lt(Q(9, 10), c_ar_200))
check("G3 Kr spin-orbit, 200 as FWHM: C_inf < 0.008, so S_L dyn <= (4/9) C_inf < 0.0036",
      lt(c_kr_200, Q(8, 1000)) and lt(Q(4, 9) * c_kr_200, Q(36, 10000)))
check("G4 Ar 3s/3p beat period 2pi/Delta in (306.8, 306.9) as", lt(Q("306.8"), ar[2]) and lt(ar[2], Q("306.9")))
# Kr p0-hole sector: S_L = 1/2 + (2/9)(1-|G|^2): check static and kappa exactly
v = [Q(2, 3), Q(1, 3)]                        # |CG|^2 for |1,0>|up>
kappa = 2 * v[0] * v[1]
check("G5 Kr p_0-hole sector: kappa = 2 p0 p1 = 4/9 and spin-sector average gives 2/9",
      kappa == Q(4, 9) and kappa / 2 == Q(2, 9))

# ----------------------------------------------------------------------------
# Section H: Theorem 2(e) (corrected).  S_L(t) is independent of the TEMPORAL
# phase phi(s) of f(s) = sqrt(I(s)) e^{i phi(s)} at a fixed temporal intensity
# I(s) = |f(s)|^2.  It is NOT independent of the SPECTRAL phase: a spectral
# phase keeps the spectrum |f~| but changes I(s), and so changes S_L(t).
# ----------------------------------------------------------------------------
print("[H] Theorem 2(e): temporal-phase independence at fixed I(s); spectral chirp is not")


def joint_time_amp(amp, tcut):
    """As joint_time, but with a complex pulse amplitude amp[j] = f_j."""
    return {(k, nu): [DIP[k][nu] * amp[j] * (Z[k] ** j) if j <= tcut else C(0)
                      for j in range(NT)]
            for k in range(NK) for nu in range(NA)}


def normalized(R):
    t = tr(R)
    assert t.im == 0
    return scale(R, 1 / t.re)


def diag_re(R):
    return [R[i][i].re for i in range(len(R))]


AMP0 = [C(f) for f in F_AMP]                       # real (unchirped) pulse
UZ = C(Q(3, 5), Q(4, 5))                           # unit-modulus Gaussian rational
# temporal phase: quadratic temporal chirp phi_j ~ j^2, plus a CEP-like offset
AMP_TP = [C(F_AMP[j]) * (UZ ** (j * j)) * C(Q(5, 13), Q(12, 13)) for j in range(NT)]
okH1 = okH1b = True
for tcut in range(NT):
    ra = normalized(ion_rdm(joint_time_amp(AMP0, tcut)))
    rb = normalized(ion_rdm(joint_time_amp(AMP_TP, tcut)))
    okH1 &= meq(ra, rb)
    okH1b &= (purity_norm(electron_rdm(joint_time_amp(AMP0, tcut))) ==
              purity_norm(electron_rdm(joint_time_amp(AMP_TP, tcut))))
check("H1 temporal phase at fixed I_j=|f_j|^2: rho_ion(t)/Tr and S_L(t) identical, all t (exact)",
      okH1 and okH1b and all((AMP_TP[j].abs2() == F_AMP[j] ** 2) for j in range(NT)))
# the same temporal phase DOES change the pulse spectrum |U f|^2 and the
# photoelectron spectrum diag rho_e(inf): H1 is not a statement about spectra
spec0 = [x.abs2() for x in to_energy(AMP0)]
specT = [x.abs2() for x in to_energy(AMP_TP)]
pes0 = diag_re(electron_rdm(joint_time_amp(AMP0, NT)))
pesT = diag_re(electron_rdm(joint_time_amp(AMP_TP, NT)))
check("H2 that temporal phase changes the XUV spectrum |Uf|^2 and the photoelectron spectrum",
      spec0 != specT and pes0 != pesT)
# spectral phase at fixed spectrum (exact discrete surrogate of a chirp):
# f' = U^dag Phi U f with Phi diagonal unit-modulus => |U f'|^2 == |U f|^2
PHI = [UZ ** (e * e) for e in range(NT)]
AMP_SP = [sum((UD[j][e] * PHI[e] * to_energy(AMP0)[e] for e in range(NT)), C(0)) for j in range(NT)]
specS = [x.abs2() for x in to_energy(AMP_SP)]
I_SP = [x.abs2() for x in AMP_SP]
SL0 = [1 - purity_norm(electron_rdm(joint_time_amp(AMP0, tc_))) for tc_ in range(NT)]
SLS = [1 - purity_norm(electron_rdm(joint_time_amp(AMP_SP, tc_))) for tc_ in range(NT)]
check("H3 spectral phase at fixed spectrum (|Uf'|^2 == |Uf|^2 exactly) changes I_j and S_L(t)",
      specS == spec0 and I_SP != [f * f for f in F_AMP] and SL0 != SLS and SL0[-1] != SLS[-1])
# Continuous Gaussian.  Spectral amplitude f~(w) = exp(-q w^2), q = a + i b,
# a = sigma0^2 (transform-limited), b = spectral chirp.  |f~| = exp(-a w^2)
# does not depend on b.  f(s) ~ exp(-s^2/(4q)), so I(s) ~ exp(-s^2 Re(1/q)/2):
# sigma^2 = 1/Re(1/q) = (a^2 + b^2)/a.  b^2 = 3 a^2 gives sigma = 2 sigma0,
# i.e. a 100 as transform-limited pulse chirped to 200 as (same spectrum).
# (i) Re(1/q) = a/(a^2+b^2): exact on Gaussian-rational samples.
okq = all(C(a_, b_).inv().re == a_ / (a_ * a_ + b_ * b_)
          for a_ in (Q(1), Q(2, 7), Q(9, 4)) for b_ in (Q(0), Q(7, 4), Q(-3, 5)))
# (ii) the stretch: Re(1/q) depends on b only through b^2; b^2 = 3 a^2 gives
# sigma^2 = (a^2 + 3a^2)/a = 4a = (2 sigma0)^2 for every a > 0 (checked on samples)
okst = all((a_ * a_ + 3 * a_ * a_) / a_ == 4 * a_ for a_ in (Q(1), Q(2, 7), Q(9, 4)))
c_tl_100 = ar[3][0][1]                             # Ar 3s/3p, FWHM 100 as (TL)
c_ch_200 = ar[3][1][1]                             # same spectrum, chirped to 200 as
check("H4 Gaussian: chirp b^2=3a^2 keeps |f~| and doubles FWHM (sigma^2 = 4 sigma0^2 exactly)",
      okq and okst)
check("H5 Ar 3s/3p: C_inf(100 as TL) in (0.5306,0.5307); same spectrum chirped to 200 as: (0.9514,0.9515)",
      lt(Q("0.5306"), c_tl_100) and lt(c_tl_100, Q("0.5307")) and
      lt(Q("0.9514"), c_ch_200) and lt(c_ch_200, Q("0.9515")))
print("      C_inf: TL 100 as in %r ; chirped to 200 as (same spectrum) in %r" % (c_tl_100, c_ch_200))

# ----------------------------------------------------------------------------
# Section S: Lemma S (spin singlet).  Closed-shell J=0 target, spin-independent
# dipoles, one-hole doublet ion levels without spin-orbit splitting.  The joint
# state is Phi_orb (x) |singlet>_{ion spin, electron spin}.  Model: ion orbital
# states 3s (m=0) and 3p (m=-1,0,1); level phases z_s = Z[0], z_p = Z[1].
# ----------------------------------------------------------------------------
print("[S] Lemma S: Ar (J=0) spin singlet; full S_L vs spin-summed energy RDM")
ORB = [(0, 0), (1, -1), (1, 0), (1, 1)]           # (level L: 0=3s, 1=3p ; m)
SING = {(0, 1): Q(1), (1, 0): Q(-1), (0, 0): Q(0), (1, 1): Q(0)}   # s_{sigma tau}
# orbital dipole amplitudes c[orb][nu]; angle-resolved = one direction nu=0
Y_AR = [[C(Q(2, 3), Q(1, 5))], [C(Q(1, 4), Q(-1, 2))], [C(Q(3, 7))], [C(Q(-1, 3), Q(1, 6))]]
Y_AI = [[C(Q(2, 3), Q(1, 5)), C(Q(1, 2))], [C(Q(1, 4), Q(-1, 2)), C(Q(0), Q(1, 3))],
        [C(Q(3, 7)), C(Q(-2, 5), Q(1, 7))], [C(Q(-1, 3), Q(1, 6)), C(Q(1, 9))]]


def spin_joint(Y, tcut, spin_filter=None):
    """amp[(orb, sigma)][(nu, tau, e)], energy basis via U; tau filter = spin-resolved."""
    nnu = len(Y[0])
    out = {}
    for o, (L, _m) in enumerate(ORB):
        for sg in range(2):
            vec = []
            for nu in range(nnu):
                for tau in range(2):
                    col = [Y[o][nu] * SING[(sg, tau)] * F_AMP[j] * (Z[L] ** j) if j <= tcut else C(0)
                           for j in range(NT)]
                    if spin_filter is not None and tau != spin_filter:
                        col = [C(0)] * NT
                    vec.extend(to_energy(col))
            out[(o, sg)] = vec
    return out


def rdm_from_rows(rows):
    """ion RDM (rows = ion states) and electron RDM from joint amplitude rows."""
    keys = list(rows)
    n = len(rows[keys[0]])
    Ri = [[sum((rows[a][x] * rows[b][x].conj() for x in range(n)), C(0)) for b in keys] for a in keys]
    Re = zeros(n, n)
    for a in keys:
        v = rows[a]
        for x in range(n):
            if v[x] == C(0):
                continue
            for y in range(n):
                Re[x][y] = Re[x][y] + v[x] * v[y].conj()
    return Ri, Re


def spin_sum(Re, nnu):
    """Tr over electron spin tau of rho_e indexed (nu, tau, e)."""
    m = nnu * NT
    out = zeros(m, m)
    for nu in range(nnu):
        for nu2 in range(nnu):
            for e in range(NT):
                for e2 in range(NT):
                    s = C(0)
                    for tau in range(2):
                        s = s + Re[(nu * 2 + tau) * NT + e][(nu2 * 2 + tau) * NT + e2]
                    out[nu * NT + e][nu2 * NT + e2] = s
    return out


def mrank(A):
    M = [row[:] for row in A]
    r = 0
    ncol = len(M[0])
    for col in range(ncol):
        piv = next((i for i in range(r, len(M)) if not M[i][col] == C(0)), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        p = M[r][col].inv()
        M[r] = [x * p for x in M[r]]
        for i in range(len(M)):
            if i != r and not M[i][col] == C(0):
                f = M[i][col]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        r += 1
    return r


def dipole_gram(Y, spin):
    """D over ion states; spin=True: (orb, sigma) with electron (nu, tau) summed."""
    nnu = len(Y[0])
    if not spin:
        return [[sum((Y[a][nu] * Y[b][nu].conj() for nu in range(nnu)), C(0))
                 for b in range(len(ORB))] for a in range(len(ORB))]
    idx = [(o, sg) for o in range(len(ORB)) for sg in range(2)]
    return [[sum((Y[a][nu] * Y[b][nu].conj() * SING[(sa, tau)] * SING[(sb, tau)]
                  for nu in range(nnu) for tau in range(2)), C(0))
             for (b, sb) in idx] for (a, sa) in idx]


tot_y = sum((Y_AR[o][0].abs2() for o in range(len(ORB))), Q(0))
P_S = Y_AR[0][0].abs2() / tot_y
P_P = 1 - P_S
G_SP = []
for tcut in range(NT):
    Ft = sum(W[:tcut + 1])
    G_SP.append(sum(((Z[0] * Z[1].conj()) ** j * W[j] for j in range(tcut + 1)), C(0)) / Ft)
C_T = [1 - g.abs2() for g in G_SP]                  # dynamical coherence loss C(t)
SL_FULL, SL_ORB, SL_RES, SL_AI, SL_AI_ORB = [], [], [], [], []
okS_schmidt = True
for tcut in range(NT):
    Ri, Re = rdm_from_rows(spin_joint(Y_AR, tcut))
    okS_schmidt &= purity_norm(Ri) == purity_norm(Re)
    SL_FULL.append(1 - purity_norm(Ri))
    SL_ORB.append(1 - purity_norm(spin_sum(Re, 1)))
    Ri_r, _ = rdm_from_rows(spin_joint(Y_AR, tcut, spin_filter=0))
    SL_RES.append(1 - purity_norm(Ri_r))
    Ri_a, Re_a = rdm_from_rows(spin_joint(Y_AI, tcut))
    SL_AI.append(1 - purity_norm(Ri_a))
    SL_AI_ORB.append(1 - purity_norm(spin_sum(Re_a, 2)))
D_full = dipole_gram(Y_AR, True)
D_orb = dipole_gram(Y_AR, False)
check("S1 angle-resolved, spin unresolved: rank Dhat = 2 (singlet), rank Dhat_orb = 1; Schmidt purity ok",
      mrank(D_full) == 2 and mrank(D_orb) == 1 and okS_schmidt)
check("S2 full ion-photoelectron S_L(t) == 1/2 + p_3s p_3p C(t) exactly, all t; S_L^0 = 1/2",
      all(SL_FULL[t] == Q(1, 2) + P_S * P_P * C_T[t] for t in range(NT)) and SL_FULL[0] == Q(1, 2))
check("S3 spin-summed energy (orbital) RDM: S_L^orb(t) == 2 p_3s p_3p C(t) exactly, all t",
      all(SL_ORB[t] == 2 * P_S * P_P * C_T[t] for t in range(NT)) and SL_ORB[0] == 0)
check("S4 spin-resolved detection: ion-photoelectron S_L(t) == 2 p_3s p_3p C(t) exactly, all t",
      all(SL_RES[t] == 2 * P_S * P_P * C_T[t] for t in range(NT)))
check("S5 angle-integrated (rank-2 orbital Dhat): S_L(t) == 1/2 + S_L^orb(t)/2 exactly; S_L^0 > 1/2",
      all(SL_AI[t] == Q(1, 2) + SL_AI_ORB[t] / 2 for t in range(NT)) and SL_AI[0] > Q(1, 2)
      and mrank(dipole_gram(Y_AI, True)) == 4)
check("S6 Ar 200 as: 1/2 + p_3s p_3p C_inf < 0.7379 and 2 p_3s p_3p C_inf < 0.4758 for all p",
      lt(Q(1, 2) + c_ch_200 / 4, Q("0.7379")) and lt(c_ch_200 / 2, Q("0.4758")))
print("      p_3s = %s, p_3p = %s (model amplitudes); S_L(t) = %s" %
      (P_S, P_P, ", ".join("%.6f" % float(x) for x in SL_FULL)))
print("      S_L^orb(t) = %s" % ", ".join("%.6f" % float(x) for x in SL_ORB))

# ----------------------------------------------------------------------------
# Section N: negative controls -- each mutation MUST be detected
# ----------------------------------------------------------------------------
print("[N] Negative controls (each mutated claim must FAIL)")
NEG = []


def neg(name, mutated_holds):
    detected = not mutated_holds
    NEG.append((name, detected))
    print("%s  %s" % ("DETECTED" if detected else "MISSED  ", name))


# N1 one-sided truncation P_t rho (not P_t rho P_t)
tc = 2
P = P_energy(tc)
neg("N1 rho_e(t) == P_t rho_inf (one-sided)", meq(electron_rdm(joint_time(tc)), mm(P, RHO_INF)))
# N2 truncation in the ENERGY basis instead of emission-time basis
Th = zeros(NA * NT, NA * NT)
for nu in range(NA):
    for j in range(NT):
        if j <= tc:
            Th[nu * NT + j][nu * NT + j] = C(1)
neg("N2 rho_e(t) == Theta_t rho_inf Theta_t in energy basis",
    meq(electron_rdm(joint_time(tc)), mm(mm(Th, RHO_INF), Th)))
# N3 matrix product instead of Hadamard product
G = G_matrix(tc)
DG = [[sum((Dm[k][m] * G[m][l] for m in range(NK)), C(0)) for l in range(NK)] for k in range(NK)]
pm = sum((DG[k][l].abs2() for k in range(NK) for l in range(NK)), Q(0)) / TRD ** 2
neg("N3 purity == |D G|^2 (matrix product)", pm == purity_norm(electron_rdm(joint_time(tc))))
# N4 |G| instead of |G|^2 in the Hadamard purity
G = G_matrix(tc)
p_lin = sum((Dm[k][l].abs2() * (G[k][l].abs2() if k == l else Q(1)) for k in range(NK) for l in range(NK)), Q(0))
neg("N4 purity ignores G (static, no buildup)", p_lin / TRD ** 2 == purity_norm(electron_rdm(joint_time(tc))))
# N5 bound with sigma^2/4 instead of sigma^2 (too strong)
okU5 = True
for x in [Q(1, 10), Q(1, 2), Q(1), Q(3, 2)]:
    okU5 &= le(one_minus_sinc2(x), I.c(x).sq() / 12)
neg("N5 1-|G|^2 <= Delta^2 sigma^2/4 (rectangle)", okU5)
# N6 monotone buildup claim for the flat-top pulse
neg("N6 rectangle buildup monotone: value at Delta t=9 >= 1", le(1, v45.lo))
# N7 asymptotic purity determines the trace (time-reversal pair)
nf, df = G_pc(FWD, Q(3, 2))
nr, dr = G_pc(REV, Q(3, 2))
neg("N7 equal asymptotic purity => equal transient |G|", nf.abs2() / df ** 2 == nr.abs2() / dr ** 2)
# N8 reversed witness direction: separable => Tr rho_A^2 <= Tr rho_AB^2
okS8 = True
for trial in range(12):
    R = zeros(6, 6)
    tot = Q(0)
    for m in range(4):
        wgt = Q(1 + (trial * 3 + m * 5) % 7)
        R = madd(R, scale(kron(proj(vecsA[(trial + m) % 5]), proj(vecsB[(trial * 2 + m) % 4])), wgt))
        tot += wgt
    R = scale(R, 1 / tot)
    okS8 &= P2(ptrace_B(R, 2, 3)) <= P2(R)
neg("N8 separable => Tr rho_A^2 <= Tr rho_AB^2 (reversed)", okS8)
# N9 "no buildup": transient entanglement equals the asymptotic one at all t
neg("N9 S_L(t) == S_L(inf) for every t (no transient dynamics)",
    all(pp == purities[-1] for pp in purities))
# N10 beat frequency without the 2 pi (Delta = c nu): Ar 3s/3p C_inf>0.9 fails
Dbad = C_CM_PER_FS * NIST_ASD["Ar II 3s.3p6 2S1/2"]
xbad = I.c(Dbad).sq() * Q(1, 25) / EIGHT_LN2      # sigma^2 = T^2/(8 ln2), T = 1/5 fs
neg("N10 Delta = c*nu (missing 2pi) still gives C_inf>0.9 at 200 as", lt(Q(9, 10), 1 - exp_I(-xbad)))
# N11 Schmidt equality broken if ion RDM computed without dipole overlap (D=identity)
Gm = G_matrix(tc)
p_noD = sum((Gm[k][l].abs2() * (Dm[k][k].re * Dm[l][l].re) for k in range(NK) for l in range(NK)), Q(0)) / TRD ** 2
neg("N11 purity == sum p_k p_l |G_kl|^2 (ignore angular overlap |D_kl|^2<p_k p_l)",
    p_noD == purity_norm(electron_rdm(joint_time(tc))))
# N12 old Theorem 2(e): spectral phase at fixed spectrum leaves S_L(t) unchanged
neg("N12 spectral chirp at fixed spectrum leaves S_L(t) unchanged (discrete, all t)", SL0 == SLS)
# N13 old Theorem 2(e), Gaussian: 100 as TL and its 200 as chirped copy (same
# spectrum) give the same C_inf  (mutated claim holds iff intervals overlap)
neg("N13 spectral chirp keeps C_inf: C(100 as TL) == C(chirped to 200 as)",
    not (lt(c_tl_100, c_ch_200) or lt(c_ch_200, c_tl_100)))
# N14 G built from the amplitude f (phase-sensitive) instead of I = |f|^2
okN14 = True
for tcut in range(1, NT):
    Ft = sum((AMP_TP[j] for j in range(tcut + 1)), C(0))
    Gb = [[sum(((Z[k] * Z[l].conj()) ** j * AMP_TP[j] for j in range(tcut + 1)), C(0)) / Ft
           for l in range(NK)] for k in range(NK)]
    pb = sum((Dm[k][l].abs2() * Gb[k][l].abs2() for k in range(NK) for l in range(NK)), Q(0)) / TRD ** 2
    okN14 &= pb == purity_norm(electron_rdm(joint_time_amp(AMP_TP, tcut)))
neg("N14 G from amplitude f (not I=|f|^2) reproduces S_L(t) of the temporally phased pulse", okN14)
# N15 old Sec.3 remark / Sec.9 claim: spin unresolved, angle-resolved => rank 1,
# S_L^0 = 0 and full ion-photoelectron S_L(t) = 2 p_3s p_3p C(t)
neg("N15 spin unresolved: rank Dhat = 1, or full S_L(t) == 2 p_3s p_3p C(t) (all t)",
    mrank(D_full) == 1 or all(SL_FULL[t] == 2 * P_S * P_P * C_T[t] for t in range(NT)))
# N16 spin-summed energy RDM carries the full value 1/2 + p_3s p_3p C(t)
neg("N16 spin-summed energy RDM: S_L^orb(t) == 1/2 + p_3s p_3p C(t) (all t)",
    all(SL_ORB[t] == Q(1, 2) + P_S * P_P * C_T[t] for t in range(NT)))
# N17 spin-resolved detection still has the singlet offset S_L^0 = 1/2
neg("N17 spin-resolved detection: S_L(t) == 1/2 + p_3s p_3p C(t) (all t)",
    all(SL_RES[t] == Q(1, 2) + P_S * P_P * C_T[t] for t in range(NT)))

ndet = sum(1 for _, d in NEG if d)
check("N* all %d negative-control mutations detected (need >= 8)" % len(NEG),
      ndet == len(NEG) and ndet >= 8)

print("-" * 72)
print("positive checks passed: %d   failed: %d   negative controls detected: %d/%d"
      % (NPASS[0], len(FAILURES), ndet, len(NEG)))
if FAILURES:
    print("RESULT: FAIL")
    sys.exit(1)
print("RESULT: ALL CHECKS PASSED")
sys.exit(0)
