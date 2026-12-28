#!/usr/bin/env python3
"""Verifier for proof.md (OP-0046, two-qutrit elegant joint measurement).

Standard library only, one thread, no random numbers, no floating-point decision.
Every PASS rests on exact rationals (Fraction) or on intervals whose end points are
integers divided by 2**96 and rounded outward.  Exit status 0 iff every check passes.
"""
import sys
from fractions import Fraction as Fr
from itertools import combinations
from math import isqrt

FAILED = []


def check(name, ok, info=""):
    print(("PASS  " if ok else "FAIL  ") + name + (("  [" + info + "]") if info else ""))
    if not ok:
        FAILED.append(name)


# ------------------------------------------------------------------ intervals
BITS = 96
ONE = 1 << BITS


class I:
    """Closed interval [a, b] / 2**BITS with outward rounding."""
    __slots__ = ("a", "b")

    def __init__(self, a, b):
        self.a = a
        self.b = b

    def __add__(s, o):
        o = iv(o)
        return I(s.a + o.a, s.b + o.b)
    __radd__ = __add__

    def __neg__(s):
        return I(-s.b, -s.a)

    def __sub__(s, o):
        o = iv(o)
        return I(s.a - o.b, s.b - o.a)

    def __rsub__(s, o):
        return iv(o) - s

    def __mul__(s, o):
        o = iv(o)
        p = (s.a * o.a, s.a * o.b, s.b * o.a, s.b * o.b)
        return I(min(p) >> BITS, -((-max(p)) >> BITS))
    __rmul__ = __mul__

    def inv(s):
        if s.a <= 0 <= s.b:
            raise ZeroDivisionError("interval contains 0")
        n = 1 << (2 * BITS)
        return I(n // s.b, -((-n) // s.a))

    def __truediv__(s, o):
        return s * iv(o).inv()

    def __rtruediv__(s, o):
        return iv(o) * s.inv()

    def sqrt(s):
        if s.a < 0:
            raise ValueError("sqrt of an interval with a negative end point")
        r = isqrt(s.b << BITS)
        return I(isqrt(s.a << BITS), r if r * r == s.b << BITS else r + 1)

    def lo(s):
        return Fr(s.a, ONE)

    def hi(s):
        return Fr(s.b, ONE)


def iv(x, y=None):
    if isinstance(x, I):
        return x
    if y is None:
        y = x
    x, y = Fr(x), Fr(y)
    return I((x.numerator << BITS) // x.denominator, -((-y.numerator << BITS) // y.denominator))


def dec(x, n=6):
    """Decimal string of a rational, for printing only."""
    s = "-" if x < 0 else ""
    k = round(abs(Fr(x)) * 10 ** n)
    return s + str(k // 10 ** n) + "." + str(k % 10 ** n).zfill(n)


class J:
    """First-order jet: value and gradient, all intervals."""
    __slots__ = ("v", "g")

    def __init__(self, v, g):
        self.v = v
        self.g = g

    def __add__(s, o):
        if isinstance(o, J):
            return J(s.v + o.v, [x + y for x, y in zip(s.g, o.g)])
        return J(s.v + o, s.g)
    __radd__ = __add__

    def __neg__(s):
        return J(-s.v, [-x for x in s.g])

    def __sub__(s, o):
        return s + (-o if isinstance(o, J) else -iv(o))

    def __rsub__(s, o):
        return (-s) + o

    def __mul__(s, o):
        if isinstance(o, J):
            return J(s.v * o.v, [x * o.v + s.v * y for x, y in zip(s.g, o.g)])
        o = iv(o)
        return J(s.v * o, [x * o for x in s.g])
    __rmul__ = __mul__

    def inv(s):
        w = s.v.inv()
        w2 = -(w * w)
        return J(w, [w2 * x for x in s.g])

    def __truediv__(s, o):
        return s * (o.inv() if isinstance(o, J) else iv(o).inv())

    def sqrt(s):
        r = s.v.sqrt()
        h = (r * 2).inv()
        return J(r, [h * x for x in s.g])


# ------------------------------------------------------------------ exact fields
class Q2:
    """x + y*t with x, y rational; t*t = -1 (Gaussian) or t*t = -1-t (Eisenstein)."""
    __slots__ = ("x", "y")
    K = 0

    def __init__(self, x, y=0):
        self.x = Fr(x)
        self.y = Fr(y)

    def __add__(s, o):
        return type(s)(s.x + o.x, s.y + o.y)

    def __sub__(s, o):
        return type(s)(s.x - o.x, s.y - o.y)

    def __mul__(s, o):
        if not isinstance(o, Q2):
            return type(s)(s.x * o, s.y * o)
        return type(s)(s.x * o.x - s.y * o.y, s.x * o.y + s.y * o.x - s.K * s.y * o.y)

    def conj(s):
        return type(s)(s.x - s.K * s.y, -s.y)

    def norm(s):
        return s.x * s.x - s.K * s.x * s.y + s.y * s.y

    def inv(s):
        return s.conj() * (1 / s.norm())

    def __eq__(s, o):
        return s.x == o.x and s.y == o.y


class Gauss(Q2):
    __slots__ = ()
    K = 0


class Eis(Q2):
    __slots__ = ()
    K = 1


def mm(A, B):
    n = range(len(B[0]))
    out = []
    for r in A:
        row = []
        for j in n:
            t = r[0] * B[0][j]
            for k in range(1, len(B)):
                t = t + r[k] * B[k][j]
            row.append(t)
        out.append(row)
    return out


def dag(A):
    return [[A[i][j].conj() for i in range(len(A))] for j in range(len(A[0]))]


def msub(A, B):
    return [[x - y for x, y in zip(r, s)] for r, s in zip(A, B)]


def tr(A):
    t = A[0][0]
    for i in range(1, len(A)):
        t = t + A[i][i]
    return t


def det3(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


def cubic(H):
    """(A, B) with A = Tr H^2 / 2 and B = det H; char. poly of a traceless H is x^3 - A x - B."""
    return tr(mm(H, H)).x / 2, det3(H).x


def D_exceeds(H, c):
    """Exact test D > c (c >= 0): the largest absolute eigenvalue is the largest root of
    f(x) = x^3 - A x - |B|, which is increasing beyond that root.
    D > c iff f(c) < 0, or f(c) >= 0 with c below the root; the latter needs 3c^2 < A."""
    A, B = cubic(H)
    f = c ** 3 - A * c - abs(B)
    return f < 0 or (3 * c * c < A)


def D_equals(H, c2):
    """Exact test D^2 = c2 for a difference with det H = 0 (then D^2 = A)."""
    A, B = cubic(H)
    return B == 0 and A == c2


LSTAR2 = Fr(16, 27)

# ================================================================== 1. optimal family
print("== 1. Attainment: every SIC gives L* = 4/(3 sqrt 3) (exact, Q(omega))")


def sic(z):
    """Nine vectors e_s - z w^k e_{s+1} (norm^2 = 2) for a unit-modulus Eisenstein number z."""
    w = [Eis(1), Eis(0, 1), Eis(-1, -1)]
    out = []
    for s in range(3):
        for k in range(3):
            v = [Eis(0)] * 3
            v[s] = Eis(1)
            v[(s + 1) % 3] = Eis(0) - z * w[k]
            out.append(v)
    return out


def sic_checks(z):
    P = [[[v[a] * v[b].conj() * Fr(1, 2) for b in range(3)] for a in range(3)] for v in sic(z)]
    one = [[Eis(int(a == b)) for b in range(3)] for a in range(3)]
    ov = all(tr(mm(P[i], P[j])) == Eis(Fr(1, 4)) for i, j in combinations(range(9), 2))
    # X = Y/sqrt27 with Y = 6P - 1
    Y = [[[P[i][a][b] * 6 - one[a][b] for b in range(3)] for a in range(3)] for i in range(9)]
    onb = all(tr(mm(dag(Y[i]), Y[j])) == Eis(27 * int(i == j)) for i in range(9) for j in range(9))
    ok = True
    for i, j in combinations(range(9), 2):
        for f in (lambda T: mm(T, dag(T)), lambda T: mm(dag(T), T)):
            H = msub(f(Y[i]), f(Y[j]))
            ok &= D_equals([[x * Fr(1, 27) for x in r] for r in H], LSTAR2)
    trip = [tr(mm(mm(P[i], P[j]), P[k])) for i in range(9) for j in range(9) for k in range(9)
            if len({i, j, k}) == 3]
    return ov, onb, ok, trip


z0, z1 = Eis(1), Eis(Fr(3, 7), Fr(8, 7))  # |3+8w|^2 = 9-24+64 = 49
check("test phase (3+8w)/7 has modulus 1", z1.norm() == 1)
r0, r1 = sic_checks(z0), sic_checks(z1)
check("Hesse SIC: overlaps 1/4, basis orthonormal, all 72 distances^2 = 16/27", all(r0[:3]))
check("another SIC of the family: same three properties", all(r1[:3]))
hesse = {(t.x, t.y) for t in r0[3]} | {(t.conj().x, t.conj().y) for t in r0[3]}
check("the second SIC has a triple product that the Hesse SIC lacks (they are not equivalent)",
      any((t.x, t.y) not in hesse for t in r1[3]))
check("negative control: the Hesse SIC passes no such test against itself",
      not any((t.x, t.y) not in hesse for t in r0[3]))

# ================================================================== 2. two-sided >= fails
print("== 2. Relaxation 'all distances >= L' (exact, Q(i))")
KR = [[0, -63, 117, 34, -62, 87, -31, -89, -16], [63, 0, -85, 240, 56, -165, -136, -35, 129],
      [-117, 85, 0, 41, 96, 24, -23, -88, 13], [-34, -240, -41, 0, 191, -18, -72, -114, 222],
      [62, -56, -96, -191, 0, 140, 87, -15, -101], [-87, 165, -24, 18, -140, 0, 47, -38, -29],
      [31, 136, 23, 72, -87, -47, 0, -79, -5], [89, 35, 88, 114, 15, 38, 79, 0, 30],
      [16, -129, -13, -222, 101, 29, 5, -30, 0]]
KI = [[279, 205, -135, 32, -40, -16, 68, 9, -100], [205, -137, -138, -161, 132, 167, 73, -26, -267],
      [-135, -138, 40, 4, 101, -10, 20, -49, 121], [32, -161, 4, 30, -48, 13, -1, 41, -64],
      [-40, 132, 101, -48, -122, 66, 45, -96, 69], [-16, 167, -10, 13, 66, -275, -67, -4, 80],
      [68, 73, 20, -1, 45, -67, 189, -87, -67], [9, -26, -49, 41, -96, -4, -87, 21, -76],
      [-100, -267, 121, -64, 69, 80, -67, -76, 156]]


def solve(A, B):
    n = len(A)
    M = [list(A[i]) + list(B[i]) for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c].norm() != 0)
        M[c], M[p] = M[p], M[c]
        iv_ = M[c][c].inv()
        M[c] = [x * iv_ for x in M[c]]
        for r in range(n):
            if r != c and M[r][c].norm() != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]


Kc = [[Gauss(Fr(KR[i][j], 250), Fr(KI[i][j], 250)) for j in range(9)] for i in range(9)]
Id = [[Gauss(int(i == j)) for j in range(9)] for i in range(9)]
check("K is anti-Hermitian", all(Kc[i][j] == Gauss(0) - Kc[j][i].conj() for i in range(9) for j in range(9)))
U = solve([[Id[i][j] + Kc[i][j] for j in range(9)] for i in range(9)], msub(Id, Kc))
check("U = (1+K)^-1 (1-K) is exactly unitary",
      all(x == y for r, s in zip(mm(dag(U), U), Id) for x, y in zip(r, s)))
Xs = [[[U[3 * a + b][i] for b in range(3)] for a in range(3)] for i in range(9)]
RA = [mm(X, dag(X)) for X in Xs]
RB = [mm(dag(X), X) for X in Xs]  # transpose of the B marginal; distances are the same
Hs = [msub(R[i], R[j]) for R in (RA, RB) for i, j in combinations(range(9), 2)]
c0 = Fr(7707, 10000)
check("0.7707 > L*", c0 * c0 > LSTAR2, "0.7707^2 = " + dec(c0 * c0) + " > 16/27 = " + dec(LSTAR2))
check("all 72 distances of this basis exceed 0.7707", all(D_exceeds(H, c0) for H in Hs))
check("negative control: not all 72 exceed 0.7709", not all(D_exceeds(H, Fr(7709, 10000)) for H in Hs))
check("negative control: distances are not equal (some exceed 0.78, some do not)",
      len({D_exceeds(H, Fr(78, 100)) for H in Hs}) == 2)
T3 = [[tr(mm(RA[i], RA[j])).x for j in range(9)] for i in range(9)]
S3 = [[tr(mm(RB[i], RB[j])).x for j in range(9)] for i in range(9)]
check("identity (2.1): sum_j Tr(rho_i rho_j) = 3 for every i, both sides",
      all(sum(r) == 3 for r in T3 + S3))
check("purities agree on the two sides", all(T3[i][i] == S3[i][i] for i in range(9)))

# ================================================================== 3. one-sided equality
print("== 3. Relaxation 'equal distances on A only' (Krawczyk test, outward rounding)")
SQ3H = iv(3).sqrt() / 2


class C:
    """Complex number whose parts are jets."""
    __slots__ = ("r", "i")

    def __init__(self, r, i):
        self.r = r
        self.i = i

    def __add__(s, o):
        return C(s.r + o.r, s.i + o.i)

    def __sub__(s, o):
        return C(s.r - o.r, s.i - o.i)

    def __mul__(s, o):
        return C(s.r * o.r - s.i * o.i, s.r * o.i + s.i * o.r)

    def conj(s):
        return C(s.r, -s.i)


NV = 4
ZERO = J(iv(0), [iv(0)] * NV)
VARS = (1, 6, 7, 8)
SGN = (1, -1, -1, 1, -1, 1, 1, -1, 1)
TAN = [Fr(0), Fr(2172120, 10 ** 7), Fr(-3330117, 10 ** 7), Fr(-1979639, 10 ** 7), Fr(-3752980, 10 ** 7),
       Fr(5723592, 10 ** 7), Fr(3258437, 10 ** 7), Fr(-100246, 10 ** 7), Fr(-1626478, 10 ** 7)]
LA = Fr(7704, 10000)
DIRS = ((0, 1), (1, 0), (1, 1), (1, 2))
SIGMA = (1, -1, 1, -1)


def om(k, one=J(iv(1), [iv(0)] * NV)):
    k %= 3
    if k == 0:
        return C(one, ZERO)
    return C(one * Fr(-1, 2), one * (SQ3H if k == 1 else -SQ3H))


def covariant(ts):
    """rho_A and (rho_B)^T of X = (1/(3 sqrt3)) sum_g u_g D_g, D_(a,b) = S^a Z^b."""
    X = [[C(ZERO, ZERO) for _ in range(3)] for _ in range(3)]
    for n, t in enumerate(ts):
        a, b = divmod(n, 3)
        q = (t * t + 1).inv() * SGN[n]
        u = C((1 - t * t) * q, t * 2 * q)
        for c in range(3):
            X[(c + a) % 3][c] = X[(c + a) % 3][c] + u * om(b * c)
    s = Fr(1, 27)
    f = lambda M: [[C(x.r * s, x.i * s) for x in r] for r in M]
    return f(mm(X, dag(X))), f(mm(dag(X), X))


def shifted(R, d):
    """D_d R D_d^dagger."""
    a, b = d
    M = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            M[(i + a) % 3][(j + a) % 3] = R[i][j] * om(b * (i - j))
    return M


def detLH(R, d, sg, L):
    H = msub(R, shifted(R, d))
    e = C(J(iv(1), [iv(0)] * NV), ZERO)
    M = [[C(-(H[i][j].r * sg), -(H[i][j].i * sg)) for j in range(3)] for i in range(3)]
    for i in range(3):
        M[i][i] = M[i][i] + C(e.r * L, ZERO)
    return det3(M).r, H


def jets(box):
    ts = []
    for n in range(9):
        if n in VARS:
            k = VARS.index(n)
            ts.append(J(box[k], [iv(int(m == k)) for m in range(NV)]))
        else:
            ts.append(J(iv(TAN[n]), [iv(0)] * NV))
    return ts


def F(box):
    R, _ = covariant(jets(box))
    return [detLH(R, d, s, LA)[0] for d, s in zip(DIRS, SIGMA)]


def inv_rat(M):
    n = len(M)
    G = [[Gauss(x) for x in r] for r in M]
    E = [[Gauss(int(i == j)) for j in range(n)] for i in range(n)]
    return [[x.x for x in r] for r in solve(G, E)]


def mid(x):
    return Fr(x.a + x.b, 2 * ONE)


def short(x):
    return Fr(round(x * 2 ** 80), 2 ** 80)


def krawczyk(c, rad):
    f = [y.v for y in F([iv(x) for x in c])]
    box = [iv(x - rad, x + rad) for x in c]
    Jm = [y.g for y in F(box)]
    Y = [[short(x) for x in r] for r in inv_rat([[mid(x) for x in r] for r in Jm])]
    good = True
    for i in range(NV):
        k = iv(c[i])
        for m in range(NV):
            k = k - f[m] * Y[i][m]
        for j in range(NV):
            e = iv(int(i == j))
            for m in range(NV):
                e = e - Jm[m][j] * Y[i][m]
            k = k + e * iv(-rad, rad)
        good &= k.lo() > c[i] - rad and k.hi() < c[i] + rad
    return good, box


cen = [TAN[n] for n in VARS]
for _ in range(6):  # Newton iteration for the centre; the proof is the Krawczyk test below
    y = F([iv(x) for x in cen])
    Yi = inv_rat([[mid(x) for x in e.g] for e in y])
    cen = [short(cen[i] - sum(Yi[i][m] * mid(y[m].v) for m in range(NV))) for i in range(NV)]
RAD = Fr(1, 10 ** 12)
ok, BOX = krawczyk(cen, RAD)
check("Krawczyk inclusion: exact solution of det(L -/+ H_d) = 0, d = 4 directions, L = 0.7704", ok,
      "phases tan ~ " + ", ".join(dec(x) for x in cen))
bad, _ = krawczyk([cen[0] + Fr(1, 1000)] + cen[1:], RAD)
check("negative control: a displaced centre is rejected", not bad)
RAi, RBi = covariant(jets(BOX))
ok = True
for d in DIRS:
    H = detLH(RAi, d, 1, LA)[1]
    t2 = sum((H[i][j].r.v * H[i][j].r.v + H[i][j].i.v * H[i][j].i.v for i in range(3) for j in range(3)), iv(0))
    ok &= (iv(LA * LA) - t2 / 2).lo() > 0
check("L^2 > Tr(H^2)/2 in all four directions, so L is the largest absolute eigenvalue", ok)
check("0.7704 > L*", LA * LA > LSTAR2)
sg = [detLH(RBi, (1, 1), -1, Fr(71, 100))[0].v, detLH(RBi, (0, 1), 1, Fr(80, 100))[0].v]
H11 = detLH(RBi, (1, 1), 1, Fr(71, 100))
A11 = sum((H11[1][i][j].r.v * H11[1][i][j].r.v + H11[1][i][j].i.v * H11[1][i][j].i.v
           for i in range(3) for j in range(3)), iv(0)) / 2
c = Fr(71, 100)
below = H11[0].v.lo() > 0 and sg[0].lo() > 0 and (iv(3 * c * c) - A11).lo() > 0
check("negative control: the B distances differ (one < 0.71, one > 0.80)", below and sg[1].hi() < 0)

# ================================================================== 4. equal small weights
print("== 4. Scalar steps of Theorem 2")
l0 = Fr(3, 4)
q = lambda L: 72 * L * L - Fr(2, 3) * (Fr(7, 2) * L + Fr(7, 3)) ** 2 - Fr(40, 3) * L - Fr(80, 9)
dq = lambda L: 144 * L - Fr(2, 3) * 7 * (Fr(7, 2) * L + Fr(7, 3)) - Fr(40, 3)
check("l0 = 3/4 < L*; excluded polynomial positive at l0 with positive slope",
      l0 * l0 < LSTAR2 and q(l0) > 0 and dq(l0) > 0, "value " + dec(q(l0)))
check("slope is increasing in L", 144 - Fr(2, 3) * 7 * Fr(7, 2) > 0)
check("lambda = 25/27 gives s = 8/9 and L^2 = (3/4)s^2 = 16/27",
      (3 * Fr(25, 27) - 1) / 2 == Fr(8, 9) and Fr(3, 4) * Fr(8, 9) ** 2 == LSTAR2)
check("spectral step: (sqrt(3) + 8 sqrt(3/4))/9 = 5/sqrt(27)",
      Fr(3) * 25 / 81 == Fr(25, 27))

# ================================================================== 5. universal bound
print("== 5. Theorem 3: no admissible basis has L >= 0.82")
S3I = iv(3).sqrt()


def Efun(d):  # E(T) with T = 72 d^2
    return 8 * (1 - d).sqrt() + (1 + 8 * d).sqrt()


# E is convex in T for d in [0.18, 1/4]: h(d) - d h'(d) >= 0, h = (1-d)^(-1/2) - (1+8d)^(-1/2)
ok, n = True, 200
for k in range(n):
    d = iv(Fr(18, 100) + Fr(7, 100) * k / n, Fr(18, 100) + Fr(7, 100) * (k + 1) / n)
    a, b = (1 - d).sqrt().inv(), (1 + 8 * d).sqrt().inv()
    ok &= (a - b - d * (a * a * a / 2 + 4 * (b * b * b))).lo() > 0
check("E(T) is convex for 72*0.18^2 <= T <= 9/2", ok)


def eta_cap(L):
    """Rational upper bound for eta(p_i), valid for every L' >= L."""
    G, e = L * L / 4, Fr(1, 2)
    for _ in range(60):
        p = min((Fr(3, 2) + 4 * L * L - 8 * G) / Fr(9, 2), Fr(1))
        if p <= Fr(1, 2):
            return None
        new = ((1 - iv(2 * p - 1).sqrt()) / 2).hi()
        e = min(e, Fr(int(new * 10 ** 6) + 1, 10 ** 6))
        if e < L / 2:
            G = min(G, e * (L - e))
    return e


def pieces(e1, e2, L):
    """Everything for eta1 <= eta2.  Works for jets and for intervals."""
    p1, p2 = 1 - 2 * e1 + 2 * (e1 * e1), 1 - 2 * e2 + 2 * (e2 * e2)
    m = (p1 + p2) * Fr(1, 2) - L * L
    K = (1 - e1) * (1 - e2)
    W = (1 - e1) * e2 + (1 - e2) * e1
    G = e2 * (L - e2)
    low = K - m - G
    ymin = low / K
    D = (K - m + e1 * e2) / (K - W) - ymin
    return p1, p2, m, G, low, D, 1 - ymin


def psi(e1, e2, L, kap, b0, b1, withG):
    p1, p2, m, G, low, D, _ = pieces(e1, e2, L)
    qq = 3 + 8 * (L * L)
    c1, c2 = (1 - e1).sqrt(), (1 - e2).sqrt()
    C1 = D * D * (kap / 4) - (c1 + c2) * Fr(1, 16) + S3I * Fr(5, 72)
    A = (5 * p1 - qq) * Fr(1, 8) + p2 * Fr(1, 2)
    B = (5 * p2 - qq) * Fr(1, 8) + p1 * Fr(1, 2)
    if withG:
        A, B = A + G, B + G
    return C1 + ((b0 + b1 * p1) * A + (b0 + b1 * p2) * B) * Fr(1, 2)


def cover(funs, dom, maxboxes=20000):
    """Prove on the triangle eta1 <= eta2 of dom that at every point at least one of funs is < 0.
    Adaptive subdivision; each box uses the plain interval value or the mean value form."""
    stack, used = [dom], 0
    while stack:
        bx = stack.pop()
        if bx[0][0] > bx[1][1]:
            continue
        used += 1
        if used > maxboxes:
            return False, used
        X = [iv(*b) for b in bx]
        done = False
        for fun in funs:
            jet = fun(*[J(x, [iv(int(i == j)) for j in range(3)]) for i, x in enumerate(X)])
            if jet.v.hi() < 0:
                done = True
                break
            c = [(b[0] + b[1]) / 2 for b in bx]
            y = fun(*[J(iv(v), [iv(0)] * 3) for v in c]).v
            for j in range(3):
                y = y + jet.g[j] * (X[j] - c[j])
            if y.hi() < 0:
                done = True
                break
        if not done:
            sc = [max(abs(g.a), abs(g.b)) * (b[1] - b[0]) for g, b in zip(jet.g, bx)]
            k = sc.index(max(sc))
            a, b = bx[k]
            h = (a + b) / 2
            stack.append(bx[:k] + ((a, h),) + bx[k + 1:])
            stack.append(bx[:k] + ((h, b),) + bx[k + 1:])
    return True, used


TOP = Fr(8661, 10000)
check("0.8661 > sqrt(3)/2", TOP * TOP > Fr(3, 4))
#        L range        Dcap    kappa    b0      b1
TABLE = [("0.820", "0.822", "0.3190", "0.0670", "4.592", "-5.094"),
         ("0.822", "0.825", "0.3115", "0.0670", "4.182", "-4.622"),
         ("0.825", "0.830", "0.3015", "0.0668", "4.001", "-4.390"),
         ("0.830", "0.840", "0.2850", "0.0665", "3.821", "-4.135"),
         ("0.840", "0.850", "0.2520", "0.0660", "3.986", "-4.221"),
         ("0.850", "0.8661", "0.1700", "0.0650", "3.544", "-3.664")]
prev = Fr(82, 100)
for row in TABLE:
    lo, hi, Dc, kap, b0, b1 = map(Fr, row)
    cont = lo == prev
    prev = hi
    e = eta_cap(lo)
    good = cont and e is not None and e < lo / 2 and e < Fr(1, 4)
    Ta = Fr(9, 2) - 18 * Dc * Dc
    good &= Ta >= 72 * Fr(18, 100) ** 2
    slope = (Efun((iv(Ta) / 72).sqrt()) - 5 * S3I) / (Fr(9, 2) - Ta)
    good &= slope.hi() <= kap
    dom = ((Fr(0), e), (Fr(0), e), (lo, hi))
    pc = lambda a, b, L: pieces(a, b, L)
    okD, nD = cover([lambda a, b, L: pc(a, b, L)[5] - Dc,            # |xA - xB| <= D ...
                     lambda a, b, L: pc(a, b, L)[6] - Dc], dom)      # ... and <= 1 - ymin
    okl, nl = cover([lambda a, b, L: -pc(a, b, L)[4]], dom)
    okm, nm = cover([lambda a, b, L: pc(a, b, L)[2] - Fr(1, 2)], dom)
    o0, n0 = cover([lambda a, b, L: psi(a, b, L, kap, b0, b1, False)], dom)
    o1, n1 = cover([lambda a, b, L: psi(a, b, L, kap, b0, b1, True)], dom)
    check("L in [%s, %s]" % (row[0], row[1]), good and okD and okl and okm and o0 and o1,
          "eta <= %s, slope <= %s, boxes %d" % (dec(e), dec(slope.hi(), 5), nD + nl + nm + n0 + n1))
check("the table covers [0.82, 0.8661] without gaps", prev == TOP)
L = Fr(81, 100)
v = psi(iv(Fr(55, 1000)), iv(Fr(95, 1000)), iv(L), Fr(67, 1000), Fr(4592, 1000), Fr(-5094, 1000), True)
check("negative control: the same certificate is violated at L = 0.81", v.lo() > 0, "value " + dec(v.lo()))
okx, nx = cover([lambda a, b, L: psi(a, b, L, Fr(67, 1000), Fr(0), Fr(0), True)],
                   ((Fr(0), Fr(13, 100)), (Fr(0), Fr(13, 100)), (Fr(82, 100), Fr(822, 1000))), 300)
check("negative control: without the state identity (b0 = b1 = 0) the cover fails", not okx)

print()
print("ALL CHECKS PASSED" if not FAILED else "FAILED: " + "; ".join(FAILED))
sys.exit(1 if FAILED else 0)
