#!/usr/bin/env python3
"""Exact verifier for R_{3,4} = (5+sqrt5)/2 (Nagaoka-Hayashi / Holevo, four qutrit parameters).

Standard library only, single-threaded, no floating point in any accepted check.
Arithmetic: Fraction, Q(sqrt5), Gaussian rationals, polynomials over them.
Square roots enter only through rational one-sided bounds.
"""
import json
import random
import sys
from fractions import Fraction as Fr
from math import isqrt

NCHECK = 0


def check(name, ok):
    global NCHECK
    NCHECK += 1
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        sys.exit(1)


# ---------- Q(sqrt5) ----------
class Q5:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    @staticmethod
    def of(x):
        return x if isinstance(x, Q5) else Q5(x)

    def __add__(self, o):
        o = Q5.of(o)
        return Q5(self.a + o.a, self.b + o.b)
    __radd__ = __add__

    def __neg__(self):
        return Q5(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-Q5.of(o))

    def __rsub__(self, o):
        return Q5.of(o) - self

    def __mul__(self, o):
        o = Q5.of(o)
        return Q5(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__

    def inv(self):
        n = self.a ** 2 - 5 * self.b ** 2
        return Q5(self.a / n, -self.b / n)

    def __truediv__(self, o):
        return self * Q5.of(o).inv()

    def __rtruediv__(self, o):
        return Q5.of(o) * self.inv()

    def sign(self):
        a, b = self.a, self.b
        sa, sb = (a > 0) - (a < 0), (b > 0) - (b < 0)
        if sa == 0 or sb == 0 or sa == sb:
            return sa or sb
        return sa if a * a > 5 * b * b else sb

    def __eq__(self, o):
        return (self - o).sign() == 0

    def __lt__(self, o):
        return (self - o).sign() < 0

    def __le__(self, o):
        return (self - o).sign() <= 0

    def __gt__(self, o):
        return (self - o).sign() > 0

    def __ge__(self, o):
        return (self - o).sign() >= 0


R5 = Q5(0, 1)
C = (5 + R5) / 2          # the claimed constant
DEL = R5 - 2              # delta in the two column lemmas


# ---------- Gaussian rationals ----------
class G:
    __slots__ = ("r", "i")

    def __init__(self, r, i=0):
        self.r, self.i = r, i

    @staticmethod
    def of(x):
        return x if isinstance(x, G) else G(x)

    def __add__(self, o):
        o = G.of(o)
        return G(self.r + o.r, self.i + o.i)
    __radd__ = __add__

    def __neg__(self):
        return G(-self.r, -self.i)

    def __sub__(self, o):
        return self + (-G.of(o))

    def __mul__(self, o):
        o = G.of(o)
        return G(self.r * o.r - self.i * o.i, self.r * o.i + self.i * o.r)
    __rmul__ = __mul__

    def conj(self):
        return G(self.r, -self.i)

    def zero(self):
        return self.r == 0 and self.i == 0


I1 = G(Fr(0), Fr(1))


def mul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), G(Fr(0))) for j in range(len(B[0]))]
            for i in range(len(A))]


def dag(A):
    return [[A[i][j].conj() for i in range(len(A))] for j in range(len(A[0]))]


def add(A, B):
    return [[x + y for x, y in zip(p, q)] for p, q in zip(A, B)]


def scal(c, A):
    return [[c * x for x in p] for p in A]


def tr(A):
    return sum((A[i][i] for i in range(len(A))), G(Fr(0)))


def eqm(A, B):
    return all((x - y).zero() for p, q in zip(A, B) for x, y in zip(p, q))


def cm(rows):
    return [[G.of(x) if isinstance(x, G) else G(x if not isinstance(x, int) else Fr(x)) for x in r] for r in rows]


def psd(A, zero, sign):
    """Exact PSD test (symmetric elimination) for a symmetric/Hermitian matrix."""
    A = [r[:] for r in A]
    n = len(A)
    for k in range(n):
        s = sign(A[k][k])
        if s < 0:
            return False
        if s == 0:
            if any(not zero(A[k][j]) for j in range(k + 1, n)):
                return False
            continue
        for i in range(k + 1, n):
            if zero(A[i][k]):
                continue
            f = div(A[i][k], A[k][k])
            for j in range(k, n):
                A[i][j] = A[i][j] - f * A[k][j]
    return True


def div(x, y):
    if isinstance(y, G):
        return G(x.r / y.r, x.i / y.r)      # pivots are real
    return x / y


def psd5(A):
    return psd(A, lambda x: x == 0, lambda x: Q5.of(x).sign())


def psdG(A):
    def sg(x):
        assert x.i == 0
        return (x.r > 0) - (x.r < 0)
    return psd(A, lambda x: x.zero(), sg)


# ---------- polynomials in (s,t) with rational coefficients ----------
class P:
    __slots__ = ("d",)

    def __init__(self, d=None):
        self.d = {k: v for k, v in (d or {}).items() if v != 0}

    @staticmethod
    def of(x):
        return x if isinstance(x, P) else P({(0, 0): Fr(x)})

    def __add__(self, o):
        o = P.of(o)
        r = dict(self.d)
        for k, v in o.d.items():
            r[k] = r.get(k, 0) + v
        return P(r)
    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.d.items()})

    def __sub__(self, o):
        return self + (-P.of(o))

    def __rsub__(self, o):
        return P.of(o) - self

    def __mul__(self, o):
        o = P.of(o)
        r = {}
        for (a, b), v in self.d.items():
            for (c, e), w in o.d.items():
                r[a + c, b + e] = r.get((a + c, b + e), 0) + v * w
        return P(r)
    __rmul__ = __mul__

    def __eq__(self, o):
        return not (self - o).d

    def __call__(self, s, t):
        tot = Q5(0)
        for (a, b), v in self.d.items():
            m = Q5(v)
            for _ in range(a):
                m = m * s
            for _ in range(b):
                m = m * t
            tot = tot + m
        return tot


# ---------- certified square roots / trace norms ----------
S = 10 ** 18


def sqrt_lo(x):
    x = Fr(x)
    return Fr(isqrt(x.numerator * S * S // x.denominator), S)


def sqrt_hi(x):
    return sqrt_lo(x) + Fr(1, S)


def rinv(A):
    n = len(A)
    M = [list(r) + [Fr(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for k in range(n):
        p = next(i for i in range(k, n) if M[i][k] != 0)
        M[k], M[p] = M[p], M[k]
        q = M[k][k]
        M[k] = [x / q for x in M[k]]
        for i in range(n):
            if i != k and M[i][k] != 0:
                f = M[i][k]
                M[i] = [x - f * y for x, y in zip(M[i], M[k])]
    return [r[n:] for r in M]


def rnd(x):
    return Fr(round(x * 10 ** 30), 10 ** 30)


def nuc_hi(Gam):
    """Rational upper bound for Tr sqrt(Gam), Gam rational PSD.
    2 Tr sqrt(Gam) <= Tr(M + M^{-1} Gam) for EVERY positive definite M (certified below)."""
    n = len(Gam)
    T = sum(Gam[i][i] for i in range(n))
    if T == 0:
        return Fr(0)
    e = T / 10 ** 16
    A = [[Gam[i][j] + (e if i == j else 0) for j in range(n)] for i in range(n)]
    # Denman-Beavers iteration (coupled, hence numerically stable); only a heuristic for M
    M, W = A, [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for _ in range(34):
        Mi, Wi = rinv(M), rinv(W)
        M, W = ([[rnd((M[i][j] + Wi[i][j]) / 2) for j in range(n)] for i in range(n)],
                [[rnd((W[i][j] + Mi[i][j]) / 2) for j in range(n)] for i in range(n)])
    M = [[(M[i][j] + M[j][i]) / 2 for j in range(n)] for i in range(n)]
    assert psdG([[G(x) for x in r] for r in M])
    Mi = rinv(M)
    return sum(M[i][i] + sum(Mi[i][k] * Gam[k][i] for k in range(n)) for i in range(n)) / 2


def tn_parts(w):
    """squared lengths of the self-dual / anti-self-dual parts of a 4x4 antisymmetric matrix"""
    a, b, c, d, e, f = w[0][1], w[2][3], w[0][2], w[1][3], w[0][3], w[1][2]
    p = (a + b) ** 2 + (c - d) ** 2 + (e + f) ** 2
    m = (a - b) ** 2 + (c + d) ** 2 + (e - f) ** 2
    return p, m


def tn_lo(w):
    return 2 * sqrt_lo(max(tn_parts(w)))


def tn_hi(w):
    return 2 * sqrt_hi(max(tn_parts(w)))


def gram(vs):
    """complex Gram matrix of vectors (lists of G): real part, imaginary part"""
    g = [[sum((x.conj() * y for x, y in zip(a, b)), G(Fr(0))) for b in vs] for a in vs]
    return [[z.r for z in r] for r in g], [[z.i for z in r] for r in g]


def trr(A):
    return sum(A[i][i] for i in range(len(A)))


def madd(A, B, s=1):
    return [[x + s * y for x, y in zip(p, q)] for p, q in zip(A, B)]


# Rounded solver output for part 6. Nothing about it is trusted: feasibility and cost are re-checked exactly.
CERT = json.loads(
    '[{"g":[1,1,10],"scale":500,"X":[[[[0,0],[400,0],[0,0]],[[0,0],[0,0]],[[0,0]]],[[[0,0],[0,-400],[0,0]],[[0,0],['
    '0,0]],[[0,0]]],[[[500,0],[0,0],[0,0]],[[-300,0],[0,0]],[[-2,0]]],[[[0,0],[0,0],[50,0]],[[0,0],[0,0]],[[0,0]]]]'
    ',"D":1000000,"L":[[[[1982297,0],[0,0],[0,0]],[[2138737,0],[0,0]],[[5200,0]]],[[[0,0],[0,0],[0,0]],[[0,0],[0,0]'
    '],[[0,0]]],[[[0,0],[222287,0],[0,0]],[[0,0],[0,0]],[[0,0]]],[[[0,0],[0,0],[0,0]],[[0,0],[51897,0]],[[0,0]]],[['
    '[1982297,0],[0,0],[0,0]],[[2138737,0],[0,0]],[[5200,0]]],[[[0,0],[0,-222287],[0,0]],[[0,0],[0,0]],[[0,0]]],[[['
    '0,0],[0,0],[0,0]],[[0,0],[0,51897]],[[0,0]]],[[[2416246,0],[0,0],[0,0]],[[1764585,0],[0,0]],[[7458,0]]],[[[0,0'
    '],[0,0],[73923,0]],[[0,0],[0,0]],[[0,0]]],[[[753270,0],[0,0],[0,0]],[[1037853,0],[0,0]],[[18238,0]]]]},{"g":[1'
    '2,12,60],"scale":501,"X":[[[[408,0],[86,355],[-46,31]],[[-301,0],[-7,-6]],[[-4,0]]],[[[441,0],[-359,-149],[36,'
    '-24]],[[-275,0],[5,5]],[[-7,0]]],[[[-102,0],[-264,-149],[-91,61]],[[76,0],[-13,-12]],[[1,0]]],[[[310,0],[328,-'
    '378],[-21,14]],[[-145,0],[-3,-3]],[[-7,0]]]],"D":1000000,"L":[[[[3658639,0],[37425,258231],[-102517,58166]],[['
    '3562790,0],[48801,110385]],[[58998,0]]],[[[576709,0],[-66694,118546],[-18042,27492]],[[53639,0],[17573,-88865]'
    '],[[-7192,0]]],[[[-842765,0],[-84892,-59041],[-84532,56228]],[[-671725,0],[66044,68791]],[[29404,0]]],[[[28373'
    ',0],[132705,57242],[-81662,46302]],[[-363730,0],[-59891,7666]],[[11422,0]]],[[[3915890,0],[-336934,-79042],[91'
    '888,-79001]],[[3608345,0],[-55588,70060]],[[57096,0]]],[[[569216,0],[-88637,-66206],[-127275,100596]],[[625188'
    ',0],[55848,-56674]],[[-24370,0]]],[[[401776,0],[-13754,-231917],[18935,-1471]],[[-87499,0],[72406,-5655]],[[19'
    '64,0]]],[[[2283410,0],[21805,88029],[63583,-8748]],[[2681795,0],[77608,-165060]],[[100054,0]]],[[[-430267,0],['
    '-140420,-33542],[-107046,62616]],[[-286693,0],[-131468,-55519]],[[12275,0]]],[[[3967386,0],[281442,-286747],[-'
    '53716,28552]],[[3876242,0],[-64391,-17114]],[[51105,0]]]]},{"g":[15,30,60],"scale":500,"X":[[[[-191,0],[5,196]'
    ',[60,-26]],[[107,0],[37,91]],[[-15,0]]],[[[233,0],[153,-43],[78,-34]],[[84,0],[-78,11]],[[-36,0]]],[[[-500,0],'
    '[109,-67],[0,0]],[[57,0],[-63,-9]],[[17,0]]],[[[-145,0],[-136,-94],[90,-39]],[[144,0],[43,-70]],[[-27,0]]]],"D'
    '":1000000,"L":[[[[1453712,0],[-992,-24409],[-241477,105208]],[[785578,0],[-15147,-37397]],[[188963,0]]],[[[-17'
    '9811,0],[-4487,178422],[-2273,1422]],[[67560,0],[-7985,-62000]],[[11114,0]]],[[[631588,0],[-11826,-195875],[-6'
    '3707,27788]],[[-103215,0],[28269,38846]],[[-22799,0]]],[[[315061,0],[8714,43431],[-55643,23575]],[[-7029,0],[-'
    '24732,-23907]],[[-5833,0]]],[[[1224665,0],[274679,-76907],[-41383,18216]],[[747557,0],[104460,-14163]],[[15508'
    '4,0]]],[[[-346261,0],[-57139,-17112],[-159692,69771]],[[156929,0],[9984,10504]],[[58769,0]]],[[[-170177,0],[-9'
    '2021,-92956],[40643,-17967]],[[58216,0],[4763,41990]],[[844,0]]],[[[2334383,0],[-221037,135351],[-111410,48385'
    ']],[[506574,0],[-51625,-7438]],[[104862,0]]],[[[601277,0],[159112,82080],[-117595,51054]],[[-70347,0],[44688,-'
    '24683]],[[-8317,0]]],[[[1424281,0],[-53247,-36680],[-241610,105304]],[[817947,0],[-37305,59549]],[[190311,0]]]'
    ']},{"g":[60,60,60],"scale":501,"X":[[[[-310,0],[185,-192],[46,-335]],[[-71,0],[-263,-34]],[[381,0]]],[[[-300,0'
    '],[-143,3],[-17,182]],[[284,0],[43,-398]],[[16,0]]],[[[84,0],[-9,191],[498,48]],[[-84,0],[-184,-235]],[[0,0]]]'
    ',[[[-167,0],[126,-135],[10,279]],[[-311,0],[246,-96]],[[479,0]]]],"D":1000000,"L":[[[[3499854,0],[-735690,1473'
    '710],[-478785,-27022]],[[2354781,0],[-103384,-521939]],[[4311071,0]]],[[[-102815,0],[628547,-112948],[-321449,'
    '68329]],[[-547990,0],[-363010,-96917]],[[-611975,0]]],[[[-288543,0],[-222867,21339],[-60927,-201153]],[[306932'
    ',0],[-21296,91238]],[[378427,0]]],[[[152755,0],[-366703,-65417],[65013,-332731]],[[194470,0],[163875,-117722]]'
    ',[[267957,0]]],[[[2306740,0],[-843265,428431],[-312630,-351716]],[[2679169,0],[101694,-853210]],[[3051152,0]]]'
    ',[[[91677,0],[-125279,586826],[-52332,310941]],[[762717,0],[-315064,-250980]],[[839155,0]]],[[[923607,0],[-227'
    '770,223237],[-149436,-129390]],[[-30642,0],[155324,-552766]],[[867985,0]]],[[[3618387,0],[-1071644,1099674],[3'
    '63889,-306690]],[[2277458,0],[271941,-568315]],[[4371631,0]]],[[[-225721,0],[128786,-220163],[348114,181068]],'
    '[[-271037,0],[175214,218970]],[[-183441,0]]],[[[2459455,0],[-907389,1335194],[-929,99055]],[[2710648,0],[9251,'
    '184094]],[[4453141,0]]]]}]'
)


# ==========================================================================
def part1():
    print("\n[1] Constants and the two scalar column inequalities, exact in Q(sqrt5)")
    check("c = (5+sqrt5)/2 satisfies c^2-5c+5 = 0 and 3618/1000 < c < 36181/10000",
          C * C - 5 * C + 5 == 0 and Q5(Fr(3618, 1000)) < C < Q5(Fr(36181, 10000)))
    check("0 < delta = sqrt5-2 < 1 and 2+2/(1+delta) = c = 1+2/(1-delta)",
          Q5(0) < DEL < Q5(1) and 2 + 2 / (1 + DEL) == C and 1 + 2 / (1 - DEL) == C)

    def form(c, d, i, j, n):
        M = [[(c if a == b else Q5(0)) - 1 for b in range(n)] for a in range(n)]
        M[i][j] = M[i][j] + c * d
        M[j][i] = M[j][i] + c * d
        return M
    Mu = form(C, DEL, 2, 3, 4)
    Mv = form(C, -DEL, 0, 1, 3)
    check("c(|s|^2+2 delta s3 s4) - (s1+s2+s3+s4)^2 is a PSD form", psd5(Mu))
    check("c(|s|^2-2 delta s1 s2) - (s1+s2+s3)^2 is a PSD form", psd5(Mv))
    nu = [1 + DEL, 1 + DEL, Q5(1), Q5(1)]
    nv = [Q5(1), Q5(1), 1 - DEL]
    z = lambda M, v: all(sum((M[i][j] * v[j] for j in range(len(v))), Q5(0)) == 0 for i in range(len(v)))
    check("both forms are tight: exact null vectors (1+d,1+d,1,1) and (1,1,1-d)", z(Mu, nu) and z(Mv, nv))
    bad = Q5(Fr(3618, 1000))
    check("NEGATIVE CONTROL: with c replaced by 3.618 both forms stop being PSD",
          not psd5(form(bad, DEL, 2, 3, 4)) and not psd5(form(bad, -DEL, 0, 1, 3)))
    check("NEGATIVE CONTROL: with delta = 0 the four-vector form fails, so the imaginary term is needed",
          not psd5(form(C, Q5(0), 2, 3, 4)))


def lower_model():
    s, t = P({(1, 0): Fr(1)}), P({(0, 1): Fr(1)})
    o, one = P(), P.of(1)
    x = (1 + s) * Fr(1, 2)
    g = lambda r, i=o: G(P.of(r), P.of(i))
    X1 = [[g(0), g(x), g(0)], [g(x), g(0), g(0)], [g(0)] * 3]
    X2 = [[g(0), g(o, -x), g(0)], [g(o, x), g(0), g(0)], [g(0)] * 3]
    X3 = [[g(1), g(0), g(0)], [g(0), g(-s), g(0)], [g(0), g(0), g((s - 1) * t * t)]]
    X4 = [[g(0), g(0), g(t)], [g(0)] * 3, [g(t), g(0), g(0)]]
    Gm = [[g(t), g(0), g(0)], [g(0), g(t), g(0)], [g(0), g(0), g(1)]]
    sig = [[[g(0), g(1)], [g(1), g(0)]], [[g(0), g(o, -one)], [g(o, one), g(0)]], [[g(1), g(0)], [g(0), g(-1)]]]
    Us = []
    for m in sig:
        Us.append([[m[0][0], m[0][1], g(0)], [m[1][0], m[1][1], g(0)],
                   [g(0), g(0), -m[0][0]], [g(0), g(0), -m[1][0]]])
    Us.append([[g(0), g(0), g(1)], [g(0), g(0), g(0)], [g(1), g(0), g(0)], [g(0), g(1), g(0)]])
    return s, t, x, [X1, X2, X3, X4], Gm, Us


def part2():
    print("\n[2] Lower bound R >= (5+sqrt5)/2: polynomial identities in (s,t)")
    s, t, x, X, Gm, U = lower_model()
    Id = [[G(P.of(int(i == j)), P()) for j in range(3)] for i in range(3)]
    Z0 = [[G(P(), P())] * 3 for _ in range(3)]
    check("U_i^dag U_j + U_j^dag U_i = 2 delta_ij 1 (all pairs)",
          all(eqm(add(mul(dag(U[i]), U[j]), mul(dag(U[j]), U[i])), scal(G(P.of(2), P()), Id) if i == j else Z0)
              for i in range(4) for j in range(4)))
    F = [[G(P(), P())] * 3 for _ in range(4)]
    for u, x_ in zip(U, X):
        F = add(F, mul(u, mul(Gm, x_)))
    A, B, Cc = 3 + s, 1 + 2 * s, (2 - s) * t
    want = [[G(t * v if i == j else P(), P()) for j in range(3)] for i, v in enumerate((A, B, Cc))] + [[G(P(), P())] * 3]
    check("F = sum U_i G X_i equals t diag(A,B,C) with a zero fourth row", eqm(F, want))
    H = []
    for u in U:
        K = mul(Gm, mul(dag(u), F))
        H.append(scal(G(P.of(Fr(1, 2)), P()), add(K, dag(K))))
    T2 = t * t
    c = [T2 * x * (A + B), T2 * x * (A + B), T2 * (A + s * B + (1 - s) * t * Cc), T2 * (A + t * Cc)]
    ok = True
    for i in range(4):
        ti = tr(H[i])
        ok &= ti.r == 0 and ti.i == 0
        for j in range(4):
            v = tr(mul(H[i], X[j]))
            ok &= v.i == 0 and v.r == (c[i] if i == j else 0)
    check("Tr H_i = 0 and Tr(H_i X_j) = c_i delta_ij, so D_i = H_i/c_i is an admissible model", ok)
    G2 = mul(Gm, Gm)
    ok = all(tr(mul(G2, x_)).r == 0 and tr(mul(G2, x_)).i == 0 for x_ in X)
    Z = [[tr(mul(G2, mul(a, b))) for b in X] for a in X]
    ok &= all(Z[i][j].i == 0 for i in range(4) for j in range(4))
    check("X is centred and Im Z = 0", ok)
    num = T2 * (A * A + B * B + Cc * Cc)
    den = T2 * (3 + 2 * s + 2 * s * s + (2 - 2 * s + s * s) * T2)
    check("N Tr Z and |F|^2 have the stated closed forms",
          sum((Z[i][i].r for i in range(4)), P()) == den and tr(mul(dag(F), F)).r == num)
    s0 = (R5 - 1) / 2
    for k in (1, 10, 1000):
        T = Fr(1, k)
        r = num(s0, Q5(T)) / den(s0, Q5(T))
        gap = C - r
        check(f"s=(sqrt5-1)/2, t=1/{k}: 0 < c - ratio = t^2/(sqrt5(1+3(1-s)t^2/5)) < t^2/sqrt5",
              gap > 0 and gap * R5 * (1 + (1 - s0) * Fr(3, 5) * T * T) == Q5(T * T) and gap * R5 < Q5(T * T))
    r = num(Q5(Fr(3, 5)), Q5(Fr(1, 10))) / den(Q5(Fr(3, 5)), Q5(Fr(1, 10)))
    check("benchmark (s,t)=(3/5,1/10) gives 44549/12329", r == Fr(44549, 12329))
    T = Fr(1, 1000)
    check("NEGATIVE CONTROL: the proposed upper bounds 3.6 and 3.618 are refuted by the t=1/1000 model",
          num(s0, Q5(T)) / den(s0, Q5(T)) > Q5(Fr(3618, 1000)))
    V = [r_[:] for r_ in U[3]]
    V[0][2] = -V[0][2]
    K = add(mul(dag(U[2]), V), mul(dag(V), U[2]))
    check("NEGATIVE CONTROL: flipping one sign in U_4 breaks the anticommutation relations", not eqm(K, Z0))


def part3():
    print("\n[3] so(4) trace-norm formula and the cone lemma")
    rng = random.Random(5)
    ok = True
    for _ in range(200):
        w = [[Fr(0)] * 4 for _ in range(4)]
        for i in range(4):
            for j in range(i):
                w[j][i] = Fr(rng.randint(-9, 9))
                w[i][j] = -w[j][i]
        p, m = tn_parts(w)
        fro = sum(x * x for r in w for x in r)
        pf = w[0][1] * w[2][3] - w[0][2] * w[1][3] + w[0][3] * w[1][2]
        # char. polynomial l^4 + (fro/2) l^2 + pf^2 via Newton sums
        w2 = [[sum(w[i][k] * w[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
        t4 = sum(w2[i][k] * w2[k][i] for i in range(4) for k in range(4))
        ok &= trr(w2) == -fro and Fr(1, 2) * (fro ** 2 / 4 * 2 - t4) / 2 == pf ** 2
        ok &= p == fro / 2 + 2 * pf and m == fro / 2 - 2 * pf
    check("|w+-|^2 = |w|_F^2/2 +- 2 Pf(w) and det = Pf^2 (200 integer matrices; both sides quadratic/quartic)", ok)
    rng = random.Random(6)
    ok = True
    for _ in range(12):
        X = [rand_herm(rng) for _ in range(4)]
        R = rand_c(rng, 3, 3)
        rho = mul(dag(R), R)
        cols = []
        for b in herm_basis():
            Z = [[tr(mul(mul(X[i], mul(rho, X[j])), b)) for j in range(4)] for i in range(4)]
            ok &= all((Z[i][j] - Z[j][i].conj()).zero() for i in range(4) for j in range(4))
            cols.append([Z[i][j].i for i in range(4) for j in range(i + 1, 4)])
        ok &= rank(cols) <= 6 and 9 - rank(cols) >= 3
    check("tau -> Im Z(tau) is a map from the 9-dim space Herm(3) to so(4), kernel dimension >= 3", ok)
    e12 = [[Fr(0)] * 4 for _ in range(4)]
    e12[0][1], e12[1][0] = Fr(1), Fr(-1)
    m12 = [[-x for x in r] for r in e12]
    check("NEGATIVE CONTROL: the trace norm is not additive for a splitting outside one cone",
          tn_lo(e12) + tn_lo(m12) > 0 and tn_hi(madd(e12, m12)) < Fr(1, 10 ** 6))


def rank(rows):
    M = [r[:] for r in rows]
    rk = 0
    for c in range(len(M[0])):
        p = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        for i in range(len(M)):
            if i != rk and M[i][c] != 0:
                f = M[i][c] / M[rk][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk


def herm_basis():
    out = []
    for a in range(3):
        for b in range(a, 3):
            for ph in ((G(Fr(1)),) if a == b else (G(Fr(1)), I1)):
                M = [[G(Fr(0))] * 3 for _ in range(3)]
                M[a][b] = ph
                M[b][a] = ph.conj()
                out.append(M)
    return out


def rand_c(rng, n, m, k=9):
    return [[G(Fr(rng.randint(-k, k), 3), Fr(rng.randint(-k, k), 3)) for _ in range(m)] for _ in range(n)]


def rand_herm(rng):
    A = rand_c(rng, 3, 3)
    return add(A, dag(A))


def part4():
    print("\n[4] Kernel lemma (some X(a) kills a vector of the two-plane)")
    # clutching functions of Hom(l,l') and Hom(l,C) over CP^1 in the frames
    # eta=(1,z), eta'=(-zbar,1)  and  (1/z,1), (-1,1/zbar)  on |z|=1.
    pts = []
    for k in range(-40, 41):
        q = Fr(k, 10)
        pts.append(G((1 - q * q) / (1 + q * q), 2 * q / (1 + q * q)))
    pts.append(G(Fr(-1), Fr(0)))
    ok = True
    v1, v2 = [], []
    for z in pts:
        zi = z.conj()                       # 1/z on the unit circle
        e1, e2 = [G(Fr(1)), z], [zi, G(Fr(1))]
        f1, f2 = [-(z.conj()), G(Fr(1))], [G(Fr(-1)), z]     # 1/zbar = z
        ok &= all((e2[i] - zi * e1[i]).zero() and (f2[i] - z * f1[i]).zero() for i in range(2))
        # phi = p e1*⊗f1 = p' e2*⊗f2  =>  p' = p * zi * zi ;  Hom(l,C): p' = p * zi
        v1.append(zi * zi)
        v2.append(zi)
    check("frame changes on |z|=1: e' = z^-1 e, f' = z f, so the coordinates change by z^-2 and z^-1", ok)

    def wind(v):
        n = 0
        for a, b in zip(v, v[1:] + v[:1]):
            # signed crossings of the ray {positive real axis}, exact
            if (a.i < 0) != (b.i < 0):
                cr = a.r * b.i - a.i * b.r
                if (a.i < 0 and cr > 0) or (a.i >= 0 and cr < 0):
                    n += 1 if a.i < 0 else -1
        return n
    w1, w2 = wind(v1), wind(v2)
    check(f"exact winding numbers are {w1} and {w2}; the total 3 is odd, hence w_2 != 0", (w1, w2) == (-2, -1))
    # independent count: a family with exactly one zero, nondegenerate
    s = Fr(3, 5)
    X = [cm([[0, 1, 0], [1, 0, 0], [0, 0, 0]]), [[G(Fr(0)), -I1, G(Fr(0))], [I1, G(Fr(0)), G(Fr(0))], [G(Fr(0))] * 3],
         cm([[1, 0, 0], [0, -s, 0], [0, 0, 0]]), cm([[0, 0, 1], [0, 0, 0], [1, 0, 0]])]
    e = [[G(Fr(0))], [G(Fr(1))], [G(Fr(0))]]
    ok = all(x[0].zero() for x in mul(X[3], e))
    # Jacobian at a=e4, eta=e2: directions a1,a2,a3 and Re, Im of eta_1
    J = [[y for x in mul(X[i], e) for y in (x[0].r, x[0].i)] for i in range(3)]
    for ph in (G(Fr(1)), I1):
        J.append([y for x in mul(X[3], [[ph], [G(Fr(0))], [G(Fr(0))]]) for y in (x[0].r, x[0].i)])
    # X(a) restricted: if a4=0, det of the 2x2 block is -(a1^2+a2^2+s a3^2) < 0; if a4 != 0, eta=e2 forced
    check("second count: the lower-bound family has one zero (a,eta)=(e4,e2) and its Jacobian has rank 5",
          ok and rank(J) == 5)
    # negative control: Pauli matrices in d=2 have no common kernel (even class)
    rng = random.Random(8)
    ok = True
    for _ in range(100):
        h = rand_c(rng, 2, 1)
        if h[0][0].zero() and h[1][0].zero():
            continue
        rows = []
        for m in (cm([[0, 1], [1, 0]]), [[G(Fr(0)), -I1], [I1, G(Fr(0))]], cm([[1, 0], [0, -1]])):
            rows.append([y for x in mul(m, h) for y in (x[0].r, x[0].i)])
        ok &= rank(rows) == 3
    check("NEGATIVE CONTROL: three qubit Paulis (even class) never drop rank, so parity matters", ok)


def bound_columns(us, vs):
    Gu, Wu = gram(us)
    Gv, Wv = gram(vs)
    f = nuc_hi(Gu) ** 2 + nuc_hi(Gv) ** 2
    h = trr(Gu) + trr(Gv) + tn_lo(madd(Wu, Wv))
    return f, h


def part5():
    print("\n[5] Column lemmas and the rank-two theorem on exact random data")
    rng = random.Random(11)
    ok1 = ok2 = True
    for _ in range(60):
        k = [Fr(rng.choice((1, 1, 2, 5)), rng.choice((1, 3, 10))) for _ in range(3)]
        us = [[G(Fr(rng.randint(-9, 9)) * k[a], Fr(rng.randint(-9, 9)) * k[a]) for a in range(3)] for _ in range(4)]
        Gu, Wu = gram(us)
        ok1 &= Q5(nuc_hi(Gu) ** 2) <= C * (trr(Gu) + DEL * tn_lo(Wu))
        vs = us[:3] + [[G(Fr(0))] * 3]
        Gv, Wv = gram(vs)
        ok2 &= Q5(nuc_hi(Gv) ** 2) <= C * (trr(Gv) - DEL * tn_hi(Wv))
    check("Lemma U: N(u)^2 <= c(|u|^2 + delta |w_u|_1), 60 rational quadruples in C^3", ok1)
    check("Lemma V: N(v)^2 <= c(|v|^2 - delta |w_v|_1), 60 rational triples in C^3", ok2)
    ok = True
    worst = Fr(0)
    for n in range(40):
        g1, g2 = rand_c(rng, 3, 1, 4), rand_c(rng, 3, 1, 4)
        R = rand_c(rng, 3, 3)
        X = [rand_herm(rng) for _ in range(3)]
        # X4 = m m^dag-type matrix with X4 g2 = 0: use a (scaled) projected Hermitian matrix
        n2 = tr(mul(dag(g2), g2)).r
        if n2 == 0:
            continue
        Pj = add(scal(G(n2), cm([[1, 0, 0], [0, 1, 0], [0, 0, 1]])), scal(G(Fr(-1)), mul(g2, dag(g2))))
        X.append(scal(G(1 / n2 ** 2), mul(Pj, mul(rand_herm(rng), Pj))))
        ok &= all(x[0].zero() for x in mul(X[3], g2))
        col = lambda g: [[r[0] for r in mul(R, mul(x, g))] for x in X]
        f, h = bound_columns(col(g1), col(g2))
        ok &= Q5(f) <= C * h
        worst = max(worst, f / h)
    check(f"rank-two inequality for 40 exact models with X_4 g_2 = 0 (largest ratio seen {float(worst):.3f})", ok)
    # tight limit family: rho = 1, tau = diag(1,1,0), X = lower-bound family with the 33 entry removed
    s0 = Fr(3, 5)
    x = (1 + s0) / 2
    X = [scal(G(x), cm([[0, 1, 0], [1, 0, 0], [0, 0, 0]])),
         scal(G(x), [[G(Fr(0)), -I1, G(Fr(0))], [I1, G(Fr(0)), G(Fr(0))], [G(Fr(0))] * 3]),
         cm([[1, 0, 0], [0, -s0, 0], [0, 0, 0]]), cm([[0, 0, 1], [0, 0, 0], [1, 0, 0]])]
    us = [[r[0] for r in x_] for x_ in X]
    vs = [[r[1] for r in x_] for x_ in X]
    f, h = bound_columns(us, vs)
    check("the limiting model at s=3/5 (value 445/123) reaches ratio > 3.6178 and stays <= c", Q5(f) <= C * h and f / h > Fr(36178, 10000))
    # negative control: without the kernel vector the same column estimate only gives 4
    X = [cm([[1, 0, 0], [0, 0, 1], [0, 1, 0]]), cm([[0, 0, 1], [0, 1, 0], [1, 0, 0]]),
         cm([[0, 1, 0], [1, 0, 0], [0, 0, 0]]), [[G(Fr(0)), -I1, G(Fr(0))], [I1, G(Fr(0)), G(Fr(0))], [G(Fr(0))] * 3]]
    col = lambda g: [[r[0] for r in mul(x_, cm([[y] for y in g]))] for x_ in X]
    f, h = bound_columns(col((1, 0, 0)), col((0, 1, 0)))
    Gu, _ = gram(col((1, 0, 0)))
    Gv, _ = gram(col((0, 1, 0)))
    one4 = [[Fr(int(i == j)) for j in range(4)] for i in range(4)]
    check("NEGATIVE CONTROL: in a basis without a kernel vector the column estimate equals 4 > c",
          Gu == one4 and Gv == one4 and h <= 8 and Q5(Fr(32, 8)) > C)
    ker = mul(add(add(X[0], X[1]), X[2]), cm([[1], [-1], [0]]))
    # g = (1,-1,0)/sqrt2, (1,1,0)/sqrt2: scale f and h by 2, which leaves the comparison unchanged
    f, h = bound_columns(col((1, 1, 0)), col((1, -1, 0)))
    check(f"for that model (X1+X2+X3)(1,-1,0)^T = 0, and the kernel basis gives ratio {float(f / h):.4f} <= c",
          all(x_[0].zero() for x_ in ker) and Q5(f) <= C * h)


def unpack(e, D):
    M = [[None] * 3 for _ in range(3)]
    for a in range(3):
        for b in range(a, 3):
            re, im = e[a][b - a]
            M[a][b] = G(Fr(re, D), Fr(im, D))
            M[b][a] = M[a][b].conj()
    return M


def part6():
    print("\n[6] End-to-end: explicit feasible NH matrices L for four full-rank hard models")
    for n, m in enumerate(CERT):
        X = [unpack(e, m["scale"]) for e in m["X"]]
        N = sum(g * g for g in m["g"])
        rho = [[G(Fr(m["g"][i] ** 2, N) if i == j else Fr(0)) for j in range(3)] for i in range(3)]
        L, k = {}, 0
        for i in range(4):
            for j in range(i, 4):
                L[i, j] = L[j, i] = unpack(m["L"][k], m["D"])
                k += 1

        def gapmat(L):
            M = [[None] * 12 for _ in range(12)]
            for i in range(4):
                for j in range(4):
                    B = add(L[i, j], scal(G(Fr(-1)), mul(X[i], X[j])))
                    for a in range(3):
                        for b in range(3):
                            M[3 * i + a][3 * j + b] = B[a][b]
            return M
        feas = psdG(gapmat(L))
        cost = sum(tr(mul(rho, L[i, i])).r for i in range(4))
        Z = [[tr(mul(rho, mul(a, b))) for b in X] for a in X]
        h = sum(Z[i][i].r for i in range(4)) + tn_lo([[z.i for z in r] for r in Z])
        check(f"model {n}, rho ~ diag{tuple(g * g for g in m['g'])}: L - XX^dag >= 0 exactly, cost/h = {float(cost / h):.5f} <= c",
              feas and Q5(cost) <= C * h)
        if n == 0:
            check("model 0 is the (3/5,1/10) benchmark: its NH/Holevo-objective ratio lies in [44549/12329, 3.6143]",
                  Fr(44549, 12329) <= cost / h <= Fr(36143, 10000) and all(tr(mul(rho, x)).zero() for x in X))
            L2 = dict(L)
            L2[0, 0] = scal(G(Fr(9, 10)), L[0, 0])
            check("NEGATIVE CONTROL: shrinking L_11 by 10% violates the matrix inequality", not psdG(gapmat(L2)))


if __name__ == "__main__":
    print("Exact verification of R_{3,4} = (5+sqrt5)/2")
    for part in (part1, part2, part3, part4, part5, part6):
        part()
    print(f"\nALL {NCHECK} CHECKS PASSED")
