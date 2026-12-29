#!/usr/bin/env python3
"""Exact verifier for: twelve expectation values identify every qutrit gate, N(3) <= 12.

Python 3 standard library only. No floating point is used anywhere.
Run:  python3 -I -B verify_all.py

The twelve numbers are the real and imaginary parts of
  v_s1 = 10 U_s1 U*_33 + U_s3 U*_32 ,   v_s2 = 10 U_s2 U*_33 - U_s3 U*_31   (s = 1, 2)
  q_1  = U_11 U*_32 - U_31 U*_22 ,      q_2  = U_21 U*_32 + U_31 U*_12 .
Section numbers refer to proof.md.
"""
import random
import sys
from fractions import Fraction as F
from itertools import permutations
from math import gcd

COUNT = 0


def ok(cond, text):
    global COUNT
    if not cond:
        print("FAIL  " + text)
        print("RESULT: FAILED")
        sys.exit(1)
    COUNT += 1
    print("ok %2d  %s" % (COUNT, text))


# ------------------------------------------------------------ Gaussian rationals and matrices
class C:
    __slots__ = ("r", "i")

    def __init__(self, r=0, i=0):
        self.r, self.i = F(r), F(i)

    def __add__(self, o):
        o = cx(o)
        return C(self.r + o.r, self.i + o.i)
    __radd__ = __add__

    def __neg__(self):
        return C(-self.r, -self.i)

    def __sub__(self, o):
        return self + (-cx(o))

    def __mul__(self, o):
        o = cx(o)
        return C(self.r * o.r - self.i * o.i, self.r * o.i + self.i * o.r)
    __rmul__ = __mul__

    def conj(self):
        return C(self.r, -self.i)

    def abs2(self):
        return self.r * self.r + self.i * self.i

    def inv(self):
        n = self.abs2()
        return C(self.r / n, -self.i / n)

    def __eq__(self, o):
        o = cx(o)
        return self.r == o.r and self.i == o.i
    __hash__ = None


def cx(x):
    return x if isinstance(x, C) else C(x)


I1 = C(0, 1)


def mat(rows):
    return [[cx(x) for x in r] for r in rows]


def eye(n):
    return mat([[int(i == j) for j in range(n)] for i in range(n)])


def mul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), C()) for j in range(len(B[0]))] for i in range(len(A))]


def add(A, B, s=1):
    return [[x + y * s for x, y in zip(p, q)] for p, q in zip(A, B)]


def scale(A, z):
    return [[x * z for x in r] for r in A]


def dag(A):
    return [[A[i][j].conj() for i in range(len(A))] for j in range(len(A[0]))]


def app(A, x):
    return [sum((a * b for a, b in zip(r, x)), C()) for r in A]


def inverse(A):
    n = len(A)
    M = [list(r) + e for r, e in zip(A, eye(n))]
    for i in range(n):
        p = next(k for k in range(i, n) if M[k][i].abs2() != 0)
        M[i], M[p] = M[p], M[i]
        z = M[i][i].inv()
        M[i] = [x * z for x in M[i]]
        for k in range(n):
            if k != i:
                f = M[k][i]
                M[k] = [x - f * y for x, y in zip(M[k], M[i])]
    return [r[n:] for r in M]


def rank(rows):
    M = [list(map(F, r)) for r in rows]
    rk = 0
    for c in range(len(M[0])):
        p = next((k for k in range(rk, len(M)) if M[k][c] != 0), None)
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        for k in range(rk + 1, len(M)):
            f = M[k][c] / M[rk][c]
            M[k] = [x - f * y for x, y in zip(M[k], M[rk])]
        rk += 1
        if rk == len(M):
            break
    return rk


def unitary(U):
    return mul(U, dag(U)) == eye(len(U))


def same_gate(U, V):
    """equality case of Cauchy-Schwarz: V = phase * U iff |Tr U^dagger V|^2 = d^2"""
    T = mul(dag(U), V)
    return sum((T[i][i] for i in range(len(T))), C()).abs2() == len(U) ** 2


def cayley(n, rng, m=3):
    H = [[C()] * n for _ in range(n)]
    rr = lambda: F(rng.randint(-m, m), rng.randint(1, 3))
    for i in range(n):
        H[i][i] = C(rr())
        for j in range(i + 1, n):
            z = C(rr(), rr())
            H[i][j], H[j][i] = z, z.conj()
    iH = scale(H, I1)
    return mul(add(eye(n), iH, -1), inverse(add(eye(n), iH)))


def su2(rng):
    x = [F(rng.randint(-4, 4), rng.randint(1, 3)) for _ in range(3)]
    n = sum(t * t for t in x)
    p = [2 * t / (1 + n) for t in x] + [(1 - n) / (1 + n)]
    a, b = C(p[0], p[1]), C(p[2], p[3])
    return [[a, b], [-b.conj(), a.conj()]]


def circle(t):
    t = F(t)
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


# ------------------------------------------------------------ the twelve observables
AL, BE = 10, 1
# each complex number is a list of (coefficient, (a,b), (c,d)) meaning coefficient * U_ab * conj(U_cd)
def v_forms(al=AL, be=BE):
    out = []
    for s in (1, 2):
        out.append([(al, (s, 1), (3, 3)), (be, (s, 3), (3, 2))])
        out.append([(al, (s, 2), (3, 3)), (-be, (s, 3), (3, 1))])
    return out


Q_FORMS = [[(1, (1, 1), (3, 2)), (-1, (3, 1), (2, 2))], [(1, (2, 1), (3, 2)), (1, (3, 1), (1, 2))]]


def hermitian(form, part):
    """9x9 Hermitian H with <U|H|U> = Re or Im of the form; |U> has entry U_ab at index 3(a-1)+(b-1)"""
    H = [[C()] * 9 for _ in range(9)]
    for co, (a, b), (c, d) in form:
        z = C(co) if part == 0 else C(0, -co)          # Im w = Re(-i w)
        x, y = 3 * (a - 1) + b - 1, 3 * (c - 1) + d - 1
        H[y][x] = H[y][x] + z * F(1, 2)
        H[x][y] = H[x][y] + z.conj() * F(1, 2)
    return H


def expval(H, U):
    vec = [x for r in U for x in r]
    z = C()
    for y in range(9):
        for x in range(9):
            if H[y][x].abs2():
                z = z + vec[y].conj() * H[y][x] * vec[x]
    assert z.i == 0
    return z.r


def twelve(al=AL, be=BE, q=Q_FORMS):
    return [hermitian(f, p) for f in v_forms(al, be) + q for p in (0, 1)]


def vmat(U, al=AL, be=BE):
    k = lambda a, b: U[a - 1][b - 1]
    return [[k(s, 1) * k(3, 3).conj() * al + k(s, 3) * k(3, 2).conj() * be,
             k(s, 2) * k(3, 3).conj() * al - k(s, 3) * k(3, 1).conj() * be] for s in (1, 2)]


def qvec(U):
    k = lambda a, b: U[a - 1][b - 1]
    return [k(1, 1) * k(3, 2).conj() - k(3, 1) * k(2, 2).conj(), k(2, 1) * k(3, 2).conj() + k(3, 1) * k(1, 2).conj()]


def normal(c, s):
    return mat([[-c, 0, s], [0, 1, 0], [s, 0, c]])


def gate(g, z, h, c, s):
    G = [[g[0][0], g[0][1], C()], [g[1][0], g[1][1], C()], [C(), C(), cx(z)]]
    H = [[h[0][0], h[0][1], C()], [h[1][0], h[1][1], C()], [C(), C(), C(1)]]
    return mul(mul(G, normal(c, s)), H)


def W(p, t, c, mu):
    return [p * t * c + mu * p * p, t * t + mu * c * p * t]


def pauli(p, q, x, z):
    """p + i q (x sigma_x + z sigma_z)"""
    return [[C(p, q * z), C(0, q * x)], [C(0, q * x), C(p, -q * z)]]


def axes(c, s, al=AL, be=BE):
    A, B = al * al * c * c + be * be * s * s, be * be * s * s - al * al * c * c
    return (2 * al * be * c * c, -A), (-2 * al * be * c, B)


def residual(c, s, k, al=AL, be=BE):
    """K, L on the residual circle, rational: p^2 + q^2 N^2 = r^2"""
    n, m = axes(c, s, al, be)
    N2 = n[0] ** 2 + n[1] ** 2
    k = F(k)
    p, q, r = N2 - k * k, 2 * k, N2 + k * k
    return scale(pauli(p, -q, *m), 1 / r), scale(pauli(p, q, *n), 1 / r)


# ------------------------------------------------------------ polynomials: dict exponent tuple -> int
def padd(p, q, s=1):
    r = dict(p)
    for e, x in q.items():
        r[e] = r.get(e, 0) + s * x
        if r[e] == 0:
            del r[e]
    return r


def pmul(p, q):
    r = {}
    for e, x in p.items():
        for f, y in q.items():
            g = tuple(a + b for a, b in zip(e, f))
            r[g] = r.get(g, 0) + x * y
    return {e: x for e, x in r.items() if x}


def psum(ps):
    r = {}
    for p in ps:
        r = padd(r, p)
    return r


def ppow(p, n, one):
    r = one
    for _ in range(n):
        r = pmul(r, p)
    return r


def det4(M):
    tot = {}
    for pi in permutations(range(4)):
        sg = 1
        for i in range(4):
            for j in range(i):
                if pi[j] > pi[i]:
                    sg = -sg
        t = {(0,) * 3: sg}
        for i in range(4):
            t = pmul(t, M[i][pi[i]])
            if not t:
                break
        tot = padd(tot, t)
    return tot


def resultant(al, be):
    """Section 6: resultant in y of the two quadratics, as a polynomial in (c, tau, mu)"""
    one = {(0, 0, 0): 1}
    K = lambda x: {(0, 0, 0): x} if x else {}
    c, tau, mu = {(1, 0, 0): 1}, {(0, 1, 0): 1}, {(0, 0, 1): 1}
    c2 = pmul(c, c)
    s2 = padd(one, c2, -1)
    A = padd(pmul(K(al * al), c2), pmul(K(be * be), s2))
    B = padd(pmul(K(be * be), s2), pmul(K(al * al), c2), -1)
    neg = lambda p: pmul(K(-1), p)
    x = pmul(K(-2 * al * be), c2)
    X0 = [[neg(A), x], [x, A]]                                         # Xi_0
    y = pmul(K(-2 * al * be), c)
    M0 = [[B, y], [y, neg(B)]]                                         # M_0
    assert pmul(M0[0][0], M0[0][0]) and padd(pmul(A, A), pmul(x, x)) == padd(pmul(B, B), pmul(y, y))
    # linear forms in y = (y1, y2) are pairs; quadratic forms are triples (y1^2, y1 y2, y2^2)
    def prod(a, b):
        return [pmul(a[0], b[0]), padd(pmul(a[0], b[1]), pmul(a[1], b[0])), pmul(a[1], b[1])]
    qadd = lambda a, b, s=1: [padd(u, w, s) for u, w in zip(a, b)]
    qs = lambda k, a: [pmul(k, u) for u in a]

    def W2(a, b):
        """2 W(a, b), polar form of W(p,t) = (c p t + mu p^2, t^2 + mu c p t)"""
        pt = qadd(prod(a[0], b[1]), prod(a[1], b[0]))
        return [qadd(qs(c, pt), qs(pmul(K(2), mu), prod(a[0], b[0]))),
                qadd(qs(K(2), prod(a[1], b[1])), qs(pmul(mu, c), pt))]
    Y = [(one, {}), ({}, one)]
    XY = [(X0[0][0], X0[0][1]), (X0[1][0], X0[1][1])]
    lhs = [qs(pmul(K(2), tau), w) for w in W2(Y, XY)]                   # 2 * (2 tau W(y, Xi0 y))
    inner = [qadd(qs(tau, a), b, -1) for a, b in zip(W2(Y, Y), W2(XY, XY))]
    rhs = [qadd(qs(M0[i][0], inner[0]), qs(M0[i][1], inner[1])) for i in (0, 1)]
    E = [qadd(l, r, -1) for l, r in zip(lhs, rhs)]
    E = [[{e: x // 2 for e, x in u.items()} for u in q] for q in E if all(x % 2 == 0 for u in q for x in u.values())]
    assert len(E) == 2
    z = {}
    R = det4([[E[0][0], E[0][1], E[0][2], z], [z, E[0][0], E[0][1], E[0][2]],
              [E[1][0], E[1][1], E[1][2], z], [z, E[1][0], E[1][1], E[1][2]]])
    return R, E


def div_one_minus_c2(p):
    """exact division by 1 - c^2"""
    q, p = {}, dict(p)
    while p:
        e = min(p)                    # lowest power of c
        if e[0] > 60:
            return None
        x = p[e]
        q[e] = x
        p = padd(p, {e: x, (e[0] + 2,) + e[1:]: -x}, -1)
    return q


# univariate polynomials: list of ints or Fractions, lowest degree first
def utrim(p):
    while p and p[-1] == 0:
        p = p[:-1]
    return p


def ueval(p, x):
    r = F(0)
    for a in reversed(p):
        r = r * x + a
    return r


def umul(p, q):
    r = [0] * (len(p) + len(q) - 1) if p and q else []
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def uadd(p, q, s=1):
    n = max(len(p), len(q))
    return utrim([(p[i] if i < len(p) else 0) + s * (q[i] if i < len(q) else 0) for i in range(n)])


def prim(p):
    """scale by a positive rational to a primitive integer polynomial"""
    p = [F(x) for x in p]
    d = 1
    for x in p:
        d = d * x.denominator // gcd(d, x.denominator)
    z = [int(x * d) for x in p]
    g = 0
    for x in z:
        g = gcd(g, x)
    return [x // g for x in z]


def urem(p, q):
    p, q = [F(x) for x in p], [F(x) for x in q]
    while len(p) >= len(q):
        f = p[-1] / q[-1]
        k = len(p) - len(q)
        p = [x - (f * q[i - k] if i >= k else 0) for i, x in enumerate(p)][:-1]
        p = utrim(p)
    return p


def sturm(p):
    ch = [prim(p), prim([i * a for i, a in enumerate(p)][1:])]
    while len(ch[-1]) > 1:
        r = urem(ch[-2], ch[-1])
        if not r:
            break
        ch.append(prim([-x for x in r]))
    return ch


def changes(vals):
    v = [x for x in vals if x != 0]
    return sum(1 for a, b in zip(v, v[1:]) if (a > 0) != (b > 0))


def roots_in(p, a, b):
    """number of distinct real roots in (a, b]; a or b may be None for -inf, +inf"""
    ch = sturm(p)
    end = lambda x, sg: [ueval(q, x) for q in ch] if x is not None else [q[-1] * (sg ** (len(q) - 1)) for q in ch]
    return changes(end(a, -1)) - changes(end(b, 1))


def disc4(e, d, c, b, a):
    """discriminant of a u^4 + b u^3 + c u^2 + d u + e; coefficients are univariate polynomials"""
    T = [(256, "aaaeee"), (-192, "aabdee"), (-128, "aaccee"), (144, "aacdde"), (-27, "aadddd"), (144, "abbcee"),
         (-6, "abbdde"), (-80, "abccde"), (18, "abcddd"), (16, "acccce"), (-4, "acccdd"), (-27, "bbbbee"),
         (18, "bbbcde"), (-4, "bbbddd"), (-4, "bbccce"), (1, "bbccdd")]
    env = dict(a=a, b=b, c=c, d=d, e=e)
    tot = []
    for co, w in T:
        t = [co]
        for ch in w:
            t = umul(t, env[ch])
        tot = uadd(tot, t)
    return tot


def shift(p, x0):
    r = []
    for a in reversed(p):
        r = uadd(umul(r, [x0, 1]), [a])
    return r


def quartics(al, be):
    """Section 6-7: G_+ and G_- as polynomials in (k, u): list over powers of u of polynomials in k.

    c^2 = be^2 k / (al^2 + be^2 k), tau = u N^2.  Positive factors are removed."""
    R, _ = resultant(al, be)
    Q = div_one_minus_c2(R)
    if Q is None:
        return None
    a = [{e[:2]: x for e, x in Q.items() if e[2] == j} for j in range(5)]
    if any(e[2] > 4 for e in Q) or a[4] != a[0] or a[3] != pmul({(0, 0): -1}, a[1]):
        return None
    out = []
    P, S = al * al, be * be
    d = [P, S]                                     # al^2 + be^2 k
    nn = uadd([P * P * S * S * x for x in (1, 2, 1)], [0, 0, 4 * P * S * S * S])   # N^2 d^2
    for sg in (1, -1):
        G = padd(a[2], a[4], 2 * sg)
        if any(e[0] % 2 for e in G):
            return None
        top = max(e[0] // 2 + 2 * e[1] for e in G)
        rows = [[] for _ in range(5)]
        for (i, j), x in G.items():
            t = [x]
            for _ in range(i // 2):
                t = umul(t, [0, S])
            for _ in range(j):
                t = umul(t, nn)
            for _ in range(top - i // 2 - 2 * j):
                t = umul(t, d)
            rows[j] = uadd(rows[j], t)
        out.append(rows)
    return out


def strip_common(rows, fac, times):
    for _ in range(times):
        new = []
        for p in rows:
            q, p = [F(0)] * max(1, len(p) - len(fac) + 1), [F(x) for x in p]
            for i in range(len(p) - len(fac), -1, -1):
                f = p[i + len(fac) - 1] / fac[-1]
                q[i] = f
                for j, y in enumerate(fac):
                    p[i + j] -= f * y
            if any(p):
                return None
            new.append(utrim(q))
        rows = new
    return rows


def content(rows):
    g = 0
    for p in rows:
        for x in p:
            if F(x).denominator != 1:
                return None
            g = gcd(g, int(x))
    return [[int(x) // g for x in p] for p in rows]


K0 = 10


def positive_certificate(rows):
    """True only if sum rows[j](k) u^j > 0 is proved for all k > 0, u >= 0"""
    lead, const = rows[4], rows[0]
    if not (all(x >= 0 for x in lead) and any(lead) and all(x >= 0 for x in const) and any(const)):
        return False
    if not all(x > 0 for p in rows for x in shift(p, K0)):               # k >= K0
        return False
    D = disc4(*rows)
    if not D:
        return False
    while D[0] == 0:                                                      # factor k^j, k > 0
        D = D[1:]
    if roots_in(D, 0, K0) != 0:                                           # 0 < k <= K0
        return False
    return roots_in([sum(p) for p in rows], None, None) == 0              # k = 1: no real root


# table of Section 7: coefficient of u^j, powers k^0 .. k^7
TABLE_PLUS = [
    [1562500, 9390625, 23718750, 32236250, 24890000, 10385700, 1859000, 17576],
    [-18750000, -87812500, -159251250, -131843750, -36862600, 11469200, 6743048, 66248],
    [84375000, 332968750, 499696250, 348731250, 118027700, 30105200, 9878544, 93288],
    [-168750000, -641062500, -868018750, -434301250, 21843200, 67345600, 6963944, 58136],
    [126562500, 536765625, 889355000, 709127500, 266422900, 38323900, 1969448, 13520]]
TABLE_MINUS = [
    [1562500, 9390625, 23718750, 32236250, 24890000, 10385700, 1859000, 17576],
    [-18750000, -87812500, -159251250, -131843750, -36862600, 11469200, 6743048, 66248],
    [84375000, 332968750, 499696250, 348701250, 117967400, 30073400, 9878232, 93288],
    [-168750000, -641062500, -868018750, -434201250, 21724200, 67282000, 6963320, 58136],
    [126562500, 536765625, 889355000, 709097500, 266362600, 38292100, 1969136, 13520]]


def main():
    rng = random.Random(70)
    H = twelve()
    vals = lambda S, U: [expval(h, U) for h in S]

    print("Part A. The observables (Section 2)")
    ok(len(H) == 12 and all(dag(h) == h for h in H), "twelve explicit Hermitian 9x9 matrices")
    us = [cayley(3, rng) for _ in range(16)]
    ok(all(map(unitary, us)), "16 exact rational unitary test gates")
    ok(all(vals(H, U) == [x for r in vmat(U) for z in r for x in (z.r, z.i)] + [x for z in qvec(U) for x in (z.r, z.i)]
           for U in us), "<U|H_k|U> are the real and imaginary parts of v and q")
    ok(rank([[1] + vals(H, U) for U in us]) == 13, "the twelve functions and the constant 1 are linearly independent")
    ph = C(F(3, 5), F(4, 5))
    ok(all(vals(H, scale(U, ph)) == vals(H, U) for U in us[:4]), "a global phase changes nothing")

    print("Part B. Normal form (Section 3)")
    good = good2 = good3 = True
    for _ in range(20):
        c, s = circle(F(rng.randint(0, 12), 12))
        g, h, z = cayley(2, rng), su2(rng), C(*circle(F(rng.randint(-9, 9), 7)))
        U = gate(g, z, h, c, s)
        vc = mat([[-AL * c * c, -BE * s * s], [0, AL * c]])
        good &= unitary(U) and vmat(U) == scale(mul(mul(g, vc), h), z.conj())
        good2 &= sum(x.abs2() for r in vmat(U) for x in r) == AL ** 2 * c ** 4 + BE ** 2 * s ** 4 + AL ** 2 * c ** 2
        U = gate(g, 1, h, c, s)
        mu = (g[0][0] * g[1][1] - g[0][1] * g[1][0]).conj()
        w = W(h[0][0], h[0][1].conj(), c, mu)
        good3 &= mu.abs2() == 1 and qvec(U) == [x * (-s) for x in app(g, w)]
    ok(good, "v(U) = z* g v_c h with v_c = [[-10c^2, -s^2], [0, 10c]]")
    ok(good2 and AL ** 2 - 2 * BE ** 2 > 0, "|v|^2 = 100c^4 + s^4 + 100c^2, increasing in c because 100 > 2")
    ok(good3, "q(U) = -s g W(a, b*), W(p,t) = (c p t + mu p^2, t^2 + mu c p t), |mu| = 1")

    print("Part C. The strata |U_33| = 1 and U_33 = 0 (Section 4)")
    good = True
    for _ in range(6):
        U = gate(cayley(2, rng), 1, su2(rng), 1, 0)
        good &= [[U[i][j] * AL for j in (0, 1)] for i in (0, 1)] == vmat(U)
    ok(good, "|U_33| = 1: v = 10 (upper-left block), so v gives the gate")
    good = good2 = True
    dg = lambda x, y: [[x, C()], [C(), y]]
    for _ in range(12):
        lam, nu = C(*circle(F(rng.randint(-9, 9), 5))), C(*circle(F(rng.randint(-9, 9), 4)))
        if rng.random() < .4:
            nu = lam * lam
        g, h = cayley(2, rng), su2(rng)
        U = gate(g, 1, h, 0, 1)
        V = gate(mul(g, dg(lam, nu)), 1, mul(dg(lam, lam.conj()), h), 0, 1)
        good &= vmat(U) == vmat(V)
        good2 &= (vals(H, U) == vals(H, V)) == same_gate(U, V) == (nu == lam * lam)
    ok(good, "U_33 = 0: the gates with equal v form the family K = diag(l, n), L = diag(l, l*)")
    ok(good2, "U_33 = 0: q is equal only for n = l^2, and then the gates are equal")

    print("Part D. The residual circle for 0 < |U_33| < 1 (Section 5)")
    good = good2 = good3 = True
    for _ in range(30):
        c, s = circle(F(rng.randint(1, 19), 20))
        K, L = residual(c, s, rng.choice([1, 2, 3, 5, 9, 17, 40, F(7, 3), F(90, 7)]))
        vc = mat([[-AL * c * c, -BE * s * s], [0, AL * c]])
        good &= unitary(K) and unitary(L) and mul(mul(K, vc), L) == vc
        for M, w in ((mul(dag(vc), vc), axes(c, s)[0]), (mul(vc, dag(vc)), axes(c, s)[1])):
            good2 &= M[0][1] == s * s * w[0] / 2 and M[0][0] - M[1][1] == C(s * s * w[1])
        g, h = cayley(2, rng), su2(rng)
        U, V = gate(g, 1, h, c, s), gate(mul(g, K), 1, mul(L, h), c, s)
        mu = (g[0][0] * g[1][1] - g[0][1] * g[1][0]).conj()
        x = [h[0][0], h[0][1].conj()]
        Lam = [[L[0][0], -L[0][1]], [-L[1][0], L[1][1]]]
        good3 &= vmat(U) == vmat(V) and qvec(V) == [t * (-s) for t in app(mul(g, K), W(*app(Lam, x), c, mu))]
        good3 &= not same_gate(U, V) and qvec(U) != qvec(V)
    ok(good2, "v_c^+ v_c and v_c v_c^+ have the axes n and m of Section 5")
    ok(good, "K v_c L = v_c on the circle (30 exact points)")
    ok(good3, "30 exact pairs on the circle: equal v, q transforms by Lambda, q differs")

    print("Part E. The resultant (Section 6), exact polynomial algebra")
    R, E = resultant(AL, BE)
    Q = div_one_minus_c2(R)
    ok(Q is not None, "the resultant is divisible by 1 - c^2")
    a = [{e[:2]: x for e, x in Q.items() if e[2] == j} for j in range(5)]
    ok(max(e[2] for e in Q) == 4 and a[4] == a[0] and a[3] == pmul({(0, 0): -1}, a[1]),
       "R/(1-c^2) = a4 (mu^4 + 1) + a3 (mu^3 - mu) + a2 mu^2")
    pe = lambda p, *x: sum((F(co) * x[0] ** e[0] * x[1] ** e[1] * (x[2] if len(x) > 2 else 1) ** (e[2] if len(e) > 2 else 0)
                            for e, co in p.items()), F(0))
    good = True                      # the quadratics agree with the matrix equation, at exact complex points
    for _ in range(20):
        c, s = circle(F(rng.randint(1, 19), 20))
        u = F(rng.randint(0, 9), rng.randint(1, 5))
        n, m = axes(c, s)
        N2 = n[0] ** 2 + n[1] ** 2
        tau, muv = u * N2, F(rng.randint(-5, 5), 3)
        Xi, M0 = mat([[n[1], -n[0]], [-n[0], -n[1]]]), mat([[m[1], m[0]], [m[0], -m[1]]])
        y = [C(rng.randint(-4, 4), rng.randint(-4, 4)) for _ in range(2)]
        Xy = app(Xi, y)
        w = lambda t: W(t[0], t[1], c, C(muv))
        pol = [(p - q) * F(1, 4) for p, q in zip(w([i + j for i, j in zip(y, Xy)]), w([i - j for i, j in zip(y, Xy)]))]
        rh = app(M0, [p * tau - q for p, q in zip(w(y), w(Xy))])
        for i in (0, 1):
            co = [pe(E[i][j], c, tau, muv) for j in range(3)]
            good &= y[0] * y[0] * co[0] + y[0] * y[1] * co[1] + y[1] * y[1] * co[2] == pol[i] * (2 * tau) - rh[i]
    ok(good, "the two quadratics are 2 tau W(y, X y) - M(tau W(y) - W(X y)) (20 exact points)")
    good = True                      # half-angle identity (6): same zero condition as K W(Lam x) = W(x)
    for _ in range(20):
        c, s = circle(F(rng.randint(1, 19), 20))
        n, m = axes(c, s)
        N2, k = n[0] ** 2 + n[1] ** 2, F(rng.randint(1, 60), rng.randint(1, 5))
        C_, S_ = N2 - k * k, 2 * k                    # cos : N sin = C_ : S_ N^2, common factor r
        r = N2 + k * k
        mu = C(*circle(F(rng.randint(-9, 9), 5)))
        y = [C(rng.randint(-4, 4), rng.randint(-4, 4)) for _ in range(2)]
        f = lambda sg: app(scale(pauli(C_, -sg * S_, *m), 1 / r), W(*app(scale(pauli(C_, sg * S_, -n[0], n[1]), 1 / r), y), c, mu))
        diff = [p - q for p, q in zip(f(1), f(-1))]
        Xi, M0 = mat([[n[1], -n[0]], [-n[0], -n[1]]]), mat([[m[1], m[0]], [m[0], -m[1]]])
        Xy = app(Xi, y)
        w = lambda t: W(t[0], t[1], c, mu)
        pol = [(p - q) * F(1, 4) for p, q in zip(w([i + j for i, j in zip(y, Xy)]), w([i - j for i, j in zip(y, Xy)]))]
        rh = app(M0, [p * (F(C_) ** 2) - q * (F(S_) ** 2) for p, q in zip(w(y), w(Xy))])
        want = [(p * (2 * F(C_) ** 2) - q) * I1 * (2 * F(S_) / r ** 3) for p, q in zip(pol, rh)]
        good &= diff == want
    ok(good, "the half-angle form of the condition on q (20 exact points)")

    print("Part F. Positivity certificate (Section 7)")
    rows = quartics(AL, BE)
    ok(rows is not None, "a2 + 2 a4 and a2 - 2 a4 are even in c")
    rows = [content(strip_common(r, [25, 50, 26], 3)) for r in rows]
    ok(rows == [TABLE_PLUS, TABLE_MINUS], "after removal of (26k^2+50k+25)^3 they are the tables G_+ and G_- of proof.md")
    good = True
    for sg, r in zip((1, -1), rows):
        for k in map(F, range(1, 13)):
            u, X = F(3 * k + 1, 7), k / (100 + k)
            N2 = 400 * X * X + (100 * X + 1 - X) ** 2
            left = sum((x * X ** (e[0] // 2) * (u * N2) ** e[1] for e, x in padd(a[2], a[4], 2 * sg).items()), F(0))
            right = ueval([ueval(p, k) for p in r], u) * (26 * k * k + 50 * k + 25) ** 3 * 2 ** 24 * 5 ** 12 / (100 + k) ** 13
            good &= left == right
    ok(good, "a2 +- 2 a4 = 2^24 5^12 (26k^2+50k+25)^3 G_+- / (100+k)^13 (24 exact points)")
    for nm, r in zip(("G_+", "G_-"), rows):
        ok(all(x > 0 for x in r[4]) and all(x > 0 for x in r[0]), nm + ": leading and constant coefficient in u are positive for k > 0")
        ok(all(x > 0 for p in r for x in shift(p, K0)), nm + ": all coefficients in (k-10, u) are positive, so G > 0 for k >= 10")
        D = disc4(*r)
        j = next(i for i, x in enumerate(D) if x)
        ok(roots_in(D[j:], 0, K0) == 0 and D[j] != 0, nm + ": Sturm: the discriminant k^%d * (degree %d) has no zero for 0 < k <= 10" % (j, len(D) - 1 - j))
        ok(roots_in([sum(p) for p in r], None, None) == 0, nm + ": Sturm: no real root in u at k = 1")
        ok(positive_certificate(r), nm + " > 0 for all k > 0, u >= 0")
    ok(all(ueval([ueval(p, F(i, 7)) for p in r], F(j, 9)) > 0 for r in rows for i in range(1, 60) for j in range(0, 40)),
       "cross-check: both are positive at 4720 exact points")

    print("Part G. Exact pairs")
    good, n = True, 0
    for _ in range(60):
        U, V = cayley(3, rng, 2), cayley(3, rng, 2)
        if not same_gate(U, V):
            n += 1
            good &= vals(H, U) != vals(H, V)
    ok(good and n >= 55, "%d random exact pairs of different gates are told apart" % n)

    print("Part H. Negative controls (each bad input must be rejected)")
    c, s = circle(F(1, 3))
    K, L = residual(c, s, 7)
    g, h = cayley(2, rng), su2(rng)
    U, V = gate(g, 1, h, c, s), gate(mul(g, K), 1, mul(L, h), c, s)
    ok(not same_gate(U, V) and vals(H[:8], U) == vals(H[:8], V) and vals(H, U) != vals(H, V),
       "v alone (8 observables) confuses an explicit pair; q separates it")
    bad = twelve(q=[[f[0]] for f in Q_FORMS])
    U, V = (gate(eye(2), 1, [[C(0), C(1)], [C(-1), C(0)]], 0, 1), gate(dg(C(1), ph), 1, [[C(0), C(1)], [C(-1), C(0)]], 0, 1))
    ok(rank([[1] + vals(bad, X) for X in us]) == 13 and not same_gate(U, V) and vals(H, U) != vals(H, V),
       "the control set of check 36 is independent; the true set separates a first pair with U_33 = 0")
    U, V = gate(eye(2), 1, eye(2), 0, 1), gate(dg(C(1), ph), 1, eye(2), 0, 1)
    ok(not same_gate(U, V) and vals(bad, U) == vals(bad, V) and vals(H, U) != vals(H, V),
       "q without its second term (still 12 observables) confuses an explicit pair")
    lin = v_forms() + [[(1, (3, 1), (3, 3))], [(1, (3, 2), (3, 3))]]
    bad = [hermitian(f, p) for f in lin for p in (0, 1)]
    ok(rank([[1] + vals(bad, X) for X in us]) == 13 and vals(bad, U) == vals(bad, V),
       "v with the four numbers U_31 U*_33, U_32 U*_33 (12 observables) confuses the same pair")
    b2 = quartics(2, 1)
    ok(b2 is not None and not any(positive_certificate(content(r)) for r in b2),
       "the certificate rejects the weights (2,1) in place of (10,1)")
    ok(any(ueval([ueval(p, F(i, 4)) for p in r], F(j, 20)) < 0 for r in b2 for i in range(1, 40) for j in range(60)),
       "for the weights (2,1) the polynomial is indeed negative at an exact point")
    t = [list(p) for p in TABLE_PLUS]
    t[2][3] = -t[2][3]
    ok(not positive_certificate(t), "the certificate rejects a table with one changed sign")
    ok(roots_in([-2, 0, 1], 0, 2) == 1 and roots_in([1, 0, 1], None, None) == 0 and roots_in([2, -3, 1], 0, 2) == 2,
       "Sturm counter: known root counts are reproduced")

    print("Part I. Finite algebra in the lower bound N(3) >= 10 (Section 9)")
    # H^*(PU(3);F_2) has basis 1, x3, x5, x3x5. Subsets of {3,5} closed under Sq^2: 3 -> 5 with 3*5 absent:
    good = True
    for owner3 in (0, 1):
        for owner5 in (0, 1):
            A = [set(), set()]
            A[owner3].add(3)
            A[owner5].add(5)
            closed = all(5 in S for S in A if 3 in S)
            top = any({3, 5} <= S for S in A)
            good &= not (closed and not top)
    ok(good, "no splitting of {x3, x5} is closed under Sq^2 and has no product in degree 8")

    print("%d checks" % COUNT)
    print("THEOREM CHECKED: the twelve observables identify every qutrit gate, so N(3) <= 12.")
    print("The argument that joins the checks is in proof.md. The lower bound 10 is a topological proof there.")
    print("RESULT: ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    sys.exit(main())
