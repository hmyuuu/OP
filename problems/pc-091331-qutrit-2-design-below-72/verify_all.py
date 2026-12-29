#!/usr/bin/env python3
"""OP-0068 (#12181): exact checks for the partial results in proof.md.

Standard library only, single thread. All proof steps use exact or outward-rounded
integer arithmetic. One extra transcription test (section D) uses floating point.
Run:  python3 -I -B verify_all.py        exit code 0 = every check passed.
"""
import itertools
import sys
from fractions import Fraction as Q
from math import gcd, isqrt

COUNT = [0, 0]


def check(name, ok, control=False):
    COUNT[1 if control else 0] += 1
    print(("PASS  " if ok else "FAIL  ") + ("[negative control] " if control else "") + name, flush=True)
    if not ok:
        print("VERIFICATION FAILED")
        sys.exit(1)


# ------------------------------------------------------------ numbers a+b*w
class E:
    """a + b*w with w a root of w^2 + p*w + 1 = 0 (p=1: cube root of 1, p=0: i)."""
    __slots__ = ("a", "b", "p")

    def __init__(s, a, b=0, p=1):
        s.a, s.b, s.p = Q(a), Q(b), p

    def _c(s, o):
        return o if isinstance(o, E) else E(o, 0, s.p)

    def __add__(s, o):
        o = s._c(o)
        return E(s.a + o.a, s.b + o.b, s.p)
    __radd__ = __add__

    def __neg__(s):
        return E(-s.a, -s.b, s.p)

    def __sub__(s, o):
        return s + (-s._c(o))

    def __rsub__(s, o):
        return s._c(o) - s

    def __mul__(s, o):
        o = s._c(o)
        t = s.b * o.b
        return E(s.a * o.a - t, s.a * o.b + s.b * o.a - s.p * t, s.p)
    __rmul__ = __mul__

    def conj(s):                       # conj(w) = -p - w
        return E(s.a - s.p * s.b, -s.b, s.p)

    def n2(s):
        r = s * s.conj()
        return r.a

    def re(s):
        return s.a - Q(s.p, 2) * s.b

    def inv(s):
        return s.conj() * E(1 / s.n2(), 0, s.p)

    def __eq__(s, o):
        o = s._c(o)
        return s.a == o.a and s.b == o.b

    def __hash__(s):
        return hash((s.a, s.b))


def power(x, n):
    r = E(1, 0, x.p)
    for _ in range(n):
        r = r * x
    return r


def mm(A, B):
    n, m, k = len(A), len(B[0]), len(B)
    out = []
    for i in range(n):
        row = []
        for j in range(m):
            t = A[i][0] * B[0][j]
            for l in range(1, k):
                t = t + A[i][l] * B[l][j]
            row.append(t)
        out.append(row)
    return out


def dag(A):
    return [[A[j][i].conj() for j in range(len(A))] for i in range(len(A[0]))]


def tr(A):
    return A[0][0] + A[1][1] + A[2][2]


# ------------------------------------------------------------ A. 72-gate design
def canon(A):
    f = next(x for r in A for x in r if x.a or x.b).inv()
    return tuple(tuple(x * f for x in r) for r in A)


def design72():
    w = E(0, 1)
    o, z = E(1), E(0)
    X = [[z, z, o], [o, z, z], [z, o, z]]
    Z = [[o, z, z], [z, w, z], [z, z, w * w]]
    F = [[power(w, j * k) for k in range(3)] for j in range(3)]
    S = [[o, z, z], [z, o, z], [z, z, w]]
    gens = [X, Z, F, mm(mm(S, F), dag(S))]
    seen = {canon([[o, z, z], [z, o, z], [z, z, o]])}
    todo = list(seen)
    while todo:
        g = todo.pop()
        for h in gens:
            k = canon(mm(g, h))
            if k not in seen:
                seen.add(k)
                todo.append(k)
                if len(seen) > 300:
                    return []
    return [list(map(list, g)) for g in seen]


def scale(g):
    P = mm(dag(g), g)
    c = P[0][0].a
    ok = c > 0 and all(P[i][j] == (c if i == j else 0) for i in range(3) for j in range(3))
    return c if ok else None


def frame(gs):
    sc = [scale(g) for g in gs]
    t = Q(0)
    for g, c in zip(gs, sc):
        gd = dag(g)
        for h, e in zip(gs, sc):
            v = E(0)
            for i in range(3):
                for j in range(3):
                    v = v + gd[i][j] * h[j][i]
            t += v.n2() ** 2 / (c * e) ** 2
    return t / len(gs) ** 2


def minor(g, i, j):
    r = [k for k in range(3) if k != i]
    s = [k for k in range(3) if k != j]
    return g[r[0]][s[0]] * g[r[1]][s[1]] - g[r[0]][s[1]] * g[r[1]][s[0]]


# test functions of bidegree at most (2,2); x/det is written with conjugate minors
def T_b2(g, c):
    return E(g[1][1].n2() / c)


def T_b3(g, c):                        # g22^3/det
    return power(g[1][1], 2) * (g[0][0] * g[2][2] - g[0][2] * g[2][0]).conj() * (1 / c ** 2)


def T_abc(g, c):                       # g11 g22 g33/det
    return g[0][0] * g[1][1] * minor(g, 2, 2).conj() * (1 / c ** 2)


def T_e1(g, c):                        # 1-2|b|^2-2|a|^2+3 conj(a^2 b) det,  a=g11+g22, b=g33
    a, b = g[0][0] + g[1][1], g[2][2]
    return 1 - 2 * (b.n2() + a.n2()) / c + 3 * power(a.conj(), 2) * minor(g, 2, 2) * (1 / c ** 2)


def T_e2(g, c):                        # |a|^2-(1+|b|^2)/2
    a, b = g[0][0] + g[1][1], g[2][2]
    return E(a.n2() / c - (1 + b.n2() / c) / 2)


def T_e3(g, c):                        # conj(a)^2 b^2 - b^3/det
    a, b = g[0][0] + g[1][1], g[2][2]
    return power(b, 2) * (power(a.conj(), 2) - minor(g, 2, 2).conj()) * (1 / c ** 2)


def mean(f, gs):
    t = E(0)
    for g in gs:
        t = t + f(g, scale(g))
    return t * Q(1, len(gs))


# ------------------------------------------------------------ B. multiplicity counts
def adj(e, n):
    a = [0] * n
    for x in e:
        for y in e:
            a[(x - y) % n] += 1
    a[0] -= 1
    return a


def left_bound(n):
    """least N allowed by multiplicities for a left symmetry of order n"""
    best = None
    for p in range(n):
        for q in range(p, n):
            if gcd(gcd(p, q), n) != 1:
                continue
            a = adj((0, p, q), n)
            v = n * max(8 * m + (k == 0) for k, m in enumerate(a))
            best = v if best is None else min(best, v)
    return best


def two_sided(p, N):
    """fixed-point numbers f allowed for a symmetry U -> V U W^+ of prime order p"""
    kinds = {tuple(adj((0, x, y), p)) for x in range(p) for y in range(p)}
    ok = set()
    for a in kinds:
        for b in kinds:
            if a[0] == 8 and b[0] == 8:
                continue
            c = [sum(a[s] * b[(t - s) % p] for s in range(p)) for t in range(p)]
            c[0] += 1
            for f in range(N % p, N + 1, p):
                m = (N - f) // p
                if (f == 0 or a == b) and c[0] <= m + f and max(c[1:]) <= m:
                    ok.add(f)
    return sorted(ok)


# ------------------------------------------------------------ interval arithmetic
SH = 70
ONE = 1 << SH


def fl(x):
    return (x.numerator << SH) // x.denominator


class I:
    """interval [lo,hi]/2^70 with outward rounding"""
    __slots__ = ("l", "h")

    def __init__(s, l, h):
        s.l, s.h = l, h

    @staticmethod
    def of(a, b=None):
        a = Q(a)
        b = a if b is None else Q(b)
        return I(fl(a), -fl(-b))

    def __add__(s, o):
        return I(s.l + o.l, s.h + o.h)

    def __sub__(s, o):
        return I(s.l - o.h, s.h - o.l)

    def __neg__(s):
        return I(-s.h, -s.l)

    def __mul__(s, o):
        a, b, c, d = s.l * o.l, s.l * o.h, s.h * o.l, s.h * o.h
        return I(min(a, b, c, d) >> SH, -((-max(a, b, c, d)) >> SH))

    def sq(s):
        a, b = s.l * s.l, s.h * s.h
        lo = 0 if s.l <= 0 <= s.h else min(a, b)
        return I(lo >> SH, -((-max(a, b)) >> SH))

    def inv(s):
        if s.l <= 0:
            raise ZeroDivisionError
        return I((ONE << SH) // s.h, -((-(ONE << SH)) // s.l))

    def sqrt(s):                       # part of the interval below 0 is cut off
        lo, hi = max(s.l, 0), max(s.h, 0)
        r = isqrt(hi << SH)
        return I(isqrt(lo << SH), r + 1)

    def cut0(s):
        return I(max(s.l, 0), max(s.h, 0))

    def mid(s):
        m = (s.l + s.h) >> 1
        return I(m, m)


ZERO = I(0, 0)
CST = {}


def K(q):
    if q not in CST:
        CST[q] = I.of(q)
    return CST[q]


class J:
    """interval value with two partial derivatives"""
    __slots__ = ("v", "x", "y")

    def __init__(s, v, x=ZERO, y=ZERO):
        s.v, s.x, s.y = v, x, y

    def _c(s, o):
        return o if isinstance(o, J) else J(K(o))

    def __add__(s, o):
        o = s._c(o)
        return J(s.v + o.v, s.x + o.x, s.y + o.y)
    __radd__ = __add__

    def __neg__(s):
        return J(-s.v, -s.x, -s.y)

    def __sub__(s, o):
        o = s._c(o)
        return J(s.v - o.v, s.x - o.x, s.y - o.y)

    def __rsub__(s, o):
        return s._c(o) - s

    def __mul__(s, o):
        if not isinstance(o, J):
            k = K(o)
            return J(s.v * k, s.x * k, s.y * k)
        return J(s.v * o.v, s.x * o.v + s.v * o.x, s.y * o.v + s.v * o.y)
    __rmul__ = __mul__

    def sq(s):
        t = s.v + s.v
        return J(s.v.sq(), s.x * t, s.y * t)

    def inv(s):
        i = s.v.inv()
        d = -i.sq()
        return J(i, s.x * d, s.y * d)

    def sqrt(s):                       # needs s.v.l > 0
        r = s.v.sqrt()
        d = (r + r).inv()
        return J(r, s.x * d, s.y * d)


def circle(t, sg):
    """point sg*((1-t^2)+2it)/(1+t^2) of the unit circle; J or I input"""
    i = (1 + t.sq()).inv()
    c, s = (2 * i) - 1, 2 * (t * i)
    return (c, s) if sg > 0 else (-c, -s)


def bnb(test, boxes, limit):
    """split boxes until test(box) is true; return number of boxes or None"""
    n = 0
    while boxes:
        b = boxes.pop()
        n += 1
        if n > limit:
            return None
        if test(b):
            continue
        s, t, sg = b
        if s.h - s.l > t.h - t.l:
            m = (s.l + s.h) >> 1
            boxes += [(I(s.l, m), t, sg), (I(m, s.h), t, sg)]
        else:
            m = (t.l + t.h) >> 1
            boxes += [(s, I(t.l, m), sg), (s, I(m, t.h), sg)]
    return n


def grid(s0, s1, ns, t0, t1, nt):
    S = [Q(s0) + (Q(s1) - Q(s0)) * Q(k, ns) for k in range(ns + 1)]
    T = [Q(t0) + (Q(t1) - Q(t0)) * Q(k, nt) for k in range(nt + 1)]
    return [(I.of(S[i], S[i + 1]), I.of(T[j], T[j + 1]), sg)
            for i in range(ns) for j in range(nt) for sg in (1, -1)]


# ------------------------------------------------------------ C. cyclic order 4
def order4_test(target, cap=True):
    """true if the box has no admissible (B,phi) with Re(b^3) + 7B/16 >= target"""
    tg = K(target)

    def test(box):
        s, t, sg = box
        s, t = J(s), J(t)
        B = s.sq()
        c3 = B * s
        c, d = circle(t, sg)
        x, y = c3 * c, c3 * d          # b^3 = x + iy, y >= 0 without loss
        if (x + B * Q(7, 16)).v.h < tg.l:
            return True
        if y.v.h < 0 or (cap and B.v.l > K(Q(3, 4)).h):
            return True                # |a||c| >= 1/16 gives |a|^2+|c|^2 >= 1/8, so B <= 3/4
        P = B * (Q(7, 8) - B)
        H2 = P * Q(1, 128) - Q(1, 16384)
        if H2.v.h < 0:
            return True
        H = H2.v.sqrt()
        M2 = (P - Q(1, 64)) * Q(1, 2)
        R = B.sq() + B * Q(1, 16)
        lhs = (x + M2).v.sq() + (y.v - H).cut0().sq()
        return lhs.l > R.v.sq().h
    return test


# ------------------------------------------------------------ D. order 2, N = 66
YX = [Q(v, 1000) for v in (57, 70, 497, 376, 312, 232, -283)]


def cert66(s, t, sg, coef, h=None):
    """returns (F, slack) ; slack < 0 means not realizable by a unitary"""
    B = s.sq()
    c3 = B * s
    c, d = circle(t, sg)
    X, Y = c3 * c, c3 * d              # beta^3 = X + iY
    A = Q(7, 8) - B                    # |alpha|^2
    h2 = B * A - Q(1, 256)
    if h is None:
        h = h2.sqrt()
    r2 = Q(1, 128) - B * A             # Re r^2 = 1/256 - h^2, r = alpha conj(beta) = -1/16 + ih
    iB = B.inv()
    iB2 = iB.sq()
    G = (r2 * X + (h * Y) * Q(1, 8)) * iB2        # Re(alpha^2 beta)
    k1 = (X * Q(-1, 16) - h * Y) * iB * 3 + Q(1, 8)
    k2 = X * (15 * B - Q(27, 2)) + ((r2 * (X.sq() - Y.sq()) + (h * (X * Y)) * Q(1, 4)) * iB2) * 15 + r2 * 6
    k3 = X * (Q(10, 3) - B * Q(35, 3) + B.sq() * Q(28, 3))
    k4 = (1 - 5 * B + 5 * B.sq()) * (B * 3 - G * 6 - X * 6)
    e1 = 3 * G - Q(3, 4)
    e2 = Q(3, 8) - B * Q(3, 2)
    e3 = r2 - X
    F = (k1 * (coef[0] / 2) + k2 * (coef[1] / 3) + k3 * coef[2] + k4 * (coef[3] / 6)
         + e1 * (coef[4] / 3) + e2 * (coef[5] / 3) + e3 * (coef[6] / 3))
    slack = 2 * G - (A * (1 + B) - (1 - B).sq())  # >= 0 iff |alpha beta - conj(alpha)| <= 1-B
    return F, slack


def mvf(f, m, box):
    """mean value form"""
    s, t = box
    ds, dt = s - s.mid(), t - t.mid()
    r = m.v + f.x * ds + f.y * dt
    return I(max(r.l, f.v.l), min(r.h, f.v.h))


def test66(coef, extra=Q(0)):
    target = K(-(sum(coef)) / 32 + extra)

    def test(box):
        s, t, sg = box
        B = J(s).sq()
        h2 = (B * (Q(7, 8) - B) - Q(1, 256)).v
        if h2.h < 0:
            return True
        if h2.l > 0:
            F, sl = cert66(J(s, K(1), ZERO), J(t, ZERO, K(1)), sg, coef)
            if F.v.h < target.l or sl.v.h < 0:
                return True
            ms, mt = s.mid(), t.mid()
            F0, sl0 = cert66(J(ms), J(mt), sg, coef)
            return mvf(F, F0, (s, t)).h < target.l or mvf(sl, sl0, (s, t)).h < 0
        F, sl = cert66(J(s), J(t), sg, coef, h=J(h2.sqrt()))
        return F.v.h < target.l or sl.v.h < 0
    return test


# ---- exact SU(3) points over Q(i), and the tensor traces behind the kernels
def su2(m, n, k, l):
    """[[x,-conj y],[y,conj x]] normalised; m+ni, k+li with square norm"""
    N = m * m + n * n + k * k + l * l
    r = isqrt(N)
    assert r * r == N
    x, y = E(Q(m, r), Q(n, r), 0), E(Q(k, r), Q(l, r), 0)
    return x, y


def embed(x, y, i, j):
    M = [[E(int(a == b), 0, 0) for b in range(3)] for a in range(3)]
    M[i][i], M[i][j], M[j][i], M[j][j] = x, -(y.conj()), y, x.conj()
    return M


def points():
    q = [(1, 1, 1, 1), (2, 4, 5, 2), (1, 2, 2, 0), (4, 1, 2, 2), (1, 3, 1, 5), (2, 2, 4, 1), (6, 2, 0, 3)]
    out = []
    for a in range(12):
        A = embed(*su2(*q[a % 7]), 0, 1)
        B = embed(*su2(*q[(3 * a + 2) % 7]), 1, 2)
        C = embed(*su2(*q[(5 * a + 1) % 7]), 0, 2)
        D = embed(*su2(*q[(2 * a + 3 + a // 7) % 7]), 0, 1)
        out.append(mm(mm(A, B), mm(C, D)))
    return out


def polymul(P, R):
    out = {}
    for m, u in P.items():
        for n, v in R.items():
            k = tuple(i + j for i, j in zip(m, n))
            out[k] = out[k] + u * v if k in out else u * v
    return out


def symtrace(g, n, m3):
    """trace of Sym^n(g) on the span of monomials with e3-degree m3 (g e_j = sum g_ij e_i)"""
    lin = [{tuple(int(i == r) for r in range(3)): g[i][j] for i in range(3)} for j in range(3)]
    t = E(0, 0, 0)
    for p in range(n - m3 + 1):
        mono = (p, n - m3 - p, m3)
        P = {(0, 0, 0): E(1, 0, 0)}
        for j in range(3):
            for _ in range(mono[j]):
                P = polymul(P, lin[j])
        t = t + P.get(mono, E(0, 0, 0))
    return t


def zonal_harmonic(p, q, co):
    """Z = sum_k co[k] x3^(p') conj(x3)^(q') ... with |x3|^2 powers; test Laplace Z = 0.
    Z(z,zb,t)=sum_k co[k] (z zb)^k (z zb + t)^(n-k) zb^(q-p), t=|x1|^2+|x2|^2, n=len(co)-1."""
    n = len(co) - 1
    P = {}
    from math import comb
    for k, c in enumerate(co):
        for j in range(n - k + 1):     # (z zb)^(n-j) t^j
            P[n - j, j] = P.get((n - j, j), 0) + c * comb(n - k, j)
    # monomial z^a zb^(a+nu) t^j ;  sum d_i dbar_i : z-part a(a+nu) z^(a-1).. , t-part j(j+1) t^(j-1)
    nu, L = q - p, {}
    for (a, j), c in P.items():
        if a:
            L[a - 1, j] = L.get((a - 1, j), 0) + c * a * (a + nu)
        if j:
            L[a, j - 1] = L.get((a, j - 1), 0) + c * j * (j + 1)
    return n + min(p, q) - n == n and all(v == 0 for v in L.values()) and sum(co) == 1


# ------------------------------------------------------------ main
def main():
    print("== A. Exact Haar moments from the known 72-gate design ==")
    G = design72()
    check("the generators give 72 gates, all unitary up to a scale", len(G) == 72 and all(scale(g) for g in G))
    check("mean of |tr(U^+V)|^4 is exactly 2, so design means are Haar means", frame(G) == 2)
    check("71 of these gates are not a 2-design", frame(G[:71]) != 2, True)
    hb2, hb3, habc = mean(T_b2, G), mean(T_b3, G), mean(T_abc, G)
    check("Haar means: |g22|^2 -> 1/3, g22^3/det -> 0, g11 g22 g33/det -> 1/6",
          hb2 == Q(1, 3) and hb3 == 0 and habc == Q(1, 6))
    check("Haar means of e1, e2, e3 (Section 5) are 0", all(mean(f, G) == 0 for f in (T_e1, T_e2, T_e3)))
    check("|g22|^4 has Haar mean 1/6, not 0 (the averaging code sees nonzero means)",
          mean(lambda g, c: E((g[1][1].n2() / c) ** 2), G) == Q(1, 6), True)

    print("== B. Multiplicity counts ==")
    lb = {n: left_bound(n) for n in range(2, 72)}
    check("left symmetry: order 2 needs N>=66, order 3 N>=72, order 4 N>=68, order n>=5 N>=17n",
          (lb[2], lb[3], lb[4]) == (66, 72, 68) and all(lb[n] >= 17 * n for n in range(5, 72)))
    check("so for 65<=N<=71 only 66:{2} 68:{2,4} 70:{2} remain before Sections 3-5",
          {N: [n for n in lb if N % n == 0 and lb[n] <= N] for N in range(65, 72)}
          == {65: [], 66: [2], 67: [], 68: [2, 4], 69: [], 70: [2], 71: []})
    tab = {N: {p: two_sided(p, N) for p in (2, 3, 5, 7, 11, 13)} for N in range(65, 72)}
    tab = {N: {p: f for p, f in r.items() if f} for N, r in tab.items()}
    want = {65: {2: [1], 3: [2, 5], 5: [0], 7: [2], 13: [0]},
            66: {2: [0, 2], 3: [0, 3, 6], 7: [3]},
            67: {2: [1, 3], 3: [1, 4, 7], 5: [2], 7: [4]},
            68: {2: [0, 2, 4], 3: [2, 5, 8], 5: [3], 7: [5]},
            69: {2: [1, 3, 5], 3: [0, 3, 6, 9], 5: [4], 7: [6]},
            70: {2: [0, 2, 4, 6], 3: [1, 4, 7, 10], 5: [0, 5], 7: [0, 7]},
            71: {2: [1, 3, 5, 7], 3: [2, 5, 8, 11], 5: [1, 6], 7: [1, 8]}}
    for N in sorted(tab):
        print("      N=%d  prime order: allowed numbers of fixed gates  %s" % (N, tab[N]))
    check("two-sided symmetries of prime order <= 13: table as in Theorem 5", tab == want)
    check("the same count allows the order-3 symmetries of the known design at N=72",
          lb[3] == 72 and 0 in two_sided(3, 72), True)

    ov = {tr(mm(dag(G[0]), g)).n2() / (scale(G[0]) * scale(g)) for g in G[1:]}
    check("overlap window of Proposition 1, (7-r)/8 <= |tr|^2 <= (7+r)/8 for N=65+r, holds for the known design (r=7)",
          ov == {Q(0), Q(1)} and all(0 <= t <= Q(14, 8) for t in ov))

    print("== C. N=68, left symmetry group of order 4 ==")
    # sum over the 16 other orbits: (68/4)*Haar - value at 1
    b2, b3, abc = (17 * hb2.a - 1) / 16, (17 * hb3.a - 1) / 16, (17 * habc.a - 1) / 16
    check("orbit means: |b|^2 -> 7/24, Re b^3 -> -1/16, Re abc -> 11/96", (b2, b3, abc) == (Q(7, 24), Q(-1, 16), Q(11, 96)))
    roots = [Q(7, 8) / 256 + s * Q(2, 4096) for s in (1, -1)]
    check("Klein four-group: |abc|^2 is 1/256 or 3/1024, so |abc| <= 1/16 < 11/96",
          sorted(roots) == [Q(3, 1024), Q(1, 256)] and Q(1, 16) < abc)
    # exact test of the cosine identity used there, at rational points of the circle
    ok = True
    for t, u in ((Q(1, 2), Q(1, 3)), (Q(2, 5), Q(-3, 7)), (Q(-5, 4), Q(7, 9))):
        c1, s1 = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
        c2, s2 = (1 - u * u) / (1 + u * u), 2 * u / (1 + u * u)
        c12 = c1 * c2 - s1 * s2
        ok &= 1 - c1 ** 2 - c2 ** 2 - c12 ** 2 + 2 * c1 * c2 * c12 == 0
    check("identity 1-c1^2-c2^2-c3^2+2c1c2c3 = 0 for c3 = cos(x1+x2)", ok)
    goal = b3 + Q(7, 16) * b2
    check("cyclic group: the mean of Re b^3 + 7|b|^2/16 is 25/384", goal == Q(25, 384))
    n = bnb(order4_test(Q(1, 16)), grid(0, Q(15, 16), 8, -1, 1, 8), 200000)
    check("but Re b^3 + 7|b|^2/16 < 1/16 < 25/384 for all admissible b (interval proof, %s boxes)" % n,
          n is not None and Q(1, 16) < goal)
    n = bnb(order4_test(Q(1, 25)), grid(0, Q(15, 16), 8, -1, 1, 8), 4000)
    check("the false bound 1/25 is not accepted", n is None, True)
    n = bnb(order4_test(Q(1, 16), cap=False), grid(0, Q(15, 16), 8, -1, 1, 8), 4000)
    check("without the condition |b|^2 <= 3/4 the bound 1/16 is not accepted", n is None, True)

    print("== D. N=66, left symmetry of order 2 ==")
    pts = points()
    I3 = [[E(int(i == j), 0, 0) for j in range(3)] for i in range(3)]
    ok = all(mm(dag(g), g) == I3 and minor(g, 2, 2) == g[2][2].conj() for g in pts)
    check("12 test points: exactly unitary, determinant 1", ok and len({canon(g) for g in pts}) == 12)
    bad = 0
    for g in pts:
        a, b = g[0][0] + g[1][1], g[2][2]
        ac, bc, B = a.conj(), b.conj(), b.n2()
        k1 = (3 * a * b * b - 2 * b * ac).conj()
        k2 = 4 * power(bc, 3) - 5 * B * power(bc, 3) + 15 * power(ac, 2) * power(bc, 4) \
            - 20 * a.n2() * power(bc, 3) + 6 * power(a, 2) * power(bc, 2)
        le = 6 * power(ac, 2) + 6 * power(bc, 2) - 3 * b
        bad += symtrace(g, 3, 2).conj() != k1
        bad += symtrace(g, 6, 4).conj() != k2
        bad += 3 * b + 6 * (symtrace(g, 2, 0) + symtrace(g, 2, 2)).conj() != le
    check("k1, k2 and the V-even kernel L equal traces of symmetric powers at all points", bad == 0)
    check("k3 and k4/L come from harmonic polynomials of bidegree (2,5) and (2,3)",
          zonal_harmonic(2, 5, [Q(10, 3), Q(-35, 3), Q(28, 3)]) and zonal_harmonic(2, 3, [1, -5, 5]))
    check("a wrong coefficient is not harmonic", not zonal_harmonic(2, 3, [2, -6, 5]), True)
    a, b = 2, 1                        # diagonal values at g = 1
    diag = (3 * a - 2 * a, 4 - 5 + 15 * a * a - 20 * a * a + 6 * a * a,
            Q(10, 3) - Q(35, 3) + Q(28, 3), 33 - (6 * a * a + 6 - 3),
            1 - 2 - 2 * a * a + 3 * a * a, a * a - 1, a * a - 1)
    check("diagonal values are (2,3,1,6 | 3,3,3)", diag == (2, 3, 1, 6, 3, 3, 3))
    # the real formula used in the interval proof against direct complex evaluation
    f_ok = 0
    for B0, A0 in ((Q(1, 4), Q(5, 8)), (Q(4, 25), Q(143, 200))):
        s0 = Q(isqrt(B0.numerator), isqrt(B0.denominator))
        for t0 in (Q(1, 3), Q(-2, 7)):
            for sg in (1, -1):
                S, sl = cert66(J(K(s0)), J(K(t0)), sg, YX)
                # floating point only as an independent plausibility check of the transcription
                import cmath
                u = complex(1 - t0 * t0, 2 * t0) / float(1 + t0 * t0) * sg
                be = float(s0) * cmath.exp(1j * cmath.phase(u) / 3)
                r = complex(-1 / 16, float(B0 * A0 - Q(1, 256)) ** .5)
                al = r / be.conjugate()
                ac, bc, Bf = al.conjugate(), be.conjugate(), abs(be) ** 2
                vals = (3 * al * be ** 2 - 2 * be * ac,
                        4 * bc ** 3 - 5 * Bf * bc ** 3 + 15 * ac ** 2 * bc ** 4 - 20 * abs(al) ** 2 * bc ** 3 + 6 * al ** 2 * bc ** 2,
                        bc ** 3 * (10 / 3 - 35 / 3 * Bf + 28 / 3 * Bf ** 2),
                        -bc * (1 - 5 * Bf + 5 * Bf ** 2) * (6 * ac ** 2 + 6 * bc ** 2 - 3 * be),
                        1 - 2 * Bf - 2 * abs(al) ** 2 + 3 * ac ** 2 * bc, abs(al) ** 2 - (1 + Bf) / 2,
                        be ** 2 * ac ** 2 - be ** 3)
                direct = sum(float(c) * v.real / float(e) if isinstance(v, complex) else float(c) * v / float(e)
                             for c, v, e in zip(YX, vals, diag))
                sld = (1 - Bf) ** 2 - abs(al * be - ac) ** 2
                f_ok += abs(S.v.l / ONE - direct) < 1e-12 and abs(sl.v.l / ONE - sld) < 1e-12
    check("the real formula for F agrees with the complex kernels (transcription test)", f_ok == 8)
    check("multipliers of the positive kernels are >= 0", all(v > 0 for v in YX[:4]))
    n = bnb(test66(YX), grid(Q(1, 16), Q(15, 16), 16, -1, 1, 16), 400000)
    check("F < -(sum of multipliers)/32 for every admissible pair (interval proof, %s boxes)" % n, n is not None)
    lo = J(K(Q(1, 16))).sq()
    hi = J(K(Q(15, 16))).sq()
    check("the searched range |b| in [1/16,15/16] covers all admissible pairs",
          all((x * (Q(7, 8) - x) - Q(1, 256)).v.h < 0 for x in (lo, hi)))
    n = bnb(test66(YX, Q(-3, 1000)), grid(Q(1, 16), Q(15, 16), 16, -1, 1, 16), 30000)
    check("the false stronger bound (by 3/1000) is not accepted", n is None, True)
    wrong = [Q(57, 1000), Q(70, 1000), Q(497, 1000), Q(0), Q(312, 1000), Q(232, 1000), Q(-283, 1000)]
    n = bnb(test66(wrong), grid(Q(1, 16), Q(15, 16), 16, -1, 1, 16), 30000)
    check("without the kernel k4 the certificate is not accepted", n is None, True)

    print("== Summary ==")
    print("Partial result. Proved: no 2-design with N<72 has a left (or right) translation symmetry,")
    print("except possibly a single one of order 2 at N=68 or N=70. Sizes 65..71 stay open in general.")
    print("ALL CHECKS PASSED: %d checks + %d negative controls = %d" % (COUNT[0], COUNT[1], sum(COUNT)))


if __name__ == "__main__":
    main()
