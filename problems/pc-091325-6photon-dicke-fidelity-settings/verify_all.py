#!/usr/bin/env python3
"""OP-0066: exact verifier for the theorem "13 is the minimum number of local settings that determine
the fidelity with the six-qubit Dicke state D(6,3)".   Run:  python3 -I -B verify_all.py
Python 3 standard library only.  All decisive checks use integers and fractions; no floating-point number
enters a decision.  Section numbers refer to proof.md."""
import sys, json, zlib, base64
from fractions import Fraction as Q
from itertools import product, combinations, permutations
from math import comb, factorial
from random import Random

if not __debug__:
    raise SystemExit("run without -O")
npass = nneg = 0


def check(name, ok):
    global npass
    if ok is not True:
        print("FAIL  " + name); print("RESULT: FAILED"); raise SystemExit(1)
    npass += 1
    print("PASS  " + name)


def reject(name, accepted):
    global nneg
    if accepted is not False:
        print("FAIL  accepted: " + name); print("RESULT: FAILED"); raise SystemExit(1)
    nneg += 1
    print("PASS  rejected: " + name)


# ------------------------------------------------------------------ linear algebra
def rank(M):
    M, r = [list(map(Q, x)) for x in M], 0
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        for i in range(r + 1, len(M)):
            if M[i][c]:
                f = M[i][c] / M[r][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        r += 1
    return r


def solve(A, B):
    """X with A X = B (square A, exact; works for Fraction and for class C). None if A is singular."""
    n = len(A); M = [list(a) + list(b) for a, b in zip(A, B)]
    for c in range(n):
        p = next((i for i in range(c, n) if M[i][c] != 0), None)
        if p is None:
            return None
        M[c], M[p] = M[p], M[c]
        d = M[c][c]; M[c] = [x / d for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]; M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return [r[n:] for r in M]


def pos_def(M):
    """Symmetric integer or rational matrix: all leading minors > 0 (fraction-free elimination)."""
    n = len(M)
    if any(M[i][j] != M[j][i] for i in range(n) for j in range(i)):
        return False
    den = 1
    for r in M:
        for x in r:
            d = Q(x).denominator
            den = den * d // __import__("math").gcd(den, d)
    M = [[int(Q(x) * den) for x in r] for r in M]; prev = 1
    for c in range(n):
        if M[c][c] <= 0:
            return False
        for i in range(c + 1, n):
            for j in range(c + 1, n):
                M[i][j] = (M[i][j] * M[c][c] - M[i][c] * M[c][j]) // prev
        prev = M[c][c]
    return True


def det(M):
    if not M:
        return Q(1)
    return sum((-1) ** j * M[0][j] * det([r[:j] + r[j + 1:] for r in M[1:]]) for j in range(len(M)) if M[0][j])


def psd_small(M):
    """Exact test for positive semidefinite, by all principal minors."""
    n = len(M)
    return all(det([[M[i][j] for j in s] for i in s]) >= 0 for k in range(1, n + 1) for s in combinations(range(n), k))


# ------------------------------------------------------------------ polynomials: {sorted tuple of variable numbers: coefficient}
def padd(p, q, c=1):
    for m, v in q.items():
        x = p.get(m, 0) + c * v
        if x:
            p[m] = x
        else:
            p.pop(m, None)
    return p


def pmul(p, q):
    r = {}
    for a, x in p.items():
        for b, y in q.items():
            m = tuple(sorted(a + b)); r[m] = r.get(m, 0) + x * y
    return {m: v for m, v in r.items() if v}


def psum(*t):
    r = {}
    for c, p in t:
        padd(r, p, c)
    return r


def var(i):
    return {(i,): Q(1)}


def con(c):
    return {(): Q(c)} if c else {}


# ------------------------------------------------------------------ the state
def dicke(n, m):
    return {s: 1 for s in range(2 ** n) if bin(s).count("1") == m}, comb(n, m)


def corr(word, state):
    amp, norm = state; total = 0
    for s, c in amp.items():
        t, ph = s, 0
        for q, P in enumerate(word):
            bit = s >> q & 1
            if P in "xy":
                t ^= 1 << q
            if P == "y":
                ph += 3 if bit else 1
            if P == "z" and bit:
                ph += 2
        if t in amp:
            total += c * amp[t] * (1, 0, -1, 0)[ph % 4]
            if ph % 2:
                assert word.count("y") % 2
    return Q(total, norm)


def moments(state, n=6, r=6):
    return {(a, b, r - a - b): corr("x" * a + "y" * b + "z" * (r - a - b) + "I" * (n - r), state)
            for a in range(r + 1) for b in range(r + 1 - a)}


def add3(*m):
    return tuple(map(sum, zip(*m)))


CUB_E = [(3, 0, 0), (2, 1, 0), (1, 2, 0), (0, 3, 0), (1, 0, 2), (0, 1, 2)]     # cubics even in z
QUA_E = [(2, 0, 0), (1, 1, 0), (0, 2, 0), (0, 0, 2)]                          # quadrics even in z
Z1, Z2 = (0, 0, 1), (0, 0, 2)


def gram(T, B, shift=(0, 0, 0), sign=1):
    return [[sign * T[add3(u, v, shift)] for v in B] for u in B]


# ------------------------------------------------------------------ section 5: branch and bound with outward rounding
S = 20; ONE = 1 << S
def imul(p, q):
    c = (p[0] * q[0], p[0] * q[1], p[1] * q[0], p[1] * q[1]); return min(c) >> S, -((-max(c)) >> S)
def iadd(*t):
    return sum(p[0] for p in t), sum(p[1] for p in t)
def isub(p, q):
    return p[0] - q[1], p[1] - q[0]
def isq(p):
    lo = 0 if p[0] <= 0 <= p[1] else min(p[0] ** 2, p[1] ** 2); return lo >> S, -((-max(p[0] ** 2, p[1] ** 2)) >> S)
def iscale(c, p):
    return (c * p[0], c * p[1]) if c >= 0 else (c * p[1], c * p[0])
def icon(c):
    return c * ONE, c * ONE


def box_done(b, num, den, use=(1, 1, 1, 1)):
    """True if the box contains no point with (a),(b),(c),(d), or if v g + t h < 2 (num/den) g h on all of it."""
    e, a, t, v = b; e2 = isq(e); u = imul(e, v); ea = imul(e2, isq(a))
    if use[0] and isub(iscale(6, t), iadd(ea, iscale(6, e2), iscale(-8, e), icon(4), iscale(2, u)))[1] < 0:
        return True
    if use[1] and isub(iadd(ea, iscale(2, e2), icon(4), iscale(2, u)), iscale(6, t))[1] < 0:
        return True
    f = isub(icon(2), e)
    if use[2] and isub(isq(f), iscale(4, imul(t, isq(isub(icon(1), a)))))[1] < 0:
        return True
    if use[3] and isub(imul(f, iadd(t, imul(e2, iadd(icon(1), a)))), imul(v, t))[1] < 0:
        return True
    g = iadd(icon(2), imul(e, a)); h = iadd(icon(2), a)
    return isub(iscale(2 * num, imul(g, h)), iscale(den, iadd(imul(v, g), imul(t, h))))[0] > 0


def branch(num=1, den=1, use=(1, 1, 1, 1), limit=60000):
    todo, n = [((0, 2 * ONE), (-ONE // 2, 5 * ONE // 2), (2 * ONE // 9, 8 * ONE), (0, 21 * ONE))], 0
    while todo:
        b = todo.pop(); n += 1
        if n > limit:
            return None
        if box_done(b, num, den, use):
            continue
        i = max(range(4), key=lambda i: (b[i][1] - b[i][0]) * (105, 70, 65, 30)[i])
        lo, hi = b[i]; m = (lo + hi) // 2
        if hi - lo < 2:
            return None
        todo += [b[:i] + ((lo, m),) + b[i + 1:], b[:i] + ((m, hi),) + b[i + 1:]]
    return n


# ------------------------------------------------------------------ section 6: six points. Monomials w^i wb^j z^k, w = x+iy
CE = [(3, 0, 0), (0, 3, 0), (2, 1, 0), (1, 2, 0), (1, 0, 2), (0, 1, 2)]
QE = [(2, 0, 0), (1, 1, 0), (0, 2, 0), (0, 0, 2)]
BI = QE[:3]
WW, WB = (1, 0, 0), (0, 1, 0)
bar = lambda m: (m[1], m[0], m[2])
def A_(e, h):
    return 6 * QE.index(h) + CE.index(e)
def l_(f, H):
    return 24 + 2 * BI.index(H) + (0 if f == WW else 1)
CONJ = {}
for e_ in CE:
    for h_ in QE:
        CONJ[A_(e_, h_)] = (A_(bar(e_), bar(h_)), 1)
for f_ in (WW, WB):
    for h_ in BI:
        CONJ[l_(f_, h_)] = (l_(bar(f_), bar(h_)), -1)


def conj_mono(m):
    s = 1; r = []
    for i in m:
        j, t = CONJ[i]; r.append(j); s *= t
    return tuple(sorted(r)), s


def Lw(T, m):
    """L(w^i wb^j z^k), exact, from the moments in x, y, z."""
    i, j, k = m; tot = Q(0)
    for a in range(i + 1):
        for b in range(j + 1):                       # (x+iy)^i (x-iy)^j
            p = (i - a) + (j - b)                    # power of y; factor i^(i-a) (-i)^(j-b)
            ph = ((i - a) + 3 * (j - b)) % 4
            if p % 2 == 0:
                tot += comb(i, a) * comb(j, b) * (1, 0, -1, 0)[ph] * T[a + b, p, k]
    return tot


HALF = Q(1, 2)
SPLIT = {(3, 0, 0): ([((2, 0, 0), 1)], []), (0, 3, 0): ([], [((0, 2, 0), 1)]),     # e = w a + wb b
         (2, 1, 0): ([((1, 1, 0), HALF)], [((2, 0, 0), HALF)]), (1, 2, 0): ([((0, 2, 0), HALF)], [((1, 1, 0), HALF)]),
         (1, 0, 2): ([(Z2, 1)], []), (0, 1, 2): ([], [(Z2, 1)])}


def relations():
    """The polynomials (q), (t), (e) of section 6 in the variables A and l."""
    rel = {}; Lm = {}
    for H in BI:
        a = {h: {} for h in QE}; b = {h: {} for h in QE}
        for e in CE:
            for h, c in SPLIT[e][0]:
                padd(a[h], var(A_(e, H)), -c)
            for h, c in SPLIT[e][1]:
                padd(b[h], var(A_(e, H)), -c)
        for f in (WW, WB):
            padd(a[add3(f, WB)], var(l_(f, H))); padd(b[add3(f, WW)], var(l_(f, H)), -1)
        out = {add3(H, Z2): con(1)}
        for s, g in ((WW, a), (WB, b)):
            for h in QE:
                for e in CE:
                    padd(out.setdefault(add3(s, e), {}), pmul(g[h], var(A_(e, h))))
        for m, p in out.items():
            rel["q", BI.index(H), m] = p
        # the split (first equation) must hold identically
        chk = {e: var(A_(e, H)) for e in CE}
        for s, g in ((WW, a), (WB, b)):
            for h in QE:
                if g[h]:
                    padd(chk.setdefault(add3(s, h), {}), g[h])
        assert not any(chk.values())
        for K in BI:
            Lm[H, K] = {WW: a[K], WB: b[K]}
    tr = {f: psum(*[(1, Lm[H, H][f]) for H in BI], (-1, var(A_(add3(f, Z2), Z2)))) for f in (WW, WB)}
    for f, p in tr.items():
        rel["t", f] = p
    e2 = {}
    for i, j in combinations(BI, 2):
        for s, (P, R) in ((1, (Lm[i, i], Lm[j, j])), (-1, (Lm[i, j], Lm[j, i]))):
            for f, p in P.items():
                for g, r in R.items():
                    padd(e2.setdefault(add3(f, g), {}), pmul(p, r), s)
    for f, p in e2.items():
        rel["e", f] = p
    return rel


def cert_residual(T, cert, rel, gamma, skip=""):
    """R + conj(R) for R = sum y m rel - gamma - sum v*Sv - sum <xi,xi>_o + <E xi,E xi>_e ; {} means the identity holds."""
    D = cert["D"]; R = con(-gamma * D)
    for tag, key, m, y in cert["Y"]:
        if tag in skip:
            continue
        k = ("q", key[0], tuple(key[1])) if tag == "q" else (tag, tuple(key))
        for mm, c in rel[k].items():
            q = tuple(sorted(tuple(m) + mm)); R[q] = R.get(q, 0) + y * c
    for ms, tri in cert["sos"]:
        ms = [tuple(m) for m in ms]; cj = [conj_mono(m) for m in ms]; it = iter(tri)
        for a in range(len(ms)):
            for b in range(a + 1):
                s = next(it)
                for i, j in {(a, b), (b, a)}:
                    q = tuple(sorted(cj[i][0] + ms[j])); R[q] = R.get(q, 0) - s * cj[i][1]
    form = {}
    for h1 in QE:
        for h2 in QE:                                # <h1,h2>_o - <E h1,E h2>_e, antilinear in the first argument
            p = con(-Lw(T, add3(bar(h1), h2, Z2)))
            for e1 in CE:
                for e2 in CE:
                    n = Lw(T, add3(bar(e1), e2))
                    if n:
                        i, s = CONJ[A_(e1, h1)]
                        padd(p, {tuple(sorted((i, A_(e2, h2)))): n * s}, -1)
            form[h1, h2] = p
    for ms, tri in cert["W"]:
        it = iter(tri); W = {}
        for a in range(len(ms)):
            for b in range(a + 1):
                W[a, b] = W[b, a] = next(it)
        for (a, b), s in W.items():
            (ma, ha), (mb, hb) = ms[a], ms[b]; ca, sg = conj_mono(ma)
            for m, c in form[bar(QE[ha]), bar(QE[hb])].items():
                q = tuple(sorted(ca + tuple(mb) + m)); R[q] = R.get(q, 0) - s * sg * c
    out = {}
    for m, c in R.items():
        if c:
            j, s = conj_mono(m); out[m] = out.get(m, 0) + c; out[j] = out.get(j, 0) + c * s
    return {m: c for m, c in out.items() if c}


def full(tri):
    n = int((2 * len(tri)) ** .5); it = iter(tri); M = [[0] * n for _ in range(n)]
    for a in range(n):
        for b in range(a + 1):
            M[a][b] = M[b][a] = next(it)
    return M


class C:                                             # Gaussian rationals
    def __init__(s, a, b=0): s.a, s.b = Q(a), Q(b)
    def __add__(s, o): o = cc(o); return C(s.a + o.a, s.b + o.b)
    def __sub__(s, o): o = cc(o); return C(s.a - o.a, s.b - o.b)
    def __mul__(s, o): o = cc(o); return C(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a)
    def __truediv__(s, o): o = cc(o); n = o.a ** 2 + o.b ** 2; return s * C(o.a / n, -o.b / n)
    def __ne__(s, o): o = cc(o); return s.a != o.a or s.b != o.b
    def __eq__(s, o): return not s != o
    def conj(s): return C(s.a, -s.b)
    __radd__ = __add__; __rmul__ = __mul__
def cc(o):
    return o if isinstance(o, C) else C(o)


def pval(p, val):
    r = C(0)
    for m, c in p.items():
        t = C(c)
        for i in m:
            t = t * val[i]
        r = r + t
    return r


def six_point_values(P, rel):
    """A and l for six real points, exact. Returns (values, all relations hold). None if A or l is not defined."""
    mon = lambda m, p: cpow(C(p[0], p[1]), m[0]) * cpow(C(p[0], -p[1]), m[1]) * Q(p[2]) ** m[2]
    X = solve([[mon(e, p) for e in CE] for p in P], [[C(-1) * mon(h, p) * Q(p[2]) for h in QE] for p in P])
    if X is None:
        return None
    val = {A_(e, h): X[CE.index(e)][QE.index(h)] for e in CE for h in QE}
    for H in BI:                                     # two unknowns, linear equations
        ids = [l_(WW, H), l_(WB, H)]; rows = []
        for k, p in rel.items():
            if k[0] == "q" and k[1] == BI.index(H):
                v = dict(val); v.update({i: C(0) for i in range(24, 30)}); c0 = pval(p, v); r = []
                for i in ids:
                    v[i] = C(1); r.append(pval(p, v) - c0); v[i] = C(0)
                rows.append((r, C(0) - c0))
        sol = next((s for s in (solve([a[0], b[0]], [[a[1]], [b[1]]]) for a, b in combinations(rows, 2)) if s), None)
        if sol is None:
            return None                              # l is not unique: the six points lie on a conic
        val[ids[0]], val[ids[1]] = sol[0][0], sol[1][0]
    ok = all(pval(p, val) == 0 for p in rel.values())
    ok = ok and all(val[i].conj() == val[j] * s for i, (j, s) in CONJ.items())
    return val, ok


def cpow(c, n):
    r = C(1)
    for _ in range(n):
        r = r * c
    return r


def contraction_real(T, P):
    """Matrix of  -L(g_h^2) , g_h = z h + E(h) in V, in the real basis of the even quadrics. None if E is undefined."""
    mon = lambda m, p: Q(p[0]) ** m[0] * Q(p[1]) ** m[1] * Q(p[2]) ** m[2]
    X = solve([[mon(e, p) for e in CUB_E] for p in P], [[-mon(h, p) * p[2] for h in QUA_E] for p in P])
    if X is None:
        return None
    Ne, No = gram(T, CUB_E), gram(T, QUA_E, Z2, -1)
    return [[No[i][j] - sum(X[a][i] * Ne[a][b] * X[b][j] for a in range(6) for b in range(6)) for j in range(4)] for i in range(4)]


def conic_matrix(T, q):
    """M_q[i][j] = L(q^2 x_i x_j); q = {quadratic monomial: coefficient}."""
    e = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    return [[sum(c * d * T[add3(m, n, e[i], e[j])] for m, c in q.items() for n, d in q.items()) for j in range(3)] for i in range(3)]


def nullvec(M):
    """A nonzero rational vector in the kernel of M (more columns than rank)."""
    M = [list(map(Q, r)) for r in M]; n = len(M[0]); piv = []; r = 0
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]; d = M[r][c]; M[r] = [x / d for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    f = next(c for c in range(n) if c not in piv); v = [Q(0)] * n; v[f] = Q(1)
    for i, c in enumerate(piv):
        v[c] = -M[i][f]
    return v


# ------------------------------------------------------------------ section 7: 13 settings (interval Newton test over Q)
def ival(p, n):
    lo, hi = p; r = (Q(1), Q(1))
    for _ in range(n):
        c = (r[0] * lo, r[0] * hi, r[1] * lo, r[1] * hi); r = min(c), max(c)
    return r
def imulq(*t):
    r = (Q(1), Q(1))
    for p in t:
        c = (r[0] * p[0], r[0] * p[1], r[1] * p[0], r[1] * p[1]); r = min(c), max(c)
    return r


# unknowns: (X, w) for Y = 6/10, 3/10; (X, Y, w) twice; weights of (0,Y,1), Y = 0, -9/10, -4/10; (Y, w); weight of (1,0,0)
START = ["0.718513532615", "-4.596861106392", "0.471174701599", "13.347107110837",
         "0.993870469453", "0.886631349891", "0.628355024117", "0.616174978867", "0.016845798836", "-2.398453768155",
         "-26.636825945982", "-2.814562867246", "14.238678741240", "-1.438488271683", "0.252415551174", "1.024285809765"]
def terms():
    """(X, Y, w, multiplicity) for axes (X,Y,1); entries are ('v', i) or a fixed rational."""
    v = lambda i: ("v", i)
    return [(v(0), Q(6, 10), v(1), 2), (v(2), Q(3, 10), v(3), 2), (v(4), v(5), v(6), 2), (v(7), v(8), v(9), 2),
            (Q(0), Q(0), v(10), 1), (Q(0), Q(-9, 10), v(11), 1), (Q(0), Q(-4, 10), v(12), 1), (Q(0), v(13), v(14), 1)]
EQ13 = [(a, b) for a in (0, 2, 4, 6) for b in range(7 - a)]           # x^a y^b z^(6-a-b), a even


def f13(T, x, tt):
    g = lambda s: x[s[1]] if isinstance(s, tuple) else s
    r = []
    for a, b in EQ13:
        t = sum(m * g(w) * g(X) ** a * g(Y) ** b for X, Y, w, m in tt) + (x[15] if a == 6 else 0)
        r.append(t - T[a, b, 6 - a - b])
    return r


def jac13(iv, tt):
    """Interval Jacobian, iv = list of intervals."""
    g = lambda s: iv[s[1]] if isinstance(s, tuple) else (s, s)
    J = [[(Q(0), Q(0)) for _ in range(16)] for _ in EQ13]
    def put(r, c, p):
        J[r][c] = (J[r][c][0] + p[0], J[r][c][1] + p[1])
    for r, (a, b) in enumerate(EQ13):
        for X, Y, w, m in tt:
            k = (Q(m), Q(m))
            if isinstance(X, tuple) and a:
                put(r, X[1], imulq(k, (Q(a), Q(a)), g(w), ival(g(X), a - 1), ival(g(Y), b)))
            if isinstance(Y, tuple) and b:
                put(r, Y[1], imulq(k, (Q(b), Q(b)), g(w), ival(g(X), a), ival(g(Y), b - 1)))
            put(r, w[1], imulq(k, ival(g(X), a), ival(g(Y), b)))
        if a == 6:
            put(r, 15, (Q(1), Q(1)))
    return J


def newton13(T, start, rad=Q(1, 10 ** 9), tt=None):
    tt = tt or terms(); x = [Q(s) for s in start]
    J0 = [[p[0] for p in r] for r in jac13([(v, v) for v in x], tt)]
    I = solve(J0, [[Q(int(i == j)) for j in range(16)] for i in range(16)])
    if I is None:
        return None
    A = [[Q(round(v * 10 ** 12), 10 ** 12) for v in r] for r in I]
    for _ in range(3):
        fx = f13(T, x, tt); x = [Q(round((a - sum(p * q for p, q in zip(r, fx))) * 10 ** 30), 10 ** 30) for a, r in zip(x, A)]
        if max(map(abs, x)) > 1000:
            return None
    fx = f13(T, x, tt); J = jac13([(v - rad, v + rad) for v in x], tt); K = Q(0)
    for i in range(16):
        s = Q(0)
        for j in range(16):
            lo = hi = Q(int(i == j))
            for q in range(16):
                a = A[i][q]; p = J[q][j]; lo -= max(a * p[0], a * p[1]); hi -= min(a * p[0], a * p[1])
            s += max(abs(lo), abs(hi))
        K = max(K, s)
    Yb = max(abs(sum(p * q for p, q in zip(r, fx))) for r in A)
    return x if K < 1 and Yb + K * rad <= rad else None


def set_partitions(n):
    if n == 0:
        yield []; return
    for p in set_partitions(n - 1):
        for i in range(len(p)):
            yield p[:i] + [p[i] + [n - 1]] + p[i + 1:]
        yield p + [[n - 1]]


def every_split_good(p):
    cl = {q: i for i, b in enumerate(p) for q in b}
    return all(len({cl[q] for q in s}) == 1 or len({cl[q] for q in range(6) if q not in s}) == 1 for s in combinations(range(6), 3))


# certificate of section 6: integers over the common denominator D (zlib + base85 of JSON)
CERT = (
    'c-n=%%Z~I)?mYG`v+f4+e)+Ba4u&x}ORo*%@15ayH-iyWtE!ZBW`NWEwOA@ClgVq4{D1%Rzy0TbTHdXumeS9E{@4HYzy9+-|F!@9^Yh>IQ~bZp|GWLaIrB&5'
    'b^fd1U->74y!<TxZ%+Kt`D6Nz!ao)e)}P`3&5b|wFMPWF@V|bK#(Om0qwyY%_vn6)&U<v;qw^l)XZn9Lo_msFl46o#`715H(&8&EzS80=Z9c)~6Kp=g<`Zl_'
    'LDrIFtx49R<XDx=598<LPyaZ6`sb^zS6#2VUUj|k4RY6gyY8zu%Ts@!`upPFi=LzCIf}lo6#N@2)7x0J*h2O>ZU1eXQz<za6a1FCODV&Ct0}itd-|z$){*RP'
    'zk9URr~T4Lv;U=^F-slxzICi(Y=lp(R%W-2Fs5?SHcFb+e#tA>y?k-@sB_^@W0c%+v86go>pwM(mh3z8sB8Dte|~36bJ_FMnO5_suut{kcP!KB?9#4z;B8as'
    'ZErl^YHi_{nhV~q_F8+xhkF`nCjZ8{xBX?WK9;{*-W~rQx%KWVF<Qq$<W}qI_L;m(Ps@IpwdS5dlh(vywJ~<X(~jCfiD#VlaeIJfA0PIMJ=w}w>SZ^!hxS`7'
    '{IX`t*_NuNY0rjdDYm%7pTC#U2iBv_Rq#|f^~P@~Yh?VTHd|Qy#r6_=(y@R3inU>>{e~M`i6xqCH{2*!`%b5_Wwu8LFIRgM`-`!{_AAA<8+Xpj7T;gSp4_PI'
    'C2HT<@0{)B`ovmvd&X&B(QE0|&jvQf{yqI}v*+y3-A8TMG+R2`3wyJ&ZP9G$mhGy2epGu}e7@{%?`FRw+bXP-eSca0VB4O=A1p21v~Oo$+e3V3S!K@+rm+Y2'
    'l}+~B&&qS-D}HBPwlen1C~H-GhrQ3-&RuPEThAZc`^tOg>8k+#@PDsPZZMXE+}wF_$D1)Q*1^`pK5xgU4f2R_wDV$11K-&<K4LF!8@TP4wyQ4`m?+_yJHEHr'
    '@$+r%Yx!m0I{qR1&xSiV<?L9|R_sZgu=>A^SH{97W#d=u$Zxa1gCZNFEi69xx|M>L$#w;MY~Q-u&i?V*?9f5_7>D`V*ggzDU`EWB8>QpuRX<;L?7K+}<5atn'
    '*YZF8u54^*JKWl~U;H*JxnQxQV9#y~(2a+?KbO6Xk=W_6X9rV^JaKA%%Q6<I-FLVo%9XY7z}xOUc@|5-FUD<lW`2yl$P>$?6i-U3W%`NRYZWmsUd&{m?TkHr'
    'G6{#nneEPPG~d=TjBz`b+ZM)tDYm2?#3pL|cJ`2|`XM!@>?Ti)<xMgzo*?d7uC}JWy!J@oRXZNT_{E;n-X`<7?c&RvXE%-@r;R-Lp=GBVFWXGyfl0b;VQ)Ab'
    '#xyu3CKkwu#`rw`_5m)HZ6B`Kf{=mjq}zAnSY*G)Z#7;A1KDA5mN&6HxQX5V?;HeX#*<|GW_*83i=4C*K3Z%wTprk74t!~;c}=dMiS`a2+xFfQe=)Z3m-uaS'
    'yXdh`w?T<B{nO31c5#<;me{i+O3s)#uqJN$@;{{Q%V~PZe-;xr{!%-QiR1N)x0;<N8Juqtawa^GF@$ZDy{EmUNwnr?d@g4udk?%gp3J42J@IytQ#N<27x0YV'
    ')#b3U-)=5OO|;<VrJH5t-(u&zP%<p49(x*Ykg2~0ezcddpUX~4a>9ybaIILdx29GWchX*{3<@9PR0>C1D2Q2;zYv>vU8u<|F0cc&`b{+2&b3_02Cix$9EZ!d'
    '>FW7+KuB&0M|{*MT)$>hRK6%C9_+`mADySkzo6R+L7>~Q1FzVpDRr<AU@OSjB`IB!i3Deb>C0-5>_WB}gSqq@JQOBQ$dYDpOt(Bz2FLu)Qh4`mg3CEE?dF=%'
    'R(JTf*l}7|R$D`y>EALTFkB#X9A)1_w{>h^%GOp**ZC&py7T=majV#Uszh6)4yJ<HQk}+3g1(jxnCUowCi{1#ww@i=s)V|6slNuyhytl%Pi~9jqIJV6a=~R*'
    '5_sC4df~j<0(M(uyuHb9JfG>o0%OI@u;oXq;d}i-O$K58px+9`qaAv@b??wi_#$H=a6&fuY+FuwRnwG;HGbOECfiLzJ4A&FX_P{aGIPVvoGpcGE|bZ=I40?R'
    '#j6RPnX|uka%Pz(S1FYD;xS!#D1UF`c`jdpec0V5D{i$+JKfXOfr;zEb=#?Tx4caYx-HhEFsG@};)kZ#5<!!hbTcX8)`}g#f;&OYkjKr&$$ng`$;%0jGu>2a'
    'bxc1{*k2byU<Q1~OiMcmu<7g-@Zxq}s<U2dw(3xMrW^8bv9V}n*~yr*yHyDjvHNjxV-f}<cX@)T%(&$4?A$3NyUPU=--9bQZO^ehwj^!^HM}nM8I=_n+GLOO'
    'ylGZ9#?~JAR+Cb87&=vzGo+n_4!wF=eNa`-I@9caaJZck=w#@rp>yspTd`8ztyO3vH%V<_hSbzbG;NwcGi(-DS6FAa`0W6=3Fc}q@eukMvt7)t{~+R$8#v%|'
    'dwSP;<UzA6_?@PQ8Xg1ulquBfhN!5yPCxErEGhzfLwh;1H_Tuy*gw08t2xtC4f@|Ciocqj72gtAD*i2IQp3u!CC|wZlWpgqM?isQ0%f~Oh3)N3Gi>=>wufCg'
    'Dg3)_oBLA5TyGPTJ#X2tW{Hh<-HkS&?G|3D+Szd%-NZ@ugFa1iflZB9oi~l=d*R`6&1vUj&?_)gy-nX&Gq<qyW(|f0GfuLXCiB4hhUbO{@q3zZq_x;g8T&gJ'
    '8_*AeGv=&mcDK8K*<Rm8zUwcu9;WezZNY-;V0Wsnq|MNv5;Yde;4M3GdYEj+kUM<Fbaw2E`$fwwn}U-#-1f6SWY^qg+nGehpUf_DjqP$23<a0c9oT8Y&<~;M'
    'd)rszd0VSS+th^H@;4~k1dy?WS?RD*O{+|INKG0+s+db@?6~0ab@%Ly*<JXVA+ez;GG1xR&T)?yx0)2+X}W?mXT|oo`^FARW7`CLI__qobhbg+nIWEGEt{<l'
    '8q=!V-_V?Oc!);Q-7L2?v-MpN1QTCuN1?hTbbAzH$!-ZbY=Q<d+-^DO<l6!1?v&!|q4SNa&3Ja(d^JDiW^EUG!6{5LNDz7%P1?!NhHb2w36NX1B5nX_L7IK9'
    'Z=~HBj^Xd>ZvIb%9egP#Ju36w6OVxH!7|-vR-T__^Qe-m3-?oed2E~abY3unp)s&faATa#)Muxc;>yn?Q=!3O+n5>3pnq<r&xVNyV$(<)%WFc`zst-T|FB$2'
    'Qy#{cP#A-TCVT|3?4n^a;%j=UuEXspRnWrY;aUxvF?R2Kx$)CC%iQTvE*n4Hgo{~$Zcl&*T{GHwbf=sCQo8gR53@a3#kq&H#PepF@a8gCK6jd06|=@^g!Ei#'
    'WxMI>GQt+u8KT))1B*a1?odO;4}YTj=?9k2FRhT)pRlIf&A98ZL+)0r?PB#WcJ-L3()?a_ZcRA5*;1iSV1(LQ^*`<SCmy#+*v=zF%?h8hglcV}5OK|qj@vN9'
    '4~mH)chs<P)2+DVHZx8R4H#1<9zHV#G5z2;*KIwfeSEnahI8WvUY3>Z!ohi(A`n|O@5knk+07ee7z<u!bxXru$d?wUkgh$B4&NG!jWcW?ZzEp!eh%aG*s~io'
    '&Q7BvG!TKfAK^H7I97g-Y8IQjWCcQxJYnpzd`(OMx~Mg4Y<esT!g^AC+e*8uVE(E<4g@LUB#ctP1_6JV+;h!iewu%-o2K?{>9(bAotQ)Dj)e)Ij&PZY!GZ1d'
    'z=Caw$0N*wY2>@UT&}|vEPuB%Yq+?VZJRPElT3FQ-%~G|K%r?%ZD#9k4k?0IwlmoFAM8}43F$7mo`;_BUOX$fgpZqOEep$9oAW;$<nH%3qaia6W~LvcZR&7`'
    'Y|UskWti6BLg+#_fpEM{ItF(Qd%M*bd33YFT%<7KH=;GG>N(Bw^_W|Qt41TpJzO)JCtOZDlJpmCS2{PEP9l6U_e}8A4BHv2n+~0_+F@%H6NJkpM{!eQ8=odR'
    'hUNt~=mtB`P#^Yc%@-FI0)wX0^fIoP3phO5nIsz#J9fp=O;kIHX>PFpGO=e$7p^u0p+|mwqgHXR!lbi%_K2-Y0M!%@r%RfMG|J^Q8M~b)D@0-o4Z-7xFjAsD'
    'EE#CbLya(KeSur&Ew~sisd*k|(=~eG(@zV8tbf=;K}p6ZMQWeTZwE`owVh-R!)lbE7i&QH(Wr1A-7Hr=p2yV}MNi6ZgW2i!$FWtQ2!iBxw`8^E9)lgu?RQCL'
    '<#<qL`ND156J|SSsjamms^IHbJMC@6S^dk*LLF`mjpZ80en}Nei(7a!4vN=96}2(iX8OqO++{3C@nm)`b(P&74}yqq?tWCv+{|>%A()_LZ9Pk)k2&0lGdnut'
    'xMdgw9#1kque)#45dWEOtv7l`(4jOvVClHZsg06-WA&Reu^AT(viCmaOSu1G2DAJ|;}yJp$D#5iAI&%3jC%-rL~6&T8Rs^ExoiwOXZnM`gQ}`})Bqug>34+F'
    'WAfH5*^YC7Pk6M*?z-vEfQ2cnYv;WhV+dw9xY8Vzd}Idqz#Exp=(e*k7~LvtuzNfF_J*v2ZCR$VV5*BoZ#I|E4Pvv0X_lJJofK5tQvcJ9X=H53BLg9e<_=@U'
    'nT7ylIC?ifZuSrJm-`>{BFa9>O$3@<UNg))IJes$juwwep5!6%WMbES?n?xQ;6e@xS_tRLWgy&0cVGu&4+V~a$IfiwJXC6$8s@)USY`Z4(@O^0cJ4(DY^r!~'
    'SThi0Jd$?!>9Rzy!x-9)cu2vi7!E^I9=($QO%#vJg{2|)5DM5$U{?;#DPTI6-AF`1c)O_d(5WYcoM{smzk*p_M4!ET&9aM_5JJ9yDi84-3P8k+!P$`^s)%m('
    'q+CnH{M;_}MYQ+gM!`Jp3>jas0LeFdMh^updI#058&9mHmuTD?652_jOPH1tfGIHo1;2aIhVv+YrZ?*bSEr%T>9Itl1qVAT88S-n4nqPsoD8f_N&zH)JTDk3'
    '7OAnR9jTL>w)@aNa~u8?0fK|;9+fU;;B-&rAl2nIga@YmWte;U#m7^+!qNzW@@A7(+1evKg~%>3ZjHbQBV$N}LJ^uYV$QEgmS!CaL?=Bsy1F7}%R_Q*Y5Rtk'
    'nPf*!_XO=-=k$9TBQYS!oQJ~WgF-CHo!heWxl1@mHNy3LRv04S8Uzi)*g$07V^0XCkI-3@@8&1Z)IEc_A(cCH@l9hPJL~>^c4p4hS=v+TD*KA;k>gNWp=j(-'
    '4wp)1bS|k0GFhrR_Iy6$B~R_(Etsk3xYJGhNn>S`@(c#70evTx<L5yt)b$k|yxQlKzS>DjX(Z`RnyJusNvdq=B<xEX<V%@jG3}iy71*loH6uf^(@lL}D%W)z'
    'ElAUC++E`kPbs!65{Yr!0Dp$iZN_OsQamdMNiM|M;oeQY;-7AlKFV-NhU-n9i4{RJq^<nR8S3pYF`Kgs9iYl2y_96=HJ53~2K<<8;hE@enw6}WahnYA+Z*`#'
    'hGtXv4GJtt!LCH5*e|7*q}nLiUEoUL^NFy=+)cM)q5WjDP{03aWmkhUNe$AZHm8+lR!1DhoxhQ2t5xO!nmM|iK`M9LozsiQ3$ubEwziYGKEzHbwUg)32b>b|'
    '4;k28K*usHgc2EtgGr6QB-pA5#PzNGN^kJNOjt5EY~Iwo-wY|)%4353ChYHw-w-{j&MHvh%G!)I{Y)a5j=-TOX?)SE`yq$}`%N3gxL=`-Wq+m`FqfY$b1aVO'
    '&qhUU7Das_xz-{c-)Y^?u8qkobJY6^+zADnt;BY>+EhcU?pRFuSJRURc39{HKw~E*lcr!BE5GPheAdlG!5IGXX&&QY(%MtjDY9%$ky}NO5hTB9lY$WO9kURr'
    'E-;%J`^^);X?nH*zNRv=snVjXQwgM{C<s>wp$s<zGSLB^#z-C;r2c^yA4XYC7ar#(h5v*D-`FuHNjcCY2ZIK&nP*FU?efbJJ#M<#KgaZ?E!58$NDOL?)|OnN'
    'yd7b%5Os9K3G!H50j<R-p?R2urC>i@4{bVP=Akjiylg{#AI<59BtpuTxsFNDOh$ZlIp$_;<?wqVMrCf<6|Pdtj2vc}%2nF2^DvD$N!eKp4hXZua}f&gyF29q'
    '65JmBFs;t4jhTRsK+5p#5ZbaQ$?i16pT*HfB%9G5J8&j)IvqhOf|VTg;4w9i6VK)MZO9C|P^`5o+h``4LwZc#w#p<xLnIZFs4ib2V{pJzn90~KR(=<NNcgH='
    '$RdC_Fvx1Rp|d$D0!*$H$FA6}I>-dyx`(^|=5)KgfE<*IErju@rv}9p4yfz_QzafUw*7MJ2{}MI1g+C~F`?{VG~M1b-=fKSOdjNd8O;MxJk1NE+f3pLrLmv|'
    'P4*x;ha`1d9v(KXAdJhzzNd^48}#^#Jv!N=14sgVNn@JG-jRr#p2$Aim0~GMu_L_f>w^rxT=~41*|kfRKKv%^;uoG6UK_fD0R-gtWpwt6H~c}0k!ctQZOP@Y'
    '9<)YwcD}?rLMC01EqEv0!6;_cRABiWw3RQT--Yt@w2tGelJfj6tLQk5B!ro1Sz1m2&bZL&g@6V7VrCe^%C#5ZQbDXR$$zEci$`y}k{XLP13)iSpLxp%gQtGw'
    'WUeSHH7gPe%CC+{T*x*@a52ec<a!67&0f3YFkR{uS)-;OmFE-Yz&!{OF1%~q3l>M0XYzRff<b<l=(kBo7{!R47&=gWzQm9&VShu5z*9m(39yMQyhytFQog3j'
    'KxiHMrUA4G9r~q?i7W%yX-V5M++bYg3Dj^LY_Vtq+X)HOj%%K^Jtv<8-Rz=D)xE#6WM3gl!2~mMTuCA8nh05WNmnBaL;>i=F5PcxEFoxMZz~dB`xT`e@uKy@'
    'xwKn2=?aI00dwJS?2R0)GGVN*fZJRUnM)~=>Hd6yFdakUhN!%h5)Lp0<z!;dRZ_nTVe&@5>m(@><iQ=IYENAV3yK(@E2ShY;x;!}vD`)abl~lug1gj`u@~K('
    'Uw;*k(KV*eO~;XILMPc(j|aF;Vwh!5w+&oD3TlxC*TM9aZ^osSE|v4Aw_Vfd918S8)s=2)I#jDHXJ|0x_Hv^bgZd{Ic7Q<%p=yHyHFSI^X4hOi1<+hgHe{#K'
    'W2QV^4N2%f$r_pq02JSQj|oU|y^3r<*W<3bLfe>?-W`wVF^gHGGsGs{w-NeAt`(2Or2)W^<E{xW<z;%n{aFC8iHitv+KBz!veG>`Uqg8n=4G8VT!%WYR!});'
    'HJ!7N$(MHe)9f!wDRdmYeCcs%Ue|RgbX}76>X&sO<XfW?v4&@OFB>4#w(B=H)Lp;1x93?%{Dt{K<I3Hx#K2|2F9{+Vc!=l^#+L@2At0~2Vr2EwmPt6|EkInQ'
    'q?k&8@?0Z@+!?TNn;l>oN(I1t)-5I!V*LUh2VAWvU}iFNFcRkZSE6#|P!XBpZ)*N<6ON%pIx-1#OPq(2gNPw8VHx?j?qFO&?&~d>a{2h4fl7jpFD_(~r_NNt'
    'E!1sWNVFuqg+GaSohiqPQ{6ZSGTn{&uo=BxAYb(YHTIFZL5qb1Pf6j3`4bK*EaRz8p^=FS2lRPFq?29}7aCylq9~Oz`BeAdY1zLBvC%CV3fLFr$B~jFT)8mL'
    'i9kUB$h%;N<o-xf09VqLMyHBQis{k>g5D$WeL0R&No8@%7SZ7MJ5u8>tC|=j_rU8UVk|;p5vcJrA|J82*L8!-M#d)+79M6$Zc@b?q1G<J=%Dc?C$7KvW0&3U'
    'g&yRFS>?2iq5O6nyx6ke#eCl7JJ;-fx4C~FvR+G%$OGb0=|2l~L<K+=5|!)~-j{7gX0kRA6##b&rN%^jy8^N8GN*DN{sSoLDVJq-tmm)I=pp0^zy~*+W)T~h'
    'YnBDx_vaprH4zAqgmX`U0SrfcMh<*NQiIG^y7ngx*Rxk}%~QYos@k{#oIOXkt|U`Lh6wX#sKf1$yD9@xPqF54dCw)>w3ebWCb2TclO(8rQQ%pD3P{oxXE5FK'
    'tcZrt9P?1BZ)%r4?yw4!uxRy5q#ErJT-HV0-_gYs3lxm->)pi%7N<#s%X#`MI1!UEzMf<yJ9{a1oA``&fVY<g0TtdoO$|R_t8B$hdWZQrqf@v#9xMsn5no4('
    'Wcyu#$IyNOLzW^@l~f)?YX}7^w}`1{^ONdu6m;ilTwREY!L)4VA5dVVBgIVKWtx-`Vk>MFL_;V@O35qAmfV|LDm3~iPV$O?9{Q|M3>L`;gnks2YJVjGVbfge'
    'Uun#Gy65uzmcT>g%A~Z5d6^DRH4)w&uBM|~E^}{@6S6E!PjC#mDNXhllS}3`H66$8zyjb3>%L)$yuN_h_%gU4baR2nYZtyoK28^`b_8BcsAa`^jAd&SN<?O$'
    'N5tAK1mGzW3nR21Q*f(F2M>8$Sq8ny;B;PsQD4I>yoxH6661MBFpB;ULg?;$_L8H7V_l^hRGryRHjLJ=rw4Ut+3Q6!0{&3sP_BI|RB}06;!F;~mX!Wme}RBX'
    'M3<xemAzCDS8@0*2M*;kSx8`M{7kb**{;iB?ZkTl+r`9+(pHR7X5~3i_>yJnQ^T1N?=Z<yWl5uoE=37Zx&y2MT<iiD)hlECSGQFd9q_D$fbo9jh4k^dkrv>G'
    'c}w1Vxcy%E<-XnJ9i%Anii(biNcMZ|>!X_NUNy$Q*DkQ_aC6R~(=uE0i@^g}iy)};UKa-KStMzrE^H{P+ZExdk;?WZk)5c0&7B#@&a?;;go?E^f3)VniN72s'
    'y)pAOiuRlUL7XcOVGc=*I2Ru8b_g|}R=}(}nFeaietS`vH0`3pBeRs12><}BTYVf7euLQ@KkjDPw)9sF=Vd^ywDNX3(=0rOu-sn??A%xHSB6@ZbTlryv&3dX'
    '$^)7Cqhjx)FfWRvyzXvB-JKr<aZW7~v@k0#+)$6@l)Wb0(4gE}k;kfwPdgMYDzXP{_k`G`F2*TpvE=mzEWPmD7YbX#6zSq|1%8si;ZkBmftvj_qU^;{+MDv&'
    'vEdh>n;3cGPYG;x(}(f}Sc@5G@OI&U8-be<av-asBtv;thPX0u01i&0?BFZFfR(?b^dh3KDY8~X%2$O)l%dJgj-8x3=n^2LuV7oDS`95a8-sd)*q4CVt5idN'
    'mP6>t)Px@a)Sj=pA$pLqa9d7+F3VRMXxxj2+?Kt}o=ABDF>pg#C@P_np(yeRQ5$D+OGK2qu3C$7soWw^!BB8ewMSRAkV^+zmZ;we<Sy;J+7w7AO<8}j2=VWV'
    '7BRLBh_KQmrAzhfc|kZYa87zHry4`iDx~L_n{phZAOFMy&x)rDaMo^!sgY!fL|GQYX;(x>(dQwQg;z|?D;adpIy_W;-7C9PfTcu|yaJqkf8@qBVA&PV`c-!2'
    '@q}<hcM7l}4H{$x?{!ylZBkgl!XULf?nV*#tL`eQq%P&VMxb(f3oy3K`>4P1>W&L%;&)>*7fjHi<m$#05kDiGJF$SvHz$f+TxzJ+WhhY@(Y>N%BII+w8`4Xv'
    'Cc8$zm!vsB!`+20#MR6>Rx~TH>osHK`XX$|mi+akcYi5vLuABdj>qUqQV|<*I5|*ao*axc)O;?SyO+mtZxAD;FHPA99Z30B<*T4}jg?#`@Uo)vU69qpJw`2n'
    'HxPhH-k7<WUT|S|0Xz}0Z6uyhC_RLjcRZBYSq|m1?`A#<u_VV0SI_U5)s>aSX1zS%FM?Xr7BI`tw_1s)-H3oNx6_fBxKWb=nGB#h%+~E5L<((7$L%&qn+s}{'
    '1~Il~qZUd8<{9G=^vOoKflP}h^*rL(d@+3Wfm?0vHwux!m<e8;t{&0cUBQb<Q3FefFiah+-(@VeWT*`;nebea97Yf!gdDrWgghZP*aT-IDo$H4UZt^)6)x9{'
    '3t{5&#1_iAs3T=sRHQ+Whq<W^xGF^u#VNnBR6mZR@fnf!a39(8d<+yhR^b;IN?)a%X$ipKR%lvQg|R9Mu#ga=k(jGkA+zkJAtdId-+ed)cuyuNDjEOpUM7B}'
    '&0YP$NgRTr&PH?uZpOU#AkwNfnSmM3m}8HTeCT9XGS_UfFjpkkb^sWcis55vOnoKTlRxNku<sPH6xZXEG?A3d*%wU-t*@QiQU>cp9Dozcc)d9Y7M%{R@5i1I'
    'C*gZTV?D>|meFW$8cjUPz8257cTm8<1M=bx?5~$3nA9j<c|ZuCZ2(=F-kM%*Y;KVwRbf^Q!pu+#?%;pM0!^J}MLC3$`&CRH&)w-aDTtvE*WBKH#7t!e^B{zn'
    'Xt@D*(7j04PnaKrHI-bg3|P|cV*+RUCXeckDNOna8ZnWngT8WTgfTWO!=Fkk?8lXeFP9kxUJSQAC9&!i%p!sifnJ)J&EeC?x>4c?^p*7})l0QJhbzf$0?1{7'
    'dEi4)U2gmGwgSJ#ErgbvSkoaIaylaBU{V6EtZ|Bp=2s_zW`$Gb(IPjW34{RV7vMQnbZkcL0O9aMH{k6%_zZrc|HZg<I*MqkSHoZo{rx**CH~$+T=DWS3_cJG'
    '7@KsxpO`|siD&hw(qO}sN<E0$fyA8*&tQz(0$-~XymfH}-cl}(-~!lQiQ6FqVwQYg88C+G^n~4;gj|E8ocF;o>Bbqc@o`FCHay>XCr(9hGk7QqjHCPrzbekz'
    '%f7#!CmjUvP7?2|^l)}@M2m2Xj7|6UdHxn_z+R3KV>aGbKy2X$mz@KgJJg!MmYuzk79&&WF%sp^O)%1EW55V-W?iGnWs3faB3ehe?SNAd|K{40mXaWLjltPk'
    ')q)|j?GpS4FEcael`6Q%R2X3hg$>FZnWfxiuy_9ol&gDrRobv$c_TMUJL{k48j{5`E2;!Z&u4Ikv`<QpQb?PtO)N{F>19Dm#Bgm5hu1j;MJ#}x`h}44oKcKe'
    'QF}`_E(cmxmA{3H*S%k72<&Z>?pvV`DCqFF(CPmA_x18`+L=X>%A5YeDJt=c%=otLrsy5^-~Xnc<elFZyTS1v-pDMmk6B_Hv!t$L-lwgw3tM3qw!$uKm2Kmi'
    'Q#4XEQZ!O@QVeg`HrQ@$u-n>Tle57dXOo2Mhuz)$sTQAV@u?P{YVoNyziso|Hoq<Fb+X<k>xHu3DC?Eb(5>m`&`<w-QDZiBw##a5m(|-YH#KZ)YS`BGJzd|^'
    '^*vqRqj$`D$vj0jMK?vK)^%CE>x!PYq`$^*1)JB(Vp*ygsT9VhDT<QcCTdl~wl<MSW*80S)D`T3<wq-?r~wn8OJSf&m#S^KG<~alprAm75tk-lg8hL2yVO(>'
    'T!+H<2>26pO5Ye-P>IXQV6~?^i7H#nd#$_`Q?%zDlH9cF%xGumxY}(2q&EM-zS;q2=9sV$(NhJs=4M`c4LmT>nY~3&bBexDrfeC^a!`|7tiWhYwoA~$wXSHH'
    'dAXbD+yqdaV~5Pc+M}D?R@086B;hX}o^e$-nCzByd)p|OPTuw57oli~SGxhqH-2!|*?I#$smz=0oAcAXI~Dy_JL)h8FR(^a0!|IcYOY?aiCPP96o!a#@@`;7'
    '2>g~9wS^f@>!B@&!v+>K*(-JU1P<X#IlDw1$Y-Mqpz+jd#9HRgUQ@P|#P!;KLNNEO(8OLujG6AFV49QZ7gW2_I<@C=bMkkfDuR__@RZ3h*$V;~hEwMudo);s'
    'W?Rz*uZ1;|Km=4K0${W;k%#2$Ko3bMQI()(VwYFz-b&$jnJMBOv6SDLa3i|s52jc2*#osq6K-TB&5(Lnf)fbsmm|QF)1;l$;S0H7uPmH^;Ge8@0iGW<p1!W`'
    '9-(aoLoG@MqrRM_x78EIKgfqNHUT9pke++vUSL`xE#J_|!eKF6(QR~*aZ|a;39%1l;5~kjLCD^T2befVwV;U#Q4S4F7Al(+x~~OJW0S&#qADVrJZ|f!xG|-N'
    '(0Wzmk^FDAUYSujSF1k9#zxT0lwljD1zJWTNR7h7Uo@Oz7y{*F)fE@OcioGFqOyK6hmFEjK0d8I1V#(XhF9YLt)_w<*vUW)7u6h@#Y%hB7R8aCfRQrH2W+kS'
    'JGPoP8vt%E@^S#33pHe-l~Hp*<xiQ2V|&*If-zf80W4-wGxEQ_aJETa#*3Jw4Bb4G6fX>zP4EI!IN31*W{SfiB^EMoLSkfeukE$VShSq?Uum=-A0(O_eqP+3'
    '0c?d~3V78@<~CZ@rZSk^tBzSiuhLZ#L-TH;BCkOhOQBW)a*<!Cz69Cp4;t&9(c`mwjgImFRp}$565%y7%C>QQ5D0RJ!w*u{Q_Z)g;^@Zn{%q)`rj{CMswdu7'
    'w=ja7y~eJ}nHf}rh!w#VtLQ7^yklC1F`kTKH`(EW6-HpHDQ<@nWwG)svgETTEx>7$ID6Y`$~-f<Dr++GQXID`-%msiL=t_j9M#)1(V#=(HoWnIPyvC1MFD!e'
    'Z&RA3FnVswtbQo95D*3k#in5(Z96;RwB|FCr?Qv*5v%3LyugBFijA=%_@?fZEEZ#V3XskXa|EV#DC#Opn_yEXTHYurf&1>2fXtAoXQkN;>uRJhn5Zliumw`M'
    'vF{WzuO_FwZz^=)_U=|lufQoVj#f7$V{J#$PTMEC3pr}OGSk`UJx0mU=sKCa8R(c~7wK74Vt3GMZB&;)2uL$_?G1J^VtH;pqOzaOY1nxbMRHyOZGOFw%*HtC'
    '3|WX1Me?5sMlh2C@I+q?J1XvDH)7LK1?`<lU>Vrrc$=rDu0!_gW-SZSkNy~lQp0$%udj@*nR_^@fNl1;ut^<3WzvaYS=FuOBIrP49}=w2^bR)YI)pDQ0OZhz'
    'q4qRQBosHqP>v>)v>a#F!2=iVK%unQ>FP~Xa{-dy>*NqHn{I{_=>HAaB3d|Bh&;F85u|fSrWp_3OelMH0Nq8ZtGe6ExHLfF$EIs+!l|PY+dWQWA~iy7WW7O%'
    'ql3N@V+G#mO2t!?TGmXSA*edz|EQZPS8j+9F=H__*#K&LM}O1IC~ER13Cpb?^b$qY9SU5G$LeGRHoGu}ErTu$8xPpMd2)0g?u+SK`!;qcNa`SoU;<A>^$xs_'
    '@u`X{uyYLZS?c+;gd`YkM0H&qRb{PBcwruPJK2iqLEmLnED8VzRj5MOadkr(LL)Tu7#u4<O4-VeuR#M2Rne@i1Wv;Dt|8inR%~i+inato#56`hfKYaiHUawI'
    '8S}_6M}d8;lrvp5poMh|eGpkvCowWGN~U0)OO>lIi&P&)2V`9x+e}Ccx?^AMvd{Fjcj2sl+|fKQv8UajEGbv&$%KacAsK)U@1TJ8X{)f9X2Z#d!)DvZc=jrp'
    'r8$%7(lLjscPb4BlPZM0)W#ZPG`S(%tmvJc<*2fW%lTyu2kur?X&WtL?MGG)Rkj{WMC>D4`~`#GEv=lropTyYN}*PSkCxS`$czb;rx?FEKYNCLUsXNck99@a'
    'Eh7+iEd7A;7@~iocj0KrzWrb&)sSnbIrf_DA!F}aBb(QW=$K)En^5)ct4KjMKUqletI#QTl{ElS$xMDn9Sa_zZf;hKGA&l)=d0(_rY8gQvpeu~Hd+$sJ{XO*'
    'rutO?xW<*;&3m5#|Grhfv{JMN6!?&Vsd}L~y?s-_pf>E8UR>`lcSXG&*J_0N^)URV_b(n`sU|0{dI1U`4$+^(_<wu(MT(H@=z)!78%%VGKo??j4~pzK33p^9'
    'in{VPmKvG-=?bz6>;V-i?5N<fDcV6~=-25j2$TB1X4Hx>gP_6(q#H&AC50%>s+%yqG54fxvbVbez2zt`Xo~=KJ8P`xbTC%;P(aC<>HF#lF*p8aVRH&#`kY~~'
    '7@kq>gSIBX3hJH-JOvvAGUxt-9+Rr)TEZ;Cfo9r1v!CSz;IBBYAhC0qDnVco69+4lISM#n*&ssh&j)A`Q=7<r2cDLFAhrO12xH?F+{tAx)7DfmZ*rtuu%)X&'
    '-q~w(B7;%))4QaM_*WZ+J{ANev9Q2?S5($*W`>tp(u4h5tPCn{<NbQW4#(4Y&&(3FxF$ipPTMS+>F7^@EVK9NU75L>$;L3)I=azP<xJ)8C?02|rV^c322W$1'
    'N<@@hYB=b*M)TR6qa$Ty#YF%x0F<xZHQn<RUY_E8G6As5de^!YfHH%fHZeN;(7Dl3G8;~~p~iTT$5E!B-rIW{O?zW_Whk&_AwO)+#<NwtU&XJxWZqHU9Eyo}'
    'KRlDk_=tJz(`~-u?Z62iV`mDq1kgqo!6gt~Fs+NPD~%=n=E$N&kdX?T-Mg9@VrzxuuTg@K5hr8kS*Br(`vsXrRY4YhV^McxH8{vs4>D4i4mA*@UEXM3f>e2)'
    'i>$|E1l^}9Bf@1%Y!p(4lNdyyt&lP<-n+ebDI>HklCj{x<$~fy-&epUJcQHH0Z#xvVsPLr3nv2HHJc|b@APWNaBuHSX|4s&Id(x%Bzb7C^;h6MIm2KEc(zm7'
    'nxnJ2AVftyIC@r&YfV8(ypqV*iGa9**7HRTW+?_%X8G=P?;7VzMIm-*GHrLWi)K{mn>wA|Att$2g<32e1Ykr_4>jo|*`>uel<GbltOZ$W+lPn?!zeR4+c1Xc'
    'js=ratSHEUsxF#gaN^Nqp3z#EfQ!+DA%NHxpvq*?rS1a?I@nSfC7;L(nde#AmJpdcRa7a2ji?%poHe)#1)inOK6wIdpoX$4bc@>@fq-Hm(k$u%WwL~-4$&t!'
    'S~Gyeljd75?!KU&%=H;cE3`Rvcu&8@js)NocE9L|3aHVj3w+{15U}D(hY~S4DG|Gp_r^!4T~_fFSQLj<zK3nA5`HPu-vRJkQFj2M5VSHQgs9rh2JIQ?C_Zot'
    'W3kJELTOeej#$Q~QzM`O^+{B&ZICzPs8OMbrY;Id4AiAM9?5(GHji|#mc?^}!J>$7n^Wxd#nUrwE(TOhwzKdqWic)Q%bNar17^q$KvzkCFpfLZssPqjp;y&$'
    '_ex~%UMq@JvdTHKFhZsUW}NE6BB-W1NVG`l%Dd)3cxOUECh9(5MwllXUq)RC8_WAzE-zC808pNXISqNREk+l<59m;j;_s=hep#hjj$qtesw%)2+L;Px(P;g&'
    'CeuJwD@#Fl)Oj(jN^F`bx)>s(xdA3#Dm@H|Tl2|S+=+HH3SnF|C=@x!8YqIn%6NR1J<gc#L7|UgMbw;CA9NTU<7pv2W)0juP6Ef;Y=Rs|XR;?oU=)CcT-B$M'
    '8M5<E-d^nKHDwSQ0pq~RxhFEcaioV=RLE~)sT7|Xf#5#QDZ+0I{ciQu1B<XV@)EcoC_eA>;MS5nsKSnpi@k~A8%!a8-~eF^iai@Q8BrQP^hjQbvmo0-W~u@b'
    'Z|!{)VH`W#t-#)z_Ucm6jVHR~s0v<cNw!;7H-JhoD>B8*PG@fCQkysgR|Psp)`!I;gUw(}+Lh>sTvH7+>QvFTgAGiadpA(PLJ?y^7aMjhhm`W@6MAAY+3%n-'
    'B+jB3m@o~%qvba!l!5*U>cq2E@l=xxnj)aCr_Q`TRk_j|B?-$|RRDlEL3IEX<^pl#)7~pub22DlJm>H53;Wy6)z#V9-HhzvZN<@uWV*9Y8+h+AqUtYZGz|a-'
    '2m@HKw9w~3RhVYYpc8p36y_6}#+wsnVFi5on4y&uu4pkuuu!fg)2~7~7I#qyWz=`<$OHNE1K})u+LpW6Yf{KY=pneO-YyuhLW$9?YR1ALB<@slE(t<wLOhkE'
    'GLGy@zhw4+2QZmsISK?p<g?kqR0s4#PYt~pGcn$R6Wi-n!WLD>iwf$h0Ug3Ur-0(r;N2uqXF{8`?R$%Hu(dg<PX`f6tng9m3i}dhbj+=B;UT+G2qe}7dkJ1)'
    'YulV8ZS#c(qIG7vgO~~!DrzM?#9&;(d>#J2Rc%!nYRQv+S;0(&i1_D3*Qp2kW2-B4A8O%4JZE9+hbrqF$H6U}m9z^oq1-oB!l9`D34h_NHkw;%5iyw0w<lCB'
    'nkKH8J*H~K78n%uJx47X^DRZ54gmDgPR=I_p^7!hwq>x<l?kIb<*#~HZZ<-x%uv@rt`-({bkEWtEy!>T{5eG>U^4kiqL%?b!`1g0W}Rr=Fe%AuD36umA2W^!'
    'L*TY##Hcm||CH#M6zXnIXTgBG8sW083K16H*r6h8Gfk^ZN=2_W^R>1G&NMzPhkd)%xwI#0aadDJ<HFJom0SFqfqRdRWQt`~_HS(99wm3GYqzE*G+mH&By<*m'
    '`zotOs*922%#a7H=d0lwt>&53?k*F%>8;D<V`&3f77mL`4Vg_bv!APX`{FA#zOE@#6`%L67K*Ms-7Tf=9o|{UZ%0AS+P}@!v0v$5wxSM}Xf-I$ES0eMXl|Q<'
    '>+^|zTsU%CT4j>Agp1ZP!&-f-ImsX%aK)G}H&z)yMV$Kw^R47x>7~kIj2>_<S0BbiOmU)nth!|q0)qsinqDSVCzQgCL)?n*QP`dzN?GkEn#!$gL78;UlBd1%'
    ';lNHzpKZycF&1&H3}Vqop+*-P939swugs3^O}*bM?T2!e)TwKNZMN&B)r9cu>J3>U$D<lBAD$JpUo6lpou5U@3;D4X)t0sgIR}D`0%8``bM#1#)<EE7&QL<<'
    'VSw1vB#?1V_5ev5cmS}n4<7KQgDUlt2QqThA9e5JfG#sV`kJVD2`l8?wP4BLxatE`Tx{B02%4cj8JRI){vS?&&$H;sXH)$2EBth|s%^o>9Wu|`&M^_)1D}P!'
    'd1rfECUwv>-_v@Yj_~o5D{>aBr7BTtop)%JErs7zTZd^A(Q&$|LXLfO>s3(`*jpadmMN86Cd?+Y?TkGzv8+3=tUED0Tbcl7;Vn&KyI@Mvx<XmkAj-kdm>FiA'
    '9g&KRnch{kpL}i*j-x^$@U__5o5#g;8~0C(9BaHf16s|o_ok#O2L|R`Sxid50x&TjQ`j^^4c%Wg$u8!UHTdW1`|dRYWA<nVfN_?{O-D6En^DB#UXzP4|HEK-'
    '#4PtBw5>Yg585=C>%v5cdfxbO4>gTYf%<M*gDfP09aADTBwdqIu?;g^mk*?xwM7$q%H6FXE}BbbZ~om0GWYU-o|i&2c`nL%Bo^J}tx;4Z=d0{}%MgrQ89}nq'
    'Jb$@v!0U1P+AlInnz@Pi&j?5nar{w<+6sHI!{>3}J9@|XBp8%@s#m(~pS4v;3I<r-uD~JMD5lWfcJ)($zRv6k!rqo1f6>ullD|fw;m|<8!K}Oq^~hvoJuaeQ'
    'MGA)&KVp(PMwq2qV?{jB-g*Ri@>DbkaK6R%MKgNuv0!yk4!5ouyntU!mDTJ^KG3_LEHj@;Wya{=G1&f$-GrKe%xgv4S6E#fh)~&!Xp}6z<W^&B6#B?b?lhQ%'
    'y{%O8p<yPac<RTk7jL_co+s|}^e8|`RYmy%`CNhb&c5*&M_|$u4uHJF-qi*U4WW4Et1@e7bVw7fE2>o1R&S=F(xI$`95N-82%{;&8C{9<V&xjfQZRmAi-O*L'
    'lD}4_M*ZCaQxsJO*QGMDwiuYReOZcPuJA$BLdDw`C}2c}o6)Rrv54$vw`e<;B&s(Hj&RsnZx9D&q8kJcOjTT2tx1Q9*l}=a-Yoiln2EL&3(8>~DHn+WB#d$v'
    ')P9&1NU72k`atH)MJ*6GEbfRQ7iG!O!5339NYk{YVz}&s96SJ_O2&dHA)y+?P9XfbV=|!{Yo~~f0K%woEmw2l<o!<J^RYMwLR6gu7Ol9w0ytpCfX5%rIxYc6'
    '9!f~4Rf76CYz-;IU|j|umqHH{PPXRyOdpPmHiDY#L)af|v#grb$(rGqi?+zBwFm|cb-gqeg2$8|Mvrn`G&dc$+_1iwDDAA7CR3u>YfQWfm-)Q5W8u6I)Dvsb'
    'twe$gy(DJn4>qhw3i~Q8wrY!_2nI9<yPDfSIihYyUoN-<tXYuYFJYM5h8Nb{6I13uORa17$z*U;!@nt^<(VEws*Vs&whY@<ovzl1);$84{8?*i{Jhy+ZPu&o'
    '6fq6*2Jy7WJWD#OpPBa*mPlsdg}T`{FLA>%uX1hg7IuyeuJ~lXF{0N;6f(<<s4F^q6<LG>Qx@4!Zu+Qgw9cO6uTUE`$ZFkIiPxGw-lCzQ6Dw7jckx;*cQa$S'
    'm++W7%C3?Cb>7L>!&b_|RW&ZW`i5q~KG3t;`K67JpNqLw4OaVYnlRVY3e5y+2nuGY<uljDo&Yo$JsC=z#ac7wT4<447ve}5Zd=WzsXogKRB7rD)evLhRQm0h'
    'HZ}oa-l_<@jt*+%v&N953#zIFt=jV!sCA{ei*gOXxDC@-)r1<+G-h;&sgW&Y8q!ER$LC;_VMphCAr5xU>MYb$4{DN@mgMyA=VrJR4nHUSsFh5uZi;HEuS#R)'
    'AMkJv&F!@8rY0xlu&V7n)W@oLR}6I+P*M~9L)rJo_P<2ag`$QC2o5vfbEP8?<d+S@wL<;2dW&SoDycn&%6}nF-ILzY>K%O(2}q!sYL_F2HRPq@-oVd6)OlGN'
    '!j0_5iYA!R`b3V8S%LIbF{6W%g!52VPwhAXGG-EQZzjI&*s0wh43L1)Q=V1<=DeY?W)r2zk|DA>g?WqaECAg#s-?;?S+f&IXN=0u1-6z7f1tIH&~tTpt4Sn;'
    '9lzXLi{7+qcL7K;MJ<NVL>rv6!f{(H1Y9e0pXybM1_tCYo5sd$#-IvfjA0_m6Gr4<$>3vNw8jZ6Q)W%cgMAc%IreXFGLwK3;C)(1lj4Rs+NfyoZ6GUBKqZIj'
    's!e1?6X+s8L!D0mE^O++rTirtG;4AJqrq5ZcY=meb+B%VZ~?2_Trh9&#U4Wu_*Dxf80v-HQ)I{F00JU+6s0c;KLWQ_RAkq+qe$<_rQPZrJrYCU2y7J@94v)i'
    'O})Y7&sQbKy3l>-*`eA!BC`OT4SPfr(<Qty$t7#}GX0Akljaqu!C9+nkwbf!?e^NpSLukla+?WJ**Biy>gqy?nPqiIl)NgLqGbxx(bVZRBQ{gSSPos>EHB8p'
    '2<FIoF1IQ;shZR2(W{zB#lX=43&s3NjlSb~u>cp<E<)#LwRJ;`RKvd}y?Zuob;P=QdXV47WF;BmR-AZKR2gidCab1&6Q>Fc2Gd+!{WuXP9Lje^b!^p~7#D}m'
    'XAD5p&TtbB%aTlEmb0>ie?_R5Eil~xqIm;RoEem>p`c`}0YB5#)POC*hWchJ)(lW4ldCKRV+|@ZeTBXG)ab4>`j9(7eI|rh4V6=h5paoPFOm|+8U_#3{BQa@'
    '^AuI>tku{kTD#a*vERQ3oIU<CISKMtun{veHF~8fNS}!~2A*gJ!&6SF>8T9Fx)pFSCo{9pfLhLN4I5ZVjmXui9Oy5ZHxV#WW4zx$(H8dpaR^RjzQ^1hq1PH~'
    'nz}mJ+s3Hle~UyLdM<I#Dvi~)qB-5*NH73eSy`1h7lxb7iNW5Gt*LlY^_7uZEi(c?UG0ZeJ?v-@?|9p&zQ`hjrC$|rZLcckp^Q#`wW^=~5X^N|HQwx=75C8B'
    'c6Uboo)Du-Y@W*AXbjn^HCDve6$s9#HxhDH;835zC<C6qAlxe#rmD!rn-Kl|Mo$@O_9aY<z;%16d@5^VnrYY)4SAY=vp3F6RQS{n-vmJ(kyw<MK}it1Y|AX+'
    'S(BHgcX5%~y%9BI1%R=ux*K~zsY?_3L+nc8IR;5@go`LcdX2HJJF*>1jVyD`QSz3rK2Kc%&9s*MQoa+EjR%9!Ek&3J4Ko6AM!_Vt=-k7>NSQIlHlizYRlEO%'
    'j$JzHibuuVI`u?ESRoP+TV-C_`=<V3wpspUh}sGt!BznfV45~C6!TXbrkSsvLiGL{Gcjg0IS-6-^^#3YmNt!}LqjJYTri_$)KWk<M>)LN7E10<CQ&fcacDTO'
    '1WI&5=brl@9QFwY_=FBoy@rHpx3cC2%q2_815yf(v%}Al$0N}WyO~98nHZc^8CHi~L^L<E&LgLobHxZpq!8^*H2Aiwqegb=FgJawzT#-1clTnDQOSc@lp2%d'
    'g~uJeWvK#yYw(WX%97ib^W0=5Nwvi;eWDNMP~66CzUT`u*aM*PhyJx#@6SSiRr4>F@hAT1{4rV0&p#Gc^ZUIP@3nZZ&6{L>QPwwQeHCi)i)!&Jf3h~dsD{3&'
    '=Dw+xzNwbJsg}O$eqHy|lVv?x*0Z4&f2rm^>8ID&!|#wwlqSU^B3V<Fnu^d?#oEy|eyPzpJGpIoNC3Xm;)w|uD7SWZKB<jtU#i37utYODgz7{wio}cpW1dtQ'
    'Z08q(zKx~E-O8C^#E&98EYjhCO9E`VLLEvx45o#VlZl?xlmmm=MI_WTnxSRoh6b(N6>v)cgCoB>qu7FGd8?|lLGPQQjO$X{6d^K45h_NIf;Cv%Q%7cu-vd`g'
    '9RpZdH==$EMXG#W4dtsq@<q^twS7ZfDye?ZZZ`%|C{@U`1zb2+jGeuKkq%$C`2*_4H5JlFliRB4V?%91iw5xsVF|G#*Ol=|Y<2Ws@n!H10aS%b>hM(8t&n$7'
    'r*x(mh$5w7hl(@h!s!pNO57t4>N}-Qq=cZE=cxvpOG8>>lMuXQDm!Y?hl-5%Vqyz|UG*594Hp+3?<m3<D(V0%s&Tq@X1JNU2@ugOKrnlG*B1Q|V?;ODr!xF8'
    'R5O}lXl%X)*{CSDE6{PZ(e!{ID*G6boiZBHF<wt7$9rs+FJpR~+Er(UfVLVX=SY{8sr)&b{BswCS+?(r^8d|{{z|fxFvE*M+d+ig1qRe~Yln=hTWm_ot2S!6'
    'B_>5QWHF&BJvBN_%b_wb^teuuT4KyO@J2Cu1*MhRH8w2+>|7zksV-&aiqIQC^?x|W(S%K!#rq03)@n0G1O3f>tU9<=&5Z@Pl+J^WXC<mUMne`k*+ZUTXV>Ih'
    'Bm%R>Mj!$0luZoeeJd!Cyn%y&c3C}9muxyUoGgEXO_U@Bt}<S4DGotJ*%sTuBK4!TVf<wb&AF{TJf^7)>;j=?H5@m?u(2&>Wq0qCudHoPY8)+K-jrHFky@4_'
    '&`i%NThhMQS8=%^!u)Mk1D}8#Pwfq=d=*Jxjj}4lmj-VNPBzsj93FGHGz#6L%v00ISl<+-IKPg`BYH^fuK^^vN{QG!mk6gh@?E)MxKSrlHcE~iy<IqF)Lohw'
    '?GweDu+?i+6|2O-I96%zrDphDQ!>24orXy!ao3<2f<)0ggKPdXroeksg_TQmEbVG^U6|ll^U|Otx~aw_jXeW~l>@%)9U?Dr9%TlCszqyfqIjk{Q)3)9`ySV#'
    '5a^D;DO&jyO@NF_PkM<amzJg&B+26`a0T(oo81yI^OyDcIeN)2)~*2$#8REeLMI0Jkpicn4hOYJvUVLE^vYG^bv0gFX#@hdsczt!Y%vC1fZPK5KFQss#SGQN'
    'fz>+(ghhsx88Q_5(%U1>{F*lk_&o!WSuIGCTEO&}Ry3L-_zVXvW`d(*Ti#t`aE4~U)LJ4U!%rBegoG<B6frln&nt+^po|*SXU&GQm7?J`lmSMrQGJA%ryEOQ'
    '(WrEqQyxU-aHgqH?bbjcgySNd61h1w(gx~>ou3l@Gq0_7-9hY{xx(V_dYK>P>P~MbY-y%d;3pQpD#thn6fg;7T2-#ANk|$d-eo^jChw6fA?lnV&8RM0H1KAN'
    'T$&odNR-v7e#?{JhUjdhIJA6&Fa?D9sj-*x2AkQ&2oYft8(|0PwKAEc_W{N-6R4l2W=A2`6H+r>H8e5@uHdpB70%ZX^izWZkStMhf^uf5;01C+CSQ$)+Fj^c'
    'G!mwmnH*zR6fJ4$iKCWyY<#0gGjo1GT1e}&<W3_7w@;CyrNXSDBGY3=(=PJ7W;>ymit-OFptFrL9dc75tSKf1D~#PS2sWKcexj$#RG>p)9HqyNML7ts>Pwn>'
    'W7Wvt4NWrf)+I$Q0>_5Isgm$V%V2_xbIe03N_-1ZoF=o{#t|APQZz{uvWZ5dre`2NKn1_9;ZQ8SUvkT<MzNXJrih7hznVC50u}&u#}L}I=6L2d^!>zA&#IK3'
    'BDxuaFF4402MniiH1}$1R04>{WT;rFdYQdL6+4q+-kwh#Te3zKF`&SNG_$glR<*?dj>_O0hda@f(^R6Oz--m<o~bsAMWg1?^_N4M28C7;_|NBpcec?~X_3y!'
    'nruwdGk>D}3DL(f3!-Pr7{u45PTOGguue5Jzn~F_9cz+F+Ul$}D6Fpb>WE4%`V35L)1_;ZBHpvH{-m5g)ir*s@ujCG$`uarf=f`?^s%ZupOLH)0G<|Yp3(Jd'
    '3KC0?qZLjDFdkQ)8{-+NReFTCw4|O`7Pf&d&(=sVbavU1H_yuV%OUL=kzzuDbC$Y73te~-R<=1PY)dEwe6sf#9<5{q?Sjr5!8=omRaxVn)?aRkR?mD*nIQ<q'
    '0EcSe*Hi<-wq-6evsmZVw@9)|XlS(O9Q5V|S}~Cz;iP6+Rc{c*EM`uq(l~X(<mVy=1`yE@?F6Yn@pnzy>rp#N;0C}6LeDZ(5(st3^Qipd(!lNrdtD$|h)D(r'
    'vTV~b<Oj8sRFgH>i?*qwwQ#-Q8+Fq)VH8bX3SoyR0oJ^$Kw6QbR5J)>Zz`Qq#TN=Ii1%j|&b-<<Cx#wdRgnW~JU8J#YDl%HwsU5!7|@oo;&Rk!_#Eyq+J$x1'
    'FrkjVLyFI5vano)T_Wu)Aqan3SR~3<GXW)8gm^;7y(Lr{lLbHvdmtef#rhREDv~X~7z-k|i6X7WsP?{;n;#SsNT)ST%}pHSsJ{J$<}&&i6TljlM(O0L)!FyE'
    'b0D7&M`VB+n(i84DF`=3)ST)TR2VNuXGcM59h@bL(d{brN3weehA@OKHHOTQ(%ov%DVvqzCM!sYY;e&G)gE9aPBkepjF;2VhLF8LL}|X5+B5^-Q8bXQL`N`H'
    'ZcOFIgqi}YLKQ}+Sb^Zd&~M`p{Yx!eBgz}m+^(Nf(cGk;MbX@*pF=+*dOP$}(OUb7*0WRMXHD7)yIwu&OCU2B%f*0tq26kOHVz$)DWGuV<ds=3az}H_A8G7<'
    'WPCPg=qJqwRAnnbQjuxUlp2&-v%_kpHeYIf^Ba+2l+JW{T52cQVrF%pjJE+J5~CHH@*zU8uB?Iu!bi}ib4B+mA;~EYyGHQ=a;U!8s_}!jsIY<_$;5pO5>ncB'
    'DLc|O%~}&|G7~lK1IQ#5z4Cz0h!ljF<M@uE)*~i%c!4%?rXXIlHR?(+jEY_(hKsO!TvIT1UWFe^#%CaARq%|$Tng@7mTIO2a@x@qKyf0R!$>JN+Lcm>np#?i'
    'e7?0b)Jo}1mZssAGy#(m1tmL7_(^xDRmjLOxlLdRZ!_4{Z&z@~Mer`$%ZfFoG*?FPwt74<LWU;piFeRU*FpFMMr~>up70Yzb8}#oQD;Wo_g44b0M!>FEOyq|'
    '-cdC*v&tQ>F?utr4_Kp(=d(*`^=OhLO6wKV5zu8aeiD#aRcBq17L1qV<PRaO)j``>LK>&6bv0I4EMa4hmR)7=z@*TiTsGQ6<7>7xW*^k(R;*#IYNw24VK*^i'
    'ATS+dXy6yo);kFW9Yc-*V^A<;3yMT9qc#mziCZN#Qt5=eA;i^$6O(74!HSn5bpv3;SNIN_s>Mc729H0<+Vpeir%Omg#%a=|q^Tl1{LvvGMds|KMu_|m>?e+5'
    'Q)5n7jgEokcV<rnLj1am7}@~x-oMfFZk}B8?$zG9+Mk6jdk|hxn0w6#uP910g@MFG85$3i?=xl>A#g?)S2Z(xh9lEroL=BV7=*=)mH>@1>AsqViz|&WMnuZh'
    'LkXigX2c(9O!T2<YdIE;$y->WP1YGxG;GJE-Ek%6n#<J|{%S4>>-7>dHB+`Cl0Xtvi4AqsN5cX3G?><mQI3qcY}Y)oE561=nEzwH|L1@I&;R@v|NG|$sZ;w='
    'J+ql<C>5pMO}Nb~`)fr08~R*de@nVS!X4~q`Nw<5|F`L<y&HHCyPx&b>9(%txIvCPpaVQF)%d09Cg7YLzmPcY4}Qw=3ok8QD)ANNddT<+SQa^c;iam#bYoTB'
    'n^hPwl7hNTt-^m7tMoC5hy&%ix?!sSg1Meqon}=&3J`S`KAp)G&HnDp4Rz&3raG$6tO=^o8=<OcOx9>obVgydZXr})E;ZXOF=wEwJPdrvpe(JPDKF3zD<?S*'
    '4Y@;0J<ib>CDI1W6fO-L&h$ImtXvvIquA&qDyee`A40H8ukT^o0Cl?SgpHzk1Kq){rmG`zC~2t=(0u|f?Nb6g1kyFZTC;G0tgxS3;$+Sl)f8OmrpkR=#~ARg'
    '#s;NEDcXoSlqLf@tl=4WQKmTTAFA46g)e9B(sL6E`ho*65I+<zYU=ud^g?6YSM5OL(Y4B3dAoHYHW?L#^TL-G*fX+og_TNZh(l|tC=e7?p%i&Vxv@$A5U6qb'
    '05l_U@YOaTrm)j-YzpQA2Fqf!&1FHBnW+^%`c^h`wW3Ow!~%fcluqjGH!vlRTc&vInwSoIz(u~eO-p8Go~i?uGD$>f;`FKMobn}V<%CWj3<VVxBhhw7RZ$iA'
    'hrt}#A)Ag<l)nG~B_ojW{mFi)s2ydQCFeF7+c2u4xwM#ppqe~daD(`MoQ=vJk%VF8STg7#WsV9<l3R>FFPsX5BqiO>wPIYl>abNK85Rz;k*j3|<t8njo!H9>'
    '<>^dGE_F&B%pjlvCi5pI-~x>{h3Hr@=AMo4Y;8F6Is;(n(nS4A(Gh<s>~p2U(-81CD<NCeGS5_XR#hG=zI$aQlgS2#C4kD6WtoLRY(gi&bBIo#VPZzVm(gS9'
    '#f%7>;HOilHK4jW89VrziJf)<1ea!(OQ@BR!p4sVJ8DYOgar9DA78e}3?!pq55hC99z!scG4{Zgiw+|7)NQ3{opTeCRpVlMw3Zqxuv&Vtz#`h33oYLmSk7|h'
    '$`EKF+7@5YDYJ({VMS*$HObV3C$tbQ(NR!i!>Xojdwnq5R4Qkto{}@5v7WJ@8WB`23h!G)X4>Q^#=X@PPG#uoT<mRs1o~tSW(w0_T8{V#F-c$Yu2+eoe8tKT'
    '7*~fk-W(nKWipLuTo!}3)mWxosdOz^6H)_k>!!XJg>9KU!$wfUOsp%Ov{38F;rOa4Uf-H^OQiE;zoM*a9RN<%ubF`B_<T|92OaPjXXNr-Ch?N1D+nvv-cC)*'
    'Qg^$mHUiWFsJvp#j8%d|1F(l6>3~bCbc$YnQ-kE+uB63MdZBkUUSTmG`ZO!+vSZ9IBW!uZ0NtcWE<5cb=1b|xPHSlE%9cAN9)S#p;_?|FVf84eL@5!I0N@a9'
    ';L#MeQB@-Q(Rn}5u1El*SYf9rsajMF2NR1?epXv{<`A;xakJ>qjW(V@=Zz8dvaB^j5LKZfU+Sd}Po3I|AQQv~ltE`UvN%`&8QEb>XZ@@)rY|F!zmzbCTbRQw'
    '%;6q1ahDvofytc0WX|zR4U_q@l>KqWri+c3B26#m1G;9hsdN|7H`faMvrc!VLPo6=L+OOm4dwuw&>PA&n`+o>ILm&ct+9n);lO2pn^?xpu7Rx$P5p?85QNdO'
    '>R8SZ(Hv7TOcm=O_bC<76z<SucGTI%grjJfp&T{!Sk<`VA~<h~K@eFJz8EQ{mCcybRh~r?KvloLO(l4y$%gDQ#yWPSIdqcML@zUza8)L#(JE4iQxh!YtEfdM'
    'A>-Hbs7p_gTt__%%NAJuB{-28_DXj2(IP*qYLMC}dEs3!t5V9<Ifr!t^mHN$*p*(qm)0s%Tvd-cCH_Yg;IKzBn|J}&qwH1*Wh>*F2)jCB@=we>-5U7W=7<*G'
    '_k2p-(IcovPnf`)OD6!9Lrzd#MQNH>xMHqziB6F*5_KwTB7>$V$B{V%f=Y5IyibdBx9HKz4uA+y#6UwqSEH$Pin-TR@f^$&t!J}@o2D!<V!4@XP}1#>5z>f$'
    'e^M@L3&u)4hBh@KK&d|;goh(PRP!!Vq$%n)89Wr=R>EuCWK)h`YRINbBwYe15n|0-P4$q>O$swGKP6HsYOf-br*amyfUTK*ak1o@`x#F>m9@=kXkpgGQqh^R'
    'pajG=HZPI>;l8rLmEJCgT+AHb>A{u%1HqO5{Gb1^zy4&+(nDAyqfiDWnEmDDG7;@SlelH_ahV^-I0g^Byj?Divj;Zg;UWjs{bJrH1jXlNr~|W+-Bx?Q+WgM&'
    'D<Br%uXcPE@ww$_ocGJaN96$qJL=O_(>h30JbiTe`(mgTXK2Rt@)M&8je#&4COuw6m<ZiD>wLOu-}`&|EXVx4Kl61pd!+$5!NbE(*Xuu=BC$R%vtHqM!fotN'
    'm;L6|o#Lmfert^N%8!@*v#ULR78`+N=X_X^>WQ|~_f}889lw|J4o?fhDTs&V;Alh`-HoB*&+E2TFp=+P;_oV+`t-#duXy-k&Q?6UF9$B3UU&Nzo_28iVjOO~'
    'xfaJ8?|-~#WL#YPfBy&EiXodn9=>Hc%rB%g9I68ek7RZ<*fU9iaffk1$M4}iFsEZYlc+QYqfSyilfb|<b6|bB%ksBg>~eM>!UNxB-v>#E&(=rm_Xmv*AK=6Y'
    'A|7b4e;q^d+VM8n#af9!I+092Zq1ttJkqd42?-&0nol&~e-uRb69rFhXY=_J4YpyKt#<yR0{LLp>gWd&mP{df?by5n4L0hghCV1*Xyu*E){(?tDGxI#c0Ci>'
    'e#5Yx=dZ$R!+xS8^+YrMf$!SwouvFRRy`~*E8c*z%ZK%48Jth&9fzG{i5%dyc^_{wT}Y=s>WRd~+81WfqI_e9;k@wsjTyYS&lAB%USL_Dooeq(aG)4cI`u?>'
    '-9aN{Psu%zY;8|6OLx70QKMZ(c!|Ao2Ne5>LI@PMDfh>T4Wc4#g&O&Mrokq4cX19BWbaiz#r%!NH7>%~>rCT98koZ`_t|c9UN+?i2{AREUMc-Z;s?o8&T#<='
    '#qrT_>qz3e2^eTUJus0xUe5l7#F-DyYCF=D^=_Ab5Rtp?hTc2L(AuC0c<(0?<R8;uwfcbs4+BW`PA3w7lr@(-GtVU016#U05Bo$k)%1+m%ROLHhi%YZ0hZd2'
    'B*>Y5A;@tPxMBN1!_nCoP?yG;1TWOLd#ooCtjdFF@JGX8+`nUdi03~V`9B4<5BW@EkJB(BVxLLuam>4P3;U6Trm(j&-8G+y+#>cA)-#Fh;?lgQ(UAt4G}k`c'
    'kpv>*W&%G^?C%tuPL2jFo;g0z;EmdNKLal$_O#|q@6#3#qEg$Rllnk0{)O{=4*l=fn<OsE&1?7|DgU-^oN14C!29qu6sr%0#hn6vH$h;}1T@0Wx9HSbtDhKh'
    '(1}Lo{B(~&qqsMw!k$UM0$-VWgx7m!>fs)!&w)NrOn)6ryPJoHU2aExV}Ru+$7{CsIFdj`e>*uW_eY^#>qiQ3Kt1l>qI&+qM2mLTR|?l+sd2{f6UnA*1AMZ!'
    'BZ)l;y12gTusgwWo8>{W)yss!;Y9oSe5AmcL5c1-QTW;Xa*yySz3`#-BMr{Y&i&2(dLcPU>OYcl@;m>C=u{##F#6$X=u=|c-uz&dKN=UIUW0O^KulpV>3AZs'
    'rFqnIHxg)sg^5w8_m<a*`pve_G<F~K?EgYSN8^((ZxnEfYF%F_pmLKti$@YWBKN@M2MOI$cuk|8Nnq5VSoHKPa!dV%PZTuU0kO(w8VE46^IAQVFxooPkzdXZ'
    '*dNXO_cKe+wfL;+XYOs%A3llTiGY49S_qeRq%eMJ7~3}biDG(0th9N$hhi8<ZsNlJe&Hthwcof&%leI*+^-#o3?E*XUagnhr`%5@gHoHRzyr;4|L)9^bZjx<'
    'D7`vV2p5JmpPwUrcM?XtKBV%EWIu}Si$IYzFN4nq5<Uw0UcC9~FC?%L*IxkofyC_$hbWda4c-W7tv5gYk0w*b*(Q!v`;i6*9x3a7yp0<HkdtMeX|OmObI$Xb'
    'hDScV`BX0?`!T@zM^YnH4!lu6(!jE57%g+YkH6KY7<(b%OL>cnBMpSN3Ef@JB(V4ruyv>PYjodGd^G22KRaWxyB;~GJ6HJ7!gVH@kJi>73A0sCuFfCLl%f0S'
    '>-^Cyz0_x9;i6%_?#Y$8lei@dInz%R^U)f<QE(?e0<w1sFlVXn!KgdMev0Yd2xz5Z)WYFG^U3G>BdG_U>!P3+-+T^yKT#}XW<KIeHww4<zU{DQLov9f9oSI`'
    '(GS1vPT(hXpy;okNZbYac9T+`y}vujcyuxE6#L&O5MlZ9q&-4lXC*`P>M7QCBk=$tCea;amomlQ<bbD(VL8=y5IK`hcbaCp9$0ZI=sefEj=z(*a!#FNET3t>'
    'NZ<HK`D+X=LzjjFiOG`Id<NiwLfNRXjs*1|juD#Yd(5u~Ytb<W1o*%uo6-tBfzA}D$1uI~7M;9PxNhn`PWnJ{GO_O@b}W22RXI|4ToJ+QGl|P*^!%v@q4pT7'
    'GEsOryXiTQdMBBWk<=Rn&u^O_rq@LQbCiu^p04NgMUC8O4za`+8rbNWvoa4P*c`O~S@}$I5aBn9{hcB!0#H{ytxANBOV6kMQRw*V(=u|52k9pgsvJQ0#=AJV'
    'k>FX@oIZf?M02qA|7e<Q-!?vU*Np^54(hPi7n=4Qs(YcC2W4FTJZ6x5W0|f*;vd}PgCs)74~E-~1iAFtbKPeWYyxU^zTAZoy(iD1{CUiWu-~2L5VU(C+22VR'
    '$j0=^-1~_FM#lJbPc8yaMj)7aAV{(NWgV7ZQS2Ak&N~g`*bAe1_VX7hJ@`$IDUh8w_U)Nsd>4fbWTQfN9}XHL*$a<Zj}&g1L-`-}R}A^>lqrynZu<L7f+d;e'
    '7M|pf$GRI@wH?IiRK9r-OZr5@Soc%#_fF!LruU6GQOrXK`9`CJbZ*DH&=_?mx1UH5hC|8e@oN^j#48`3C>YCb4sq=#3a}cwb&hr<c@Fkf2NwRtO&TgK+L5F_'
    '$Et56`!OJX5h!?UkNRd3{ZT{&2enIY3Fa3f=SWnWpT3Hb6K@MY&Lp0rE9ng;@j~+KBL9&vw9?SHYWE|Fvz&QhZ`R_S#)A;<+Rigg`PZlMAVhBajip{lJU@&s'
    'OQ)w%Xr-EjTJuZ;3rRyz4<v^$<_pPl9P@?5UFBBtX`lL0jJ?pfG&Ikmk24K-Dt!dy{)p(9Re<PEB$KvF;c)2_3At~MFL!C*_q!+>{h>$h6x~(to7r+FAcm^U'
    'nolHdmOsESZzQnGF<xjr9|8qD9@O(6Nj<9Pi$)<2jCrm7M1h;kG2YW3HxdU=en!1-6yUh+{g@sJ7}5B)@Db4X3^m+H4z|^e!p-EtE_6>6j7Ai6b2-RVrh^{B'
    '6*r25>wcr~Ta;2yYdVe*z8i@zh|d-{h)RYljLGIIM+z4Pdz}`Z!HSA$8}mfrF|Th7z*t2Au&o}RRk4b}8J^D+kOF4E<>R+N1}tD}Pv0Tb>{%RntOBK@^}wnM'
    'RcxPebRa-j74@G72H67EXo&YS$#eSiPVkuhyc6IwV4g=iyz4(++w<=AG)IfmMmg}{jRaX`cS8=>srTA`dyg9hxOn-t_eTmj?Cz45Bgr7Ly|;9tSpV`anGm^8'
    'DC3R7zGa#g+WGJt=?E74qsg+#K7r&fG;SVh7~z2i#{rYbYde!v8s{aqFGTGCRQMyRd>}+V%RCd|i9S#WF9g+b3T2#_4m9mK@BBhDiO_6bQ~OBNxfivX5<T(F'
    'bQ-vY{lK4@=jbcrFx>Zzr1+krH^m(NL;>+<VtCIJ#arRW1HoJI#{-2!Xxs4)?J=2iBiM4&*4)pJS?N`NBG>K|-2=6I&U_@%27kHBTY=33LHWKM%pX4Cg>NM5'
    'F??|mGy&l3UDkmUn+`Kti1ZW5N6ps*Nqw|#ZWQg=Lb_4F(w?i=!|Qg%;rr?65jUFA94+r7iHmd$<Vz<KcVxc3Za+C^cZxwbaOES#K7h1uG|P|OJ_&%yCBfLY'
    '6CcgU$Fa59fy7b!E4>H6ZzNolyk?$9lEM_nUi(OL0PWvN_A?gzM&gF@ob4oDnS%Z%T(|VxKwJKLq=CrV?|#mWzz;_AHp?dp2u?Iw8Apot2-dq(OqW?_b+Vbm'
    'Lhq;B`{q~dyPsh*4(?StZzMRwwqkd*(<=q*GmT)5Bgq50`;DS~BthN?+yV8$70(0@*y2|L2QqZb^LVCUbP8RF)`=oktmk?U?7q?X_P(KU@+)ZjDgE?D@_=N2'
    'rSQWCtE3+(JVf~l$bF+259p#dlKpjO-0{z5F3)v(m-J)@yi?ek?OyYlpgqXn{032f&^PZS?K_DIBQo%<^+@7@jE*Y0ej@S6ZcAn4(_LV^e|-|7iOM{1V^am)'
    'I_@tasb9WB;ROuEoX->t9#k|}-$x1-7TLL3<wS#*eNP|1QVb7K*K+t8#upYE($*72>0jTL@dtQI{cvRD_3xV6I8jjCWzO$DkURnZ-$>@a96WdHF>7GI6I|GF'
    'H+*clMm<rGK}sn*pJ_Vru5}+NrU%kr>YiUI9$f!7f=}1~jbML9cwZ?TrG%Lp{h1;%|LeuOe5dGiWXrr~ZQh9{5U=f}TH=j_hR>(6xluSmbaCkXiDtMRu=@Fd'
    '%l<4=&ToKx7g*B=q8({)x-hn`pGhE&%II?*NK{w$UbOc@L-9F0p>m`k7TCmAKP?}<i+<cl<^6Z{8FeR;_JDrQZz%XKKc}DALC(ROi}^<4>@ZTP^Gs44%dl%d'
    'evy}?zxulG6#Emwk>7CgURN<j?_X$6da}L%41PZ_`R_#YU-)-E$H3oc=r>`4)8TmtALtmbHjfloyw>WfM~a6e=qm-I!e7>xwRGqZUF+#CJhQ(~=1%>CA?$}d'
    '$DO7s8;)L^>+sS7BA7<Z{Yc>t+&L!kK(d}9Q?E3`L09v%(W<($?Lm8tN0JfF6({i>NIdL-!CdP^0{(8Lom7pOJ7X5kINyZs)jDa;K+ilHaP<ag_{9*ceV`zs'
    'p%rf_^+-WL1LoR$Z`}il%cxz(Z2d$sJ!!H}&q_Q4W@MZRAfL967CTWqfScYZs2}Ry$FIQ|Y_*-9L$!NA$e(y^3tqO7N9re%Cv@2>Nm-Aw^j;`Jk1^Lb)AvSF'
    'pD<RhB>mCwy%BhUT3Y*!rSH`y43mx2-xlRgGdxf>>zTrHeC(9_OyTK-*XYzMfpC3$ymI18NeesnaH#7u5%US?u~++<1P<XGbDc?;@<(c;oN0iiLs#8>CXuRp'
    'sYS_eMI=?3%RY}Z?&Rj?&0J3;Zj!uJh`iG{CiqjU-s?6zlJ#*C|0woTsQI1ZA=aE<ODVFa9({J;i3EWiTa!2U;$A7imSv-?BLyLxbG9Qzd$hpr6rW`wuLNGI'
    'Yb<%Xz7<^<<Mf>Q5XE?*c#2}Y5FDZyFGU~E*4Yb5`%Y4$xlT(b9#KvM;~VBZ*!f0-4h3kFyH9rkqxpjzAH~hPl{ho!K=SMe-6@{^pc@6mxoOeU=~LQcwASmH'
    '#O;sV_elg^-7HqCCw^_G0N|aXJ)6ZhlJ*$exe;JR+G{VN{91#;;E#9rJWzN!73QeSej<T5!d${UPIn<zGLKpInFg(?_MELBDfUBWs#g;4m4mTK2VP_5!|b}X'
    '`;h{#+%PC)_Y;ZtLNqgUjMH6Qyw<VGkpQ7&43gOSNaCjXFrGc_v4GVW0pI$OW_drkkq-y`D!nVK99C9|51@ok=W7S!n-g$i>n+>+t>*BJq<QsDtLK}{@4~<n'
    '8xu9C@0(m+(5$dA%f~@3cQ|XG{o@q>m7+XUAG}dGfX_^~ainkuZE#Zcfn+}G@;?H$Ny~k&6Uj*(lp8SDP4^EDD0gJ8J*k;(Cz4p!Ro}H}dBNPGO<m3ByAVxo'
    'F3)IZnt3#=%N_ZMo?$7kBMEU$B^?PKYC2vi9F_Zu1Aim%z|JcS{EcEiI!-qV_T9jn9C%F$kSFWoR@=}H7G1exCx6TKlIjzQyZSqwHm4qas~d?LiM-)OUuhUg'
    'F<;^>iE=NZKzUWm?XbV?xqRi7gv#k1K=(#dzMmiAG{5p=dn|%^rC91J*XKcUsi7oh%Iw}xB<tVasA~g!PSugdYXXN!mGb;ef#^i({Na_Da{0c~%(~P)``XVG'
    'stfhr9^*vfl4Y)XdS_)_>Nu?}b1vV`;i8!A7#sIYfyy_NZLi;OhaW-|m^1Vi-nfJM5(UmaQy_^|*0_Up-zZ>|uT<0V9-j7lgJrx?us!E~+mk!Ren4fsk|3v7'
    '>+w~x@N9OIHxu*)rUyLRXHMY-tkxcokogsh_Jo{!C7}ynd{W9Yg*!w8Scek@K^J?s`b<$Hv{CC}RjRrpeMpi!$jf7#d!-`*%U?bcP<ImGA^L0Ius4cRi1S9n'
    ')>Ctx-^Q)>35oW+B5Y^z(Shle1Zvt|=k4_02w)Pn(#B!QI?;+4*}9Gt)f=h3=YH?lD=fRuNH|hdR*B}`jwB9bsVk>5$z*$pl#gHJ=uBh9dAP|8Nbc(ENC7?@'
    'c^}_cMJl#=bsj0aiHPRBA4p)BtapR{PB5Rb5H}K7^d|hvK^kqI@3Jn8(f{KV(Y!u=G}V8<?k(p3VBhbTQK^5!e7|3wj-p;sEbw}n@!5u|wtcvcW^-m3$jSb='
    'yuLkqmNLh*#PLipn26}@`T4jy7{IZgZ=itetr5{D0Y(d$(>(iufb~xHiuFX`O^PtZ==mWi7|rV&&zlqx)<2lR=k@x6GI+bru<6}!eI+OY##WBacqDKW1B<kt'
    '3EpQFd|ZE@R`5aaYNEVfZZB<T-mh*p1G%jG*XuPpG_0KKfdHjq%^1D)=j-0T;r#jckqIBy%h%WUARgwW)W?&;5MJe|`RD7-rF*2q_4la^AJ<>!GQ3}YgBZSF'
    'c4)TUJ$(Jw>x{?U+v$E>cUwB`{VXULi>t8e`tuFmXFq&gFJE5I!)v+kydO88v9;z6{?qeyFpu3jA3hEts`;!>*YWT-qvzu?-R$!G@KX)NZc65ZV823Y->(Bz'
    'y*YFG^Rj|yXW_AxEkVj^9|&N8aEATU<rl=u$Hh0e%lma_y`5WoV9oraCZayQd7KEm!V{GRCjtjY^tS3eP?Y!9)Nd3eN^&q8d>lwzkK7u;e-hw~-nziQ5k#x0'
    '-DavMiplv9<#Y>AYRo4_=Vg`t?|u4)uiQwA{o1<pjX;rrhI;(k4-|{Bf~#B08-=DL7)y^b4-{%Ig!U-yL{d28;+pO8Nukjwe-`a4i3UcXlWTt5cXr*>5X8^R'
    'Lwz4Q=8*Si0{7iEMuHs(n8)yf&qo4ZiGu+0>)Q14%r&tJ=S^3$&GV*ngv3f5<o0=;oi<A?B|tVG*THrOjjzLX<O+;yb9=r&yZ=8Mn)yeAB`}Ni$<oZ1shQ2x'
    'Y>$HEGB)pxF&`+{K)B3uya`<wlm@LMiI*;<wjKq+WpbLwSL&W85|uZko%=J%{%ZD!;+x^)ar3XHqbS_#ztYR^1ofNw;>*sWg1?;NCjonW-@=>^B;~Ey=sSt('
    '+_JIxI8u~1g!CJUY6dW)dYmb~tVi|*D_;qyOZs2j;g#SG74mYizTr6T7t2pHe}yM9P6Vh!#^8#4AP_%1x&kCP?{@i#wj`JzyH5m|HJ7dk@yB(Vlf53V7X}!{'
    '^E*b><X`KF4+64VdldU6_~hQO<C9=~U8VNjZbM*~X{3trO9ukB277cXaeaMzf*S4HYwIV1;RT!HNlM{5-T!<4vUdu%6gs3!f4I&(%Du?r<9a75<?xCRd6stq'
    'Z$bF%nBwyKwu0)XiOSir4+O)fi(QkI-mkNT>8&%sJAs3PS00ZG6#ZQOS_Hpe_ki6nsrYzZO)Jo8s2{E~LbF#b2ZC>=90<IA=GI>8^?FQ(OslS)4is#DQ!ga&'
    'JHa;v<k!E&E<gZqx?>)mF0%_o-DaDV!}ZrbH6NE5uC|j_*E5B1C?|0eTKFhV_B#Uq<??&E^UK9I$kxj>*~U*|wEn1S<vthalK>FX-15pN0=5yoV*MWktWU@s'
    'ANx!Je2%T#fq*g2VQcr~fs$bO8G6*VByj6CKYQTyC+bV?ja%L*qBsv3r6&W0BwjZ6*U0RRpoKyA7)B&PeQikfM$j+4c6BrSq<E_t`5^eptEBkGtfV+|E3faj'
    'zL#$l55*#H6c6<q9~56rx%v}@47HCrAKz7F46V1i`hmc+;<=`Jxc)vx?VaGQ*7E%_G_d)m{gJ0s+|b5zWV-&aw4wB!=RRDotdZUG`MTywwZm19njE4(AV4S~'
    'VM6*7H?j&LV@BdLr>F?Qto60_fxsDl^?bSk@^fjeww|xE`k+4V|B47h9{q6ri;?Ho_csd(6id3}`M~aLgvEY7^E-;xdM)KZ;lA_f8Cv)R_wfp!1kNUZO#<Ht'
    'G{oU#hqa%p(crU-*TSd=o^#B6qJSz$<?%GMFzfHN_@4yx94K#L_y69z<9$+KZXd?MpB~~JZSzK;v~x2t-k%?{e{-PPPmDe=q4OB=gwXk#b!;-M&)Y?_`Mgj9'
    '3>`lojp+YI^n6?=*ZxhG{UG?53HeSDUF!GaBgP_~*IDqNVyf`@DW?t}LJsRd;EHbNHV@aA1K;w_?U|sgZ_E<bGwR#wfxtrzW`39cOz<tU)My)zag9!Uy}H8('
    'U60ZCCfj)IzsbHI*B!Fl`r$I?o1BiD4C962wI_moJ}O@fgdX<oeW>LpflIa7(^E*lhk-k1c`|@|*tdO*^9`tB)=Ezyss3|SQQt<WeNwRN!{6lYPYORxy+6A0'
    'JuKYX#+c6!Dsbh!wdfl~i@}3^?RBDX`?Z)i{7fMO_SS6sli(a0>S4a#nwWoH{}LMNVVj;D_8z8bHj(fcAR`4kvppY*{%5>CE5rV0yWR%Zyi!D2>uvV#D?t>s'
    'u6Z>scqb5UaXkvRF6-_Di|91&09)HRr>D(|w%N(vvOnHJ_FYD$$T|>kd@Y>NbfB1?yqx23-6hNo_x*9byj2E#5bQ4@oK6!CnTfjc(=u$$CFp5B@=I87IKJ~h'
    'uwI+`zF+qqsfPy~KY?~c$EEqi4C6;&$D@ZkehBLtv-c-W;nzLVu*ahi0s-R`dF53P1XUoA-ku4z=b`J9u|0maKs0kc9jf^!?`s-QX|Ndr-<EkjhD7HT(I|b^'
    '69JoLr!}6IdR`*GY?D$?*))=jHz3|8#r~4go}oA9w$nLJ1dPt6vf7D)t;?R`^fQ#k9U=Qhz^DkyqS}+dpFda64SUf?7j1^-IoY!Fikmz-sq@l0Cogq|)<J#O'
    'd=O;w(mKyUlNnm);6~0XWODE$=g-4@j!%O9HpbwMg7W+nF`1#34yMu!rF62FW+<h5H;h*T%6q8R^!NlTW^t|ORiLmR_V}ldvjKWdee7q7zzozr4+I>+oSs=}'
    'MW#H}Rt^v0_NKX*r*B|5r>@6+q%JT!Z1vO+1gz&s0NEZWzNE^hw84>6*3VT5Z;$YlC|!{V2dH&D39%JfZu2VElVQIi$9*#OR%Ez;PpHauOK?BNLs!5mPw~(d'
    'xXNRWZ3#SezP^Rt9^-kX2%SQ?Us=!B&!TDl?C+9k5k1vLeT3ERE17G|^t3`d0yie(O|-QG1>vzK#h)zAeZ_VFq|f<8F&RaCVul^D9b3kgj|3hGL=NYXpnl82'
    '?7zUxA#A<>GW&<H^^TP7K?d&#+?<$YhqG+F(4W#BTh8+D@h!IMXKF3&`T7?%v%^_FXql}f(n-m{wu&)q|NMXdKdXRBbp')


def main():
    D63 = dicke(6, 3); T = moments(D63)
    print("Exact checks for proof.md.  T = six-body correlation tensor of D(6,3).\n")

    print("-- Section 1: the condition on the settings")
    poly = {0: -1, 2: 9, 4: -9, 6: 1}
    def want(e):
        if any(v % 2 for v in e):
            return Q(0)
        s = e[0] + e[1]
        return Q(poly[s] * comb(s // 2, e[0] // 2) * factorial(e[0]) * factorial(e[1]) * factorial(e[2]), 720)
    check("T is the symmetric tensor of r^6 - 9 r^4 z^2 + 9 r^2 z^4 - z^6", all(T[e] == want(e) for e in T))
    check("T does not depend on the order of the qubits (all 729 components)",
          all(corr("".join(w), D63) == T[w.count("x"), w.count("y"), w.count("z")] for w in product("xyz", repeat=6)))
    low = {r: moments(D63, 6, r) for r in range(7)}
    check("odd-order correlations vanish", all(not v for r in (1, 3, 5) for v in low[r].values()))
    check("contraction of two slots gives the correlations two orders lower (6->4->2->0)",
          all(low[r - 2][m] == sum(low[r][add3(m, s)] for s in ((2, 0, 0), (0, 2, 0), Z2)) for r in (6, 4, 2) for m in low[r - 2]))

    print("\n-- Section 2: the form L on cubics")
    cub = [(a, b, 3 - a - b) for a in range(4) for b in range(4 - a)]
    odd = [add3(h, Z1) for h in QUA_E]
    check("L(even * odd) = 0 for cubics even / odd in z", all(T[add3(u, v)] == 0 for u in CUB_E for v in odd))
    check("L(g^2) is positive definite on the 6 even cubics", pos_def(gram(T, CUB_E)))
    check("L(g^2) is negative definite on the 4 odd cubics", pos_def(gram(T, odd, sign=-1)))
    idx = list(product((0, 1, 2), repeat=3)); ex = lambda w: tuple(w.count(i) for i in (0, 1, 2))
    check("the 27 x 27 flattening of T has rank 10", rank([[T[ex(i + j)] for j in idx] for i in idx]) == 10)

    print("\n-- Section 3: from different axes to equal axes")
    parts = list(set_partitions(6))
    good = [p for p in parts if every_split_good(p)]
    check("203 partitions of the 6 qubits; those with a one-class side in all 10 splits are the 7 with a class of size >= 5",
          len(parts) == 203 and len(good) == 7 and all(max(map(len, p)) >= 5 for p in good))

    print("\n-- Section 5: at most 5 negative terms are impossible")
    al, be, de, ga, t, ep, rh = (var(i) for i in range(7))
    q = {(2, 0, 0): al, (1, 1, 0): be, (0, 2, 0): de, Z2: ga, (1, 0, 1): t}
    e3 = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    def entry(i, j, q):
        r = {}
        for m, c in q.items():
            for n, d in q.items():
                padd(r, pmul(c, d), 5 * T[add3(m, n, e3[i], e3[j])])
        return r
    pr = lambda *f: f[0] if len(f) == 1 else pmul(f[0], pr(*f[1:]))
    check("entries of M_q: 5M_xx + 5M_zz = 2(alpha^2 - (delta-gamma)^2), 5M_xz = -2t(3alpha+delta-3gamma), 5M_yz = -2 t beta",
          psum((1, entry(0, 0, q)), (1, entry(2, 2, q))) == psum((2, pr(al, al)), (-2, pr(psum((1, de), (-1, ga)), psum((1, de), (-1, ga)))))
          and entry(0, 2, q) == pmul(psum((-6, al), (-2, de), (6, ga)), t) and entry(1, 2, q) == psum((-2, pr(t, be))))
    one = con(1)
    qa = {(1, 1, 0): be, (0, 2, 0): de, Z2: de, (1, 0, 1): t}
    qb = {(2, 0, 0): one, (1, 1, 0): be, (0, 2, 0): de, Z2: psum((1, one), (1, de)), (1, 0, 1): t}
    check("boundary cases: alpha=0, gamma=delta: 5M_xx = 2delta^2+beta^2-3t^2;  alpha=1, gamma=1+delta: 5M_zz = 3t^2-2delta^2-2-beta^2; 5M_xz = 4t delta",
          entry(0, 0, qa) == psum((2, pr(de, de)), (1, pr(be, be)), (-3, pr(t, t))) and entry(0, 2, qa) == psum((4, pr(t, de)))
          and entry(2, 2, qb) == psum((3, pr(t, t)), (-2, pr(de, de)), (-2, one), (-1, pr(be, be))) and entry(0, 2, qb) == psum((4, pr(t, de))))
    d1 = psum((Q(3, 2), ep), (-HALF, pr(ep, rh))); g1 = psum((1, one), (HALF, ep), (-HALF, pr(ep, rh)))
    q1 = {(2, 0, 0): one, (1, 1, 0): be, (0, 2, 0): d1, Z2: g1, (1, 0, 1): t}
    X, Y, Z = (entry(i, i, q1) for i in range(3)); om = psum((1, one), (-1, rh)); e2 = pr(ep, ep)
    check("alpha = 1, delta = eps(3-rho)/2, gamma = 1 + eps(1-rho)/2:  X + Z = 2 eps(2-eps)", psum((1, X), (1, Z)) == psum((4, ep), (-2, e2)))
    check("  Z = 3t^2 - [eps^2(1-rho)^2/2 + 3eps^2 - 4eps + 2 + beta^2]",
          Z == psum((3, pr(t, t)), (-HALF, pr(e2, om, om)), (-3, e2), (4, ep), (-2, one), (-1, pr(be, be))))
    check("  Y + Z = 2t^2 + 2eps^2(2-rho),  off-diagonal entries -2t eps rho and -2t beta",
          psum((1, Y), (1, Z)) == psum((2, pr(t, t)), (4, e2), (-2, pr(e2, rh)))
          and entry(0, 2, q1) == psum((-2, pr(t, ep, rh))) and entry(1, 2, q1) == psum((-2, pr(t, be))))
    n = branch()
    check("branch and bound: (a)-(d) imply beta^2/(4 delta) + t^2/(4 gamma) < 1 (%s boxes)" % n, isinstance(n, int))
    rnd = Random(66); bad = 0
    for _ in range(200):
        P = [[Q(rnd.randint(-9, 9), rnd.randint(1, 5)) for _ in range(3)] for _ in range(5)]
        quad = [(2, 0, 0), (0, 2, 0), Z2, (1, 1, 0), (1, 0, 1), (0, 1, 1)]
        v = nullvec([[p[0] ** m[0] * p[1] ** m[1] * p[2] ** m[2] for m in quad] for p in P])
        bad += psd_small(conic_matrix(T, dict(zip(quad, v))))
    check("sample: for 200 random conics through 5 rational points, M_q is never positive semidefinite", bad == 0)

    print("\n-- Section 6: at most 6 positive terms are impossible")
    cert = json.loads(zlib.decompress(base64.b85decode(CERT))); rel = relations(); gamma = Q(3, 200)
    check("29 relations (q),(t),(e) are built: %d + 2 + 3" % sum(k[0] == "q" for k in rel), len(rel) == 29 and sum(k[0] == "q" for k in rel) == 24)
    cnt = undefined = 0; rnd = Random(1)
    while cnt < 6:
        P = [[rnd.randint(-5, 5) for _ in range(3)] for _ in range(6)]
        r = six_point_values(P, rel) if all(p[0] or p[1] for p in P) else None
        if r is None:
            undefined += 1; continue
        if not r[1]:
            break
        cnt += 1; sample = r
    check("sample: all relations hold exactly for 6 random sets of six integer points", cnt == 6)
    amon = [(i,) for i in range(24)]
    check("the certificate has the stated form (monomials 1, A_i, A_i A_j; multiplier monomials 1, A_i)",
          all(len(m) <= 2 and all(0 <= i < 24 for i in m) for ms, _ in cert["sos"] for m in ms)
          and all(len(m) <= 1 and all(0 <= i < 24 for i in m) and 0 <= h < 4 for ms, _ in cert["W"] for m, h in ms)
          and cert["D"] > 0 and gamma > 0)
    check("sum-of-squares blocks S are positive definite (sizes %s)" % ",".join(str(len(m)) for m, _ in cert["sos"]),
          all(len(tr) == len(m) * (len(m) + 1) // 2 and pos_def(full(tr)) for m, tr in cert["sos"]))
    check("multiplier blocks W are positive definite (sizes %s)" % ",".join(str(len(m)) for m, _ in cert["W"]),
          all(len(tr) == len(m) * (len(m) + 1) // 2 and pos_def(full(tr)) for m, tr in cert["W"]))
    check("identity (6.6) holds exactly, with %d multipliers y and gamma = 3/200" % len(cert["Y"]), not cert_residual(T, cert, rel, gamma))
    rnd = Random(2); n = psd = 0
    while n < 200:
        P = [[Q(rnd.randint(-9, 9)) for _ in range(3)] for _ in range(6)]
        M = contraction_real(T, P)
        if M is None:
            continue
        n += 1; psd += psd_small(M)
    check("sample: for 200 random sets of six integer points, -L is never positive semidefinite on V", psd == 0)

    print("\n-- Section 7: 13 settings are enough")
    x = newton13(T, START)
    check("interval Newton test: an exact real solution with 13 equal-axis settings exists within 1e-9", x is not None)
    axes = [(x[0], Q(3, 5)), (-x[0], Q(3, 5)), (x[2], Q(3, 10)), (-x[2], Q(3, 10)), (x[4], x[5]), (-x[4], x[5]), (x[7], x[8]), (-x[7], x[8]),
            (Q(0), Q(0)), (Q(0), Q(-9, 10)), (Q(0), Q(-2, 5)), (Q(0), x[13])]
    wts = [x[1], x[1], x[3], x[3], x[6], x[6], x[9], x[9], x[10], x[11], x[12], x[14], x[15]]
    vec = [(a, b, Q(1)) for a, b in axes] + [(Q(1), Q(0), Q(0))]
    check("its axes are pairwise different and no weight is 0",
          len(set(axes)) == 12 and min(abs(p[0] - r[0]) + abs(p[1] - r[1]) for p, r in combinations(axes, 2)) > Q(1, 100) and min(map(abs, wts)) > Q(1, 100))
    check("it has 7 positive and 6 negative weights, so both bounds of Sections 5 and 6 are sharp", (sum(w > 0 for w in wts), sum(w < 0 for w in wts)) == (7, 6))

    print("\n-- negative controls")
    six = lambda v, m: v[0] ** m[0] * v[1] ** m[1] * v[2] ** m[2]
    MON = sorted(T)
    for drop in (0, 4, 8, 12):
        vs = [v for i, v in enumerate(vec) if i != drop]
        r = [[six(v, m) for v in vs] for m in MON]
        reject("the 13 axes without number %d span T" % (drop + 1), rank(r) == rank([a + [T[m]] for a, m in zip(r, MON)]))
    ghz = moments(({0: 1, 63: 1}, 2)); w3 = moments(dicke(6, 2))
    reject("Newton test for the GHZ state with the same start values", newton13(ghz, START) is not None)
    reject("Newton test for D(6,2) with the same start values", newton13(w3, START) is not None)
    reject("signature (6,4) for the GHZ state", pos_def(gram(ghz, CUB_E)) and pos_def(gram(ghz, odd, sign=-1)))
    reject("a partition 4+1+1 or 3+3 passes the split test of Section 3",
           every_split_good([[0, 1, 2, 3], [4], [5]]) or every_split_good([[0, 1, 2], [3, 4, 5]]))
    reject("branch and bound with the bound 1 replaced by 7/10 (false statement)", branch(7, 10) is not None)
    reject("branch and bound without condition (d)", branch(use=(1, 1, 1, 0)) is not None)
    reject("branch and bound without condition (c)", branch(use=(1, 1, 0, 1)) is not None)
    reject("the definite conic x^2 + 3/2 (y^2+z^2) + xz has a non-PSD matrix M_q (it is PSD: the zeros of q are needed)",
           not psd_small(conic_matrix(T, {(2, 0, 0): Q(1), (0, 2, 0): Q(3, 2), Z2: Q(3, 2), (1, 0, 1): Q(1)})))
    c2 = json.loads(json.dumps(cert)); c2["Y"][100][3] += 1
    reject("identity (6.6) with one multiplier y changed by 1/%d" % cert["D"], not cert_residual(T, c2, rel, gamma))
    c3 = json.loads(json.dumps(cert)); c3["sos"][0][1][5] += 1
    reject("identity (6.6) with one Gram entry changed by 1/%d" % cert["D"], not cert_residual(T, c3, rel, gamma))
    reject("identity (6.6) with gamma = 4/200", not cert_residual(T, cert, rel, Q(4, 200)))
    reject("identity (6.6) without the relations (e)", not cert_residual(T, cert, rel, gamma, "e"))
    reject("identity (6.6) without the relations (t)", not cert_residual(T, cert, rel, gamma, "t"))
    T2 = dict(T); T2[0, 0, 6] -= Q(1, 1000)
    reject("identity (6.6) for a target tensor changed by 0.001", not cert_residual(T2, cert, rel, gamma))
    M = full(cert["sos"][0][1]); M[3][3] = -M[3][3]
    reject("a Gram block with one diagonal sign changed is positive definite", pos_def(M))
    zero = {i: C(0) for i in range(30)}
    reject("A = 0, l = 0 satisfies the relations (then the contraction condition would hold)", all(pval(p, zero) == 0 for p in rel.values()))
    val, ok = sample; v2 = dict(val); v2[0] = v2[0] + C(Q(1, 1000)); v2[1] = v2[1] + C(Q(1, 1000))
    reject("relations after a change of A by 0.001 (six points; unchanged A passes: %s)" % ok, not ok or all(pval(p, v2) == 0 for p in rel.values()))

    print("\n%d checks passed, %d negative controls rejected" % (npass, nneg))
    print("CONCLUSION (with proof.md): every decomposition of T into real product terms has at least 13 terms; 13 are enough.")
    print("The minimum number of local settings for the D(6,3) fidelity is 13. No list with 10, 11 or 12 settings exists.")
    print("RESULT: ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
