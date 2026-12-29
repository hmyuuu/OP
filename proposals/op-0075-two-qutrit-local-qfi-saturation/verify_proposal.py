#!/usr/bin/env python3
"""Verifier for: can two qutrits reach the quantum Cramer-Rao bound without communication?

python3 -I -B verify_proposal.py              run all checks (exit 0 if all pass)
python3 -I -B verify_proposal.py --lm FILE    check a local measurement for one state (exact)
python3 -I -B verify_proposal.py --state FILE test one state against the solved classes (exact)

Python 3 standard library only.  Exact checks use the field Q(sqrt2, sqrt3, i).
Notation: psi = sum A_ij |ij>, phi = sum B_ij |ij>, C = <e f|psi>, D = <e f|phi>.
A rank-one local measurement reaches the bound iff Im(conj(C) D) = 0 for all outcomes.
"""
import json
import math
import random
import sys
from fractions import Fraction as F

# ---------- exact field Q(sqrt2, sqrt3, i): 8 rational coordinates ----------
# index bits: 1 -> sqrt2, 2 -> sqrt3, 4 -> i
SQ = {1: 2, 2: 3, 4: -1}
MUL = [[(a ^ b, math.prod(SQ[k] for k in (1, 2, 4) if a & b & k)) for b in range(8)] for a in range(8)]


class N:
    __slots__ = ("c",)

    def __init__(self, c):
        self.c = c

    def __add__(s, o):
        o = num(o)
        return N([x + y for x, y in zip(s.c, o.c)])

    __radd__ = __add__

    def __neg__(s):
        return N([-x for x in s.c])

    def __sub__(s, o):
        return s + (-num(o))

    def __rsub__(s, o):
        return num(o) - s

    def __mul__(s, o):
        o = num(o)
        r = [F(0)] * 8
        for a, x in enumerate(s.c):
            if x:
                for b, y in enumerate(o.c):
                    if y:
                        k, m = MUL[a][b]
                        r[k] += m * x * y
        return N(r)

    __rmul__ = __mul__

    def flip(s, bit):
        return N([-x if a & bit else x for a, x in enumerate(s.c)])

    def conj(s):
        return s.flip(4)

    def re(s):
        return N([F(0) if a & 4 else x for a, x in enumerate(s.c)])

    def im(s):
        return N([s.c[a | 4] if a < 4 else F(0) for a in range(8)])

    def inv(s):
        p, q = num(1), s
        for bit in (1, 2, 4):
            t = q.flip(bit)
            p, q = p * t, q * t
        assert not any(q.c[1:]) and q.c[0]
        return p * N([1 / q.c[0]] + [F(0)] * 7)

    def __bool__(s):
        return any(s.c)

    def __eq__(s, o):
        return not (s - num(o))

    def __complex__(s):
        v = [1, 2 ** .5, 3 ** .5, 6 ** .5]
        return complex(sum(float(s.c[k]) * v[k] for k in range(4)), sum(float(s.c[k + 4]) * v[k] for k in range(4)))


def num(x):
    if isinstance(x, N):
        return x
    if isinstance(x, float):
        raise TypeError("decimals are not exact")
    return N([F(x)] + [F(0)] * 7)


def g(re, im=0):
    return N([F(re), F(0), F(0), F(0), F(im), F(0), F(0), F(0)])


I_, R2, R3 = g(0, 1), N([F(k == 1) for k in range(8)]), N([F(k == 2) for k in range(8)])


# ---------- matrices ----------
def mat(rows):
    return [[num(x) for x in r] for r in rows]


def mm(X, Y):
    return [[sum((X[i][k] * Y[k][j] for k in range(len(Y))), num(0)) for j in range(len(Y[0]))] for i in range(len(X))]


def dag(X):
    return [[X[i][j].conj() for i in range(len(X))] for j in range(len(X[0]))]


def add(X, Y, a=1, b=1):
    return [[a * x + b * y for x, y in zip(r, s)] for r, s in zip(X, Y)]


def eye(n):
    return [[num(int(i == j)) for j in range(n)] for i in range(n)]


def zero(X):
    return not any(x for r in X for x in r)


def tr(X):
    return sum((X[i][i] for i in range(len(X))), num(0))


def rank(M):
    M = [list(r) for r in M]
    rk = 0
    for c in range(len(M[0])):
        p = next((i for i in range(rk, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        iv = M[rk][c].inv()
        M[rk] = [x * iv for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c]:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk


def nullspace_q(M):
    """Reduced row echelon null space of a Fraction matrix (free columns in increasing order)."""
    M = [list(r) for r in M]
    n, piv, rk = len(M[0]), [], 0
    for c in range(n):
        p = next((i for i in range(rk, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        iv = 1 / M[rk][c]
        M[rk] = [x * iv for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c]:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        piv.append(c)
        rk += 1
    out = []
    for fr in (c for c in range(n) if c not in piv):
        v = [F(0)] * n
        v[fr] = F(1)
        for r, c in enumerate(piv):
            v[c] = -M[r][fr]
        out.append(v)
    return out


# ---------- the model ----------
def outer(v):
    return [[a * b.conj() for b in v] for a in v]


def complete(povm, d):
    """povm = list of (positive rational weight, vector); sum w |v><v| = I ?"""
    S = [[num(0)] * d for _ in range(d)]
    for w, v in povm:
        if len(v) != d or F(w) <= 0:
            return False
        S = add(S, outer(v), 1, F(w))
    return zero(add(S, eye(d), 1, -1))


def amp(A, e, f):
    return sum((e[i].conj() * A[i][j] * f[j].conj() for i in range(len(A)) for j in range(len(A[0]))), num(0))


def reality(A, B, PA, PB):
    """Number of outcomes with Im(conj(C) D) != 0."""
    return sum(bool((amp(A, e, f).conj() * amp(B, e, f)).im()) for _, e in PA for _, f in PB)


def model_ok(A, B):
    return not tr(mm(dag(A), B)) and not zero(A) and not zero(B)


def reaches(A, B, PA, PB):
    return model_ok(A, B) and complete(PA, len(A)) and complete(PB, len(A[0])) and reality(A, B, PA, PB) == 0


def Lmap(A, B, X):
    """L(X) = (A^+ X B - B^+ X A)/(2i); condition: <f'|L(|e><e|)|f'> = 0 with f' = conj f."""
    Y = add(mm(dag(A), mm(X, B)), mm(dag(B), mm(X, A)), 1, -1)
    return [[x * g(0, F(-1, 2)) for x in r] for r in Y]


def hbasis(d):
    out = []
    for i in range(d):
        for j in range(i, d):
            X = [[num(0)] * d for _ in range(d)]
            X[i][j] = X[j][i] = num(1)
            out.append(X)
            if i < j:
                Y = [[num(0)] * d for _ in range(d)]
                Y[i][j], Y[j][i] = I_, -I_
                out.append(Y)
    return out


def coords(X):
    d = len(X)
    return [X[i][j].re() for i in range(d) for j in range(i, d)] + [X[i][j].im() for i in range(d) for j in range(i + 1, d)]


def Lrank(A, B):
    return rank([coords(Lmap(A, B, X)) for X in hbasis(len(A))])


def det3(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


# ---------- exact real roots of det(xA - B) for Gaussian-rational A, B ----------
def ptrim(p):
    while p and not p[-1]:
        p = p[:-1]
    return p


def pmod(a, b):
    a = list(a)
    while len(a) >= len(b):
        q = a[-1] / b[-1]
        s = len(a) - len(b)
        for i, y in enumerate(b):
            a[s + i] -= q * y
        a.pop()
    return ptrim(a)


def pgcd(a, b):
    a, b = ptrim(a), ptrim(b)
    while b:
        a, b = b, pmod(a, b) if len(a) >= len(b) else a
    return a


def real_roots(p):
    """Number of distinct real roots (Sturm)."""
    p = ptrim(p)
    if len(p) < 2:
        return 0
    seq = [p, ptrim([i * c for i, c in enumerate(p)][1:])]
    while len(seq[-1]) > 1:
        r = pmod(seq[-2], seq[-1])
        if not r:
            break
        seq.append([-x for x in r])

    def var(sg):
        s = [(1 if q[-1] > 0 else -1) * (sg if (len(q) - 1) % 2 else 1) for q in seq]
        return sum(x != y for x, y in zip(s, s[1:]))
    return var(-1) - var(1)


def singular_real_combination(A, B):
    """Is some real combination aA + bB singular?  Gaussian-rational 3x3 input."""
    if not det3(A):
        return True
    vals = [det3(add(A, B, x, -1)) for x in range(4)]
    assert not any(v.c[k] for v in vals for k in (1, 2, 3, 5, 6, 7))
    polys = []
    for part in (0, 4):
        y = [v.c[part] for v in vals]
        d1, d2, d3 = y[1] - y[0], y[2] - 2 * y[1] + y[0], y[3] - 3 * y[2] + 3 * y[1] - y[0]
        polys.append([y[0], d1 - d2 / 2 + d3 / 3, d2 / 2 - d3 / 2, d3 / 6])
    return real_roots(pgcd(*polys)) > 0


def marginals(A, B):
    d = len(A)
    MB = Lmap(A, B, eye(d))
    MA = [[x * g(0, F(-1, 2)) for x in r] for r in add(mm(B, dag(A)), mm(A, dag(B)), 1, -1)]
    return MA, MB


# ---------- Fisher information at a finite offset (floating point) ----------
def fisher(A, B, PA, PB, delta):
    a = [[complex(x) for x in r] for r in A]
    b = [[complex(x) for x in r] for r in B]
    na = math.sqrt(sum(abs(x) ** 2 for r in a for x in r))
    nb = math.sqrt(sum(abs(x) ** 2 for r in b for x in r))
    tot, c, s = 0.0, math.cos(delta), math.sin(delta)
    ea = [(math.sqrt(w), [complex(x).conjugate() for x in v]) for w, v in PA]
    fb = [(math.sqrt(w), [complex(x).conjugate() for x in v]) for w, v in PB]
    for w, e in ea:
        for u, f in fb:
            C = w * u * sum(e[i] * a[i][j] * f[j] for i in range(len(a)) for j in range(len(a[0]))) / na
            D = w * u * sum(e[i] * b[i][j] * f[j] for i in range(len(a)) for j in range(len(a[0]))) / nb
            p, dp = abs(c * C + s * D) ** 2, 2 * ((c * C + s * D).conjugate() * (c * D - s * C)).real
            if p > 1e-28:
                tot += dp * dp / p
    return tot


# ---------- JSON input ----------
def rd_real(x):
    if isinstance(x, dict):
        k = {"1": 0, "r2": 1, "r3": 2, "r6": 3}
        c = [F(0)] * 8
        for a, b in x.items():
            c[k[a]] = rd_q(b)
        return N(c)
    return num(rd_q(x))


def rd_q(x):
    if isinstance(x, bool) or not isinstance(x, (int, str)) or (isinstance(x, str) and any(ch in x for ch in ".eE")):
        raise ValueError("use integers or strings such as \"3/5\"; decimals are rejected")
    return F(x)


def rd(z):
    return rd_real(z[0]) + I_ * rd_real(z[1]) if isinstance(z, list) else rd_real(z)


def rd_state(o):
    A, B = ([[rd(z) for z in r] for r in o[k]] for k in "AB")
    if any(len(M) != 3 or any(len(r) != 3 for r in M) for M in (A, B)):
        raise ValueError("A and B must be 3x3")
    if not model_ok(A, B):
        raise ValueError("need A, B nonzero and Tr(A^+ B) = 0")
    return A, B


def check_lm(o):
    A, B = rd_state(o)
    PA, PB = ([(rd_q(x["w"]), [rd(z) for z in x["v"]]) for x in o[k]] for k in ("alice", "bob"))
    return reaches(A, B, PA, PB), len(PA), len(PB)


def classify(A, B):
    MA, MB = marginals(A, B)
    return dict(alice_marginal_zero=zero(MA), bob_marginal_zero=zero(MB),
                singular_real_combination=singular_real_combination(A, B), rank_L=Lrank(A, B))


# ---------- explicit data ----------
def zzj():
    """Example (27) of Zhou, Zou and Jiang, multiplied by 2."""
    A = mat([[R2, 0, 0], [0, 1, 0], [0, 0, 1]])
    B = mat([[I_ * R2, 0, 0], [0, -I_, 0], [0, 0, -I_]])
    PA = [(F(1, 3), [num(1), R2, num(0)]), (F(1, 6), [R2, num(-1), -I_ * R3]), (F(1, 6), [R2, num(-1), I_ * R3])]
    z = (1 + I_) * R2 * F(1, 2)      # exp(i pi/4)
    PB = [(F(1, 4), [z, num(1), num(1)]), (F(1, 4), [I_ * z, num(1), num(-1)]),
          (F(1, 4), [-z, num(1), num(1)]), (F(1, 4), [-I_ * z, num(1), num(-1)])]
    return A, B, PA, PB


def cayley(H):
    """(1+iH)(1-iH)^-1 for a Gaussian-rational Hermitian H."""
    n = len(H)
    P, Q = add(eye(n), H, 1, I_), add(eye(n), H, 1, -I_)
    M = [list(r) + e for r, e in zip(Q, eye(n))]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c])
        M[c], M[p] = M[p], M[c]
        iv = M[c][c].inv()
        M[c] = [x * iv for x in M[c]]
        for i in range(n):
            if i != c and M[i][c]:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return mm(P, [r[n:] for r in M])


def solve_B(A, PA, PB, coef):
    """Exact B from the linear conditions Im(conj(C) D) = 0 and Re Tr(A^+ B) = 0."""
    units = [(p, q, u) for u in (g(1), I_) for p in range(3) for q in range(3)]
    rows = [[(amp(A, e, f).conj() * e[p].conj() * u * f[q].conj()).im().c[0] for p, q, u in units] for _, e in PA for _, f in PB]
    rows.append([(A[p][q].conj() * u).re().c[0] for p, q, u in units])
    ns = nullspace_q(rows)
    if coef is None:
        return ns
    assert len(ns) == len(coef)
    v = [sum(c * n[k] for c, n in zip(coef, ns)) for k in range(18)]
    return [[g(v[3 * p + q], v[9 + 3 * p + q]) for q in range(3)] for p in range(3)]


def generic():
    """Generic state: L is invertible.  Alice uses 3 outcomes, Bob uses 4."""
    s, i6 = F(1, 6), lambda a, b: g(F(a, 6), F(b, 6))
    H = [[g(-4 * s), g(-s), g(-1), g(-s)], [g(-s), g(3 * s), i6(-1, -3), g(3 * s)],
         [g(-1), i6(-1, 3), g(-1), i6(1, 7)], [g(-s), g(3 * s), i6(1, -7), g(-4 * s)]]
    U = cayley(H)
    A = [[g(4, 5), g(2, -3), g(-1, -5)], [g(0, -6), g(-2, -3), g(3, -3)], [g(3, -6), g(2, 7), g(1, -3)]]
    PA = [(F(1), r) for r in eye(3)]
    PB = [(F(1), [x.conj() for x in U[k][:3]]) for k in range(4)]
    B = solve_B(A, PA, PB, [F(-7, 100), F(19, 100), F(-11, 50), F(-17, 100), F(-1, 50)])
    return A, B, PA, PB


STD = [(F(1), r) for r in eye(3)]
T, FAIL = [0], []


def check(name, ok):
    T[0] += 1
    print("[%s] %02d %s" % ("PASS" if ok else "FAIL", T[0], name))
    if not ok:
        FAIL.append(name)


def raises(f):
    try:
        f()
    except (ValueError, TypeError, KeyError):
        return True
    return False


def rint(rng, n=3):
    return [[g(rng.randint(-3, 3), rng.randint(-3, 3)) for _ in range(n)] for _ in range(n)]


def rstate(rng):
    while True:
        A, B = rint(rng), rint(rng)
        nrm = tr(mm(dag(A), A))
        if nrm:
            B = add(B, A, nrm, -tr(mm(dag(A), B)))
            if not zero(B):
                return A, B


def main():
    rng = random.Random(75)
    print("A. Criterion and finite form")
    ok = True
    for _ in range(20):
        A, B = rstate(rng)
        e, f = ([g(rng.randint(-3, 3), rng.randint(-3, 3)) for _ in range(3)] for _ in range(2))
        fb = [[x.conj()] for x in f]
        lhs = (amp(A, e, f).conj() * amp(B, e, f)).im()
        ok &= lhs == mm(dag(fb), mm(Lmap(A, B, outer(e)), fb))[0][0]
    check("Im(conj(C)D) = <f'|L(|e><e|)|f'> on 20 random exact cases", ok)
    ok = True
    for _ in range(10):
        A, B = rstate(rng)
        MA, MB = marginals(A, B)
        X = rint(rng)
        X = add(X, dag(X))
        ok &= not tr(MA) and not tr(MB) and tr(Lmap(A, B, X)) == tr(mm(X, MA))
    check("L(1) = M_B, Tr L(X) = Tr(X M_A), both marginals traceless (10 cases)", ok)
    ok = True
    for _ in range(10):
        A, B = rstate(rng)
        a, b, c, d = 2, 3, 1, 5
        X = add(rint(rng), eye(3))
        ok &= zero(add(Lmap(add(A, B, a, b), add(A, B, c, d), X), Lmap(A, B, X), 1, -(a * d - b * c)))
    check("real 2x2 mixing of (A,B) multiplies L by its determinant (10 cases)", ok)

    print("B. Two-qutrit example of Zhou, Zou and Jiang")
    A, B, PA, PB = zzj()
    check("states are orthogonal with equal norm", model_ok(A, B) and tr(mm(dag(A), A)) == tr(mm(dag(B), B)))
    check("Alice: 3 orthonormal outcomes; Bob: 4 outcomes; both complete", complete(PA, 3) and complete(PB, 3))
    check("all 12 conditions hold exactly: 3+4 outcomes reach the bound", reaches(A, B, PA, PB))
    zc = sum(not amp(A, e, f) and bool(amp(B, e, f)) for _, e in PA for _, f in PB)
    check("no outcome has C = 0 and D != 0, so the strict rule of [1] holds as well", zc == 0)
    check("rank L = 5, so this state is not generic", Lrank(A, B) == 5)
    MA, MB = marginals(A, B)
    check("both marginals are nonzero; no real combination is singular (K has eigenvalues i, -i, -i)",
          not zero(MA) and not zero(MB) and all(det3(add(A, B, x, 1)) for x in range(-5, 6)))
    # no-go for projective measurements: the exact steps used in sources.md
    ok = True
    for _ in range(10):
        e = [g(rng.randint(-3, 3), rng.randint(-3, 3)) for _ in range(3)]
        E = outer(e)
        u = [num(0), e[1], e[2]]
        ub = [[x.conj()] for x in u]
        target = add([[2 * E[0][0] if i == j == 0 else num(0) for j in range(3)] for i in range(3)],
                     outer([num(0), e[1], e[2]]), 1, -1)
        ok &= zero(add(Lmap(A, B, E), target, 1, -1))
    check("no-go step 1: L(|e><e|) = 2|e_1|^2 |1><1| - |u><u| with u = (e_2,e_3)", ok)
    h = F(1, 2)
    s3 = R3 * h
    tri = [(0, 1), (s3, -h), (-s3, -h)]
    check("no-go step 2: trine directions sum to zero and span a plane; three unit vectors on its normal cannot sum to zero",
          all(sum((num(t[k]) for t in tri), num(0)) == 0 for k in (0, 1)) and
          bool(num(tri[0][0]) * tri[1][1] - num(tri[0][1]) * tri[1][0]) and all(a + b + c for a in (1, -1) for b in (1, -1) for c in (1, -1)))

    print("C. Explicit generic state")
    A2, B2, PA2, PB2 = generic()
    check("state is valid; Alice 3 and Bob 4 outcomes are complete", model_ok(A2, B2) and complete(PA2, 3) and complete(PB2, 3))
    check("all 12 conditions hold exactly", reaches(A2, B2, PA2, PB2))
    c2 = classify(A2, B2)
    check("rank L = 9: generic, so k + l <= 9 applies (here 3 + 4)", c2["rank_L"] == 9)
    check("outside the solved classes: marginals nonzero, no singular real combination",
          not (c2["alice_marginal_zero"] or c2["bob_marginal_zero"] or c2["singular_real_combination"]))

    print("D. Fisher information at finite offset (floating point, quantum value 4)")
    x1 = [fisher(A, B, PA, PB, d) for d in (1e-2, 1e-4)]
    x2 = [fisher(A2, B2, PA2, PB2, d) for d in (1e-2, 1e-4)]
    x3 = fisher(A2, B2, STD, STD, 1e-4)
    print("     example B: %.6f -> %.6f; example C: %.6f -> %.6f; standard bases on C: %.6f" % (*x1, *x2, x3))
    check("both 3+4 measurements tend to 4", abs(x1[1] - 4) < 1e-6 and abs(x2[1] - 4) < 1e-6)
    check("standard product basis stays below 4 on example C", x3 < 3.9)

    print("E. Solved cases")
    z = (1 + I_) * R2 * F(1, 2)
    Aq, Bq = mat([[1, 0], [0, 1]]), mat([[0, z], [z, 0]])
    S2 = [(F(1), r) for r in eye(2)]
    check("two-qubit state of [1]: strict rule fails but the limit condition holds",
          reaches(Aq, Bq, S2, S2) and not amp(Aq, S2[0][1], S2[1][1]) and bool(amp(Bq, S2[0][1], S2[1][1])))
    check("its Fisher information at finite offset is 4", abs(fisher(Aq, Bq, S2, S2, 1e-3) - 4) < 1e-9)
    worst = 0.0
    for _ in range(300):
        worst = max(worst, two_qubit(rng))
    check("two-qubit construction works on 300 random states (worst error %.0e)" % worst, worst < 1e-10)
    K = [[num(0), g(2, 1), g(0, 3)], [g(1, -1), num(0), g(4)], [g(-2, 5), g(1), num(0)]]
    check("maximally entangled psi: standard bases work for a zero-diagonal K", reaches(eye(3), K, STD, STD))
    ok = True
    for _ in range(10):
        A, B = rint(rng), rint(rng)
        A[2] = [num(0)] * 3
        MA, _ = marginals(A, B)
        ok &= zero(Lmap(A, B, outer(eye(3)[2]))) and not MA[2][2]
    check("singular psi: L(|x><x|) = 0 and <x|M_A|x> = 0 for x in the left kernel (10 cases)", ok)
    X = rint(rng)
    Hh = add(X, dag(X))
    Bm = add(Hh, eye(3), 3, -tr(Hh))
    check("example with zero marginals is recognised", classify(eye(3), Bm)["bob_marginal_zero"] and classify(eye(3), Bm)["alice_marginal_zero"])
    check("singular real combination is recognised (K has a real eigenvalue)",
          singular_real_combination(eye(3), mat([[2, 1, I_], [0, g(-1, 1), 5], [0, 0, g(-1, -1)]])))
    check("complex-conjugate eigenvalues are not mistaken for a real one",
          not singular_real_combination(eye(3), mat([[g(0, 2), 0, 0], [0, g(0, -1), 0], [0, 0, g(0, -1)]])))

    print("F. Negative controls (each must be rejected)")
    A, B, PA, PB = zzj()
    check("standard product basis on example B", not reaches(A, B, STD, STD))
    check("Alice basis of example B used by both sides", not reaches(A, B, PA, PA))
    check("one Bob outcome removed", not reaches(A, B, PA, PB[:3]))
    check("one Bob weight changed", not reaches(A, B, PA, [(F(1, 5), PB[0][1])] + PB[1:]))
    check("negative weight", not complete([(F(-1), eye(3)[0]), (F(2), eye(3)[0])] + STD[1:], 3))
    check("phi replaced by i*phi in example C", not reaches(A2, [[I_ * x for x in r] for r in B2], PA2, PB2))
    Bx = [list(r) for r in B2]
    Bx[0][0] = Bx[0][0] + F(1, 10 ** 12)
    check("example C with one entry shifted by 1e-12", reality(A2, Bx, PA2, PB2) > 0 and not reaches(A2, Bx, PA2, PB2))
    check("measurement of example B used on state C", not reaches(A2, B2, PA, PB))
    check("non-orthogonal pair", not reaches(eye(3), eye(3), STD, STD))
    js = dict(A=[["1", "0", "0"], ["0", "1", "0"], ["0", "0", "1"]], B=[["0", ["2", "1"], "0"], ["1", "0", "0"], ["0", "0", "0"]],
              alice=[dict(w="1", v=v) for v in (["1", "0", "0"], ["0", "1", "0"], ["0", "0", "1"])])
    js["bob"] = js["alice"]
    check("JSON format: a valid file is accepted", check_lm(json.loads(json.dumps(js)))[0])
    bad = json.loads(json.dumps(js))
    bad["bob"][0]["v"] = ["1.0", "0", "0"]
    check("JSON format: decimals are rejected", raises(lambda: check_lm(bad)))
    bad2 = json.loads(json.dumps(js))
    bad2["B"][2][2] = "1"
    check("JSON format: non-orthogonal state is rejected", raises(lambda: check_lm(bad2)))

    print("\n%d checks, %d failed" % (T[0], len(FAIL)))
    print("The question for all two-qutrit states is NOT decided by this program.")
    return 1 if FAIL else 0


def two_qubit(rng):
    """Floating-point check of the two-qubit construction; returns the largest |Im(conj(C) D)|."""
    A, B = ([[complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(2)] for _ in range(2)] for _ in range(2))
    n = sum(abs(x) ** 2 for r in A for x in r)
    ov = sum(A[i][j].conjugate() * B[i][j] for i in range(2) for j in range(2))
    B = [[B[i][j] - A[i][j] * ov / n for j in range(2)] for i in range(2)]
    P = [[[1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]

    def t(a, b):
        # Im <psi| s_a (x) s_b |phi>
        s = 0
        for i in range(2):
            for k in range(2):
                for j in range(2):
                    for m in range(2):
                        s += A[i][j].conjugate() * P[a][i][k] * P[b][j][m] * B[k][m]
        return s.imag

    def cross(x, y):
        return [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]]

    def unit(x):
        r = math.sqrt(sum(c * c for c in x))
        return [c / r for c in x]
    a = unit(cross([t(k, 0) for k in (1, 2, 3)], [1, .3, -.2]))
    w = [sum(a[k] * t(k + 1, m) for k in range(3)) for m in (1, 2, 3)]
    b = unit(cross([t(0, m) for m in (1, 2, 3)], w))

    def vec(r, s):
        x, y, zz = (s * c for c in r)
        v = [1 + zz, complex(x, y)] if zz > -.9 else [complex(x, -y), 1 - zz]
        q = math.sqrt(sum(abs(c) ** 2 for c in v))
        return [c / q for c in v]
    worst = 0.0
    for s in (1, -1):
        for u in (1, -1):
            e, f = vec(a, s), vec(b, u)
            C, D = (sum(e[i].conjugate() * M[i][j] * f[j].conjugate() for i in range(2) for j in range(2)) for M in (A, B))
            worst = max(worst, abs((C.conjugate() * D).imag))
    return worst


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] in ("--lm", "--state"):
        with open(sys.argv[2]) as fh:
            data = json.load(fh)
        try:
            if sys.argv[1] == "--lm":
                good, k, l = check_lm(data)
                print("ACCEPT" if good else "REJECT", "local measurement with %d + %d outcomes" % (k, l))
                sys.exit(0 if good else 1)
            res = classify(*rd_state(data))
            print(json.dumps(res, indent=1))
            solved = any(v for k, v in res.items() if k != "rank_L")
            print("SOLVED CLASS: not a counterexample" if solved else "not covered by the solved classes tested here")
            sys.exit(0)
        except (ValueError, TypeError, KeyError, AssertionError) as err:
            print("REJECT invalid input:", err)
            sys.exit(2)
    if len(sys.argv) != 1:
        print(__doc__)
        sys.exit(2)
    sys.exit(main())
