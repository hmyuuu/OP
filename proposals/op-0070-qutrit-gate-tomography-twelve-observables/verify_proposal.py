#!/usr/bin/env python3
"""Checks for: Can twelve expectation values identify every qutrit gate?

Python 3 standard library only.

  python3 -I verify_proposal.py                    default checks
  python3 -I verify_proposal.py --ambiguous FILE   exact check of an ambiguous pair of gates
  python3 -I verify_proposal.py --search FILE      numerical search for an ambiguous pair

An observable is a list of 64 rationals c[a][b] (row by row, a = output, b = input).
Its expectation value for the gate U is  sum c[a][b] Tr(L_a U L_b U^dagger),
with L_1..L_7 the Gell-Mann matrices and L_8 = diag(1,1,-2).

Parts 1 to 4 use exact rational arithmetic. Part 5 is numerical and is not a proof.
"""
import json
import math
import random
import sys
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("run without -O")


# ---------------------------------------------------------------- exact complex numbers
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
        return self.r ** 2 + self.i ** 2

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
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), C()) for j in range(len(B[0]))]
            for i in range(len(A))]


def add(A, B, s=1):
    return [[x + y * s for x, y in zip(p, q)] for p, q in zip(A, B)]


def scale(A, z):
    return [[x * z for x in r] for r in A]


def dag(A):
    return [[A[i][j].conj() for i in range(len(A))] for j in range(len(A[0]))]


def trace(A):
    return sum((A[i][i] for i in range(len(A))), C())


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
            if f:
                M[k] = [x - f * y for x, y in zip(M[k], M[rk])]
        rk += 1
        if rk == len(M):
            break
    return rk


def is_unitary(U):
    return mul(U, dag(U)) == eye(len(U))


def same_gate(U, V):
    """True if U and V differ only by a global phase."""
    return trace(mul(dag(U), V)).abs2() == len(U) ** 2


def cayley(n, rng, m=3):
    """exact rational unitary (I - iH)(I + iH)^-1"""
    H = [[C()] * n for _ in range(n)]
    for i in range(n):
        H[i][i] = C(F(rng.randint(-m, m), rng.randint(1, 3)))
        for j in range(i + 1, n):
            z = C(F(rng.randint(-m, m), rng.randint(1, 3)), F(rng.randint(-m, m), rng.randint(1, 3)))
            H[i][j], H[j][i] = z, z.conj()
    iH = scale(H, I1)
    return mul(add(eye(n), iH, -1), inverse(add(eye(n), iH)))


def su2(rng):
    """exact rational SU(2) matrix from a rational point of the 3-sphere"""
    x = [F(rng.randint(-4, 4), rng.randint(1, 3)) for _ in range(3)]
    n = sum(t * t for t in x)
    q = [2 * t / (1 + n) for t in x] + [(1 - n) / (1 + n)]
    a, b = C(q[0], q[1]), C(q[2], q[3])
    return [[a, -b.conj()], [b, a.conj()]]


# ---------------------------------------------------------------- observables
def unit(i, j, n=3):
    return mat([[int((r, c) == (i - 1, j - 1)) for c in range(n)] for r in range(n)])


def lc(*terms):
    out = scale(terms[0][1], terms[0][0])
    for z, M in terms[1:]:
        out = add(out, scale(M, z))
    return out


def gell_mann():
    L = []
    for i, j in ((1, 2), (1, 3), (2, 3)):
        L.append(lc((1, unit(i, j)), (1, unit(j, i))))
        L.append(lc((-I1, unit(i, j)), (I1, unit(j, i))))
    d = [mat([[1, 0, 0], [0, -1, 0], [0, 0, 0]]), mat([[1, 0, 0], [0, 1, 0], [0, 0, -2]])]
    return [L[0], L[1], d[0], L[2], L[3], L[4], L[5], d[1]]


LAM = gell_mann()
NORM = [2] * 7 + [6]
PAULI = [mat([[0, 1], [1, 0]]), [[C(), -I1], [I1, C()]], mat([[1, 0], [0, -1]])]


def transfer(U, basis=LAM):
    """T[a][b] = Tr(L_a U L_b U^dagger), exact"""
    W = [mul(mul(U, B), dag(U)) for B in basis]
    out = []
    for A in basis:
        row = []
        for w in W:
            z = sum((A[i][k] * w[k][i] for i in range(len(A)) for k in range(len(A))), C())
            assert z.i == 0
            row.append(z.r)
        out.append(row)
    return out


def values(S, U):
    t = [x for r in transfer(U) for x in r]
    return [sum(c * x for c, x in zip(o, t) if c) for o in S]


def coeffs(L, R):
    """observable for Re Tr(L U R U^dagger); L is traceless"""
    assert trace(L) == 0
    l = [trace(mul(L, M)) * F(1, n) for M, n in zip(LAM, NORM)]
    r = [trace(mul(R, M)) * F(1, n) for M, n in zip(LAM, NORM)]
    return [(x * y).r for x in l for y in r]


AL, BE = 2, 1
B1 = lc((AL, unit(1, 3)), (BE, unit(3, 2)))
B2 = lc((AL, unit(2, 3)), (-BE, unit(3, 1)))
GAMMA = [[C(1), C(0)], [C(0), C(1, 1)]]


def cmat(g):
    return lc((g[0], unit(1, 3)), (g[1], unit(2, 3)), (g[0].conj(), unit(3, 1)), (g[1].conj(), unit(3, 2)))


def set14(gammas=GAMMA):
    S = []
    for B in (B1, B2):
        for s in (1, 2):
            S.append(coeffs(unit(3, s), B))
            S.append(coeffs(scale(unit(3, s), -I1), B))
    for g in gammas:
        for a in (0, 1, 2):
            S.append(coeffs(LAM[a], cmat(g)))
    return S


# thirteen observables, numerical candidate (integer coefficients)
T_C = [0, -4, -1, -1, -4, 1, -5, 2]
T_D = [[5, 2, -1, -3, 5, -2, 3, 4], [0, 1, 2, 5, 4, 5, 2, 0]]
T_W = [[[-1, 0, 5, -4, -2, -4, 0, 0], [0, -2, 1, 0, 0, 2, -1, -2],
        [3, -2, -5, -4, -4, -4, -1, 1], [-2, 3, 0, 0, -4, -2, -4, -2]],
       [[-2, -3, 0, 2, 0, 1, -5, 0], [1, -4, -2, 1, -5, 3, -1, 0],
        [0, -4, 1, 1, -3, 0, -1, 1], [3, 3, 1, -1, 4, 1, 0, 0]]]


def left_action():
    """integer 4x4 matrices of ad(L_1), ad(L_2), ad(L_3) on span(L_4..L_7)"""
    out = []
    for a in (0, 1, 2):
        M = []
        for p in range(3, 7):
            row = []
            for q in range(3, 7):
                X = add(mul(LAM[a], LAM[q]), mul(LAM[q], LAM[a]), -1)
                z = trace(mul(LAM[p], X)) * F(1, 2)          # i [L_a, L_q] component
                row.append((z * I1).r)
            M.append(row)
        out.append(M)
    return out


def set13():
    S = []
    for a in (0, 1, 2):
        o = [F(0)] * 64
        o[8 * a:8 * a + 8] = map(F, T_C)
        S.append(o)
    for d in T_D:
        o = [F(0)] * 64
        o[56:64] = map(F, d)
        S.append(o)
    Q = [[[F(int(i == j)) for j in range(4)] for i in range(4)]] + left_action()
    for w in T_W:
        for q in Q:
            o = [F(0)] * 64
            for i in range(4):
                for b in range(8):
                    o[8 * (3 + i) + b] = sum(q[i][k] * w[k][b] for k in range(4))
            S.append(o)
    return S


# ---------------------------------------------------------------- reporting
COUNT = 0


def ok(cond, text):
    global COUNT
    if not cond:
        print("FAIL  " + text)
        raise SystemExit(1)
    COUNT += 1
    print("ok    " + text)


# ---------------------------------------------------------------- part 1: known counts
def part1():
    print("Part 1. Published counts, d = 2 and d = 3")
    gj = lambda d: 6 if d == 2 else 4 * d * d - 2 * d - 4
    kvw = lambda d: d * d + 4 * d - 6
    ok((gj(2), kvw(2)) == (6, 6), "d = 2: published 6 and 6")
    ok((gj(3), 2 * 9 - 1, kvw(3)) == (26, 17, 15), "d = 3: published 26 (explicit), 17 (generic), 15 (explicit)")
    ok(3 * 3 + 3 == 12, "d = 3: d^2 + d = 12 outcomes for almost every gate")


# ---------------------------------------------------------------- part 2: qubit
def qubit_functionals(lam):
    e = lambda *t: [F(dict(t).get(k, 0)) for k in range(9)]
    # index 3*row + column of the rotation matrix; X, Y, Z = 0, 1, 2
    return [e((2, 1)), e((5, 1)), e((7, 1)), e((0, 1), (4, -lam)), e((3, 1), (1, lam))]


def part2(rng):
    print("Part 2. Five observables identify every qubit gate (exact)")
    S = qubit_functionals(2)
    ok(rank(S) == 5, "XZ, YZ, ZY, XX-2YY, YX+2XY are independent")

    def X(a, b, d, e):
        return [[2 * a, -b, 0], [2 * b, a, 0], [d, 0, e]]
    flat = lambda M: [x for r in M for x in r]
    basis = [flat(X(*[int(i == j) for j in range(4)])) for i in range(4)]
    ok(rank(basis) == 4 and all(sum(p * q for p, q in zip(s, k)) == 0 for s in S for k in basis),
       "unseen differences are X(a,b,d,e) = [[2a,-b,0],[2b,a,0],[d,0,e]]")
    good = True
    for a in range(-2, 3):
        for b in range(-2, 3):
            for d in range(-2, 3):
                for e in range(-2, 3):
                    M = X(a, b, d, e)
                    det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                           - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                           + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
                    G = [[sum(M[k][i] * M[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
                    good &= det == 2 * e * (a * a + b * b)
                    if e == 0:
                        good &= G == [[4 * (a * a + b * b) + d * d, 0, 0], [0, a * a + b * b, 0], [0, 0, 0]]
    ok(good, "det X = 2e(a^2+b^2); for e = 0, X^T X = diag(4(a^2+b^2)+d^2, a^2+b^2, 0)")
    good = True
    for _ in range(25):
        R, Q = ([[x / 2 for x in r] for r in transfer(su2(rng), PAULI)] for _ in range(2))
        D = [[x - y for x, y in zip(p, q)] for p, q in zip(R, Q)]
        G = [[sum(D[k][i] * D[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        t = sum(G[i][i] for i in range(3))
        G2 = [[sum(G[i][k] * G[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        good &= all(2 * G2[i][j] == t * G[i][j] for i in range(3) for j in range(3))
        good &= any(sum(s * x for s, x in zip(f, flat(D))) != 0 for f in S) or t == 0
    ok(good, "25 exact pairs: singular values of R - R' are (s, s, 0), and the five values differ")
    P, Q = [1, 0, 0, 0, 1, 0, 0, 0, 1], [-1, 0, 0, 0, -1, 0, 0, 0, 1]
    dot = lambda f, x: sum(p * q for p, q in zip(f, x))
    ok(all(dot(f, P) == dot(f, Q) for f in qubit_functionals(1)) and any(dot(f, P) != dot(f, Q) for f in S),
       "negative control: XX-YY, YX+XY instead confuses the gates I and Z")


# ---------------------------------------------------------------- part 3: fourteen observables
def circle(t):
    t = F(t)
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def normal_form(c, s):
    return mat([[-c, 0, s], [0, 1, 0], [s, 0, c]])


def doublet(U):
    """2x2 matrix v; column 1 is 2 U_s1 U_33* + U_s3 U_32*, column 2 is 2 U_s2 U_33* - U_s3 U_31*"""
    return [[U[s][0] * U[2][2].conj() * AL + U[s][2] * U[2][1].conj() * BE,
             U[s][1] * U[2][2].conj() * AL - U[s][2] * U[2][0].conj() * BE] for s in (0, 1)]


def triplet(U, g):
    """traceless part of the upper-left 2x2 block of U C(g) U^dagger"""
    M = mul(mul(U, cmat(g)), dag(U))
    t = (M[0][0] + M[1][1]) * F(1, 2)
    return [[M[0][0] - t, M[0][1]], [M[1][0], M[1][1] - t]]


def blocks(g, z, h, U):
    G = [[g[0][0], g[0][1], C()], [g[1][0], g[1][1], C()], [C(), C(), z]]
    H = [[h[0][0], h[0][1], C()], [h[1][0], h[1][1], C()], [C(), C(), C(1)]]
    return mul(mul(G, U), H)


def pauli_xz(p, q, n):
    """p + i q (n_x sigma_x + n_z sigma_z)"""
    return [[C(p, q * n[1]), C(0, q * n[0])], [C(0, q * n[0]), C(p, -q * n[1])]]


def part3(rng):
    print("Part 3. Fourteen observables identify every qutrit gate (exact steps of the proof)")
    S = set14()
    ok(len(S) == 14 and rank(S) == 14, "the fourteen observables are independent")
    good = True
    for _ in range(6):
        U = cayley(3, rng)
        v = doublet(U)
        want = [x for j in (0, 1) for s in (0, 1) for x in (v[s][j].r, v[s][j].i)]
        for g in GAMMA:
            t = triplet(U, g)
            want += [2 * t[0][1].r, -2 * t[0][1].i, 2 * t[0][0].r]
        good &= is_unitary(U) and values(S, U) == want
    ok(good, "their values are the matrix v and the two triplets t(gamma_1), t(gamma_2)")

    good = True
    for _ in range(12):
        c, s = circle(F(rng.randint(1, 9), 10))
        g, h = cayley(2, rng), su2(rng)
        z = C(*circle(F(rng.randint(-9, 9), 7)))
        Uc = normal_form(c, s)
        U = blocks(g, z, h, Uc)
        good &= doublet(U) == scale(mul(mul(g, doublet(Uc)), h), z.conj())
        d = [C(rng.randint(-3, 3), rng.randint(-3, 3)) for _ in range(2)]
        hd = [r[0] for r in mul(h, [[d[0]], [d[1]]])]
        good &= triplet(U, d) == mul(mul(g, triplet(Uc, hd)), dag(g))
        good &= sum(x.abs2() for r in doublet(U) for x in r) == 5 * c ** 4 + 2 * c ** 2 + 1
    ok(good, "normal form: v -> phase g v h, t(gamma) -> g t(h gamma) g^dagger, |v|^2 = 5c^4+2c^2+1")

    good = rk = nul = True
    pts = [F(k, 42) for k in range(1, 42)]
    for t in pts:                      # enough points for polynomial identities of degree 8 in t
        c, s = circle(t)
        v = doublet(normal_form(c, s))
        good &= v == mat([[-AL * c * c, -BE * s * s], [0, AL * c]])
        A, B = AL ** 2 * c * c + BE ** 2 * s * s, BE ** 2 * s * s - AL ** 2 * c * c
        n, m = (2 * AL * BE * c * c, -A), (-2 * AL * BE * c, B)
        for M, w in ((mul(dag(v), v), n), (mul(v, dag(v)), m)):
            good &= M[0][1] == s * s * w[0] / 2 and (M[0][0] - M[1][1]) == s * s * w[1]
        N2 = n[0] ** 2 + n[1] ** 2
        good &= N2 == m[0] ** 2 + m[1] ** 2 and n[0] != 0
    ok(good, "axes of v^dagger v and v v^dagger are n and m, with equal length, for 0 < c < 1")
    good = True
    for t in pts[::5]:
        c, s = circle(t)
        Uc = normal_form(c, s)
        v = doublet(Uc)
        A, B = AL ** 2 * c * c + BE ** 2 * s * s, BE ** 2 * s * s - AL ** 2 * c * c
        n, m = (2 * AL * BE * c * c, -A), (-2 * AL * BE * c, B)
        N2 = n[0] ** 2 + n[1] ** 2
        for k in (F(1, 3), 1, 2, F(7, 2), 6, 11):
            p, q, r = N2 - k * k, 2 * k, N2 + k * k          # p^2 + q^2 N2 = r^2
            L = scale(pauli_xz(p, q, n), F(1) / r)
            K = scale(pauli_xz(p, -q, m), F(1) / r)
            good &= is_unitary(L) and is_unitary(K) and mul(mul(K, v), L) == v
            rows = []
            for d in ([C(1), C()], [I1, C()], [C(), C(1)], [C(), I1]):
                Ld = [x[0] for x in mul(L, [[d[0]], [d[1]]])]
                D = add(mul(mul(K, triplet(Uc, Ld)), dag(K)), triplet(Uc, d), -1)
                rows.append([D[0][1].r, D[0][1].i, D[0][0].r])
            rk &= rank(rows) >= 2
            nul &= rank([x[:2] for x in rows]) == 2
    ok(good, "residual circle: K v L = v for the rotations about m and n")
    ok(rk and nul, "the condition on t has rank at least 2 on the circle (48 exact points)")
    z = GAMMA[0][0] * GAMMA[1][1] - GAMMA[0][1] * GAMMA[1][0]
    ok((z * z).r == 0 and (z * z).i == 2, "det(gamma_1, gamma_2)^2 = 2i is not real, so no plane h Gamma is blind")

    good = True
    for _ in range(40):
        U, V = cayley(3, rng, 2), cayley(3, rng, 2)
        good &= same_gate(U, V) or values(S, U) != values(S, V)
    ok(good, "40 exact random pairs of gates are told apart")
    U0 = normal_form(0, 1)
    V0 = mul(mat([[1, 0, 0], [0, -1, 0], [0, 0, 1]]), U0)
    one = set14(GAMMA[:1])
    ok(not same_gate(U0, V0) and values(one, U0) == values(one, V0) and values(S, U0) != values(S, V0),
       "negative control: without gamma_2 the eleven others confuse two explicit gates")


# ---------------------------------------------------------------- part 4: file format checks
def frac_matrix(M):
    return [[C(F(str(x[0])), F(str(x[1]))) for x in r] for r in M]


def check_ambiguous(S, U, V):
    if len(S) != 12 or any(len(o) != 64 for o in S):
        return "need twelve observables with 64 coefficients"
    if not (is_unitary(U) and is_unitary(V)):
        return "gates must be exactly unitary"
    if same_gate(U, V):
        return "the two gates are the same up to phase"
    if values(S, U) != values(S, V):
        return "the values differ"
    return "AMBIGUOUS"


def part4():
    print("Part 4. Exact check of a proposed ambiguous pair")
    U0 = normal_form(0, 1)
    V0 = mul(mat([[1, 0, 0], [0, -1, 0], [0, 0, 1]]), U0)
    twelve = set14(GAMMA[:1]) + [coeffs(LAM[7], LAM[7])]
    ok(check_ambiguous(twelve, U0, V0) == "AMBIGUOUS", "a bad set of twelve and its explicit pair are accepted")
    ok(check_ambiguous(set14()[:11] + set14()[12:13], U0, V0) == "the values differ",
       "negative control: a pair that the set separates is rejected")
    ok(check_ambiguous(twelve, U0, scale(U0, I1)).startswith("the two gates are the same"),
       "negative control: a pair that differs by a phase is rejected")


# ---------------------------------------------------------------- part 5: numerical search
def fl_setup():
    G = [[[complex(x.r, x.i) / math.sqrt(n) for x in r] for r in M] for M, n in zip(LAM, NORM)]
    m3 = lambda A, B: [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    ad = []
    for c in range(8):
        M = [[0.0] * 8 for _ in range(8)]
        for b in range(8):
            X, Y = m3(G[c], G[b]), m3(G[b], G[c])
            for a in range(8):
                M[a][b] = (1j * sum(G[a][i][k] * (X[k][i] - Y[k][i]) for i in range(3) for k in range(3))).real
        ad.append(M)
    return G, ad


def expm8(ad, x):
    """rotation exp(sum x_c ad_c) by scaling and squaring"""
    M = [[sum(x[c] * ad[c][i][j] for c in range(8)) / 64 for j in range(8)] for i in range(8)]
    E = [[float(i == j) for j in range(8)] for i in range(8)]
    P = [r[:] for r in E]
    for k in range(1, 9):
        P = [[sum(P[i][l] * M[l][j] for l in range(8)) / k for j in range(8)] for i in range(8)]
        E = [[p + q for p, q in zip(r, t)] for r, t in zip(E, P)]
    for _ in range(6):
        E = [[sum(E[i][l] * E[l][j] for l in range(8)) for j in range(8)] for i in range(8)]
    return E


def solve_linear(A, b):
    n = len(b)
    M = [r[:] + [y] for r, y in zip(A, b)]
    for i in range(n):
        p = max(range(i, n), key=lambda k: abs(M[k][i]))
        M[i], M[p] = M[p], M[i]
        for k in range(i + 1, n):
            f = M[k][i] / M[i][i]
            if f:
                M[k] = [x - f * y for x, y in zip(M[k], M[i])]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))) / M[i][i]
    return x


def orthonormal(S):
    """rescale to the orthonormal basis and orthonormalise the observables"""
    out = []
    for o in S:
        v = [float(o[8 * a + b]) * math.sqrt(NORM[a] * NORM[b]) for a in range(8) for b in range(8)]
        for _ in range(2):
            for w in out:
                t = sum(p * q for p, q in zip(v, w))
                v = [p - t * q for p, q in zip(v, w)]
        n = math.sqrt(sum(p * p for p in v))
        out.append([p / n for p in v])
    return out


def search(S, starts, rng, iters=45):
    """smallest found value of |A(R-R')|/|R-R'| over pairs of gates, |R-R'| > 0.001"""
    A = orthonormal(S)
    _, ad = fl_setup()
    sparse = [[[(k, ad[c][a][k]) for k in range(8) if abs(ad[c][a][k]) > 1e-12] for a in range(8)] for c in range(8)]
    # J[o][c] is linear in R: sum_ab A_ab ad_c[a][k] R[k][b]
    TA = []
    for o in A:
        row = []
        for c in range(8):
            W = [0.0] * 64
            for a in range(8):
                for k, y in sparse[c][a]:
                    for b in range(8):
                        W[8 * k + b] += y * o[8 * a + b]
            row.append(W)
        TA.append(row)
    dot = lambda p, q: sum(map(lambda x, y: x * y, p, q))

    def state(R, Q):
        X = [x - y for x, y in zip(R, Q)]
        n = math.sqrt(dot(X, X))
        if n < 1e-3:
            return None
        r = [dot(o, X) / n for o in A]
        return X, n, r, dot(r, r)

    def move(x, R):
        E = expm8(ad, x)
        cols = [R[b::8] for b in range(8)]
        return [dot(E[i], cols[b]) for i in range(8) for b in range(8)]
    zero = [float(i == j) for i in range(8) for j in range(8)]
    best = 9.0
    for _ in range(starts):
        R = move([rng.gauss(0, 2) for _ in range(8)], zero)
        Q = move([rng.gauss(0, 2) for _ in range(8)], zero)
        st, lam = state(R, Q), 1e-2
        for _ in range(iters):
            X, n, r, c = st
            if c < 1e-24:
                break
            cols = [R[b::8] for b in range(8)], [Q[b::8] for b in range(8)]
            grad = []
            for sg, Y in ((1, cols[0]), (-1, cols[1])):
                for g in range(8):
                    grad.append(sg * sum(X[8 * a + b] * y * Y[b][k] for a in range(8)
                                         for k, y in sparse[g][a] for b in range(8)) / n)
            J = [[dot(t, R) - r[o] * grad[g] for g, t in enumerate(TA[o])]
                 + [-dot(t, Q) - r[o] * grad[8 + g] for g, t in enumerate(TA[o])] for o in range(len(A))]
            JT = list(zip(*J))
            H = [[dot(p, q) for q in JT] for p in JT]
            for i in range(16):
                H[i][i] += lam
            x = solve_linear(H, [-dot(p, r) for p in JT])
            x = [n * y for y in x]
            size = math.sqrt(dot(x, x))
            if size > 0.7 * n:
                x = [y * 0.7 * n / size for y in x]
            R2, Q2 = move(x[:8], R), move(x[8:], Q)
            new = state(R2, Q2)
            if new and new[3] < c:
                gain = c - new[3]
                R, Q, st, lam = R2, Q2, new, max(lam * 0.3, 1e-9)
                if gain < 1e-10 * c:
                    break
            else:
                lam = lam * 5
                if lam > 1e6:
                    break
        best = min(best, math.sqrt(st[3]))
    return best


def part5():
    print("Part 5. Thirteen observables, numerical (not a proof)")
    S = set13()
    ok(len(S) == 13 and rank(S) == 13 and all(x.denominator == 1 for o in S for x in o),
       "the thirteen integer observables are independent")
    rng = random.Random(2)
    b = search(S, 14, rng)
    ok(b > 0.07, "14 starts find no ambiguous pair; smallest normalised difference is above 0.07")
    b = search(S[:12], 3, rng)
    ok(b < 1e-9, "negative control: the first twelve of them have an ambiguous pair (residual below 1e-9)")


def load(name):
    with open(name) as f:
        D = json.load(f)
    return D, [[F(str(x)) for x in o] for o in D["observables"]]


def main(argv):
    if argv[:1] == ["--ambiguous"] and len(argv) == 2:
        D, S = load(argv[1])
        res = check_ambiguous(S, frac_matrix(D["U"]), frac_matrix(D["V"]))
        print(res)
        return 0 if res == "AMBIGUOUS" else 1
    if argv[:1] == ["--search"] and len(argv) == 2:
        _, S = load(argv[1])
        if any(len(o) != 64 for o in S) or rank(S) != len(S):
            print("need independent observables with 64 coefficients each")
            return 1
        print("smallest normalised difference found in 60 starts: %.3e (numerical, not a proof)"
              % search(S, 60, random.Random(1)))
        return 0
    if argv:
        print(__doc__)
        return 2
    rng = random.Random(20261229)
    part1()
    part2(rng)
    part3(rng)
    part4()
    part5()
    print("%d checks" % COUNT)
    print("Scope: 5 (qubit) and 14 (qutrit) are proved in sources.md; the exact steps are checked here.")
    print("Scope: 13 is numerical. The case of twelve observables is open and is not decided here.")
    print("RESULT: ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
