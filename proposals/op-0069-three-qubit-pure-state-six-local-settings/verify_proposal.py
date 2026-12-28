#!/usr/bin/env python3
"""Exact checks for OP-0069: local measurement settings that identify every pure state.

Standard library only. No floating-point number decides any check.

  python3 -I verify_proposal.py                       run all checks
  python3 -I verify_proposal.py --ambiguous FILE      check one ambiguous pair for given settings
  python3 -I verify_proposal.py --certificate FILE    check a sum-of-squares proof for given settings

A setting on n qubits is a list of n integer 3-vectors (measurement axes, any length).
Two pure states with equal data have a difference Q = |f><f| - |g><g|. Q is nonzero, traceless,
Hermitian, of rank 2, and Tr[Q (a_J.sigma)] = 0 for every setting and every nonempty subset J.
Conversely, each nonzero traceless Hermitian Q of rank 2 with these zeros is such a difference,
up to a positive factor. The functions below use this criterion.
"""
import base64
import itertools
import json
import sys
import zlib
from fractions import Fraction as Fr
from math import lcm
from operator import mul

PASSED = FAILED = 0


def check(name, ok):
    global PASSED, FAILED
    PASSED += bool(ok)
    FAILED += not ok
    print(("PASS  " if ok else "FAIL  ") + name)


# ---------- exact complex matrices: entry = (re, im) ----------
def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def mm(A, B):
    n, m = len(A), len(B[0])
    out = []
    for r in A:
        nz = [(k, x) for k, x in enumerate(r) if x[0] or x[1]]
        row = []
        for j in range(m):
            re = im = 0
            for k, x in nz:
                y = B[k][j]
                re += x[0] * y[0] - x[1] * y[1]
                im += x[0] * y[1] + x[1] * y[0]
            row.append((re, im))
        out.append(row)
    return out


def madd(A, B, s=1):
    return [[(x[0] + s * y[0], x[1] + s * y[1]) for x, y in zip(r, q)] for r, q in zip(A, B)]


def scal(c, A):
    return [[(c * x[0], c * x[1]) for x in r] for r in A]


def kron(A, B):
    return [[cmul(x, y) for x in r for y in q] for r in A for q in B]


def trprod(A, B):
    """Tr(AB) for Hermitian A, B: a real number."""
    return sum(x[0] * B[j][i][0] - x[1] * B[j][i][1]
               for i, r in enumerate(A) for j, x in enumerate(r) if x[0] or x[1])


def trace(A):
    return sum(A[i][i][0] for i in range(len(A)))


def hermitian(A):
    n = len(A)
    return all(A[i][j][0] == A[j][i][0] and A[i][j][1] == -A[j][i][1] for i in range(n) for j in range(n))


def crank(A):
    """Exact rank over Q(i)."""
    M = [[(Fr(x[0]), Fr(x[1])) for x in r] for r in A]
    rk = 0
    for c in range(len(M[0]) if M else 0):
        p = next((i for i in range(rk, len(M)) if M[i][c] != (0, 0)), None)
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        a, b = M[rk][c]
        inv = (a / (a * a + b * b), -b / (a * a + b * b))
        for i in range(rk + 1, len(M)):
            if M[i][c] != (0, 0):
                f = cmul(M[i][c], inv)
                M[i] = [(x[0] - (t := cmul(f, y))[0], x[1] - t[1]) for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk


def rrank(rows):
    return crank([[(x, 0) for x in r] for r in rows])


SIG = [[[(1, 0), (0, 0)], [(0, 0), (1, 0)]], [[(0, 0), (1, 0)], [(1, 0), (0, 0)]],
       [[(0, 0), (0, -1)], [(0, 1), (0, 0)]], [[(1, 0), (0, 0)], [(0, 0), (-1, 0)]]]
AX = {"X": (1, 0, 0), "Y": (0, 1, 0), "Z": (0, 0, 1)}


def pauli_op(p):
    M = [[(1, 0)]]
    for k in p:
        M = kron(M, SIG[k])
    return M


def paulis(n):
    return [p for p in itertools.product(range(4), repeat=n) if any(p)]


def word(w):
    return [AX[c] for c in w]


def data_rows(settings, n):
    """Pauli coefficients of a_J.sigma for every setting and every nonempty J."""
    P = paulis(n)
    rows = []
    for s in settings:
        for J in range(1, 2 ** n):
            r = []
            for p in P:
                v = 1
                for q in range(n):
                    if J >> q & 1:
                        v = v * s[q][p[q] - 1] if p[q] else 0
                    elif p[q]:
                        v = 0
                r.append(v)
            rows.append(r)
    return P, rows


def valid_settings(settings, n):
    return all(len(s) == n and all(len(a) == 3 and all(isinstance(x, int) for x in a) and any(a)
                                   for a in s) for s in settings)


def is_ambiguous(settings, Q, n):
    """True if Q proves that the settings do NOT identify every pure state."""
    if len(Q) != 2 ** n or not hermitian(Q) or trace(Q) != 0 or crank(Q) != 2:
        return False
    P, rows = data_rows(settings, n)
    coef = [trprod(Q, pauli_op(p)) for p in P]
    return all(sum(a * b for a, b in zip(r, coef)) == 0 for r in rows)


def ket(v):
    return [[x if isinstance(x, tuple) else (x, 0)] for x in v]


def outer(v):
    return [[cmul(a[0], (b[0][0], -b[0][1])) for b in v] for a in v]


# ---------- sum-of-squares certificate ----------
def pd_exact(P):
    """Exact proof that the symmetric rational matrix P is positive definite.
    Floats only propose an integer matrix C. The accepted fact is exact: P - C C^T / 2^60 is
    strictly diagonally dominant with a positive diagonal."""
    n = len(P)
    f = [[float(x) for x in r] for r in P]
    big = max(abs(f[i][i]) for i in range(n))
    if big == 0:
        return False
    for shift in (3e-6, 3e-5, 1e-4, 1e-3, 1e-2):
        C, ok = [], True
        for i in range(n):
            r = []
            for j in range(i):
                r.append((f[i][j] - sum(map(mul, r, C[j]))) / C[j][j])
            v = f[i][i] - shift * big - sum(x * x for x in r)
            if v <= 0:
                ok = False
                break
            C.append(r + [v ** 0.5])
        if not ok:
            return False
        C = [[round(x * 2 ** 30) for x in r] for r in C]
        off = [0] * n                       # off-diagonal row sums (upper bounds), unit 2^-60
        dia = [0] * n
        for i in range(n):
            for j in range(i + 1):
                e = (P[i][j].numerator << 60) // P[i][j].denominator - sum(map(mul, C[i], C[j]))
                if i == j:
                    dia[i] = e              # rounded down
                else:
                    off[i] += abs(e) + 1
                    off[j] += abs(e) + 1
        if all(a > b for a, b in zip(dia, off)):
            return True
    return False


def certificate_ok(settings, n, kernel, L, P):
    """Prove that the settings identify every pure state of n qubits.

    A(y) = sum_i y_i K_i runs over all traceless Hermitian matrices with zero data (checked).
    If A has rank <= 2 then 2A^3 = Tr(A^2) A, so f(y) = Tr[(2A^3 - Tr(A^2) A) L(y)] = 0 for any
    linear L(y). The given P is corrected exactly, by spreading the difference over equal monomials,
    until z^T P z = f(y) holds as an identity with z = (y_i y_j), i <= j. If the corrected P is
    positive definite, f(y) = 0 forces y = 0. So no ambiguous pair exists.
    kernel[i], L[i]: rational coefficients in the Pauli words; L[i] has the identity first."""
    pw, rows = data_rows(settings, n)
    m = len(kernel)
    if any(len(v) != len(pw) for v in kernel) or any(len(v) != len(pw) + 1 for v in L) or len(L) != m:
        return False
    if m == 0 or rrank(rows) + m != len(pw) or rrank(kernel) != m:
        return False
    if any(sum(a * b for a, b in zip(r, v)) != 0 for r in rows for v in kernel):
        return False
    z = [(i, j) for i in range(m) for j in range(i, m)]
    if len(P) != len(z) or any(len(r) != len(z) for r in P):
        return False
    if any(P[i][j] != P[j][i] for i in range(len(z)) for j in range(i)):
        return False
    ops = [pauli_op((0,) * n)] + [pauli_op(p) for p in pw]
    d = 2 ** n

    def build(v):                           # integer matrix and common denominator
        den = lcm(*[Fr(x).denominator for x in v])
        M = [[(0, 0)] * d for _ in range(d)]
        for c, o in zip(v, ops):
            if c:
                M = madd(M, scal(int(c * den), o))
        return M, den
    K, kd = zip(*[build([0] + list(v)) for v in kernel])
    Lm, ld = zip(*[build(v) for v in L])
    flat = lambda M: [x[0] for r in M for x in r] + [x[1] for r in M for x in r]
    flatT = lambda M: [M[b][a][0] for a in range(d) for b in range(d)] + [-M[b][a][1] for a in range(d) for b in range(d)]
    KL = {(k, l): flatT(mm(K[k], Lm[l])) for k in range(m) for l in range(m)}
    h = {(k, l): trprod(K[k], Lm[l]) for k in range(m) for l in range(m)}
    f = {}
    for i, j in z:
        S = mm(K[i], K[j])
        S = S if i == j else madd(S, mm(K[j], K[i]))
        g = trprod(K[i], K[j]) * (1 if i == j else 2)
        S = flat(S)
        for (k, l), M in KL.items():
            v = 2 * sum(map(mul, S, M)) - g * h[k, l]
            if v:
                key = tuple(sorted((i, j, k, l)))
                f[key] = f.get(key, 0) + Fr(v, kd[i] * kd[j] * kd[k] * ld[l])
    cells = {}
    for a, u in enumerate(z):
        for b, v in enumerate(z):
            cells.setdefault(tuple(sorted(u + v)), []).append((a, b))
    P = [[Fr(x) for x in r] for r in P]
    for key, ab in cells.items():
        e = (f.get(key, 0) - sum(P[a][b] for a, b in ab)) / len(ab)
        if e:
            for a, b in ab:
                P[a][b] += e
    return pd_exact(P)


FIVE = [[(0, 0, 1), (0, 0, 1)], [(1, -1, 1), (1, 1, 1)], [(1, 1, 1), (1, -1, 0)],
        [(0, 1, -1), (0, 1, 0)], [(0, 1, 0), (1, -1, -1)]]
# kernel of the five settings: A = sum_ij T[i][j] sigma_i (x) sigma_j, T listed row by row
T2 = [[-1, -1, 2, 0, 0, 0, 0, 0, 0], [1, 3, 0, 2, 0, 2, 0, 0, 0], [-1, 0, 0, 0, 0, 0, 1, 0, 0], [1, 0, 0, 1, 1, 0, 0, 1, 0]]
# coefficient of y_l sigma_i (x) sigma_j in L(y): L2[3i+j][l]
L2 = [[33, -3, 69, 18], [45, 24, -33, -63], [-6, -6, -75, 54], [153, 48, -87, -147], [-72, -15, 72, -6], [-6, 27, 81, 9], [-195, -45, -72, 183], [99, 12, 30, -21], [-132, -141, -192, 186]]
# upper triangle of the 10 x 10 matrix P
P2 = [[4320, 2424, -48, -3696, -2088, -2592, 168, -2512, 2904, 240], [1920, -48, -2256, -1272, -1632, 24, -1536, 1848, 96], [752, 216, -48, 312, 72, 192, -72, -72], [4272, 1608, 3072, -168, 2448, -2904, -168], [1776, 912, -168, 1264, -1248, -272], [4768, 240, 2064, -2400, -216], [544, -48, -24, 0], [2256, -1992, -208], [3008, 72], [528]]


def two_qubit_certificate():
    w = paulis(2)
    pos = [w.index((i, j)) for i in (1, 2, 3) for j in (1, 2, 3)]
    K, L = [], []
    for l in range(4):
        k, m = [0] * 15, [0] * 16
        for a, p in enumerate(pos):
            k[p] = T2[l][a]
            m[p + 1] = L2[a][l]
        K.append(k)
        L.append(m)
    P = [[P2[min(i, j)][abs(i - j)] for j in range(10)] for i in range(10)]
    return K, L, P


# Three qubits. The set is invariant under: shift the qubits (1->2->3->1) and turn x->y->z->x.
def turn(s):
    r = lambda a: (a[2], a[0], a[1])
    return [r(s[2]), r(s[0]), r(s[1])]


def orbit(s):
    s = [tuple(a) for a in s]
    return [s, turn(s), turn(turn(s))]


SEVEN = orbit([(3, -1, 3), (1, 0, -3), (-2, -1, -2)]) + orbit([(1, 2, 0), (-3, -2, 3), (-1, -2, -3)]) \
    + [[(-2, 1, 2), (2, -2, 1), (1, 2, -2)]]
# Certificate data. Eight generators have three images under the symmetry; the last two are fixed.
K_GEN = [
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -6307, 0, 0, 0, 706, 0, 0, 0, -2179, 0, 0, 0, 0, 0, 0,
     0, -2448, 0, 0, 0, 4288, 0, 0, 0, -1418, 0, 0, 0, 0, 0, 0, 0, 372, 0, 0, 0, 4752, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 9987, 0, 0, 0, 7662, 0, 0, 0, -15645, 0, 0, 0, 0, 0, 0,
     0, -21600, 0, 0, 0, 11280, 0, 0, 0, 1290, 0, 0, 0, 0, 0, 0, 0, -8388, 0, 0, 0, -9504, 0, 0, 0, 19008, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1858, 146, 643, 0, 2158, -481, 557, 0, -690, 0, 345,
     0, 0, 0, 0, 0, -216, -414, 0, 0, -828, 115, 0, 0, 0, 690, 0, 0, 0, 0, 0, 0, -6210, 2070, 0, 0, 0, 0, 1380, 0, 0,
     -720, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2175, -269, 417, 0, 2994, -1461, 1739, 0, 690, 345,
     690, 0, 0, 0, 0, 0, -1344, 0, 414, 0, -828, 621, -828, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -6210, 0, 690, 0,
     0, -1260, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 608, 470, 215, 0, -364, -336, -617, 0, 0, 0, 345, 0,
     0, 0, 0, 0, -138, 414, 0, 0, 0, -230, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 53, -138, 608, 0, -40, -218, 125, 0, 0, 0, 345, 0, 0,
     0, 0, 0, -924, 0, 0, 0, 828, 92, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -90, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -530, -1131, -62, 0, 712, -904, -686, 0, -690, -345,
     690, 0, 0, 0, 0, 0, -120, 0, 0, 0, -414, 184, 828, 0, 0, -690, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2070, 0, 0, 0,
     -630, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 659, -779, -403, 0, -254, 226, -165, 0, 0, 345, 0, 0,
     0, 0, 0, 0, -756, 414, -414, 0, 414, 138, 414, 0, 0, -690, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -450, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 55, 427, -736, 0, 607, -736, 1065, 0, 0, 759, 607, 0,
     0, 0, 0, 0, 114, -954, 759, 0, 0, 55, 607, 0, 0, 114, 0, 0, 0, 0, 0, 0, -954, 6210, 427, 0, 759, 427, -736, 0,
     114, -954, 55],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3349, -271, 2161, 0, 3900, 2161, 2637, 0, -1932, 759,
     3900, 0, 0, 0, 0, 0, 606, -5202, 759, 0, -1932, 3349, 3900, 0, 12420, 606, -1932, 0, 0, 0, 0, 0, -5202, 0, -271,
     0, 759, -271, 2161, 0, 606, -5202, 3349]]
K_DEN = [27442, 110296, 21231, 22721, 3606, 4129, 9162, 5231, 19490, 52910]
L_GEN = [
    [24289, -4, 1, 1, 3, -24936, 4277, 23981, 5, -23099, -3036, 7844, 4, 10593, -6730, 3175, -5, -1357, 31860, 3277,
     303919, -2, 0, -2, 23034, -2, 0, 0, -53790, -2, 1, 0, 1, -6506, 7086, -11701, 107408, 3, -2, 1, 9245, 3, 1, 0,
     -37464, 1, 0, 0, -5, -600, 12794, -11905, 50889, -1, -1, 0, 62584, 0, 1, 2, -59296, -3, 4, -2],
    [-49982, 1, -7, 1, 0, 26074, -24114, -27770, 0, 3793, 11119, -25306, -1, -17072, -7332, 33780, -2, 11002, -13905,
     -8521, -195511, -2, -1, -2, 31263, -1, 0, -1, -35749, 3, 0, -2, -1, -11450, 28940, -15631, 326629, 3, -1, 1,
     -51591, -4, -3, 1, -194450, 2, -3, 3, -5, -15007, -7203, 16192, 78769, 3, -2, -1, -147454, 4, 5, -2, 65931, 1, 0,
     -2],
    [7, 26779, -12161, -1179, -46362, 0, 5, -1, -20899, 7, 4, 8, 7022, 1, -2, -1, 19442, 5, 1, 8, 1, -49728, -535,
     -30291, 8, -84199, 22289, -19496, 9, 35799, -4397, 5592, -760, 7, -1, 4, -1, 17929, 3749, -6387, 0, 32181, 869,
     -15992, 2, -15335, 2499, 20967, 10089, -6, 5, 4, 2, 150766, -9646, 16008, 2, -6539, 12966, -44533, 5, 20177,
     22424, 6822],
    [0, -114804, 41523, -754, -19037, 1, -3, 5, -55285, 0, -2, -3, 14163, 0, -4, -9, 8053, 0, -2, -3, 2, -61453,
     23549, -23112, -1, -85114, 40378, -32387, 3, -1751, -25715, -2643, 17805, -3, -3, -5, 0, 42506, 6465, -47368, -1,
     20389, 11856, 35876, -2, 22336, -1016, 18299, -17833, 3, -1, -2, 2, 6706, -16302, 15802, 3, 136325, 11439,
     -13173, 2, 5413, 36039, 20813],
    [4, -5345, 29522, 43349, 319, -4, 6, 4, 19572, 0, 0, -2, 3140, 4, -1, 0, 1481, -3, -3, -1, 3, -98851, -54834,
     -26278, 0, 29649, 40930, 117862, 1, -14720, 7031, -41417, 9578, 4, -3, -1, -4, 18500, -34491, 3513, -12, -7144,
     37443, -7647, -1, -10517, 15337, -19748, -10601, -8, 6, 0, 7, -16869, 27912, -183, 2, -8419, -16821, 8210, -4,
     2442, 23578, 13816],
    [3, -27975, 21217, -12254, 785, 3, -4, -1, -55297, 4, -3, -1, -46597, 1, 0, 2, 44665, 1, -7, 1, -1, -22321, 41672,
     -86105, 0, -11341, 10555, -26367, 2, -17779, -21996, -56458, 54777, -3, 0, 0, -2, 111286, 43082, -20341, -4,
     -111530, -23307, 18446, -1, -7776, -11337, -18084, 5054, 0, -7, -7, 8, -12664, -18941, -2115, -3, -23626, 15318,
     -23483, 0, 1567, 5100, 1532],
    [8, -41904, 114662, 66735, -21820, -1, 8, 4, -40175, 1, 5, -4, -5775, -2, -4, -6, 64299, -1, -1, -2, -1, 34550,
     58352, 23948, 6, -70923, 68893, 49809, 0, 12365, 17671, -63923, -15970, 2, 0, -2, -3, 22182, 3592, 5417, -2,
     19588, -17394, -39512, 3, -8414, 61437, 35648, -18636, -4, 10, 1, 9, 731, -7664, 27172, -4, 11930, -101240,
     -3609, 5, 12156, 31238, 12526],
    [6, -32074, 59157, 18788, 12303, -1, -1, 4, 19117, 5, 3, -2, 58630, 3, -3, 3, 3221, -3, -4, 0, -6, -80158, 75229,
     45182, -1, 10687, -31473, 17473, 0, -35492, -46637, 1807, -36842, -7, -4, 1, 0, 74617, -3515, 28009, -1, -46231,
     -20767, -14982, 2, -14478, 101499, 7082, -11332, -1, -3, -3, 3, -16774, -8171, 17384, -8, -15668, 39080, -10949,
     -2, -28320, 43297, 15607],
    [8, 12328, -45265, -27826, -45265, 5, 6, 7, -27826, 0, 4, 6, 12328, -1, 0, -1, -27826, -1, 7, 6, 4, 2964, -4313,
     33070, 6, -29308, 33070, -122, 0, 157, -21505, -29308, 12328, -1, 5, 0, 0, 21575, 242, -21505, -1, 157, 2964,
     -29308, -1, -24390, 21575, 157, -45265, 0, 6, 4, 6, 242, -90989, -4313, 7, -21505, -4313, 33070, 5, 21575, 242,
     2964],
    [3, -46954, -3270, -2824, -3270, 2, 7, 0, -2824, 9, 3, 9, -46954, 5, -4, 0, -2824, 0, 0, 9, 3, -26633, 23825,
     -31910, 9, -51079, -31910, -29273, 9, 41387, -31522, -51079, -46954, 5, 2, 9, -4, 14101, 62157, -31522, 0, 41387,
     -26633, -51079, 5, -133614, 14101, 41387, -3270, -4, 7, 3, 7, 62157, 54479, 23825, 0, -31522, 23825, -31910, 2,
     14101, 62157, -26633]]   # unit 2^-22
P_GEN = (   # upper triangle of P, one entry per symmetry orbit, unit 2^-14, 16-bit integers, zlib, base85
    "c-qZ<2|N|w`~S>byF@~ZinJp;l@>&zMWiUDD6|QsP^p9@S|k-ESyCdEB70e~w1~=5LRwTPWi88{`QJHb=2G2CefxfYf3MF+%$+;;oaa2}{k)&;"
    "klx`Y!!ruu@HIavYy1vQFHA^X%;|Ehi5RELI=P&#`f|F+99lPS$>yVrZp^3|Bf85yGeXK}_paU6<?H8cJ-cY;(~m+uW}c7sT~>-|NDBRU3%OLJ"
    "S+wp@$XKm4p8G2j&d#%al<z3K==`D9qFj-f8;PU%uk3GsS8so(#n<>t!`I?4{yM^TjY8|35Q!XPeVwLDWmhAm^xRho)H%xQMtA2{Jk{|l8+Gxr"
    "n&8grkec#>mm8HWx#OqTNKN@rpD6l4Oz4yJo-ItTTTv2?uU%iYO?#tMR4=tC=50|<?eW95_OtAx4vkDHni`z@X-S-Q!0?xsu5J1vHfo{o3Qki^"
    "F8<2t@)ti&SCRV(RvfOPhAy0Le#7aa#-b4e{Jm8z)0>Xe-eNdyt-F3aF>d3GB<Xc=i*1%FE!)8z;H{Kxc<r=UVu$SDF<#5vYy%zMKT|%n*7t){"
    "sp08iQn_u5xvp&MR2=EBe)rd#aYuxmW!yh~Rz0C+u*dL40hej@!szt9leTokA+-znqh8EEd3Nj~r}cSz#;uk9<YX(oC?L2!X!DaR7Z+!Y$McV+"
    "`;_8cMdjyS+KzLt@NfQP^+*r>oO?cIjG&`fw3u+m7p~z-ZqFUtpJcXJRX^)7n<vOs7qCo3ZbxnTikTrtQzzETwMlTAXvi8)q9Ufe<#aQ**%MBe"
    "&kG|25b!sTh~{+b&FQzXL+eaMXG$eqZT*mCYNjA6@Nu{D`^v}fXI3d!1a;j(_b$=?bVl7MJ0`<toLsI|NomZ3G{!h>E|E7=$5yl&6)T8LoBAQ-"
    "#+|s+*(*QE@vX7<4!q)WdxGUN8*dxiSK(*%UsV~p$|_guO|I!=_$;uVHegfE3a4u)4l;*Y&R!TX_#JQi!$y^TOGJnrlWjlmQs4;>m@aDZ*=kz("
    "F`lJU+}EjCT4r(wX^P(E7T8lG>1)U@Zm0XDLcOkY?sg~l&7zB6<om5J88RTGC~@Dcl@eoXQ#j2tYY?ZaWt=XiB-e3LR>?R{H=pHnvGZKOq?%|K"
    "$DJcCc#1|`d9uPoGBBlKd%oDt%W8w2d^eVew|SPN`VIJCDz1|pG&ry4{Yf-!LZ09oOguo-^YApIc7vdjwPs-jXEU$ek_@VzC|rr9jJrK=W^A?g"
    "4GEj28`8A{UJAV)qiSo`JZY_)a?jzO6mQ3zS*}bc)mopU?@hL>i~nqv8_2)lN$?n>ZKE>R2o1hm7V92mw!B^=Py3egfpC$ECdrbC#7^<<?JYQx"
    "a4YBCn)sswE^q33^5EmBh;vCxMzxof^UIoLtGwjhzKA=P(=<mQ{rpn%;0Tv#93{$eR|G}Oo8fX`(MkVti8eXTh0Gb&{`*^HTnDb|`Lapq@YmQw"
    "@>ct^oHZIh?jI?+RLv<W?D6<<EB8t9wjK6;c5$b*tM@6f=__^x&JXdm_Ehguu+*+GTX#O%*Lv-M8w>0f8(aFssRmxSc&zzgrS=5pjQm7yKFK6+"
    "%|hSNzCxSrd@!}Nvc>ifmk)WtJb1n;{QeVzEj-b)T0RY(l0Pg`!^HOC&LKtFpH?-vPj<N`K4Imgj;r0DU52KY&F>1BJa`-7b9q(SDHYl1JLU<K"
    "!{!;?aaC9K_nvAj?YZdOg0LE`X~tD2I=&1E3Qs=FwPitd(q_M>JgD&IrCEm061HSdnTG_G7I{8ad3`R_xh={Rcb~(Ohi7)c`K>ZLrUk_}X-+H?"
    "UM{2_F#|!?<SbdY$0^h;PJ7qzC7N!Yv7?l-5qait!4t2JuKSW~zv9>j!Kl<TkB|R!rBD<h2nZJl#1QId_zyw7fcAM2{KS4+-!~B7VOSqHLchf("
    "1pW3$*2@I=H1zus^!-etcbLT0&Ek=TsXL$h_&T?X3Tt?b(X?4rpL+N5sSc%?lg?S<A)}p%vy=I{Qlt)8iFWN5mJn{SyyGKyoAq9Po@}p~C1#s?"
    "9vQXC&eye$d%ax|K`tIYqIPw-MvHj)_SSqUhbdkQq&yMBovkM2S>{4cf;};sHwVs$5WKVi45W`h;BVA0iC(#JoGkIZoQNL<hoa<6QIx}bi65Uy"
    "e7_1mJda?12>RVfs9EeDVN%U!JZ_6p+4SzbO642Iy2GE0Ua&T@L@eaSw6V#q%&+6Mx5jH7YpHZ;ixwLsGjY})du`VHCS{j+Cyq}L-L?1Flh{u6"
    "foso1cp}IL?yn+_wk37z5Bf)pwqEMcSl{Y`@J0Bq^pdOcE|0Yyb!YzO$mZk)1>a5t{cg<v?h8f!`4`Ih$+y0`PCYcdIq#|aY!{J_TU(DmcQrO?"
    "eOPPp>g0f<Bdmlh`43cobgX=5);MHWf^NIaO_Hu=Omkvd4GP>K*P4-actQFB(ad@c1R3zcuj$qxx9mYt<E~0>^H&_a+BXrYxNquq{E^4JM{3J@"
    "_$Aby9=Ps1hST)=s1EwWmB0ET{_=LBp9|CXK2dJ*VZkfa$A2p1mpuE~t0D0HBbCy@CziD{pS($V|7F#U4f$z$JYM{FpSKM#ysON5hfSK=@LLLr"
    "ev6$n)3P6H?Z16Oq!U3h-#uRuCi!&#B1P`0S-dSNhjL5zARbS--a6(u3R)OTFDUq6)G&Lp-kUzdA;1<P{#XFSKa*(RRr`J;qd&ZW{;;F~g4XS`"
    "FMOkpDwmXBJ%(i8_gXYG@paJZmFptp716BB#Cmhz!S{CGsFI5~Fxs1S`|v2e+&wqzqq|x^TWzV9@VYp1)HMXbcV2wb(|MI|dZEYEmQ%9Q3gOuo"
    "5x3yNi^;+=ne)r|B}>N-86W;I;O#fCL{Nhu`b-DdkKdr)|LE&`14D4w6a>=Is^w}iOl{(>+aH%K>S1!tiXWEJeEV+vmFVP5W5a-<GlIiazs%Qn"
    "XkgvF>QTt-ArbRTC%ESn?KfDqjn60QG=dm1r3JEMwbVbp-y44D>sfR42>BkwmhrLDp{tf(?3Cjo%zDe6TxUaP4sz&^t`WpPf;{SJv;{~1<Z%Rt"
    "I|;;d?WL7MPdmyL15E6aU+jLb7vW->9bPVCe`#%eeFFYUA<N=}Su*S9xtSG46=E0OUHqUN+5IdhF=yz<fe2!JS3xM$Q(L4bKj>KWqb|8@oiT#Q"
    "q0z~w$F27lLPBHbOUN)BQiiwn^cQysgeDIhU-^cjpy+>~Stz}CiGD52k9P%LU-|~?KCRO6!ryOnRq>dB`$6RrH=MIy1!fPhjjX!%)}DON<+dFU"
    "W;G5llD#|ez?<j0B1T?%F$F>PYWp3ypR<0c|5>isb55?i^+#8(L)x}inZEw$6Q6i?^k&z)4;0P9rx)~ppP>K1e4>8<kl!v5`rG%=&wh0;IPXSt"
    "g#IHZ)g$8+#kWaC1+U%w?z)f7d(G*d2PJe^xA-*Q5J;OCZfCJ<-qVsznKpCk+Y=Dvv!>I7S0A&MRPPh4E*^3Ht6=q%`N-0N@iQybt#@mgOi@_z"
    "vObq<jHpyEe<k{oC)#NI)a-JWL?10he+7udk8kHF5`y@1TN9aZI41Ude&n!8<<`|BgPIN|cP&yGdn;vC>ee38bzY$8kwh5W@<8#SlIqEXg|h8k"
    "eFV9bsaapTaPpD5V!vr(`<ITDOY$v4-1U+2nrXZ`31;U7dFqT44p(lTjr?dw(LQ^N+9~J{b`Sky>xxpEiv9++&>wt|A07g4;5Y^p85Qr$5J@;N"
    "<-joQ$0ZEkE3$Hxsc$!&80&kDbSaXBqAZW>yEoU(0{aqWa73qIN-lyF8*}AupE!*-@Z{4o2JdQ2LL|mqMQ(Dh?l@id^wQ*6*L(~rgJxV5$REzZ"
    "kwX8Py%N8c7tz-lBYwgfk#C3b=axF4G&?Z$iFrZDj=}Fnzsg^CFhL?%cL&L|Ua0Rb3E9|@;+(j6myTs<&|vGda0F2mE!g@}C+&QXW$^w`uj9_{"
    "`hrTxyKqM2Tk8=kVjSMyes}6_l(|N!*6$Y^{TqNnf5*i7V_MPQ??et?UKRN(xAN_=zIfo?)#m05o0P@acGl(k?v~0uXHHFBC0rtiMs;T_E#8xZ"
    "Ac~@=c-B8J3g0hrVQAG+$@z+V!n%;$V(G`h75cZ&jPU;aZeq@`d}m*aU(T2KQ`SoS<O=b(yn{f0_vys<9_;lTXSqkt>)(eeUXyX${<Zxw>xB;K"
    "yjSA>srIjjd+L;0jBQHJl4W_I!F$ea_*^`6_ZiQ5#ZgyJIuss1T#igCcD{+r^19R{gb0uMJne$`t*e^<(9!wD{E7a1KxlvT@|T}fEu-EhTvIZ!"
    "jTmx@%#yrYsQ0*Y+1D|`ShCUf6Q7nB?s_SUAo^Y6DGE_?e$$_{+$}kHUwp8Ou^D1wxCV0(%Mgvfe08j8X~HC(=4ahMq9NJ`#|gI2gmS>sA4m7M"
    "P89Lm>wSqU+B=3H_$-R7U;8OKxn1S`)*e|hp#I{~hrD$Uxf!a7t5pp{ZYT_Seg{FC9Fj#F<O`&Xi<s{xigs(2g!^1Y0*Bp=J!G1{<^G8q-A}zW"
    "PsHqe>iXXaSp3_d$DfU?M#4#IT3zxj){pwhT8FIUE;@*~ocr49wO6CrqGua|Z1bC_<1;>DaB%V1;jP00r=HxRd;qCj>o8}}ja0XAFD*>@V%CI~"
    ">aE=zLR4rUO+ml0-t;B3A1d%mq$mD`;84!u^xA2XrAUVR?M;dH4HI@>nWbT@x~Mbt!Jrv72(nA{%3^ivJq0Es^_#z}Ht?JuQfZDP@83VhQQ^~~"
    "i+V)#*-bfF;Zr=ae--!o8D}Q`7?X(aCC%|Z;?G2f5*(FlZ5r!a%(D^gjDyp~H_RE=RHevM>)^B82|=>O%%^l0?0*zIZhf=g$|)~zOInXavL@cP"
    "lq}ngl<i_n9v^YUzWi3S+z$i$ZCLgD=m_z>Vfz<*lK3g)5^P)g6I-UIs>11s=KK5m*@rh)4{$Dcmh?tAE3MNvrqN>k6$jN<ZCAEGZ(4O-{;7?U"
    "&-r)7JlmA{jr}$>*6$3Rp_C|8@Ri4`G$hocwP+Lfs1`lhuZivVuxUm7yN(K$r7YQL#rLq?{G~yHY2=0}-Dh-Nbsx_f@OVSE<_e+Loe}O;i}jU#"
    "55DAT_ZyTl!Q_aow|&#fME~J4%$h$M->sG9Nk4J1w7gFBYk^6WxmVk~uA0wo3YPXt0|ur|5^LwWv#9wbVI5faXvt2YQ^y4_?=|g~pZ3Xd)2Zj%"
    "ucf$S>fy;+^N0K=YhiWE=e>-aO0>M16<3L~kH^c+6Xy*ym(D!Tv+ol!X7-T$$i`1ws`k!)tt9Uh>J~fMs?E-Q@BMdP5{^9D4tsBg21_eT54)Ts"
    "GP)FR#;Oi@8#}~}cwo0Y$w{*{-0T&SmzOkfb4`MxV#)qR-uZ2v=_iEVK3iwHHHpjby2<$j^O1T*dXt{Yy-;TeZoTd!aW13Y==$cwC(%dV^5nMI"
    "$%t;-dm{_msd3zbPtlhfds!Eva`MKa*x<rhQ?>1Oscv7M!6heIpQ7IJb^Mfl0+ntztCt!~%i}IgAFxlZt*ztE*+62i)utPhE*hrI8XK6bx&(7n"
    "+9&OI%*lP^L@W2P!HJS}orjX{f9ml~DNXYp&_8q_IQRve-iUtxCX^#2qd#GQKV^g8eLnFW^7s1stS`yEx2K<2Dyt}HG1F+Zf+C+@ys7JnFWbB{"
    "0z}&ve5{e=H9a`H>NwImU0!TXS%+}o?Ka5)W-sRsLw`=vzoYOd2M7L_lHfFTq95@(;=8$_KLc}4J_d^TgdSD@Fon0!z|N(?sv&nof{plYV_ng*"
    "T}S;Ix%9&pt-Lm2$HoxW9bwH%)0eCscqlT&&X&Vq&>zj(&ykVfz{!bU=oi6x!sxGJKE!uZCVpvjcd09mA5ymRi(y2{<BdJ*)=KhbR21<MDxcr`"
    "XdIhfRyZ&+Y2gZ2k51dM#Bw1&`zxLbzw(6tBin%f<jurCvo1e*^}w4sMWc7>Nt{YM>^Xh)QLFV;9vu%y6G~g1EX)^uQB1TL<sUzz9KGYaBTYg0"
    "tO3G-2U9Wl|5c9cPejr;c=HpQvSrfK&xOft;@1-6Qobl}cvvbmBWJF~&a5e~uz(R_l}F4B6p!sKaBq_)@EJb|1ry)G81cOu+^ZS{%Gqc6O|bpD"
    "d(dBH3jd7MIR#9TIneFazH+T0veUEY^*xOdPp6kYkRaNuL?+F<dvQxc@jjgwT@BZMx+j01Z2DFB?U#u>^w$x~|M1HISx{B$H{rAJ=!BdS-8dVa"
    "Sp{PXLcMGqEz>GCSdAW{el?JHKy}}h{8r(=nHT!AI6wO581S>8+AnV*I4C^lyFbjmw=d?)t7pS4k`FKT9vG~AkzZl`!)ZId$`<-<+Vv&UcA|VA"
    "WJCKv9r2Bc`h!>$xsWvaqkRZChq!cKryBiPI0*fg01$l(H#jkOgxJ=Y7jM<F=hpl>!~s`RC?as>H9i+~PI!BsWH>%Jqw>R&5*!4`Ar8@x@HqNM"
    "AV_dVDo%kg^p~MRkD8U6I{ZR&MYP5Yzhqf=NNkztCE<o+astK3i-$ixkAq<*2+nctzxJJf2j(cp)WgqXUVTAt!m+hPphN4CJy&MWRu!#xNVp)J"
    "{HWX&k)ObUVSS6mKWKXY7VP`zHSxPZ5<&bFwEJi4=-(zRi5jqcYgF06%HgTzITKYPPS=Rp4qo;nPyJ=KkwCt4gZu7k;y00bg7`j<@I468N#CFB"
    "jvr9<N1KTvbrMEKLk@;7by+bzRd-ZYeaOHKvcE}C5u7+Q$E6|qekl5TtJ|LlBZtlMTc{+Sf9k5Pt>YINVfRqmT7I-(;IA|g<>2}J(U^!ou&Dox"
    "wG~<>^0`@dOMk+!m&<zk+RI*>ihj$~`ckUiblx`sA{6cKBK-EI-j5=P?-Pe;U$Eu;FsI42x>_&iUcZ0!@*fJX-+Al5qdw>_;ii8>Jlb>F?&xs|"
    "o1YI4{k5Ok-xL|~GY9xP!%zIBD1Ufxk;VF(iX5bc{v>_!9WVV!pyL-6RzHRGZ)4Rzw?Swx+xht#dVc-|g#Qq-AgFHyg7zzTLvRS*5Winw;>Q>`"
    "!9lyxpZMxKtTK<x;CrLu#c*oKe~|pFWL+lj8GO~sq>lsM#R^r3@jeh8vzK><!rbZFQATSLYZmU6K7HgMkDJ2P9X^UBu3Ine%?Pc$8zi|UV#ECX"
    "r}#(ONL@-;AY<x0W4E{aijj@CT11WSofH)}HHtV@?`<`1(XvX>GdHXBW(nE}9+)Y8Iw4)9*>^(JIGLMEjQ9FCwO)IAd&Jp^cOT7LCviv4(eurh"
    "8EZ$yEe&xKnmBBM<SRL)ufmSu<&FiTMGYq&2(#ZmIDXT`S3QH4`=2%svA(fkPu_WvnBy-uPmI-$s+?D4`Q^=o0nRgOV{X{J5Gg@-?{LYtG#z@-"
    ")k@}0a7M0X)$XoS`yAfe*sEj@yOyaKvtpmd!OhS1`);4gcg^Y1^IG%4;hw9XNPg8$thPz(SRdaR{^UlPxbNOiLqEn?6)TKRyl}gm54*=VE5a)K"
    "!V1H=vQKUe;A>l}r*?5_>T>C+4YoWMh1v&)n!l?*;g>YxSff_C&#IJar9?@$!GinNC!CS^@F8wu)aeY_k4N9m7rT`fd(kDL`&!Ko+naCs8x;n{"
    "1s$Gs==q*3wDR%`jcJe5)uJV;Z8wa(Q534GU(hl_RXJ5He||uo)k;3yWB28h4{eH?uwqr(K~LUj9ktcVW)&aX>vZF~T)EPM<AouKwmeR856eru"
    "<}Mf+dnm0?_LP89)r<!jNkX|&InDD4fwm8`H%ECg$9}duf80Gz!rLV9gvCp}ndi=2+ImIpOKQcjYn`EQg96{YlsLp4E7f6}dPS6Ht+7JJai!f0"
    "E7!_f-?o=r(CH?VFurW}GsgUnThAx*Z(S4694q4cN!E0qW6B+!u!q~43KXu}hgn~cp1o^F?u44$)m|-POC$<h!qPE+W^SOhnYK+rY{O9zjg1%F"
    "OVo0cw>=}49Mo-+w;ERI_T+K7rGS2_Y~kpuog=tn=PLz0&MWbHcWh)+rRSldlbWfQR@4l?!><-A7ifOH%*QM{H&5q-!P%vW(N2C{je44=j`rjh"
    "PCvCZt2M~@T^Fi&Fh(Y9;qjKS5<EMVoXQ;sjlXPs)c*2|xlXNPMpqBJ;U1hE@zC%6wBw8p#j8V?nX2l$2!EZQ>m_N>k!~uiUc)8my3sQ{?jSRH"
    "i~Q3|6KwL|35svrm=Y#n)>yOn>_R{7K$G!v_{*nVjx(&{*V8UPd#LXDv$c~P!Wy{NxK+qbSDmf0&Tk0Pa7|KJYY=nhV?WKfIir%j+I@z%s$bf="
    "8=3i3+hxj8+wO?YEa%;GBi)FjZg1=J>PwbKFYIbsk|_{5u40aB*%^&D72KyAmg#=D+n9G3A9w9__Q{o>qC#bgrPR(PG)Yzuymlu%$|Yv6RsMze"
    "_ZhZrxq_9!3)-Jro!Xn=E0`H?Hd)MM)Jhv{weLnjGm#kK`k{7qNoUi;W}g&3r+0Uz756S)b+u29;TDa{EObXWg?<^kJy-g4j;mWm%*p67UE}%Q"
    "3guT%Fy9-RWr*OZ$rbMNHJfY~E699uJ8tG5tl+vnADdEKF-N7-C-+_S%+9*We$Q6is~nD1?ijd{ad=8V#$IoWlH$BX$*1R%k6nA^E9c5x8aTvA"
    "%BYI*woJb<&*p%Ofz|GuQ~Y|@nwnQXmS0-2`t&L5o2EyGbR3kpc(bNK+d+reFiIWY<x{w7!Za;$y!73gH-~pTSYhL5)bgb?dXfK=65~ZT>xZ~M"
    "Qb-)bWgqmZqSV47Qf`dTZQpSb1&8!^=8bw)CYZ;(cf6~pQ94iU^1{36)`!GS%V~ElNA%<j9QkhV-k5gb<J{D<%%FuUL-dCR9~vi+H1BKu?ijP2"
    "*-yokv?hD%x5Ry!qc&`xg^d4^Q)@D;+}_0akI)$4I<4(dV{(-6?HN7H5ANgY0*OTa>H6vK8y=cg8xJy>^6{md^rhewLv^`P=k;grKXOwlqE`3y"
    "<EJwig+<b8dd_uK?N5?-g=st77cq8wZNhbPRFjEqPt&^?SwrDsyJm$~Yi>%IR9zA|TaKs}&s)WHA#!Hg(N(99M~3AW)Z9JiF>#$}XJq&h)pb){"
    "H?6TrIb3pdb$yV;hI*fyTkOZy3?EsN{CIVt&{_w#q_&9_1p%hQYDFFLchOBpOnDB-wBVgWRw;6CV?0c`j8h5|J>8f^tBc+EBp3s=icI5s+^X*;"
    "&5vs<^U?8fNOow-s=t?3!eee4Vf}!w*!bxA%{yGmb(^;uU$gNm+!)i4s($Kn=&-eC`Cg4<eqJ?5$0VcmIF>P}EAhmTq{5^^gB3M-cdVur>01rl"
    "$IaK_=dT`;IW832!#&)4`GEUg8EeY#?Ov-GvSCcoEX7Z463>M{JDH!;9dBHyUvMpR;$ben$@<N$WzFL+gk^Ov;0=wv@Wx~7m#A?qRlbuBPw;u("
    "d}_KkUsvt0jO*%iZC`zDfAP3ogjdc#>SMXX(husy9;3Ir%}=e4SbR89=xuZ1x^?5W<=m1H=^kQeG!=XM%HYU2tIPR&N+kz9O)79<yphNbEH01B"
    "dix2TD_8hsT916u1|BsxOP_+wy%8E=x<Waw##^Tg>m|KhcYmstvwC!)K*{3HqYqj<s?J|+nc+13-f<;ewOQMe-=1(tOk0tpb|<ntCStIZ{-7^h"
    "#v(PA?{Bx|3?3t(eC_t#Vcv*C>izuz0~OXfj-A3-m^1!~?=l;`k*jB36|i$yEz322yW9)aD27B$wEL>L_h+IeTh(0JAGRy<u1X*1vZi6l)0wX6"
    "o-M{h^OZw7khiX7_e&7Xq31Qt_nbDLKIH2qiDgSQd>>ifei_YsLEBbE&E0;yZn>oNkk?5PenLaq8_%>S>CP=nTX_i;5ON$OkUz=6Z}Ft7LOw3>"
    "<F<BRN8F_*XdPJTufq_tdzmtO3!1;^t%_Mk@_-9sb3d2otd+fT_`!3#sskcBhq=#5Z)_bpS@U&$=9b~j&cUZQ%^82+T-6Iby!%dvX52^HsiiKj"
    "hSW!0d0D=XSSoJ%*l2IS^m41>owdWADitp)AKT-Z+xoom`W3D18rtheO9%*gofz+RtVje)b24_glv=)`RwIZ%{z1gLRF}q)BTttc-Ql2Cm+MxD"
    "FP&nnSyg5&Z(~@!&V2Kp0KI9>(%vmR(i<#Wx|D^DJ+?cC7|SaL)~gzO?>i-LX)|iG{K<wjp>G*l0!O<RaOFptXjaJF8S`ub@10!vXL8%oveK<@"
    "lVjpMii>M%Q{CF{)b2Jj`xq1`TD4AWay8#nrJ9R#Zp~g<H%&T#5X@b2S^L!Bk*Dp$c6=Hf>-Ki0w%w;kM?03wYNe(hP1<*M@noyhn}%AcHt_O_"
    "+=;nse`C~~+q0*e2pfCaEz-9?zx_^vv+X_MsMtck6sZCC?ssgf72kWxfia{&ZuUZ@ec@`Ov{jN(QJXx`7JPZ@){ke4lswgHjV9}!+cbE!TF1!)"
    "M$H#wGL;0LeZD@(w90zvs*mE2b+wZNF(<ht?UkJ)+BfeWe4?f5ipqisQspzdXN`<L^1)?G`tiEq<sO#DxeT>+Pe1OkZ@TEh=Pf+(-u^2+nfIS~"
    "hI&rDxpWz>o8_Bhp3i%rd7ReV*wk2tudYDci?T&24lhkCG$vkklYM#0;#u6>z2?#S(-Sw_u9UjBa3<q|Nw?&tyiu!tmup?&k~P*iV(+|v-t5~<"
    "nV2E-o}4;+y+pWj&bAR_y!?+GA38hRYF>qM?6fY0s+#)wg-zC75_Z0!3i$&N^})6KGZijJe082VNacccs#uGqaL($}Zq99wop%hs7`*jF2}6SG"
    "%ckQ?U!{u5x9oLG9X)Kz{VJ~4(K*X2CG)0!+1fPY?T(92$37W8S~RN8@yHVcJ=p?j{lR)&jc(nsBjz2c2w5t`c-X>}Gk)!r66$zP(<7q0VO7)f"
    "nY$a7V~2w5riAK0T)7E5|6aHv%k%ofV`*Yrw%;_Ik({bJcByY^qWvJ%*Mdf0FKizlb5{JR)Vsg{`KzAyc1=pV%Zm;1<;t*_xg#Zh;isfvg#)LT"
    "zkfJnRE<~8g<92fjR}jRPOi5)6M1%Ox%oVkgjvHUmtKB8>)@IR5>vzd=4O7JW4tN6ZU|qbMvO!F&`G=6U+fP{iivQ|TGPnyJbM57&;=?%>zB3J"
    "96oQe@4?yU#aD`M3FVv-%FH+up)>31&FH&v2AFc*zR9z64xKwZ?Y&8|PMDYSMc0ddO#{_T$~SNHU3TKt6VErwFJj_(0t~Ak$otA@EIBjsbCz4l"
    "b?oSab@MOnU+vN}Sypp%q@VftfD<cKUFsU<K8#;KqekiFp<@yIZ;s59-EPG6N=~wO#m9;t8+~}$9%)=`!3bvY>M;@y<tv{(n74MNWe&c1Z<x{~"
    "-#~khk;x0puPz=oa);5z#V2-UB`!I8GQiz6cXqUX)jb#QlqUaULHFAxE_=19rc){Du!!7y{TJGY%FpiXPLKYu98ER;RCQ9Y)#cDA-pf+Ej*gI)"
    "mT|fl7y9}sj}XFr2R&`j)G}Gr`N}9<xJmbfK-2b_EmcaUnS%@K5@*g&RDE;vOuUxN@vL=|ckX=p>gzhe47)ELviTo7@87o0Umr4b&06hs{%=Og"
    "C|b%{OPu86eRgVv(GW|%4SQ?CXRqs+prdqh|G6n;E6RNnja0lFo&_aL86JAqIeoZ&`TQww6H=txFYkNzrSi^f*%@0;`#n6p$e6L<<=nhCJtobS"
    "jNzr#PP{8`wcnIFcZfNr(caJ2{J@s;Pliq|eD`efurGQ?E;!%K93HdzsKAboORagh1tjCQjQToo3!jG7;T;yjsToH!m#68O*vmYe@M8Lo?3t&x"
    "X1u*3H7{Y`%SXl%jRRj9);4V06C50ljaTj*W0Jf$&ih<P$NA^N;XKI}$72jHE*Ks@a7AV(m)~+`Lap8EVJ$i<-@iFzyRE7w%dKYY&5HA5Z&!>C"
    "8yK?9X==;ZeSEH^wJGn0FrwtA1<p)b((Ezm&Hh_%Ue}}1jPgNwT<?nJ-Zg8^C~VjgKVr`1oE84*&a*Gu`%QRxe)!mB@i*3KMGo#N7&&#DVwTBb"
    "r`JM<u9b#fo?{xUT%5Y*fPzu<+?EnKO_`X*^V0=33VROUc20d*(f-F#hlEyb)fViYe@5$zTCj4^27wiiL#2xuKB=wu?7QlpP1jHTYLKjO__XDU"
    "7b~+PI~voIe6~l=TYi1b;iwTQgG5UwcBq^+6S#l2r1{8xjSQ<r`AMx~R*BtL-=xzi+IaT<*6IUl%#6k)VsiKyJ!>Jc$)`e$s=H5r72eadXsS^8"
    "qTyq13mo@a(s`k^VS$H0W>{y9Pu<8&#^Y6k!b^79#PHu=@@D4K%CNA4jO34Zuj-^pna`^YIe8+dwa{mQhsq!go-LoY<?VEM?5cB8$KCGjtB_B*"
    "JdgZOUv55@=`UFtyU%co-^$NMfo9rib{a;Kx2C5%zT4>5AZ8%6Fv$Nw&We<zlJ1uD14V)kv$vXTD@o7Z+-YxHRvTYG$k_1yK!pWDDMC3%Ynl3Q"
    "Yb=(HxGChv^J!mL=+sB1yzdJYJXeZtz8Tm?blu$_=9IVit?VaB`Kz<9Zd%AYa-;ayF0FzE>9*S!7&c|zofgyXEqQnL-SeiEYo!;(8@XnN&y7rZ"
    "=T|UWw!mR(Qmc~6qUl3lHQT*WYjBhd-~ICIKA}2~qKUb(SEjvO#@Fb-S=UHKg3si9VD6+_Rr`X?q)oOJs!rcI?_u?uSBYE>XQZEn4cMe{F}E#M"
    "UOg-9I@9ru|FoOUU)no8n#-Aw&?g})8itH|de6Gc@P_u3F4R0>kB6$vU;*3x+YD|8CXF1DeY-xyC132Ll=FC%K>pgV>+N{1aP0_>QlE56PJsBb"
    "ZAop`%h{F*Y3F2YXY7f>U0#{-olrL5#~gRX<&Q18rdls@^W02aC0e9DNylQz=7glk7d$t&s7~2oZ?j*wATgq|aNPch9-g7w)bw7BbCDXnReBEN"
    "jzYl)r*S4@#Eta@6{Z`WcHz|xbdWI%X;^)2*QE&8Ctc%h6SA{4Lx+vtjHrIx8uij@kBH*cTLD7OPi{Rm=rmg~z-pAUWm56kB3sRg%srxtyo5n="
    "_Cte+=T1Jp%DR(XZ7k9qYI8~}lU%)Q`PUyjJ<_)@PTV6YcVOznrg_DF=(J^dvw0q7Y{>q^SfwMeOj7n-U|EW3Qr60Qhxj+T$El3eD?J!?Js2M#"
    "*AN+CcjmrmY<G@7<FZB?PmHOawCMG?av!&_F&%2*Tx0T9>`f693|i%tYvx&8`$b4bFKvoKytx9mzzV;wy6=3h@VbmDRL{@3`CziSP*rrww35~*"
    "mUrY_zQ&3StABO;eOJT!=meWv2FVjc+9$|QUATO$Ri~t^H7}mE@?B$|*W!V@rkz^$?(qkm*HV%i=XZ+CO|UqrHmTi|M^ycQRD%AjCP!Z#%lTUN"
    "p0B5bhM<RM8JQaOeE8tKDDJX+llW3CjruLe`R(kMBg4u*EY>;s(4lMc%Uv(stV6sOo_kVw{l(H-GVQ+R1=U#P##1AU3s0gKef_%^3N72OqkO;g"
    "s`2tNGuiT8@8Z=>&nmr&e3Ex#&b@-rBRSy_12^3nwrSrB-l4n?vom(=PE&lHsx{YVOl%CUIN`n4gu{M?nj1Gs<Q?R)Ob;G8fyeA+V^PeT_V|_r"
    "1KT<-OWVycnIGCF+U6~L(sV-0(*DMsG5l4<g>Q0Z<X#z(otDw9qPeZGGcBq|3-b{!e1pAdFxq^6-(`(R%i6U{w>Ax2X}|QvbiuYm3F*EshH<q@"
    "b{_ns)*#6hcPM6(&gjwBn=6|?zu#iGqx8W1DwEQ|>qZ?lHu9R0c-G5U(R1&zk+=C)C$&8j)iu8pt8!a<rTDnlqvE%2s#`W%=5yNmO*;pAw4XJf"
    "JZ`b%!9gdUis!uZ(t2FGyU|3(bADT#xVvYpoa(^5hd0L?$#c!i7-o9TVd#x*dsS}AC#&cV*T%f_S8=6yeD!u;Y9aYr{qXatFWf_ew8wTF_Md-u"
    "w!ofl$46fdrsy4ZskD2vuERAwd6#N!;hfHv(6Ts%<<p}SbVtN$yP2!{i;cQ4dXetbNskZjo^)o|b8PqhEdlTMTu-0VrJ#_XJ+O1q=Q*{dDR*K8"
    "gS?KTKIe_Y-Z(D2E_VHTSb5#)oqC}rnvSlM7g{NcS=U(ApE5t_zalS!=dsWAcLi#Z@yli$bviMu+4^#j#?q`uUUAr()z=0cj1Y@N*SpF@7OD@Z"
    "adM9NG^h0WlVXn%;?*Z_JlVheW5%F8kA*%P54pFq*s$@&ZL^{G-|iK$NpMj;vcbQ^|6-4zx|MFMt;fR^bGereXoz&UJG7n|^v3AaNh8&Hi=WvP"
    "@k}#h92!42KT~?rk*0+SDqo~}6b7{4*6l_`<^?V)vQeG3X2tIDhU09tuJ}B6@C)6wtlK;F-E&5SxR;*Gra9;m;qepBS++(^dj5I%xP#*7#ANOm"
    "s-~EB54&|O;6&L+hh--ZkDX+yqxXF6<he+h#1TbzJZbpR_R4!^5~)kQZwqa(Sbtx`%PA!)voy0)WJr1A&6!_a0v+;P)sQpqYKJ}L7Mk(!ghY19"
    "fl;E%mP%?CZyZ0meMx5E-0^Rm4;NQ2^tIWDy;^l*&U%eY&%$*~j^svf5-to3sFoj`WYBZ)K3}%Or!BbOQ}@aT`X`L%Mr|+AW^Rruk~(u`#@Xz~"
    "jXGP_41Hzp@#=%df|fna`f1~r3Q7g6okH}S)ZF#>-Ha!^v2*U0G^Dn66<@lbvqpSlz)YhrtAl6kd8c$F_TZy*owDK&2Q#Fc`8)O~2uNqt#h1PJ"
    "Ov~fN4n+CQc@|SPW>@iv)xPBn>wq)aisv^8ioPDbts*wP;P^(K@+_4=`3nU{%_omsH1+e%w)Psst?#E!&6=LOAU^-Z0hN98+&<@bc&}$3d3xtw"
    "Hojs0ss`^PsjnqAS8W?tHZA^Xl;x!5Yhz|yT;iUS*IcaM9i|iU_>tqq5$gP5GinRN5;ms?tB$zl;E}P|ecDW}$xjsg$1ikOysQ1(Vz2mOyY$@a"
    "JI;zNkr=jZt7NeHNj>6YiWS$?HzV9imuQObaXen{F}f|#hxxd%dY*mYkre_ppDPA_Vm3yM*q&bMbnZFtla*X<*6VicG`T-^Mi2Lu@j^`osRIP!"
    "3WH7d)hSwVcfQ>*ujs0zLGUth*`Qf`%i70#B;77JWtXQAAlANQqV~Mqeiq@y&suzsy|{T}VV&uaK^N4ktDEl_A3*#KxA{&VFhRie$O-Pq#oi)Z"
    "(<SGX`bw{vFvKA^Fd^lH<AJqV32yw#t2Tz@8{^#FPyMSBX1Q^FnBKaQdsFLJgQFV44>nYdxv?<(K*^3B;+H$lqj#7RQ>yK6qK!nTjpkbaopGaw"
    "T~aZXGP_mfzCWRCYQ^C@P4U&MTC$AVVjWq&!!fyNt=gLjV?{)!im6P!sB_?nM~zqV(ouGIbkmKOXsobZu2iI?*fQ(g97OxGZ*q{H{d|L&w*#_Q"
    "jg_j6a8X#+I`_pw+3OeP4tlm%VeqWo1~OMOM57dz#=V>H;?}V>&7U8(mKN-nvWu}vv^R1+AkcU{PVdb14~l|w68xn`j3`fwGuiZd*xnY8+XnGN"
    "mXE9G)DDxhlela2VZ`BQkMqQNtt&$HSMREqpRK>{u)$>EY3V#iO*dSd_o&IUCA?xv>a97er_N<GiLOx)&{!6I?&==RLr3q=-gj&87vY_oM2}mK"
    "9DRI?>m_-UJJGK3EBTs=TTXuU;Wbpr`})lFVb1yak*)=nDX!aZtx1Z$m3+Eqf>GTp>(WSp$;T>cv#-ZjycnLyUB(;mO6K&K>u0+*J4x8JwxZIZ"
    "u{+);jC}4f;TU$e#cjKrz0?K6wX#vOMoijqS>n}}7sIspBK(B5?L(@PxJ(S>t&Xqpm^bET&7z^+o35%G+1PZ1KU?Bx@WNE^Os&t%Nc^|}H^1os"
    "A!OyQRr=ffkxWclH#cAAkVr|~(VB9zFI^k`7kG&0xJw1wUiM#r&vbnFxvtdo(aS>%f|tYvK3J|d!BlDlGu=aEa>-;#_dNS7DLbnItt#U35QkKk"
    "J9lzZMr~wPp-*iwFI=Jhuv@I;mbw@3eO^e!kF)0CiAr&KJAmn0StwqXyth$FTc$-c^I<gaNB@|MBI)PmjG7~=KiF$-Rf|ShF4yd{l@Em@&E-z3"
    ">MP$``haoqa}N46((J`*!P}xqf*G0Dr{IbrE1akC*c%NwWs$}V%9`m>BrtoQKYHNpa3yOkyVT%M&F^^>GB*sXY&vr0K<WCtCFkV1BF-=_hK}|Q"
    "j%{$=6YRUMZA(RtcHmCsb%PXi@?)NuOilJzUYf;Y%(cd}>e@PiEdf`9KRms@me2U?{>Vt{bJZj6Wd}c8wCC;4P0L-Zm%0hBO=G#bP4mZ^mtN5x"
    ";@T6lCrESU&ZnpL%Gcc<L5vO160py^zw7pnd&udS!zq($HaLfPTq{1aYj1_t);TM}d_@=?qhI9t-TnGSNx0A`JMD|fNYxm8H?wK`)pWfb*qJ!V"
    "f-%nmKQ^tJ`p#=`+im^}XTq;Uu9<Pl`fiS--{~iBbq>v0lM~N<O-G4eS%2XmwCGWeYod6e2mi$9Q#38}<VV%#U*XX`s-oHHIihK>N8A}M|3Iw^"
    "+=f+eS2?D~ghgtozs;6d6YdePuJP@v;i2k2N5g6}Qq<qxTDm}4f@{N&h5D05mphyIAC#ZBk|}%e)$QE<qm<{B1rNICeeS}|V=3*Y8$S<>zi4oo"
    "-(-^7d{?f9pbyQhtHZc8H=L9@u+PvjW@3-K_}Hr^VTX#Mq(?qq_jws};C$S@Ksg+-jNQ^TDl|1#4zb7^Ii=wI=8RXfL*}i}@cdjmZi!g+<~78a"
    "SvzHRf7J09>^b{FM`!ATGuLyk;>#3wzp9`6@_pw#-iDZqYmeobNj%}NsN0ZeJ7ZGzXvIldb)Fk@Z}{_8Mfix=3n!S4v^Z-!v{@x+#nqaSoQ9wq"
    "0SEIVDvVF^BPUc}FYO#TOxo1#!0Sb=L^CF2v$x^$4d<R{r)wdpv35Dr$8AvSI(`uw(B!vgq|<oBqi&l}w!%S8uS{ztY;hCUkA<Oqs;1HYC9{8-"
    "8t;E42Z0cHZz&KsXoD*L!@+B4Z(R=oTVklg9at~p1cp-Y!pWz=r+srLiWAgZ$kRp$g!MZLAIZ9dNnqeL9HhBf??lO8QE(^0KJ$b1o%IkLhhsvS"
    "2>BT}!L9%VpM}%IM+iRFMdlw=4B(ulMG#p3AHw+wtU-|jA!R_02uO^a3m7_1Fv(v)ex1CIlCKjelYEWIdJj&f=~+K8!Q06}vgAb2%SHZ#(>)MS"
    "Sma&wf}$vnz@=l7Z)Lr+hm<>$UK|4S785|sIJiWh^h>0yaVGo;X8&2ggOL&fIA<+HnH&Z9Cxsh0(eHW^AU3jog3>kC$XNqKupV;K^pJt_k@6#d"
    "#d{E_m|$z*K-I`ek%GkO?qLE&X$b&XQqN{mkAgY}9zw1I3jZO80oDfIgRqnahZ_PslF53BNop(#_7V=(mPtTyqEP;<SNOX*iiD$9b^l2%4BqdH"
    "eKr&8CngS#AtU9(gyo`83gq5JfksiMr%_v#d=;lL0%$JOP9~*jIH>;s;(<SrE5!N~a4WqdfG98$Q+g{ENkP+M2lZgAr3PZbz+&NGXeiiKIMg8&"
    "LKuedbDAXMKP_#;`j4zM4nim+2zr|m5LYRLB=;7I;XsHePKl$pU>c|^g$?AZK;BR+K+#x$K|dd%fRw71WeEx_6ArNxT*u*nSXzxj3?hKmlS;wD"
    "BOHaVQitcUApxQc6A{Ev3}gM=%|J17`!Ns(7r`KKmP|+_M=%US!Aj!@d<a#<hofwHfEgeR67Nt9m^vmw7jpwFBFKFSL5_ZboG4E8qtfe_XAW}c"
    "v+2i~gMZelLU5?3B7P|AqesJ!v9!2{wP+}7lQD3X__$CMP97o#x%L=XGnBLkaI4V=`H^~$lX}iXF-k8{f~sgFO)9Vu1Q0*D(By}ZKt!%Q`a>BO"
    "@nfkk(eLs^q928C99yV<)mcLHqi?2<gt?$}=z>uKrBH;Rtq>p=EJ5IGTi2(U4F`ZhO1p1SHL!$KHv=s*g1v)?-;u2U-&*+l_r*hQLYzTPn<YXn"
    "mOugQ5KuS-&^1zuB#@Jv9HlG@N|{d#Xeb8onu$`z5Z;3UpeJyO=|L>(SCRGqypas)@0o)?dA=YEOnXog4OyaK&9)2TEDo$XiL(S`UL@1P@m}y?"
    "35<oO1Ovw@x!?d?$sfB(E)AFr0C{i+5G9MNq3G{`tRE90{yP#Se!JB<!#O`|V&FVk6lcInaEiC0kS!u?pMZK02IPU_+$`y`Obbd{B)Hw_I#Xbj"
    "2#AwV|8OQtsR4Ep9NIUCpLNLmhgI7DR-rl4Yy#nB*=i=_TYwpnl#8Wo&<i2xCM^uIL7+|0sRLXZI8cDQ;cU)Jk~sp(85$)hNhU{7|Ig1H{8K^n"
    "o;mm*>o7}r43=?)D%9)CQiKawP!uva;2J^O!rF*EIAt=3-pLV2udRXP2bd|qdw=rb97gu-)QJCql_CD}E<PsFgEE)^mk<U^988LwvI7$U)&N@t"
    "R+PztN>VLxNH}4<0MH)<cyBnxdf{aRrTn=6yZzR$d;auDEI!trB2X@rMX3=G1Ax{Mx?t2%)vSGo1GbKl?gEA~2uh?d&_G26dZ25;_T~Y9#(xA}"
    ";y)p}oV4`!XAb^~82-hXgS_Nr7Sa<KjzPl!2^v6s`b|uhK_y8GFvrvl6u+i?RiL4)cQ8qagH{D+(?*2&pYEss?iVkhvlvt-K#(zZumX7f2(4~J"
    "@9~BxjDwNUDk@w7;sZ1;GGSN>?+5?*BViH!m1RGVef#tAaAUpgeAIMN5H6ykc7Xk&kZdsF{6R>Gjvf&((n<O1l!H#%;{U%LfWJXkeliY&B5d5D"
    "0?^R4$5GhHM`9MiWQU*#c7z1%PvDb5Im58XZ@Sg~YiADr(T@JZGY5Hbgh9d(4r7#nwv%9mf<QQeu`DL!Ty*dS2oj~jl<){TijBZ1I{FWwhWKab"
    "^=}Ty;v;BdPq0t;Apsl%sD<=kRDOfHjet>L5bpw7NHSI?6*xoi{&_w9_woLlXAbuFjobjEQM}ht0sDoFd60oM!0CHU7(xHW?t=$A4aU9y7gX|p"
    "Z9I8dBEV=kLQsUBF+ox+0;ePEfMlXz8!~AmVp5%o(A&iSwQB$0Qw3fEp-~5idj*6XduK~iPw*Y3JGCJ?1ICUcf6^%aAD%h*rx^S<SVm9;90CnN"
    "g;L4zD;dvbP`N3BO4gC#7A9a#Abkg&V1ghxL<fj|gjN5?XAUAi4WM$qjf)`uV-=;tt|(3?D#%162uT19WI`ZEVFn4Nj8PbsrHCo`P6mT$41?)2"
    "yjQ9yoh+bIn=n#ArQK-IgI^d(A@!!RsT3>~6G92L%TE7G(9t@|JpIS~3Z_P2e4b9*GAX!1aVqFchHk*n`ye?EGb@x5F`0C-4geRKssl8P%rio`"
    "XMz}E4>XJH^e{q;23*9+pduUy3L+V7&_ij75mXuh!*LkBWjpKShwzbU9P-1-Oa_^az%g#tqOx`p6HJAC0~5zVfdG{dhbb<O*^=Kv2+==SA^sR<"
    "`V%%KetB8}i6UGmM)?8^@OPKExO+S8VOpL_;gEu6z>_Ap{*JK`f4?dJ^vuD(0COJFvXVhGm`Fev3>0WS4v+X@A~<!xIRQ`HK>MU-|C+K91oAJ="
    "9PEc&`YQ<@05MSCK`b8>#84R(grcZ`rIMLboZxUO?7up5@MrV<ub(-{jZ=YR6lI`2C<!D46==XwD!&iUT_LFC|NnIi<sW|#H%Tz@z7-ZYh<yS;"
    "MrmtA75{J!UJ$<vYY@NK+C+ah74gU7>Bl?xKoJQ}1~!5DVxkz1l185i{aW-}V?g}<C;e3j=)Za9AUCPn7^qT#S!b$ziw>i~gw_8a-WTx?cLfib"
    "B0{N1BCJ9IKjCDt6v0ku5<f!SU!OVn%?X3ZFV7tOneq4)0qDn>gM8#lGs&<#Yejp=92trby;TUre}XdqH0443E70R7**gQHj`E_;6k>uxMNZ{>"
    "zdCd9zlg}hU&{7};qnq>h6b=T4B!=p!t50OGdTTeHOpT@*B_iY_?O}#*fA7<)^znR`40xtp@07DzMAmunS;NHjP)a-MEnjWew$(CN1<zpQhbbw"
    "{#Hx=_{_oI7@t2rbMU7C_0t>pfDeZeFiQVRlJyTZ9r4fh?jL*!Fd(1A$e0E5|0DMIkI<Y4R?xDLmHA(o&;M~XivSrCz;OI8I2`deviPkv{%2<n"
    "@-hg5_?va=XP^W5qcaElITPZyxh;OYKM?-CcJ()SL;Rf<6Tc*NzkL7~C`l%W9t5HCZU9SAI){t)@lFAwgJtgUR~**A<8&E9pN~XoSVt+^3+u2^"
    "s>}eTuOn305*AQ1aViHvzeWZAV9bc1%2`RG4gaSfi@>-FIW9hoz_1>wSBCVo7z_qUS;!Mv$*ev`Ft|`EgGOavQII9UQCKkyb0$>HCIa0RDsD*?"
    "h(pdt&@pnHN*%DPo~Xz!>FdGcv~f6e7zZS1X;G_0I!ZVK3rS(poC#YE$Ttg-@e?NLO|UpN&Ok5*>qEIfMGRS+iZKZW-Mc|Okc=o1-Q+MZ29BXz"
    "JRpBhz*q#6>c?S81qAe|GC3v;Y~s|yk+~s|1HnmRz$6C*E52X~8&U?C!Y1qDSfe0|bP!mlLuLCxJhlggoee<V{5TU<XrsVQK<TC(@JVz@KGAz{"
    "HJLXjsD=kx=ej{zI4K>ByH61ZTueHmK>Hmyoh+qw4F+B?(iI0IXR?=*TrVa<hm0xxgh?VMN=M2m3G;!f5U>pxWZr~o$N{54QMkyYLSO`}lfYqt"
    "7dy!h)(8}<!|8(1DY%WnMXM1R&nD=ycGy%yMT|gb8P+xt;G;0AXa$7%shT}1ici&R6O?ihzzc<~Dgp?>Aji#MfPzU_UJ4`ZI7YjWC<s)rW(gD="
    "C<g5Cf!!%EO@SgkP&^>NNFfQJmI!O35jaApKM=f!90HT-K?2oB<dlG0fl;{%pj%WE9uE8GsFp7j6y=~)!T@LaVXXHvpqI_0k{AeGV2y*;Gn|aY"
    "vStUj3rG_XRFei3hy}ej<W^z=G+=@fKB}UgNwW@&919B-p=z^{iJ%k<r}Pg)C_DtI0?-oz@){(lFxfaoXMFf@9OfQCs}x<+%T|9<DqtiSRaXLA"
    "+KAqK85@j2D<MU4VYUe7I&r!=iNsY5R`Ih$$UuPVVWfO<Dm#J$U80ITVdx%*2^N?hBJ=JzzyKgTesD9{1p@>Cs-c)<D;o6|1)w&8Za%7H2nX8>"
    "$dk1+7=^Sby?qg?Q<B`B7**6ptyVXgNkN%7yOE77eB*-k&nQk+z4cA8uw6HhR$|=@yVyY0J|A3vQmJ8EA(M<$QN3CeelW;SK%v(_Aw69Zg_9~w"
    "PMt}%3KC$m&{gRG$UuGxmdH|jkgDy$NqI8iJ||fFoGxR*>HP{TUQjAE#~KX=J7LK8^OOEIAo_GYE(>{>wB$%UK;f2xn8Ct!vR?_*|DiC=1?rc{"
    "nUVTV?Pj3mU|C5;Afb`$sX@Vh1mI0oMH4W|#sq(N5F?wPAO(Oe53nB)3XAI1BL5R)p$0)Wy%F%^nJ5emu>{CuFxlNr1SJc02UTy61=vcU<O9|k"
    "v%Z4_6Grt}b;C_cZ3eWD<4&3%kR$}!Mq(W~ZkUZF8x)unpn(Jh@ceOr*yIc;mciycIEulLeJ?2>=;R@_1!+>yHvmV_Wz=v+7=lCd19uU-U>X+H"
    "(dTW`cn>!=#(;)~p!PZjQ@#S^CPv{d2Ad0fK4>^2Gxr#j1jVyp;W3C%^}tdFf<9j!qcWnP9+XN?K$PgFa+oxJz$QIN0SMRzLy4XBGzK)S<W}P%"
    "XlMncNUV{PjRrW;1Eh;Wg+@WF41)#**g2MTFfe{F2bu|x>PHt4!gn(u9AVIkuzu`;<>UZU$qB%wI}~S^FOupE%sC1>o0+hdfps%!n-Cl>CqE^A"
    "3~m-W_YI@<001xmmJAd;31ALMYe*m?*qjg6c!Ty=x`+$3yLQ93P%6X3*yU}I_7XrDU<MpzSA9Y1O}2qhu9N^(|3>wcQh!4hLouY6Lz7IFU6(=C"
    "?Smc&I{Qu08VGc(*|AIyX(YSos60aR1gPj#?+(I5D0Kt77-}xNK!!Cp23dT?gVF1UQ1$EpTTy~t(FVmtu_3xS6vgS?0zjH-d4Ux-Fl$7$8?XzM"
    "*lo%PMcfFww;rXug5Lc{_0D3103ex69HFQJK^BsO3>;nXfI$n4Qh$LO1@TS_`$2sS8xa7upg@d77meO9n@N!_ss$8~O(=bGlTh_p6e$Ib7A(kR"
    "Z5omUz^WsXQerS)P6-jGNI5KuN7)bo@t&$Fg&p7+<)T2ur2G@ACXk{lbSDBN>p1&R0%{?81K6w!yi~;|RDamD3aJ5s(L9-^LiFdMNS`8dntT&9"
    "abXfvuOVIPND#f!2FMIc8PVQqEb37xO^x`0lyM3cnLuSBRG~P|9uon{G2Hh(uvUY1<>=Z#uv0(<JVC`^Fr2-U>F##2aUCbvr8xvuYY8D8nrD6%"
    "4B!|-wYd|NHKf!ECwdQ?U_#Ibq!*`1ImxX_x&e1EYYjk$AuJ(gQf>%>LMq1u1{rkTvz-x?UH?OW6Cj;VZUCM*>=6g|F`>7EfKGB0fklCoCgN0K"
    "BuP?W<rm6iv0akLV<_kp0B#;RPH;#9iUZ;WYEOapOq)K)tPm#cj|zY_=R!cMbT<$>3+ZvHKMjY*216-ohp>yKfE$7V28lw34)h<RnowbbA<;{o"
    "XjOwpZBSV@j5f+FnF^3nWg$Mf>agdP^4sZZB8r4jz7~eSrcV^ejVfNC9L3(&I-J465U?VkERJCN_RwLWVi*`f0S%Mj>tT(Gh39Yqz~;hnwnGld"
    "4(+LfIy*?`pokEv;gsze5Kv&0gT#eU?2i-<ic@#s>^dAuwtVDy7^LljyB$CR#&%tCwgJJpXipEPs>vwa!4QhD^x5S&?Szm>0s2Yk!&peGOSjm8"
    "u?qkug#y2iVj^VIA{oX&>EbL36X41+fqM!mD$G5xh7VSsiBZ-HcAG+629w7CJ|P%N5fsSz39=Ie1LT2#%SrV(W02@Fsd{1@q4g1_^+=}>9612R"
    "g;T5wCV4S{R?wuu^9sndg{B0j^n_$=px7S=EyASF!KBYMK@iHTrHmikji6x>U^D?75o#4l3Qq+s;29~9abr{g8`%+yGhn9+&?8iUGW$JrR+jD3"
    "5NNNj3|uox^{Ar?Q1*Ev1j3F*AUGAhfz_f=`QQ{#oIx{R0jhNz$0>{?X9D_@5H_6x@j@n<FQ&V!sRK120cFD*lUfS;F3RJj=?MnJ#)m?CjI*s7"
    "*e4j>wh7@LP!~wBP^#(%9&SSA=&7&>g~J349YRF}vI8+k*1du_JGx1A6jAr$1kIsHcFCF=6N3|iqhqZO3Ct}0BO@+w+W{*<HAvG=6)a5#?3jyU"
    "*-$+Y99j*cPq2?}{{kBt7E96x60uEepF$J-8?T1_H*t6|7#Jn3JeUVYa!PP|3;``Y-GfX8I#H^~0fD{{gh~`jn~uUzPB6qE*4?~7;0zKUXt6M<"
    "zysA6Le3P!=^_!DAK)lXFBKW=WM7~H1Q6(e_6U%g%3uJ01B6~#8<#SVC|Ep%Iy!`OSwKLTHlQeNKWOt##UH6tf#A~ckzjyfC{0x<_XGz)N~$*l"
    "19lXF6{9E}H^A6#6m_%^q?S0r&Nv9b@v+qxqa=a@9}UFy5O}Nr$__k{(n5hRL(_V4$gtuVrHYHm2Lp8`o9}^E;eBehQQCQd#vjs20tVMu+6Q(Q"
    "LUy$>5Q45|0psVRDj%3sl`gf35b9hU+N)xp%K=<7u)|OwB#KevIKigd{O|!xI)DSFM_OVWhUamFb^+KGsW@%HFz5=A5f)09P!`?C>84t^kYt+("
    "26YjqBHb`=0W=&%>C^;*QTqulGEi%N0tUHYl!5ZJfz+u_M5x#tPEin;QDGTzl#&P?qUS-`1q<vp70Tzv>27N_4zdHzw8RLyi<ln_4hN^#fT5x^"
    "U!)s=m=G>-HY3LYEkUW{Jy@@CgFyjvK`Ap8|HUavM=2W$n`{Z3`s=0yt%ZERlfocqVlYlg^e}N)_=O_9!A#hELeQQyxX#<lwm=9QMEC$ekwc<<"
    "29({u!#-PypgLet=&SWY1QnVfM?#+#M1_{<Fp~fXF47@6O32i4WWdBTNJ~sEE|cA_NC<$sT@v}2Fs_Zz5oxmBiU2*y1a;;ZoDDw=F9PY)$FuYn"
    "enAR>(pXB6u?G+_r~Pv}ng=7fB=;o`8Uwh4@bm^Zzo~Gff)zO3b5978Nec`dxdr(f9Uf+fcF93=p)mXa5s!_6v<DB62_6T)fYCz`?jjv!jN0B9"
    "KeV0%eV!QD9u&TlO#>JcM7fz%K#KmWa(q-dFyLq~?njzKeu^|>G=Cs>GMV85E&$cD!065Tk%X2_A5cC@&b-iQvh;-U{{TRf@>B")


def three_qubit_certificate():
    w = paulis(3)
    nxt = {0: 0, 1: 2, 2: 3, 3: 1}
    img = [w.index((nxt[p[2]], nxt[p[0]], nxt[p[1]])) for p in w]

    def move(v, shift=0):
        out = list(v)
        for i, j in enumerate(img):
            out[j + shift] = v[i + shift]
        return out
    K, L = [], []
    for a, (k, l) in enumerate(zip(K_GEN, L_GEN)):
        k, l = [Fr(x, K_DEN[a]) for x in k], [Fr(x, 2 ** 22) for x in l]
        for _ in range(3 if a < 8 else 1):
            K.append(k)
            L.append(l)
            k, l = move(k), move(l, 1)
    sg = [3 * (i // 3) + (i + 1) % 3 if i < 24 else i for i in range(26)]
    z = [(i, j) for i in range(26) for j in range(i, 26)]
    pos = {q: a for a, q in enumerate(z)}
    mp = [pos[tuple(sorted((sg[i], sg[j])))] for i, j in z]
    raw = zlib.decompress(base64.b85decode(P_GEN))
    half = len(raw) // 2
    vals = iter(int.from_bytes(bytes((raw[i], raw[half + i])), "little", signed=True) for i in range(half))
    P = [[None] * 351 for _ in range(351)]
    for i in range(351):
        for j in range(i, 351):
            if P[i][j] is None:
                x, u, v = Fr(next(vals), 2 ** 14), i, j
                for _ in range(3):
                    P[u][v] = P[v][u] = x
                    u, v = mp[u], mp[v]
    return K, L, P



# ---------- three-qubit Pauli settings ----------
def commute(a, b):
    return sum(1 for x, y in zip(a, b) if x and y and x != y) % 2 == 0


def foursets():
    P = paulis(3)
    out = set()
    for a, b, c in itertools.combinations(P, 3):
        if commute(a, b) and commute(a, c) and commute(b, c):
            d = tuple(x ^ y ^ z for x, y, z in zip(a, b, c))
            if any(d):
                out.add(frozenset((a, b, c, d)))
    return out


def fourset_witness(q):
    """Rank-2 traceless combination of four commuting Pauli words whose product is +-1."""
    a, b, c, d = (pauli_op(p) for p in sorted(q))
    abcd = mm(mm(a, b), mm(c, d))
    s = abcd[0][0][0]                     # +1 or -1
    A = madd(madd(a, b), madd(c, scal(s, d)))
    return A if crank(A) == 2 and trace(A) == 0 and hermitian(A) else None


SET3 = list(itertools.product((1, 2, 3), repeat=3))


def covers(q):
    return sum(1 << i for i, s in enumerate(SET3)
               if any(all(x == 0 or x == y for x, y in zip(p, s)) for p in q))


def hitting(rows, budget, banned=0):
    """True if at most `budget` settings meet every row (complete search)."""
    if not rows:
        return True
    rows = sorted((r & ~banned for r in rows), key=lambda r: bin(r).count("1"))
    if rows[0] == 0:
        return False
    used = c = 0
    for r in rows:
        if not r & used:
            used |= r
            c += 1
    if c > budget:
        return False
    deg = [sum(r >> i & 1 for r in rows) for i in range(27)]
    if sum(sorted(deg, reverse=True)[:budget]) < len(rows):
        return False
    for i in sorted((i for i in range(27) if rows[0] >> i & 1), key=lambda i: -deg[i]):
        if hitting([r for r in rows if not r >> i & 1], budget - 1, banned):
            return True
        banned |= 1 << i
    return False


def direct_test(K, L):
    """Evaluate Tr[(2A^3 - Tr(A^2)A) L(y)] without the polynomial code. It must be positive."""
    ops = [pauli_op((0,) * 3)] + [pauli_op(p) for p in paulis(3)]
    x = 1
    for _ in range(20):
        y = []
        for _ in K:
            x = x * 1103515245 % 2147483647
            y.append(x % 7 - 3)
        co = lambda M: [sum(c * v[j] for c, v in zip(y, M)) for j in range(len(M[0]))]
        mats = []
        for v in ([0] + co(K), co(L)):
            M = [[(0, 0)] * 8 for _ in range(8)]
            for c, o in zip(v, ops):
                M = madd(M, scal(c, o)) if c else M
            mats.append(M)
        A, B = mats
        A2 = mm(A, A)
        if 2 * trprod(mm(A2, A), B) - trprod(A, A) * trprod(A, B) <= 0:
            return False
    return True


def parse_q(obj):
    return [[(Fr(str(x[0])), Fr(str(x[1]))) if isinstance(x, list) else (Fr(str(x)), Fr(0)) for x in r] for r in obj]


def load(path):
    o = json.load(open(path))
    n, S = o["qubits"], o["settings"]
    if not isinstance(n, int) or not 1 <= n <= 4 or not S or not valid_settings(S, n):
        raise ValueError("bad settings")
    return o, n, S


def main_file(mode, path):
    try:
        o, n, S = load(path)
        if mode == "--ambiguous":
            ok = is_ambiguous(S, parse_q(o["Q"]), n)
            msg = "these %d settings do NOT identify every pure state" % len(S)
        else:
            f = lambda M: [[Fr(str(x)) for x in r] for r in M]
            ok = certificate_ok(S, n, f(o["kernel"]), f(o["L"]), f(o["P"]))
            msg = "these %d settings identify every pure state of %d qubits" % (len(S), n)
    except (ValueError, KeyError, TypeError, IndexError, OSError, ZeroDivisionError) as e:
        ok, msg = False, "malformed input: %s" % e
    print(("ACCEPTED: " + msg) if ok else "REJECTED" + ((": " + msg) if msg.startswith("malformed") else ""))
    return 0 if ok else 1


def main():
    print("== A. One qubit: 3 settings are needed and enough ==")
    P, rows = data_rows([word("X"), word("Y"), word("Z")], 1)
    check("three axes X, Y, Z give rank 3, so no ambiguous pair exists", rrank(rows) == 3)
    a, b = (1, 2, 0), (3, 1, 1)
    c = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
    Qc = [[(0, 0)] * 2 for _ in range(2)]
    for k in range(3):
        Qc = madd(Qc, scal(c[k], SIG[k + 1]))
    check("two axes a, b fail: the pair along a x b is ambiguous", is_ambiguous([[a], [b]], Qc, 1))

    print("== B. Two qubits: 5 settings are enough ==")
    K, L, PP = two_qubit_certificate()
    P, rows = data_rows(FIVE, 2)
    check("the five settings give 11 independent numbers; 4 free parameters remain", rrank(rows) == 11 and len(K) == 4)
    check("exact sum-of-squares certificate: no nonzero matrix with zero data has rank <= 2",
          certificate_ok(FIVE, 2, K, L, PP))

    print("== C. Lower bound 5: four settings fail (examples; general proof in [1]) ==")
    four = [word("XX"), word("YY"), word("ZZ"), word("XY")]
    T = [[0, 0, 0], [0, 0, 1], [0, 1, 0]]
    Q2 = [[(0, 0)] * 4 for _ in range(4)]
    for i in range(3):
        for j in range(3):
            if T[i][j]:
                Q2 = madd(Q2, scal(T[i][j], pauli_op((i + 1, j + 1))))
    check("XX, YY, ZZ, XY: the matrix YZ + ZY is an ambiguous pair", is_ambiguous(four, Q2, 2))
    Q3 = kron(Q2, [[(1, 0), (0, 0)], [(0, 0), (0, 0)]])
    ext = [s + [t] for s, t in zip(four, [(1, 0, 0), (0, 0, 1), (1, 1, 1), (0, 2, 1)])]
    check("the pair stays ambiguous when a third qubit in |0> is added", is_ambiguous(ext, Q3, 3))

    print("== D. Three qubits: 7 settings are enough ==")
    K7, L7, P7 = three_qubit_certificate()
    P, rows = data_rows(SEVEN, 3)
    check("the seven settings give 37 independent numbers; 26 free parameters remain", rrank(rows) == 37 and len(K7) == 26)
    check("exact sum-of-squares certificate: seven settings identify every pure three-qubit state",
          certificate_ok(SEVEN, 3, K7, L7, P7))
    check("independent test: f(y) > 0 by direct matrix products at 20 integer points", direct_test(K7, L7))

    print("== E. The usual 2n+1 = 7 settings fail ==")
    std = [word(w) for w in ("ZZZ", "XZZ", "YZZ", "ZXZ", "ZYZ", "ZZX", "ZZY")]
    gp, gm = ket([1] + [0] * 6 + [1]), ket([1] + [0] * 6 + [-1])
    QG = madd(outer(gp), outer(gm), -1)
    check("ZZZ and its six one-site changes do not separate |000> + |111> from |000> - |111>",
          is_ambiguous(std, QG, 3))

    print("== F. Pauli axes only: 13 settings are the minimum ==")
    F4 = foursets()
    check("945 commuting four-sets with product +-1", len(F4) == 945)
    check("each four-set contains a traceless rank-2 matrix, so one of its words must be measured",
          all(fourset_witness(q) for q in F4))
    masks = {covers(q) for q in F4}
    masks = [m for m in masks if not any(o != m and o & m == o for o in masks)]
    T13 = "XXZ XYX XYY XYZ XZX YXX YXY YXZ YZX YZY ZXZ ZZX ZZY".split()
    T19 = "XXZ XYZ XZX XZY XZZ YXX YXY YYX YYY YZX YZY YZZ ZXX ZXY ZXZ ZYX ZYY ZYZ ZZX".split()
    enc = lambda W: sum(1 << SET3.index(tuple("XYZ".index(c) + 1 for c in w)) for w in W)
    check("13 listed settings meet all four-sets (enough by [4])", all(m & enc(T13) for m in masks))
    check("the published 19 settings meet all four-sets", all(m & enc(T19) for m in masks))
    check("complete search: no 12 Pauli settings meet all four-sets", not hitting(masks, 12))
    check("control: the search finds a solution with 13", hitting(masks, 13))
    check("control: each 12-element subset of the 13 fails",
          all(not all(m & enc(T13[:i] + T13[i + 1:]) for m in masks) for i in range(13)))
    print("== G. Negative controls (each input must be rejected) ==")
    zero = [[0] * 16 for _ in range(4)]
    check("two-qubit certificate with L = 0", not certificate_ok(FIVE, 2, K, zero, PP))
    bad = [r[:] for r in PP]
    z2 = [(i, j) for i in range(4) for j in range(i, 4)]
    p, q, r = z2.index((0, 0)), z2.index((1, 1)), z2.index((0, 1))
    bad[p][q] += 10 ** 4
    bad[q][p] += 10 ** 4
    bad[r][r] -= 2 * 10 ** 4
    check("two-qubit certificate with a changed P that keeps the identity but is not positive", not certificate_ok(FIVE, 2, K, L, bad))
    check("certificate used for a different fifth setting", not certificate_ok(FIVE[:4] + [word("XY")], 2, K, L, PP))
    check("certificate used for the first four settings only", not certificate_ok(FIVE[:4], 2, K, L, PP))
    neg = [[-x for x in r] for r in PP]
    check("certificate with the sign of L and P reversed",
          not certificate_ok(FIVE, 2, K, [[-x for x in r] for r in L], neg))
    check("three-qubit certificate used after one axis is changed",
          not certificate_ok(SEVEN[:6] + [[(1, 1, 1), (1, 2, 1), (2, 1, -1)]], 3, K7, L7, P7))
    check("the first six of the seven settings: certificate is not accepted",
          not certificate_ok(SEVEN[:6], 3, K7, L7, P7))
    check("YZ + ZY is not ambiguous for the five good settings", not is_ambiguous(FIVE, Q2, 2))
    check("GHZ pair is not ambiguous once XXX is measured", not is_ambiguous(std + [word("XXX")], QG, 3))
    check("rank-4 matrix XYZ is not a pair of pure states", not is_ambiguous(std, pauli_op((1, 2, 3)), 3))
    check("matrix that is not Hermitian", not is_ambiguous(std, [[(int(i == 0 and j == 7), 0) for j in range(8)] for i in range(8)], 3))
    check("zero matrix", not is_ambiguous(std, [[(0, 0)] * 8 for _ in range(8)], 3))
    check("setting with a zero axis", not valid_settings([[(0, 0, 0), (1, 0, 0)]], 2))

    print()
    print("Scope: whether 6 settings can work for three qubits is NOT decided here.")
    print("%d passed, %d failed" % (PASSED, FAILED))
    print("RESULT: " + ("ALL CHECKS PASSED" if not FAILED else "FAILED"))
    return 1 if FAILED else 0


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] in ("--ambiguous", "--certificate"):
        sys.exit(main_file(*sys.argv[1:]))
    if len(sys.argv) != 1:
        sys.exit(__doc__)
    sys.exit(main())
