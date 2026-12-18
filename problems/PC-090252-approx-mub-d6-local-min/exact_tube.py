"""Verify a uniform quantitative lower bound transverse to the phase family.

Uses only Python integers, the real field Q(sqrt(3),sqrt(11)), and positivity
of Bernstein coefficients on short intervals. See proof.md for all scalings.
"""

import sys
from math import comb, isqrt
from pathlib import Path

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from exact_local import (
    I,
    O,
    Z,
    add,
    adj,
    check,
    con,
    diagonal,
    grams,
    ii,
    inner,
    mat,
    minus,
    mm,
    mul,
    one,
    order,
    plus,
    product,
    rg,
    scale,
    times,
)


def numerator(k):
    # tan(phi/2)=k/12. N clears denominators in the Gram entries.
    h = 144 + k * k
    N = 96 * h
    z = (scale(one, 144 - k * k), scale(one, 24 * k))

    def signed(i, j):
        return (0, 1, -1)[(j // 2 - i // 2) % 3]

    G = [
        mat(
            lambda i, j, A=A: times(
                A[i][j], [(scale(one, h), O), z, con(z)][signed(i, j)]
            )
        )
        for A in grams()
    ]
    B, V = G[0], adj(G[2])
    check(mm(mm(G[0], G[1]), G[2]) == diagonal((scale(one, N**3), O)), "cycle")
    check(
        all(mm(adj(M), M) == diagonal((scale(one, N * N), O)) for M in G), "unitarity"
    )
    # Upper triangle of 96*N^4 times the matrix of the quadratic form.
    Q = [[O] * 60 for _ in range(60)]

    def outer(x, weight):
        t = [(j, v) for j, v in enumerate(x) if v != O]
        for ix, (j, v) in enumerate(t):
            y = mul(weight, v)
            for l, w in t[ix:]:
                Q[j][l] = add(Q[j][l], mul(y, w))

    def abs2(x, weight):
        outer([z[0] for z in x], weight)
        outer([z[1] for z in x], weight)

    def coords(U):
        return [U[i][j][s] for s in [0, 1] for i, j in order]

    # Infinitesimal common row phases and angular velocity, in right coordinates.
    for l in range(7):

        def dot(U, l=l):
            def term(i, j):
                d = int(i == l) if l < 6 else signed(i, j)
                return times([Z, ii, minus(ii)][d], U[i][j])

            return coords(mm(adj(U), mat(term)))

        outer(dot(B) + dot(V), scale(one, 96 * 4))
    # Eadj = 2 E^dagger
    rt3 = (0, 1, 0, 0)
    Eadj = mat(
        lambda i, j: I if i == j else (scale(rt3, i - j), O) if i // 2 == j // 2 else Z
    )
    # Columns of dG and of V Y E^dagger - B X. V denotes the third basis.
    DG = [[] for _ in range(3)]
    df = []
    for j in range(60):
        a, b = order[j % 15]
        u = I if j % 30 < 15 else ii
        M = diagonal(Z)
        M[a][b], M[b][a] = u, minus(con(u))
        if j < 30:
            dB = mm(B, M)
            DG[0].append(dB)
            D = mm(M, G[1])
            DG[1].append(mat(lambda i, l, D=D: minus(D[i][l])))
            DG[2].append(diagonal(Z))
            df.append(mat(lambda i, l, dB=dB: minus(plus(dB[i][l], dB[i][l]))))
        else:
            DG[0].append(diagonal(Z))
            DG[1].append(mm(G[1], M))
            D = mm(M, G[2])
            DG[2].append(mat(lambda i, l, D=D: minus(D[i][l])))
            df.append(mm(mm(V, M), Eadj))
    for i, l in product(rg, repeat=2):
        # tau=(15-sqrt(33))/24. The map in df has an extra factor 2.
        abs2([X[i][l] for X in df], scale((15, 0, 0, -1), N * N))
        for a in range(3):
            dg = [X[i][l] for X in DG[a]]
            if i // 2 == l // 2:
                p = (-3, 0, 0, 1) if i == l else (6, 0, 0, 0)  # 6 P
                abs2(dg, scale(p, -16 * N * N))
            if i // 2 != l // 2 or i == l:
                # J = 2 Re(conj(G) dG)
                outer([inner(G[a][i][l], x) for x in dg], scale(one, 96 * 20 * 4))
    for j in range(60):
        Q[j][j] = add(Q[j][j], scale(one, -72 * N**4))
    return [Q[j][l] for j in range(60) for l in range(j, 60)]


def bernstein(a, b):
    # 8! * choose(8,m) times Bernstein control value m on [a,b].
    samples = range(-4, 5)
    weights = []
    for k in samples:
        v = [(-1) ** (4 - k) * comb(8, k + 4)]
        for j in samples:
            if j == k:
                continue
            v = [(a - j) * x + (b - j) * y for x, y in zip(v + [0], [0] + v)]
        weights.append(v)
    return list(zip(*weights))


def positive(A):
    # Certify by integer lower bounds in Loewner order. No numerical eigensolver.
    d = 60
    q = 10**30
    roots = [isqrt(t * q * q) for t in (1, 3, 11, 33)]
    error = max(sum(map(abs, x)) for x in A)
    it = iter(A)
    M = [[0] * d for _ in range(d)]
    for i in range(d):
        for j in range(i, d):
            M[i][j] = sum(a * b for a, b in zip(next(it), roots))
        M[i][i] -= d * error
    # Rounded Schur complements. Each rounding changes an entry by < 1.
    for k in range(d):
        p = M[k][k]
        if p <= 0:
            return False
        for i in range(k + 1, d):
            for j in range(i, d):
                M[i][j] -= M[k][i] * M[k][j] // p
            M[i][i] -= d
    return True


def verify():
    samples = [numerator(k) for k in range(-4, 5)]
    entries = list(zip(*samples))

    def prove(a, b, depth=0):
        for weights in bernstein(a, b):
            A = [
                tuple(sum(w * t for w, t in zip(weights, x)) for x in zip(*v))
                for v in entries
            ]
            if not positive(A):
                check(b - a >= 2, "need finer subdivision")
                m = (a + b) // 2
                return prove(a, m, depth + 1) + prove(m, b, depth + 1)
        return [(a, b)]

    intervals = prove(-4, 4)
    print("EXACT positive Bernstein matrices on k=12 tan(phi/2) intervals", intervals)
    print("EXACT uniform transverse quadratic bound > 3/4")


if __name__ == "__main__":
    verify()
