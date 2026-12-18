"""Exact rank check for the full circle via the linearized cyclic identities."""

import functools
import operator
import sys
from pathlib import Path

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from exact_local import (
    O,
    add,
    check,
    grams,
    ii,
    minus,
    mul,
    primitive,
    product,
    recip_num,
    rg,
    scale,
    sub,
    times,
)


def split_matrices():
    g = grams()

    def blank():
        return [[O] * 108 for _ in range(216)]

    L, R, T = blank(), blank(), blank()
    for i, j, k in product(rg, repeat=3):
        h = times(times(g[0][i][j], g[1][j][k]), g[2][k][i])
        ids = (6 * i + j, 36 + 6 * j + k, 72 + 6 * k + i)
        if len({i // 2, j // 2, k // 2}) == 3:
            q = times(ii, h)
            if (j // 2 - i // 2) % 3 == 2:
                q = minus(q)
            pieces = ((R, h), (T, q))
        else:
            pieces = ((L, h),)
        for M, z in pieces:
            for r in ids:
                for s in ids:
                    M[r][s] = add(M[r][s], z[0])
                    M[r + 108][s] = add(M[r + 108][s], z[1])
    return L, R, T


def basis(A):
    # Fraction-free sparse row operations. Normalize by the integer content.
    piv = {}
    for row in A:
        r = {j: v for j, v in enumerate(row) if v != O}
        while r:
            j = min(r)
            if j not in piv:
                inv = recip_num(r[j])
                piv[j] = dict(zip(r, primitive([mul(inv, v) for v in r.values()])))
                check(piv[j][j][1:] == (0, 0, 0) and piv[j][j][0] != 0, "bad pivot")
                break
            B = piv[j]
            p, q = B[j][0], r[j]
            r = {k: scale(x, p) for k, x in r.items()}
            for k, x in B.items():
                t = sub(r.get(k, O), mul(q, x))
                if t == O:
                    r.pop(k, None)
                else:
                    r[k] = t
            r = dict(zip(r, primitive(r.values())))
    return piv


def annihilate(L, R, T, K):
    n = 108
    # Project the linear system L h + R u + T v = 0, K u = K v = 0 onto h.
    rz = [O] * n
    A = [r + rz + rz for r in K] + [rz + r + rz for r in K]
    A.extend(r + t + l for r, t, l in zip(R, T, L))
    P = basis(A)
    return [[d.get(j + 2 * n, O) for j in range(n)] for p, d in P.items() if p >= 2 * n]


def verify():
    L, R, T = split_matrices()
    K = []
    for dimension in [45, 30, 24]:
        K = annihilate(L, R, T, K)
        check(108 - len(K) == dimension, "wrong projected dimension")
        print("EXACT phase restriction dimension", dimension, flush=True)

    # On ker K the column spaces of L and R coincide, independently of T.
    def restricted(*Ms):
        n = len(Ms)
        zero = [O] * 108
        A = [zero * i + r + zero * (n - i - 1) for i in range(n) for r in K]
        A.extend(functools.reduce(operator.iadd, rows, []) for rows in zip(*Ms))
        return len(basis(A)) - len(K) * n

    results = [restricted(*Ms) for Ms in ((L,), (R,), (T,), (L, R), (R, T))]
    print("EXACT image ranks L, R, T, [L R], [R T]", results)
    check(results == [6, 6, 6, 6, 12], "bad image ranks")
    print("EXACT phase certificate passed")


if __name__ == "__main__":
    verify()
