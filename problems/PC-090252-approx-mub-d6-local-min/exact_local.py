"""Exact finite part of the local minimum proof. No floating point or packages.

The coefficient order for real scalars is (1, sqrt(3), sqrt(11), sqrt(33)).
All linear algebra uses integers, clearing denominators as needed.
"""

from functools import reduce
from itertools import combinations, product
from math import gcd, isqrt


def check(test, msg):
    if not test:
        raise ArithmeticError(msg)


O = (0, 0, 0, 0)
one = (1, 0, 0, 0)


def neg(x):
    return tuple(-i for i in x)


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(x, k):
    return tuple(a * k for a in x)


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (
        a * e + 3 * b * f + 11 * c * g + 33 * d * h,
        a * f + b * e + 11 * (c * h + d * g),
        a * g + c * e + 3 * (b * h + d * f),
        a * h + d * e + b * g + c * f,
    )


def recip_num(x):
    # Multiply the other three field conjugates.
    a, b, c, d = x
    return mul(mul((a, -b, c, -d), (a, b, -c, -d)), (a, -b, -c, d))


def positive(x):
    # lower rational enclosure based on exact integer square roots
    q = 10**36
    return (
        sum(
            v * (isqrt(id_ * q * q) - (0 if v >= 0 else -1))
            for v, id_ in zip(x, (1, 3, 11, 33))
        )
        > 0
    )


def primitive(row):
    g = gcd(*(a for x in row for a in x))
    return [tuple(v // g for v in x) for x in row] if g > 1 else row


def kernel(M):
    """Row reduction over the field, keeping a separate scalar per row."""
    A = [primitive(row) for row in M]
    n = len(A[0])
    pivots = []
    for j in range(n):
        k = len(pivots)
        choices = [i for i in range(k, len(A)) if A[i][j] != O]
        if not choices:
            continue
        i = min(choices, key=lambda i: sum(abs(v) for v in A[i][j]))
        A[i], A[k] = A[k], A[i]
        inv = recip_num(A[k][j])
        row = A[k] = primitive([mul(inv, x) for x in A[k]])
        check(row[j][1:] == (0, 0, 0) and row[j][0] != 0, "bad field inverse")
        for i, B in enumerate(A):
            if i == k or B[j] == O:
                continue
            A[i] = primitive(
                [sub(scale(x, row[j][0]), mul(B[j], y)) for x, y in zip(B, row)]
            )
        pivots.append(j)
    N = []
    for col in range(n):
        if col in pivots:
            continue
        from math import lcm

        v = [O] * n
        den = lcm(*(row[j][0] for row, j in zip(A, pivots)))
        v[col] = scale(one, den)
        for row, j in zip(A, pivots):
            v[j] = scale(row[col], -den // row[j][0])
        N.append(primitive(v))
    for row in M:
        for v in N:
            check(
                reduce(add, (mul(x, y) for x, y in zip(row, v)), O) == O,
                "nullspace check",
            )
    return N


# Complex numbers are ordered pairs of real field elements.
Z = (O, O)
I = (one, O)
ii = (O, one)


def con(x):
    return x[0], neg(x[1])


def minus(x):
    return neg(x[0]), neg(x[1])


def plus(x, y):
    return add(x[0], y[0]), add(x[1], y[1])


def times(x, y):
    a, b = x
    c, d = y
    return sub(mul(a, c), mul(b, d)), add(mul(a, d), mul(b, c))


def inner(x, y):
    return add(mul(x[0], y[0]), mul(x[1], y[1]))


def norm(x):
    return inner(x, x)


rg = range(6)


def mat(f):
    return [[f(j, k) for k in rg] for j in rg]


def adj(A):
    return mat(lambda i, j: con(A[j][i]))


def mm(A, B):
    return mat(
        lambda i, j: reduce(
            plus,
            (times(A[i][k], B[k][j]) for k in rg if A[i][k] != Z and B[k][j] != Z),
            Z,
        )
    )


def skew_action(A, G, B):
    left = mm(A, G)
    right = mm(G, B)
    return mat(lambda i, j: plus(right[i][j], minus(left[i][j])))


def diagonal(a):
    return mat(lambda i, j: a if i == j else Z)


# 96 times each cyclic overlap. Each nonzero entry in P has modulus one.
C = (6, 0, 0, 6)  # 96 c
S = (0, 30, -6, 0)  # 96 s
P = [[I, minus(ii)], [minus(ii), minus(I)]]
D = [[(C, O), (S, O)], [(neg(S), O), (C, O)]]
r = (9, 0, 0, -1)  # 6 r
six = scale(one, 6)


def grams(c=C):
    xi = [((-3, 0, 0, -3), (0, 3, 9, 0)), ((-3, 0, 0, -3), (0, -3, -9, 0)), (c, O)]

    # xi_j = 96 c omega^j
    def entry(i, j, z):
        k = (j // 2 - i // 2) % 3
        if k == 0:
            return D[i % 2][j % 2]
        m = times(z, P[i % 2][j % 2])
        return m if k == 1 else minus(con(m))

    return [mat(lambda i, j, z=z: entry(i, j, z)) for z in xi]


order = list(combinations(rg, 2))
drop = (0, 1, 2, 3, 4, 9)
keep = [j for j in range(60) if j not in drop]


def unpack(v):
    w = [O] * 60
    for j, y in zip(keep, v):
        w[j] = y

    def skew(w):
        X = diagonal(Z)
        for k, (i, j) in enumerate(order):
            z = w[k], w[k + 15]
            X[i][j], X[j][i] = z, minus(con(z))
        return X

    return [diagonal(Z), skew(w[:30]), skew(w[30:])]


def slice_test(g):
    # 5 independent row phases plus variation of phi, in right coordinates of B
    A = []
    for k in rg:
        if k < 5:
            dB = mat(lambda i, j, k=k: times(ii, g[0][i][j]) if i == k else Z)
        else:

            def deriv(i, j):
                h = (j // 2 - i // 2) % 3
                return times([Z, ii, minus(ii)][h], g[0][i][j])

            dB = mat(deriv)
        X = mm(adj(g[0]), dB)
        A.append([X[order[t][0]][order[t][1]][0] for t in drop])
    check(not kernel(A), "singular slice")


def equations(g):
    active = [
        (k, i, j) for k, i, j in product(range(3), rg, rg) if i // 2 != j // 2 or i == j
    ]
    weights = [r if i == j else six for k, i, j in active]

    def derivatives(v, second=False):
        X = unpack(v)
        dG = [skew_action(X[k], G, X[(k + 1) % 3]) for k, G in enumerate(g)]
        if not second:
            return [inner(g[k][i][j], dG[k][i][j]) for k, i, j in active]
        ddG = [skew_action(X[k], d, X[(k + 1) % 3]) for k, d in enumerate(dG)]
        return reduce(
            add,
            (
                mul(w, add(norm(dG[k][i][j]), inner(g[k][i][j], ddG[k][i][j])))
                for (k, i, j), w in zip(active, weights)
            ),
            O,
        )

    rows = []
    for k in range(len(keep)):
        v = [O] * len(keep)
        v[k] = one
        d = derivatives(v)
        check(reduce(add, (mul(x, y) for x, y in zip(weights, d)), O) == O, "KKT")
        rows.append(d)
    N = kernel(list(zip(*rows)))
    check(len(N) == 3, "expected dimension 3")

    def Q(v):
        return derivatives(v, True)

    diag = [Q(n) for n in N]
    H = [
        [sub(Q(list(map(add, u, v))), add(a, b)) for u, a in zip(N, diag)]
        for v, b in zip(N, diag)
    ]
    a, b, c = H[0]
    _, d, e = H[1]
    _, _, f = H[2]
    minors = [a, sub(mul(a, d), mul(b, b)), O]
    minors[2] = add(
        sub(mul(f, minors[1]), mul(a, mul(e, e))),
        mul(c, sub(scale(mul(b, e), 2), mul(c, d))),
    )
    check(all(map(positive, minors)), "weighted Hessian is not positive definite")
    return H, [primitive([x])[0] for x in minors]


def verify():
    g = grams()
    for G in g:
        check(mm(adj(G), G) == diagonal((scale(one, 96**2), O)), "not unitary")
        for i, j in product(rg, repeat=2):
            z = S if i // 2 == j // 2 and i != j else C
            check(norm(G[i][j]) == mul(z, z), "bad modulus")
    check(mm(mm(g[0], g[1]), g[2]) == diagonal((scale(one, 96**3), O)), "cycle")
    slice_test(g)
    _H, minors = equations(g)
    print(
        "EXACT scaled Gram checks, 6x6 slice nonsingular, 90x54 rank 51, kernel dimension 3"
    )
    print(
        "EXACT weighted differential vanishes. Positive leading minors up to positive rational factors"
    )
    for m in minors:
        print(" ", m)
    print("EXACT transverse local minimum checks passed")


if __name__ == "__main__":
    verify()
