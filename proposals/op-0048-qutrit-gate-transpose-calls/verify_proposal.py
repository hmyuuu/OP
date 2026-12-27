#!/usr/bin/env python3
"""Exact benchmark for deterministic qutrit-gate transposition.

Run with python3 -BIS -W error verify_proposal.py. Standard library, serial.
Based on Chen, arXiv:2610.12664v1, S1-S3. Instead of constructing large
unitaries, check equality of all cross-Gram matrices. See sources.md.
"""

import os
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import ceil

if not __debug__:
    raise RuntimeError("Run without optimization so all checks are active.")
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS",
            "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

D = range(3)


def eps(a, b, c):
    if len({a, b, c}) != 3:
        return 0
    return 1 if b == (a + 1) % 3 else -1


# Each entry is a tuple of (sign, monomial). Indeterminate X_ij has index 3i+j.
# On SU(3), conjugate(X_ij) is the signed 2x2 minor C_ij, det X = 1.
def x(i, j):
    return ((1, (3*i+j,)),)


def cofactor(i, j):
    a, b = (i+1) % 3, (i+2) % 3
    c, d = (j+1) % 3, (j+2) % 3
    return ((1, (3*a+c, 3*b+d)), (-1, (3*a+d, 3*b+c)))


DET = tuple((eps(*p), tuple(3*i+p[i] for i in D)) for p in permutations(D))


@lru_cache(None)
def expand(degree, factors):
    # Homogenize terms whose degrees differ by a multiple of three.
    gap = degree - sum(len(f[0][1]) for f in factors)
    assert gap >= 0 and gap % 3 == 0
    terms = [(1, ())]
    for f in factors + (DET,) * (gap // 3):
        terms = [(s*t, m+n) for s, m in terms for t, n in f]
    return [(s, tuple(sorted(m))) for s, m in terms]


def add(poly, key, weight, degree, *factors):
    if weight:
        for sign, m in expand(degree, factors):
            poly[key, m] += sign * weight


def clean(poly):
    return {k: v for k, v in poly.items() if v}


def match(a, b, label):
    if a != b:
        bad = next(k for k in sorted(a.keys() | b.keys()) if a.get(k, 0) != b.get(k, 0))
        raise AssertionError(f"{label} at {bad}: {a.get(bad, 0)} != {b.get(bad, 0)}")
    assert a, "empty certificate"


def preparation():
    # A_ab,j = eps(a,b,j)/sqrt(2). Two forward queries implement X-bar.
    for i, j in product(D, repeat=2):
        assert sum(eps(a, b, i)*eps(a, b, j) for a, b in product(D, repeat=2)) == 2*(i == j)
    lhs, rhs = defaultdict(int), defaultdict(int)
    for a, b, j in product(D, repeat=3):
        for c, d in product(D, repeat=2):
            add(lhs, (a, b, j), eps(c, d, j), 2, x(a, c), x(b, d))
        for t in D:
            add(rhs, (a, b, j), eps(a, b, t), 2, cofactor(t, j))
    match(clean(lhs), clean(rhs), "wedge")

    # The third query supplies X. Use (1 direct-sum vec(X tensor X-bar))/sqrt(10).
    # The scalar branch can use the invariant determinant vector on three calls.
    vol = defaultdict(int)
    for a in product(D, repeat=3):
        for b in permutations(D):
            add(vol, a, eps(*b), 3, *(x(i, j) for i, j in zip(a, b)))
    expected = defaultdict(int)
    for a in permutations(D):
        add(expected, a, eps(*a), 3)
    match(clean(vol), clean(expected), "determinant vector")


# In a block, K(U) = sqrt(weight) (L(U) tensor I) S U^T.
# Store S as (query, left indices, spectator indices, input column) -> real value.
# '+' denotes U, '-' denotes conjugate(U). The query is included in L only
# after the call. Different blocks occupy orthogonal memory sectors.
def block(weight, signs, entries):
    return weight, signs, [(q, l, r, j, v) for (q, l, r, j), v in entries.items() if v]


def p15(row, col):
    # Complement of the 3- and 6-dimensional inclusions in S52, in 3* x 3 x 3*.
    a, b, c = row
    i, j, k = col
    trless = (a == i) * ((b == j)*(c == k) - F((b == c)*(j == k), 3))
    p3 = F(1, 24)*sum((3*(a == b)*(c == t) - (b == c)*(a == t)) *
                      (3*(i == j)*(k == t) - (j == k)*(i == t)) for t in D)
    p6 = F(1, 4)*((b == j)*sum(eps(a, c, t)*eps(i, k, t) for t in D)
                   + eps(a, c, j)*eps(i, k, b))
    return trless - p3 - p6


def first(relative=1):
    # S62, S64-S67. Use tensor coordinates, avoiding a basis choice for the 15.
    a, b, c = {}, {}, {}
    for q, l, r, j in product(D, repeat=4):
        a[q, (l,), (r,), j] = ((4-relative)*(q == r)*(l == j)
                                + 3*relative*(q == l)*(r == j))
    for q, h, k, r, s, j in product(D, repeat=6):
        def seed(u, v):
            return (r == v)*eps(u, s, j) - eps(r, u, j)*(v == s)
        b[q, (h, k), (r, s), j] = sum(eps(q, h, t)*seed(k, t) +
                                        eps(q, k, t)*seed(h, t) for t in D)
    for q, h, k, l, r, j in product(D, repeat=6):
        c[q, (h, k, l), (r,), j] = p15((h, k, l), (j, r, q))
    return [block(F(1, 240), "-", a), block(F(1, 480), "++", b),
            block(F(1, 10), "-+-", c)]


def sym(q, r, s, j):
    return (q == r)*(s == j) + (q == s)*(r == j)


def second():
    # S75, S78, S80, S85. Both adjoint paths interfere in the second block.
    a, b = {}, {}
    for q, r, s, j in product(D, repeat=4):
        a[q, (), (r, s), j] = sym(q, r, s, j)
    for q, h, k, r, j in product(D, repeat=5):
        b[q, (h, k), (r,), j] = (2*(q == k)*eps(h, r, j) +
                                  (k == r)*eps(q, h, j) - (h == k)*eps(q, r, j))
    return [block(F(1, 40), "", a), block(F(1, 20), "+-", b)]


def midpoint():
    # S8-S9 at U=I. No query at this stage. Keep the two symmetric axes.
    a, b, c = {}, {}, {}
    for q, r, s, j in product(D, repeat=4):
        a[None, (q,), (r, s), j] = b[None, (r, s), (q,), j] = sym(q, r, s, j)
    for q, r, j in product(D, repeat=3):
        c[None, (q,), (r,), j] = eps(q, r, j)
    return [block(F(1, 40), "+", a), block(F(1, 40), "--", b),
            block(F(3, 10), "+", c)]


def factors(signs, left, right):
    assert len(signs) == len(left) == len(right)
    return tuple((x if sign == "+" else cofactor)(a, b)
                 for sign, a, b in zip(signs, left, right))


def kernel(blocks, after, degree):
    # R(X) = S^dagger (L(X) tensor I) S, X=U^dagger V.
    # Then K(U)^dagger K(V) = conjugate(U) R(X) V^T.
    poly = defaultdict(int)
    for weight, signs, entries in blocks:
        rows = defaultdict(list)
        for q, left, right, j, value in entries:
            if after:
                assert q in D
                rows[right].append(((q,) + left, j, value))
            else:
                rows[(q,) + right].append((left, j, value))
        for row in rows.values():
            for (l, i, v), (r, j, w) in product(row, repeat=2):
                add(poly, (i, j), weight*v*w, degree,
                    *factors(("+" if after else "") + signs, l, r))
    return clean(poly)


def start():
    # Inner product of programs at U,V is (1 + |tr(X)|^2)/10.
    poly = defaultdict(int)
    for i, j in product(D, repeat=2):
        add(poly, (i, j), F(1, 10), 5, cofactor(i, j))
        for a, b in product(D, repeat=2):
            add(poly, (i, j), F(1, 10), 5, cofactor(i, j), x(a, a), cofactor(b, b))
    return clean(poly)


def flip(sign=-1):
    # Compare J K(U) and K(U^dagger) U^T = L(U^dagger) S.
    # J swaps the symmetric blocks and acts by negative swap on the third.
    lhs, rhs = defaultdict(int), defaultdict(int)
    blocks = midpoint()
    for k, (weight, signs, entries) in enumerate(blocks):
        dest = (1, 0, 2)[k]
        assert weight == blocks[dest][0]  # common square root cancels
        for _, left, right, j, value in entries:
            for out in product(D, repeat=len(left)):
                for i in D:
                    add(lhs, (dest, right, out, i), (sign if k == 2 else 1)*value,
                        (5, 2, 2)[dest], *factors(signs, out, left), x(i, j))
                adj = "".join("-" if s == "+" else "+" for s in signs)
                add(rhs, (k, out, right, j), value, (5, 2, 2)[k], *factors(adj, left, out))
    return clean(lhs), clean(rhs)


def small_cases():
    # Odake et al., arXiv:2405.07625v4, PDF (B21)-(B26).
    # Input from their proof: the second term is nonnegative and the
    # contraction subtracted inside its bracket is at most d(d+1)/2.
    # Recompute from (B21) without using the rounded corollary.
    for d, answer in ((2, 4), (3, 6), (4, 7), (5, 8)):
        scale = F(d-1, 2)
        bracket = scale*(d*d-1) - F(d*(d+1), 2)
        extra = max(F(0), bracket/(d*d-1))
        bound = d + 1 + (scale + extra)/scale
        assert bound == (4 if d == 2 else d+3-F(d, (d-1)**2))
        if d >= 3:
            assert bound >= d+3-F(d, 2*(d-1))  # weaker B26 form
        assert ceil(bound) == answer and answer-1 < bound <= answer
        if d == 3:
            assert bound == F(21, 4)
        print(f"d={d}: B21 gives N >= {bound}, hence N >= {answer}")

    # One call: simply apply U. Its Haar-mean process fidelity against U^T is
    # E |tr(conjugate(U) U)|^2 / d^2. Enumerate all four index contractions
    # of the Haar second moment. The integrand is invariant under global phase.
    for d in (2, 3):
        total = F(0)
        for i, j, k, l in product(range(d), repeat=4):
            direct = (i == j and k == l)
            crossed = (i == l and j == k)
            total += F(d*(direct+crossed)-2*direct*crossed, d*(d*d-1))
        assert total/d**2 == F(2, d*d)
        print(f"d={d}: one-call example, mean process fidelity = {total/d**2}")


def reject(actual, expected, label):
    # A nonzero coefficient after homogenization is enough to fail this
    # certificate. Also exhibit a difference on SU(3) at X=I or a 3-cycle.
    assert actual and expected
    for perm in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        diff = defaultdict(int)
        for poly, sign in ((actual, 1), (expected, -1)):
            for (key, monomial), value in poly.items():
                if all(perm[t // 3] == t % 3 for t in monomial):
                    diff[key] += sign*value
        if any(diff.values()):
            print(f"REJECT {label} at permutation {perm}")
            return
    raise AssertionError(f"mutation passed: {label}")


def main():
    print("Scope: seven-call construction, lower-bound arithmetic and small cases.")
    print("The analytic lower-bound inequality is imported. Six calls remain undecided.")
    small_cases()
    preparation()
    print("PASS three-call program: wedge isometry, cofactor action, determinant vector")
    a, b, m = first(), second(), midpoint()
    k0, k1, k2 = start(), kernel(b, False, 6), kernel(m, False, 4)
    for i, (src, dst) in enumerate(((k0, kernel(a, False, 5)),
                                    (kernel(a, True, 6), k1),
                                    (kernel(b, True, 4), k2))):
        match(src, dst, f"G{i}")
        print(f"PASS G{i}: cross-Gram identities, {len(src)} nonzero coefficients per side")
    left, right = flip()
    match(left, right, "midpoint")
    print(f"PASS midpoint flip: {len(left)} nonzero coefficients per side")
    print("PASS forward calls: 3 preparation + 2 encoding + 2 decoding = 7")
    # Each mutation preserves normalization. The first passes the initial Gram test.
    bad = first(relative=-1)
    match(k0, kernel(bad, False, 5), "mutant G0")
    reject(kernel(bad, True, 6), k1, "reversed first relative phase")
    reject(*flip(sign=1), "positive swap on the antisymmetric block")
    print("PASS all checks")


if __name__ == "__main__":
    main()
