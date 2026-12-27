#!/usr/bin/env python3
"""Finite exact checks for PC-2107. This does not prove the analytic interpolation."""
import os
import sys

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"
if sys.flags.optimize:
    raise SystemExit("Run without -O or -OO.")

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt


class CheckFailure(Exception):
    pass


def check(condition, label):
    if not condition:
        raise CheckFailure(label)


def must_fail(name, test):
    try:
        test()
    except CheckFailure as exc:
        print("EXPECTED FAILURE |", name, "|", exc)
    else:
        raise CheckFailure("negative control was accepted: " + name)


def vacancy_gate(i, j, empty):
    if i == empty or j == empty:
        return j, i
    return i, j


def payload_gate(x, n):
    """Bits from low to high: A payload, vacancy A, B payload, vacancy B."""
    m = n + 1
    mask = (1 << n) - 1
    a, b = x & mask, (x >> m) & mask
    f, g = (x >> n) & 1, x >> (2 * m - 1)
    b ^= a
    a ^= (f ^ g) * b
    b ^= a
    return a | (g << n) | (b << m) | (f << (2 * m - 1))


def check_gate(n):
    d = (1 << n) - 1
    m = n + 1
    enc = lambda i: i if i < d else 1 << n
    basis = list(product(range(d + 1), repeat=2))
    images = [vacancy_gate(i, j, d) for i, j in basis]
    check(sorted(images) == basis, "vacancy permutation")
    check(sum(u != v for u, v in zip(basis, images)) == 2 * d, "Choi trace")
    for (i, j), (s, t) in zip(basis, images):
        x = enc(i) | (enc(j) << m)
        check(payload_gate(x, n) == enc(s) | (enc(t) << m), "coherent embedding")
    check(all(vacancy_gate(i, j, d) == (i, j)
              for i, j in product(range(d), repeat=2)), "joint Bell test")
    check(all(vacancy_gate(i, d, d) == (d, i) and
              vacancy_gate(d, i, d) == (i, d) for i in range(d)), "crossed tests")


def check_corrections(n):
    """Check all first Pauli keys and generators of all second keys, signs included."""
    bits = 2 * (n + 1)
    N = 1 << bits
    V = [payload_gate(x, n) for x in range(N)]
    check(all(V[V[x]] == x for x in range(N)), "involution")
    generators = [(1 << j, 0) for j in range(bits)] + [(0, 1 << j) for j in range(bits)]
    for px, pz in product(range(N), repeat=2):
        # K = V X^px Z^pz V^dagger as signed basis permutation
        k = [V[V[x] ^ px] for x in range(N)]
        inv = [0] * N
        for x, value in enumerate(k):
            inv[value] = x
        z = [(V[x] & pz).bit_count() & 1 for x in range(N)]
        for tx, tz in generators:
            # K^dagger X^tx Z^tz K must act by translation and affine signs
            def image(x):
                y = inv[k[x] ^ tx]
                return y, z[x] ^ ((tz & k[x]).bit_count() & 1) ^ z[y]
            shift, const = image(0)
            phase = sum((image(1 << j)[1] ^ const) << j for j in range(bits))
            for x in range(N):
                check(image(x) == (x ^ shift, const ^ ((x & phase).bit_count() & 1)),
                      "residual error is non-Pauli")
    print("PASS | encoded n=%d | %d first keys x %d generators x %d basis states" %
          (n, N * N, len(generators), N))


def check_sharing(d, broken=False):
    # Lists of basis terms have common amplitude 1/sqrt(d).
    pairs = set()
    inv2 = (d + 1) // 2
    for i in range(d):
        keep, send = [], []
        for k in range(d):
            u, v = (i + k) % d, (2*i + k) % d
            pairs.add((u, v))
            keep.append(((u - k) % d, (2*u - k) % d, v))
            divisor = 1 if broken else inv2
            send.append((((v-k)*divisor) % d, ((v+k)*inv2) % d, u))
        # As vectors, not just measured data. Same pure junk for every input index.
        target = [(i, t, t) for t in range(d)]
        check(sorted(keep) == target, "local data or junk mismatch")
        check(sorted(send) == target, "remote data or junk mismatch")
    check(len(pairs) == d*d, "encoding not invertible")
    for i, j in product(range(d+1), repeat=2):
        outputs = [d, d]
        for source, (data, opposite) in enumerate(((i, j), (j, i))):
            if data != d:
                destination = source if opposite != d else 1-source
                check(outputs[destination] == d, "destination collision")
                outputs[destination] = data
        check(tuple(outputs) == vacancy_gate(i, j, d), "measured channel flags")


# Two by two exact real matrix algebra
def diag(a, b):
    return ((F(a), F(0)), (F(0), F(b)))


def mul(A, *rest):
    for B in rest:
        A = tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in zip(*B))
                  for row in A)
    return A


def tr(A):
    return A[0][0] + A[1][1]


def det(A):
    return A[0][0]*A[1][1] - A[0][1]*A[1][0]


def positive(A):
    return A[0][1] == A[1][0] and A[0][0] > 0 and det(A) > 0


def filter_example(wrong_square=False):
    # Construct noncommuting R,S backwards. H is the positive square root of S.
    C, invC = diag(F(1, 2), 2), diag(2, F(1, 2))
    G, invG = mul(C, C), mul(invC, invC)
    H = ((F(249), F(448)), (F(448), F(2104)))
    S = mul(H, H)
    rootD = mul(invC, H, invC)
    R = mul(invG, H, invG, H, invG)
    check(all(positive(A) for A in (S, R, H, rootD)), "positive definiteness")
    check(mul(R, S) != mul(S, R), "example has to be noncommuting")
    m = tr(R)
    check(m == tr(S), "trace normalization")
    D = mul(C, R, C)
    check(mul(rootD, rootD) == D, "square root of D")
    check(mul(G, R, G) == mul(H, invG, H), "fixed point (5)")
    T = mul(C, rootD, C)
    check(T == H, "congruence (6)")
    check((mul(C, D, C) if wrong_square else mul(T, T)) == S, "positive-edge square")
    M1, M2 = tr(mul(R, G))/m, tr(mul(R, G, G))/m
    check(tr(mul(H, invG, H, invG)) == m*M1 and tr(mul(S, invG)) == m*M2, "moments")
    check(M2*M2 <= M1 and M1*M1 <= M2, "two moment inequalities")
    # For two by two matrices, f^2 = (Tr RS + 2 sqrt(det R det S)) / m^2.
    rad = det(R)*det(S)
    root = F(isqrt(rad.numerator), isqrt(rad.denominator))
    check(root*root == rad, "determinant square root")
    f2 = (tr(mul(R, S)) + 2*root)/(m*m)
    check(f2 <= M1*M2 and 2*M2 <= 1+M1, "fidelity inequality")
    for upper in (1-F(3, 4)*(1-M1), 1-(M2-2*M1+1)/2):
        check(upper >= 0 and upper*upper >= f2, "moment bound (7)")
    print("PASS | noncommuting filters | Tr R = Tr S =", m)


def flat_schmidt(rows, rank, side):
    # Each disjoint all-ones rectangle contributes one singular value.
    blocks = Counter(frozenset(cols) for cols in rows.values())
    used_cols = set()
    check(len(blocks) == rank, "flat Schmidt rank")
    for cols, row_count in blocks.items():
        check(len(cols) == row_count == side, "rectangle dimensions")
        check(used_cols.isdisjoint(cols), "nonorthogonal right Schmidt vectors")
        used_cols.update(cols)


def sharing_saturation(d):
    # Joint Bell input with both occupied. Each basis term has amplitude d^(-2).
    by_origin, by_dest = defaultdict(set), defaultdict(set)
    singles = [Counter() for _ in range(4)]
    for i, j, k, ell in product(range(d), repeat=4):
        u, v = (i+k) % d, (2*i+k) % d
        t, w = (j+ell) % d, (2*j+ell) % d
        X, Y, W, Z = (i, u), (v, ell), (w, k), (j, t)
        by_origin[X, Y].add((W, Z))
        by_dest[X, W].add((Y, Z))
        for tally, label in zip(singles, (X, Y, W, Z)):
            tally[label] += 1
    terms = [(x, y, w, z) for (x, y), cols in by_origin.items() for w, z in cols]
    check(len(terms) == d**4, "joint normalization")
    for h, tally in enumerate(singles):
        check(len({a[:h]+a[h+1:] for a in terms}) == len(terms), "marginal coherences")
        check(len(tally) == d**2 and set(tally.values()) == {d**2}, "flat marginal")
    flat_schmidt(by_origin, d*d, d)
    flat_schmidt(by_dest, d*d, d)
    # P,Q are the Schmidt supports on XW,YZ (one data Bell test each).
    # Their traces on products of the uniform marginals are d^2 / d^4.
    p = q = F(d*d, d**4)
    rank = d*d
    check(rank**2*p*q == 1, "equality in (4)")
    print("PASS | joint sharing state | d=%d | both ranks=%d | p=q=%s" % (d, rank, p))


def four_register_example(a, b):
    # alpha_k = beta_k are the normalized Bell matrices I/sqrt(2), X/sqrt(2).
    # The XY:WZ flattening equals (a I + b X tensor X)/2.
    check(a*a + b*b == 1, "normalization")
    M = [[((a if x == y else 0) + (b if (x ^ y) == 3 else 0))*F(1, 2)
          for y in range(4)] for x in range(4)]
    R = mul(M, M)
    check(tr4(R) == 1, "norm across original cut")
    purity = tr4(mul(R, R))
    check(purity == F(1, 4) + a*a*b*b <= F(1, 2), "midpoint purity")
    # Marginals are I/2. Both support projections have rank two.
    for sign in (1, -1):
        def mat(x0, x1):
            return [[(x0 if i == j else F(0)) + (x1 if (i ^ j) == 3 else F(0))
                     for j in range(4)] for i in range(4)]
        neg = mat(a*a, sign*b*b)
        pos = mat(F(1, 4), F(sign, 4))
        check(max(sum(map(abs, row)) for row in neg) <= 1, "negative edge norm")
        check(tr4(mul(pos, pos)) == F(1, 2), "positive edge HS square")
    print("PASS | four-register Bell superposition | purity =", purity)


def tr4(M):
    return sum(M[i][i] for i in range(4))


def check_scalars():
    # g and h are rational squares. All square roots below are exact.
    values = [F(i, 16) for i in range(65)]
    for x, y in product(values, repeat=2):
        g, h = x*x, y*y
        loss = (g-1)**2 + (h-1)**2
        check(x*y >= (g+h)/2-F(5, 8)*loss, "geometric mean")
        check((x*y-1)**2 <= loss, "geometric deviation")
    for i, j in product(range(51), repeat=2):
        u, v = F(i, 50), F(j, 50)
        # Squared-angle overlap lower bound, by isolating the one radical.
        if u+v <= 1:
            A = (1-u)*(1-v)-(1-u-v)**2-u*v
            check(A >= 0 and A*A >= 4*(1-u-v)**2*u*v, "purification angle")
    check(10*5*4-14*14 > 0, "quadratic discriminant")
    check(F(15, 2)+2*F(9, 4) == 12, "failure weights")
    ratio = F(7, 8)**2 * (1-6*F(1, 100))**4
    check(ratio > F(1, 2), "whole-qubit consequence")
    print("PASS | scalar grids and weights | n=3, error=1/100, r/4^n >=", ratio)


def main():
    for n in range(2, 7):
        check_gate(n)
        check_sharing((1 << n)-1)
    print("PASS | vacancy, embedding, both decoders and coherent junk | n=2..6")
    check_corrections(2)
    filter_example()
    for d in (3, 7):
        sharing_saturation(d)
    four_register_example(F(3, 5), F(4, 5))
    four_register_example(F(5, 13), F(12, 13))
    check_scalars()
    must_fail("omitted inverse of 2", lambda: check_sharing(7, broken=True))
    must_fail("misplaced matrix square", lambda: filter_example(wrong_square=True))
    print("All finite checks passed. General bounds require the proof.")


if __name__ == "__main__":
    main()
