#!/usr/bin/env python3
"""Exact, offline checks for proof.md. Standard library only. No external input."""

import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache, reduce
from itertools import combinations, combinations_with_replacement, product
from math import comb
from operator import xor as xor_op

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assert.")


def xor(values):
    return reduce(xor_op, values, 0)


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def binary_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            key = row.bit_length()
            if key not in pivots:
                pivots[key] = row
                break
            row ^= pivots[key]
    return len(pivots)


def kraw(n, j, i):
    return sum(
        (-1) ** h * 3 ** (j - h) * comb(i, h) * comb(n - i, j - h) for h in range(j + 1)
    )


def analytic_checks():
    for i in range(11):
        assert 13 + kraw(10, 1, i) + kraw(10, 2, i) == 8 * (i - 7) * (i - 8) >= 0
    assert 13 * 1024 < 448 * 33
    L = [1 + kraw(11, 1, i) for i in range(12)]
    for i, l in enumerate(L):
        assert l * l == 34 + 4 * kraw(11, 1, i) + 2 * kraw(11, 2, i)
    gaps = [(-1) ** i * l - 3 + F(l * l, 4) for i, l in enumerate(L)]
    assert gaps == [320, 192, 192, 96, 96, 32, 32, 0, 0, 0, 0, 32]
    print("Shadow polynomial gaps:", *gaps)

    def coefficients(K):
        c = [K * x / 2048 for x in gaps]
        c[0] -= F(13, 2)  # f - 1
        c[1] -= 1
        c[2] -= F(1, 2)
        return c

    c = coefficients(33)
    assert c[:7] == [
        F(-43, 32),
        F(67, 32),
        F(83, 32),
        F(99, 64),
        F(99, 64),
        F(33, 64),
        F(33, 64),
    ]
    slope = c[2] / 2
    assert c[1] >= slope > 0
    # slope*u^2-u+1/(4*slope) is a square times slope.
    budget = 1 / (4 * slope) - c[0]
    cap = budget / c[3]
    assert cap == F(742, 747) < 1
    assert (F(1, 4) - c[0]) / (c[2] - 2) == F(51, 19) < 3 and c[1] > 1
    assert c[0] + c[2] - 1 > 0 and c[2] > 1  # singular single-error Gram
    assert coefficients(42)[0] == F(1, 16)
    c43 = coefficients(43)
    assert c43[0] == F(7, 32) and c43[1] >= c43[2] / 2 == F(113, 64)
    assert c43[0] > 1 / (2 * c43[2])
    c42 = coefficients(42)
    assert 32 * c42[0] == 2 and 32 * c42[2] / 2 == 55
    u = F(1, 8)
    assert 55 * u * u - 32 * u + 2 < 0  # inequality alone does not rule out rank 42
    print("K >= 33: A3 + A4 <=", cap, "(A normalized by K^2)")
    print("Bound checks: pure K <= 41, unrestricted K <= 42")
    print("Control: u=1/8 passes the rank-42 scalar inequality.")
    # CWS lower bound from one basis state and the odd-size upper bound.
    lower = F(11, 2) * 64 - 10
    upper = 41 * (416 - 10 * 41)
    assert lower == 342 and upper == 246 and lower > upper
    assert all(abs(41 - 2 * j) >= 1 for j in range(42))
    print("CWS K=41: weighted trace-square sum would be >=342 and <=246.")


# Six binary checks. Each pair gives the X and Z syndromes at that site.
PAIRS = [
    (15, 22),
    (13, 19),
    (4, 27),
    (7, 9),
    (12, 17),
    (1, 20),
    (2, 24),
    (6, 32),
    (10, 33),
    (16, 45),
    (28, 36),
]


def symp(u, v):
    return (((u >> 11) & v) ^ ((v >> 11) & u)).bit_count() & 1


def weight(u):
    return ((u | (u >> 11)) & 2047).bit_count()


def check_example(pairs):
    rows = [
        sum(
            ((z >> j & 1) << i) | ((x >> j & 1) << (11 + i))
            for i, (x, z) in enumerate(pairs)
        )
        for j in range(6)
    ]
    assert binary_rank(rows) == 6
    assert not any(symp(a, b) for a, b in combinations(rows, 2))
    stab = {xor(rows[j] for j in bits(t)) for t in range(64)}
    assert len(stab) == 64 and 2048 // len(stab) == 32
    assert min(map(weight, stab - {0})) == 4
    single = [(1 << i, 1 << (i + 11), (1 << i) | (1 << (i + 11))) for i in range(11)]

    def syndrome(u):
        return sum(symp(u, r) << j for j, r in enumerate(rows))

    assert [(syndrome(x), syndrome(z)) for x, z, y in single] == pairs
    seen = Counter()
    for j in range(4):
        for sites in combinations(range(11), j):
            for factors in product(*(single[i] for i in sites)):
                e = xor(factors)
                if j <= 2:
                    seen["KL"] += 1
                    assert (syndrome(e) == 0) == (j == 0), "bad low-weight error"
                elif not syndrome(e) and e not in stab:
                    seen["logical3"] += 1
    assert seen["KL"] == 529 and seen["logical3"] == 91
    # Independent shadow trace check by stabilizer membership.
    A = Counter(map(weight, stab))
    assert A == {0: 1, 4: 1, 7: 8, 8: 24, 9: 24, 10: 6}
    f = F(sum((-1) ** w * (34 - 4 * w) * v for w, v in A.items()), 64)
    assert f == sum(
        all(symp(e, r) == weight(r) % 2 for r in rows)
        for e in [0] + [p for q in single for p in q]
    )
    print(
        "Rank-32 example: 529/529 KL checks,",
        seen["logical3"],
        "weight-three logical Paulis. Stabilizer weights:",
        sorted(A.items()),
    )


def check_controls():
    check_example(PAIRS)
    # Repeated pairs in twos cancel their symplectic contributions.
    bad = [(1, 2), (4, 8), (16, 32), (5, 10), (20, 40)] * 2 + [(0, 0)]
    try:
        check_example(bad)
    except AssertionError as err:
        assert str(err) == "bad low-weight error"
        print(
            "Failing control: rejected commuting rank-six checks with an undetected error."
        )
    else:
        raise AssertionError("negative control unexpectedly passed")


def structural_checks():
    # On a fixed sign class of the 3-cube, the six degree 1 and 2
    # characters are balanced. Together the two classes lose no information.
    chars = [[(-1) ** ((x & y).bit_count()) for x in range(8)] for y in range(8)]
    for y in range(1, 7):
        for s in [-1, 1]:
            assert sum(chars[y][x] for x in range(8) if chars[7][x] == s) == 0
        for z in range(1, 7):
            assert sum(a * b for a, b in zip(chars[y], chars[z])) == 8 * (y == z)
    far = [x for x in range(16) if x.bit_count() >= 3]
    assert len(far) == 5 and all(
        1 <= (x ^ y).bit_count() <= 2 for x, y in combinations(far, 2)
    )
    assert F(256 * 2, 16) == 32
    # Exhaust the two independent local Pauli labels' syndrome data.
    signs = set()
    for x, z in product(range(8), repeat=2):
        r = binary_rank([x, z])
        local = (x, z, x ^ z)
        if r == 2:
            normal = xor(1 << (3 - i - j) for i in bits(x) for j in bits(z) if i != j)
            assert set(local) == {
                v for v in range(1, 8) if not (v & normal).bit_count() % 2
            }
            signs.add(normal)
        elif r == 1:
            assert sorted(local) == [0, x or z, x or z]
        else:
            assert local == (0, 0, 0)
    assert signs == set(range(1, 8))
    counts = Counter()
    # a<=7 goes directly through the identity syndrome; enumerate a>=8.
    for a in range(8, 12):
        for normals in combinations_with_replacement(range(1, 8), a):
            if xor(normals):
                continue
            base = [
                sum((v & s).bit_count() % 2 == 0 for v in normals) for s in range(1, 8)
            ]
            assert all(q % 2 == a % 2 for q in base)
            if max(base) >= 5:
                counts["five distinct"] += 1
                continue
            assert a == 8
            for b in range(4):
                for twins in combinations_with_replacement(range(1, 8), b):
                    if b < 3:
                        counts["zero syndrome"] += 1
                        continue
                    t = [twins.count(s) for s in range(1, 8)]
                    h = [x + 2 * y for x, y in zip(base, t)]
                    assert sum(h) == 30 and max(h) >= 5
                    j = h.index(max(h))
                    if base[j] + t[j] >= 4:
                        counts["four or more sites"] += 1
                    else:
                        assert base[j] == 0 and t[j] == 3
                        counts["three sites"] += 1
    assert counts["three sites"] > 0
    # Matrix units on two sites pair a transition and its reversed complement.
    even = [x for x in range(8) if not x.bit_count() % 2]
    for x, y in combinations(even, 2):
        k = 7 ^ (x ^ y)
        assert k.bit_count() == 1 and (x ^ k, y ^ k) == (y ^ 7, x ^ 7)
    for K in range(33, 43):
        for p, q in product(range(K + 1), repeat=2):
            if p + q <= K:
                assert max(K - p + q, K - q + p) > 32
    print("Syndrome branches checked:", sorted(counts.items()))
    print("Three-check exclusion: character, cube, parity and rank tests passed.")


# In dimension seven a fiber of size >=10 would be a compatibility clique.
def can_pack_7(extra, target):
    A = [0, 1, 2, 4, 8, 16, 32, 64, extra]
    forbidden = {a ^ b for a in A for b in A}
    full = (1 << 128) - 1
    adjacency = [full ^ sum(1 << (x ^ d) for d in forbidden) for x in range(128)]

    def extend(V, need):
        if need == 0:
            return True
        if V.bit_count() < need:
            return False
        # A greedy proper coloring bounds the clique number from above.
        rem, colors = V, []
        while rem:
            W, color = rem, []
            while W:
                x = (W & -W).bit_length() - 1
                W &= ~(adjacency[x] | (1 << x))
                rem ^= 1 << x
                color.append(x)
            colors.append(color)
        while len(colors) >= need:
            for x in colors.pop():
                if extend(V & adjacency[x], need - 1):
                    return True
                V ^= 1 << x
        return False

    return extend(adjacency[0], target - 1)


# The even subspace of nine bits represents an affine 8-space.
SPACE = tuple(x for x in range(512) if x.bit_count() % 2 == 0)
OK = {x: sum(1 << y for y in SPACE if (x ^ y).bit_count() >= 4) for x in SPACE}
MID = {x: sum(1 << y for y in SPACE if (x ^ y).bit_count() in (4, 6)) for x in SPACE}


def partitions(num, limit=10, d=9):
    if not num:
        yield (0,) * d
        return
    if not d:
        return
    for i in range(min(num, limit), 0, -1):
        if num <= i * d:
            for suffix in partitions(num - i, i, d - 1):
                yield (i, *suffix)


def candidates(m, t):
    """All necessary distance-eight pair patterns, up to isometries."""
    idx = [i for i, num in enumerate(t) for _ in range(num)]
    s = xor(511 ^ (1 << i) for i in idx)
    left = m - 2 * len(idx)
    if (left == 0 and s) or (left == 2 and s.bit_count() not in (4, 6)):
        return

    def fill(V, C):
        if not left:
            yield C
        elif left == 2:
            for x in bits(V):
                if x < (x ^ s) and V >> (x ^ s) & 1:
                    yield C + (x, x ^ s)
        else:
            assert left == 4
            for x in bits(V):
                V ^= 1 << x
                W = V & MID[x]
                for y in bits(W):
                    W ^= 1 << y
                    Z = W & MID[y]
                    for z in bits(Z):
                        r = s ^ x ^ y ^ z
                        if z < r and Z >> r & 1 and MID[z] >> r & 1:
                            yield C + (x, y, z, r)

    def step(V, C, j, minimum):
        if V.bit_count() < m - len(C):
            return
        if j == len(idx):
            yield from fill(V, C)
            return
        q = idx[j]
        delta = 511 ^ (1 << q)
        # For the first few pairs remove coordinate permutations that fix
        # all earlier words and the current direction, preserving multiplicities.
        order = []
        if j < 4:
            last = {}
            for a in range(9):
                if a == q:
                    continue
                label = (t[a], tuple(z >> a & 1 for z in C))
                if label in last:
                    order.append((1 << last[label], 1 << a))
                last[label] = a
        for x in bits(V & (-1 << minimum)):
            y = x ^ delta
            if y < x or not V >> y & 1:
                continue
            if any((x & high) and not (x & low) for low, high in order):
                continue
            lo = x + 1 if j + 1 < len(idx) and idx[j + 1] == q else 0
            yield from step(V & MID[x] & MID[y], C + (x, y), j + 1, lo)

    yield from step(MID[0] & MID[510], (0, 510), 1, 0)


def signature(C):
    dif = Counter(x ^ y for x, y in combinations(C, 2))
    return tuple(sorted(Counter((v, k.bit_count()) for k, v in dif.items()).items()))


@cache
def profile(C):
    return tuple(tuple(sorted(x & ((1 << i) - 1) for x in C)) for i in range(10))


def same(R, C):
    """Deduplicate ONLY with an explicit translation and coordinate bijection."""

    def normalize(T):
        d = sum(1 << i for i in range(9) if sum(x >> i & 1 for x in T) > 9)
        return tuple(x ^ d for x in T)

    if len(C) == 18:
        R, C = normalize(R), normalize(C)
        shifts = [0]
    else:
        shifts = C  # R contains zero
    P = profile(R)

    def check(Q, j, rest, Y):
        if j == 9:
            return True
        for i in rest:
            Z = tuple(x | ((y >> i & 1) << j) for x, y in zip(Y, Q))
            if tuple(sorted(Z)) == P[j + 1] and check(Q, j + 1, rest - {i}, Z):
                return True
        return False

    return any(
        check(tuple(x ^ s for x in C), 0, set(range(9)), (0,) * len(C)) for s in shifts
    )


def large_slices(m):
    reps = defaultdict(list)
    total = 0
    for j in range(8 if m == 20 else 9, m // 2 + 1):
        for t in partitions(j):
            for C in candidates(m, t):
                assert len(set(C)) == m and xor(C) == 0
                assert all((x ^ y).bit_count() >= 4 for x, y in combinations(C, 2))
                total += 1
                group = reps[signature(C)]
                if not any(same(R, C) for R in group):
                    group.append(C)
    result = [R for group in reps.values() for R in group]
    print(
        "Slice size",
        m,
        "normalized leaves",
        total,
        "isometry representatives",
        len(result),
        flush=True,
    )
    return result


# Binary Gram matrices, packed as nine 9-bit rows.
OUTER = {x: sum(x << (9 * i) for i in bits(x)) for x in SPACE}


def gram(C):
    return xor(OUTER[x] for x in C)


def rows(G):
    return [(G >> (9 * i)) & 511 for i in range(9)]


def wedge(x, y):
    return OUTER[x] ^ OUTER[y] ^ OUTER[x ^ y]


def span(R):
    S = {0}
    for x in R:
        S.update([u ^ x for u in S])
    return S


def add_lines(V, G, k):
    """Complete the remaining k internal triples with residual Gram G."""
    if k == 0:
        return not G
    assert k <= 2
    W = span(rows(G))
    if len(W) > 1 << (2 * k):
        return False
    if len(W) == 1 << (2 * k):
        V &= sum(1 << x for x in W)
    if k == 1:
        return len(W) == 4 and V.bit_count() == 3 and gram(bits(V)) == G
    for x in bits(V):
        V ^= 1 << x
        T = V & OK[x]
        for y in bits(T):
            z = x ^ y
            if (
                y < z
                and T >> z & 1
                and add_lines(T & OK[y] & OK[z], G ^ wedge(x, y), k - 1)
            ):
                return True
    return False


def crossing_large(C):
    """C is the slice away from zero. Enumerate all allowed matchings."""
    k = 11 - len(C) // 2
    n = 0

    def pair(P, V, G):
        nonlocal n
        if not P:
            n += 1
            return add_lines(V, G, k)
        x = P[0]
        for i in range(1, len(P)):
            d = x ^ P[i]
            if V >> d & 1 and pair(P[1:i] + P[i + 1 :], V & OK[d], G ^ OUTER[d]):
                return True
        return False

    assert not pair(C, OK[0], gram(C)), "compatible crossing slice found"
    return n


def direction_sets(C):
    """C contains zero after translation. Choose the internal triples."""
    k = len(C) // 2 - 6
    seen = set()
    for p in C:
        Y = {x ^ p for x in C if x != p}
        lines = [
            (x, y, x ^ y)
            for x, y in combinations(sorted(Y), 2)
            if x ^ y in Y and x ^ y > y
        ]
        for T in combinations(lines, k):
            Z = Y.difference(*T)
            if len(Z) != len(Y) - 3 * k:
                continue
            D = tuple(sorted(Z))
            if D not in seen:
                seen.add(D)
                yield D


def pivots(xs):
    B = {}
    for x in xs:
        while x:
            i = x.bit_length()
            if i not in B:
                B[i] = x
                break
            x ^= B[i]
    return B


def remainder(x, B):
    r = 0
    while x:
        i = x.bit_length()
        if i in B:
            x ^= B[i]
        else:
            bit = 1 << (i - 1)
            x ^= bit
            r ^= bit
    return r


def origin_large(C, directions):
    """Place crossing pairs. Reduce the Gram equation modulo all later wedges."""
    D = []
    pool = set(directions)
    while pool:
        d = min(pool, key=lambda d: (binary_rank(pool - {d}), d))
        D.append(d)
        pool.remove(d)
    target = gram(C) ^ gram(D)
    basis = [1 ^ (1 << i) for i in range(1, 9)]
    suffix = [
        pivots(wedge(x, d) for d in D[i:] for x in basis) for i in range(len(D) + 1)
    ]
    if remainder(target, suffix[1]):
        return False
    choices = []
    for i, d in enumerate(D):
        T = defaultdict(list)
        for x in SPACE:
            y = x ^ d
            if x < y:
                g = wedge(x, d)
                T[remainder(g, suffix[i + 1])].append((x, y, g, OK[x] & OK[y]))
        choices.append(T)

    def visit(i, G, V):
        if i == len(D):
            return G == 0
        key = remainder(G, suffix[i + 1])
        for x, y, g, W in choices[i].get(key, []):
            if V >> x & 1 and V >> y & 1 and visit(i + 1, G ^ g, V & W):
                return True
        return False

    # The crossing slice can be translated freely. Put its first pair at 0,d.
    return visit(1, target, OK[0] & OK[D[0]])


def unions():
    # Positive controls for the two Gram-completion routines. All nonzero
    # vectors in this 4-dimensional space have weight four or eight.
    a, b, c, d = 0xAA, 0xCC, 0xF0, 0xFF
    assert all(x.bit_count() >= 4 for x in span([a, b, c, d]) - {0})
    two_lines = [a, b, a ^ b, c, d, c ^ d]
    assert add_lines(sum(1 << x for x in two_lines), gram(two_lines), 2)
    # In a 3-space the four elements of a plane coset are differences of
    # a matching: pair u in the plane with a+T(u), T a 3-cycle off zero.
    directions = [a, a ^ b, a ^ c, a ^ b ^ c]
    assert origin_large(span([a, b, c]), directions)
    print("Positive controls: two internal triples and a four-pair matching recovered.")
    for r in (3, 5, 7):
        assert not can_pack_7((1 << r) - 1, 10)
    assert can_pack_7(7, 9)
    print(
        "Affine dimension 7: all three size-10 tests failed as required. Size-9 control passes."
    )
    for i, want in zip((0, 4, 6, 8), (45, -3, -3, 13)):
        a = 9 - 2 * i
        assert a + (a * a - 9) // 2 == want
    for m in range(18, 35, 2):
        possible = [
            a
            for a in range(m // 2 + 1)
            if 48 * m - 3 * m * m + 32 * a >= 45 * (m % 4) ** 2
        ]
        assert possible == {18: [9], 20: [8, 9, 10]}.get(m, [])
    for m in (18, 20):
        Cs = large_slices(m)
        assert len(Cs) == {18: 5, 20: 1}[m]
        count = sum(crossing_large(C) for C in Cs)
        starts = 0
        for C in Cs:
            for D in direction_sets(C):
                starts += 1
                assert not origin_large(C, D), "compatible origin slice found"
        assert (count, starts) == {18: (76915, 38), 20: (27792, 0)}[m]
        print(
            "  Crossing matchings",
            count,
            "origin direction sets",
            starts,
            "compatible completions 0",
            flush=True,
        )
    print("No nine translates of a four-dimensional stabilizer code.")


if __name__ == "__main__":
    analytic_checks()
    check_controls()
    structural_checks()
    unions()
    print("All exact checks passed.")
