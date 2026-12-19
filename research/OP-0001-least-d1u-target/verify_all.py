#!/usr/bin/env python3
"""Exact certificates and finite exclusions for OP-0001. Python 3.10+."""

import argparse
import json
import sys
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O")


class Invalid(ValueError):
    """A malformed certificate or a witnessed collision."""


def decode(obj):
    if type(obj) is not dict or not all(k in obj for k in ("A", "B", "f")):
        raise Invalid("expected an object with A, B and f")
    for key in ("A", "B"):
        factors = obj[key]
        if type(factors) is not list or any(
            type(m) is not int or m < 2 for m in factors
        ):
            raise Invalid(
                f"{key} must list cyclic orders >=2 (empty list = trivial group)"
            )
    a, b = tuple(obj["A"]), tuple(obj["B"])
    f = obj["f"]
    if prod(a) < 2 or type(f) is not list or len(f) != prod(a):
        raise Invalid("require |A| >= 2 and exactly |A| values")
    values = []
    for i, v in enumerate(f):
        if len(b) == 1 and type(v) is int:
            v = [v]
        if (
            type(v) is not list
            or len(v) != len(b)
            or any(type(x) is not int or not 0 <= x < m for x, m in zip(v, b))
        ):
            raise Invalid(f"invalid target coordinate(s) at f[{i}]")
        values.append(tuple(v))
    return a, b, values


def elements(group):
    return list(product(*(range(m) for m in group)))


def plus(g, x, y):
    return tuple((u + v) % m for u, v, m in zip(x, y, g))


def minus(g, x, y):
    return tuple((u - v) % m for u, v, m in zip(x, y, g))


def check_map(obj):
    a, b, f = decode(obj)
    points = elements(a)
    table = dict(zip(points, f))
    for h in points[1:]:
        seen = {}
        for x in points:
            z = minus(b, table[plus(a, x, h)], table[x])
            if z in seen:
                raise Invalid(f"shift {h}, inputs {seen[z]} and {x} give {z}")
            seen[z] = x
        if plus(a, h, h) == points[0]:
            assert all(any(2 * u % m for u, m in zip(z, b)) for z in seen)
    return a, b, f


def no_duplicate_keys(pairs):
    if len(dict(pairs)) != len(pairs):
        raise Invalid("duplicate JSON field")
    return dict(pairs)


def nonfinite(s):
    raise Invalid(f"invalid JSON constant {s}")


def load_map(arg):
    if arg == "-":
        raw = sys.stdin.read()
    elif arg.lstrip().startswith(("{", "[")):
        raw = arg
    else:
        raw = Path(arg).read_text(encoding="utf-8")
    return json.loads(
        raw, object_pairs_hook=no_duplicate_keys, parse_constant=nonfinite
    )


def cyclic(n, values):
    return {"A": [len(values)], "B": [n], "f": values}


def references():
    for d in (2, 4, 6, 10, 12, 16, 18):
        q = d + 1
        g = next(g for g in range(2, q) if len({pow(g, i, q) for i in range(d)}) == d)
        yield cyclic(q, [pow(g, i, q) for i in range(d)])
    yield cyclic(3, [0, 1, 1])
    # F_9 = F_3[u]/(u^2+1) supplies a noncyclic example with n=d.
    yield {
        "A": [3, 3],
        "B": [3, 3],
        "f": [[(x * x - y * y) % 3, 2 * x * y % 3] for x, y in elements((3, 3))],
    }
    yield cyclic(20, [0, 4, 1, 12, 4, 18, 8, 3, 3, 19, 17, 16, 9, 15])
    yield cyclic(31, [(1, 11)[i % 2] * pow(15, i // 2, 31) % 31 for i in range(20)])
    yield cyclic(
        31,
        [0, 22, 12, 8, 25, 7, 30, 18, 23, 16, 19, 19, 16, 23, 18, 30, 7, 25, 8, 12, 22],
    )
    coeff = [1, 2, 24, 54, 50, 6, 34, 48, 21, 4, 45]
    yield cyclic(61, [coeff[i % 11] * pow(47, i // 11, 61) % 61 for i in range(33)])


def controls():
    return {
        "constant": cyclic(3, [0, 0, 0]),
        "local": cyclic(25, [pow(2, x, 25) for x in range(20)]),
        "range": cyclic(3, [0, 1, 3]),
        "boolean": cyclic(3, [0, True, 1]),
        "shape": {"A": [2, 2], "B": [3, 3], "f": [[0, 0]] * 3},
        "torsion": {"A": [2], "B": [2], "f": [0, 1]},
    }


def negative(name):
    cases = controls() if name == "all" else {name: controls()[name]}
    for label, obj in cases.items():
        try:
            check_map(obj)
        except Invalid as err:
            if label in ("constant", "local", "torsion"):
                assert "shift" in str(err)
            if label == "local":
                assert "shift (4,)" in str(err)
            print(f"REJECT {label} | {err}")
        else:
            raise AssertionError(f"accepted negative control {label}")


def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def moments(a, b, f):
    """Cross-check pair counts against explicit characters in a splitting field."""
    d, n = prod(a), prod(b)
    graph = [x + y for x, y in zip(elements(a), f)]
    g = a + b
    sums = Counter(plus(g, u, v) for u in graph for v in graph)
    energy = sum(t * t for t in sums.values())
    assert len(sums) == d * (d + 1) // 2 and energy == 2 * d * d - d
    # The full moments are integers by orthogonality. A modulus above the
    # triangle-inequality bound d*n*d^4 determines them without rounding.
    L = lcm(*g)
    p = (d**5 * n // L + 1) * L + 1
    while not prime(p):
        p += L
    primes = [r for r in range(2, L + 1) if L % r == 0 and prime(r)]
    for t in range(2, p):
        w = pow(t, (p - 1) // L, p)
        if all(pow(w, L // r, p) != 1 for r in primes):
            break
    assert pow(w, L, p) == 1 and all(pow(w, L // r, p) != 1 for r in primes)
    roots = [pow(w, i, p) for i in range(L)]
    fourth = variance = second = 0
    for char in elements(g):
        weights = [u * (L // m) for u, m in zip(char, g)]
        powers = [sum(u * v for u, v in zip(weights, x)) % L for x in graph]
        # Conjugation in the original expression means negating each exponent.
        r = sum(roots[i] for i in powers) * sum(roots[-i] for i in powers) % p
        fourth += r * r
        second += r
        if any(char[len(a) :]):
            variance += (r - d) ** 2
    assert second % p == d * d * n
    assert fourth % p == d * n * energy
    assert variance % p == d * d * (d - 1) * (n - d)
    assert (d % 2 or n >= d + prod(gcd(2, m) for m in b)) and n >= d
    print(
        f"d={d:2d} n={n:2d} | E={energy:4d} fourth={fourth % p:8d} variance sum={variance % p}"
    )


def exclusion_tests():
    # Projected character sums expressed as integer cyclic correlations.
    for d, n, r in ((20, 21, 7), (21, 21, 7), (33, 33, 3)):
        assert n % r == 0 and n in (d, d + 1)
        h = n // r
        off = -h
        diag = n + off

        # The sum of the projected vector is zero. Enumerate the whole
        # integer sphere before testing the off-diagonal correlations.
        def sphere(k, left, s):
            if k == 1:
                if s * s == left:
                    yield (-s,)
                return
            bound = isqrt(left)
            for x in range(-bound, bound + 1):
                rest = left - x * x
                if (s + x) ** 2 <= (k - 1) * rest:
                    for tail in sphere(k - 1, rest, s + x):
                        yield (x,) + tail

        count = 0
        for v in sphere(r, diag, 0):
            count += 1
            assert any(
                sum(v[i] * v[(i + j) % r] for i in range(r)) != off for j in range(1, r)
            )
        assert count == (3066 if r == 7 else 0)
        print(
            f"exclude {d}->{n} | quotient C{r}, {count} zero-sum sphere points, 0 survivors"
        )
    for d, n in ((20, 22), (21, 22), (33, 34)):
        # Any omitted set sums to n/2. Its parity determines the sign sum here.
        omitted = [S for S in combinations(range(n), n - d) if sum(S) % n == n // 2]
        correlations = {-sum((-1) ** x for x in S) for S in omitted}
        assert len(correlations) == 1
        square = d + (d - 1) * correlations.pop()
        assert isqrt(square) ** 2 != square
        print(f"exclude {d}->{n} | required square {square}")


# --- Order 14. A = C7 x C2, represented by seven columns of two values.


def check14(q):
    """Exhaust one target. Zero is a tag for C2 x C3 x C3."""
    n = q or 18
    I = range(n)
    if q:
        sub = [[(a - b) % n for b in I] for a in I]
        autos = [[k * a % n for a in I] for k in I if gcd(k, n) == 1]
        e = 1
    else:
        V = list(product(range(2), range(3), range(3)))
        sub = [
            [V.index(((p - t) % 2, (a - x) % 3, (b - y) % 3)) for t, x, y in V]
            for p, a, b in V
        ]
        autos = [
            [V.index((p, (a * i + b * j) % 3, (a * k + b * l) % 3)) for p, a, b in V]
            for i, j, k, l in product(range(3), repeat=4)
            if (i * l - j * k) % 3
        ]
        e = V.index((1, 0, 1))
    # Normalize an ordered pair of columns by an automorphism of B, optionally swapping rows
    norm = [[h for h in autos if h[t] == e] for t in I]
    assert sum(bool(x) for x in norm) > n - 14
    neg = sub[0]
    cols = [(u, v) for u in I for v in I if sub[v][u] != sub[u][v]]
    ts = [sub[v][u] for u, v in cols]
    root = cols.index((0, e))

    def least(u, v, r, s):
        x, y = sub[r][u], sub[s][u]
        z, w = sub[s][v], sub[r][v]
        return min(
            [(h[x], h[y]) for h in norm[sub[v][u]]]
            + [(h[z], h[w]) for h in norm[sub[u][v]]],
            default=(n, n),
        )

    L = len(cols)
    # The smallest normalized second column can be put at index 1.
    # Every ordered pair, in either row orientation, must respect that minimum.
    good = [[] for _ in cols]
    bm = [[[0] * L for _ in cols] for k in range(2)]
    # For each assigned column i and direction, store the set of candidate
    # columns yielding a particular difference in each of the two rows.
    block = [[[0] * (2 * n) for _ in cols] for k in range(2)]
    for i, (u, v) in enumerate(cols):
        for j, (r, s) in enumerate(cols):
            if ts[i] in (ts[j], neg[ts[j]]):
                continue
            key = min(least(u, v, r, s), least(r, s, u, v))
            good[i].append((key, j))
            # Within each type both differences are distinct since t_i != +/-t_j.
            for k, flip in enumerate((I, neg)):
                bits = (
                    flip[sub[r][u]],
                    flip[sub[s][v]],
                    n + flip[sub[s][u]],
                    n + flip[sub[r][v]],
                )
                bm[k][i][j] = sum(1 << b for b in bits)
                assert len(set(bits)) == 4
                for b in bits:
                    block[k][i][b] |= 1 << j
    opp = [[int((x - y) % 7 > 3) for y in range(7)] for x in range(7)]
    delta = [[min((x - y) % 7, (y - x) % 7) for y in range(7)] for x in range(7)]
    stats = Counter()

    def dfs(t, allowed, prev, used):
        choices = allowed
        stats[t] += 1
        assert t < 7, ("full assignment", [cols[j] for j in prev])
        for y, i in enumerate(prev):
            overlap = used[delta[t][y]]
            bad = block[opp[t][y]][i]
            while overlap:
                b = overlap & -overlap
                choices &= ~bad[b.bit_length() - 1]
                if not choices:
                    return
                overlap -= b
        while choices:
            # Descendants inherit allowed, not this index's pruned choices.
            bit = choices & -choices
            choices -= bit
            j = bit.bit_length() - 1
            new = used.copy()
            for y, i in enumerate(prev):
                a = delta[t][y]
                dif = bm[opp[t][y]][i][j]
                if new[a] & dif:
                    break
                new[a] |= dif
            else:
                dfs(t + 1, allowed & adj[j], prev + [j], new)

    # Descending threshold lets us add compatible edges only once.
    edges = sorted(((pair, i, j) for i, row in enumerate(good) for pair, j in row))
    adj = [0] * L
    for key, z in sorted(good[root], reverse=True):
        if cols[z] != key:
            continue
        stats[1] += 1
        while edges and edges[-1][0] >= key:
            _, i, j = edges.pop()
            adj[i] |= 1 << j
        dfs(2, adj[root] & adj[z], [root, z], [0, bm[0][root][z], 0, 0])

    totals = tuple(stats[i] for i in range(1, 7))
    assert (
        totals
        == {
            15: (76, 76, 2564, 43609, 41309, 21),
            16: (80, 80, 3043, 61974, 83806, 110),
            17: (63, 63, 2688, 77314, 218343, 1415),
            18: (112, 112, 6818, 249667, 969117, 16121),
            0: (25, 25, 1816, 73737, 309642, 6494),
            19: (80, 80, 4695, 210668, 1354670, 66241),
        }[q]
    )
    name = "C" + str(q) if q else "C2 x C3 x C3"
    print(f"exclude 14->{name} | thresholds and prefixes of length 2..6 {totals}")


def order14():
    groups = [
        (14,),
        (15,),
        (16,),
        (2, 8),
        (4, 4),
        (2, 2, 4),
        (2, 2, 2, 2),
        (17,),
        (18,),
        (2, 3, 3),
        (19,),
    ]
    for g in groups:
        n = prod(g)
        size = prod(gcd(2, m) for m in g)
        assert size == sum(
            all(2 * x % m == 0 for x, m in zip(v, g)) for v in elements(g)
        )
        if n < 14 + size:
            print(f"exclude 14->{g} | {n - size} allowed involution-shift values")
        else:
            check14(n if len(g) == 1 else 0)


# --- Order 21 to 23. First enumerate output counts and input sums per fiber.


def profiles(stats):
    # The parity of the 23 multiplicities has even autocorrelation away from 0.
    full = (1 << 23) - 1

    def rot(w, j):
        return w >> j | ((w << (23 - j)) & full)

    def affine(v):
        for k in range(1, 23):
            w = tuple(v[i * k % 23] for i in range(23))
            for j in range(23):
                yield w[j:] + w[:j]

    # An odd support can be translated to contain zero. Its lexicographically
    # greatest rotation starts with 1. The all-ones mask has weight >21.
    reps = set()
    for mask in range(1, full, 2):
        if mask.bit_count() % 2 and all(
            not ((mask & rot(mask, j)).bit_count() & 1) for j in range(1, 12)
        ):
            v = tuple(mask >> i & 1 for i in range(23))
            stats["anchored"] += 1
            if not any(v[j:] + v[:j] > v for j in range(1, 23)):
                reps.add(min(affine(v)))
    stats["parity"] = len(reps)
    seen = set()

    def grow(n, start, left, pairs):
        if not left:
            if pairs or any(
                sum(n[i] * n[(i + a) % 23] for i in range(23)) > 20
                for a in range(1, 12)
            ):
                return
            stats["profiles before dedup"] += 1
            v = min(affine(tuple(n)))
            if v not in seen:
                seen.add(v)
                yield v
            return
        for i in range(start, 23):
            # C(k+2,2)-C(k,2)=2k+1, all remaining steps cost at least one.
            if 2 * n[i] + left <= pairs:
                cost = 2 * n[i] + 1
                n[i] += 2
                yield from grow(n, i, left - 1, pairs - cost)
                n[i] -= 2

    for v in sorted(reps):
        yield from grow(list(v), 0, (21 - sum(v)) // 2, 10)


def kernel(matrix, p):
    rows = [[x % p for x in row] for row in matrix]
    pivots = []
    n = len(rows[0])
    for j in range(n):
        r = len(pivots)
        k = next((i for i in range(r, len(rows)) if rows[i][j]), None)
        if k is None:
            continue
        rows[r], rows[k] = rows[k], rows[r]
        z = pow(rows[r][j], -1, p)
        rows[r] = [x * z % p for x in rows[r]]
        for i, row in enumerate(rows):
            if i != r and row[j]:
                rows[i] = [(x - row[j] * a) % p for x, a in zip(row, rows[r])]
        pivots.append(j)
    free = [j for j in range(n) if j not in pivots]
    for vals in product(range(p), repeat=len(free)):
        v = [0] * n
        for j, x in zip(free, vals):
            v[j] = x
        for j, row in zip(pivots, rows):
            v[j] = -sum(row[k] * v[k] for k in free) % p
        assert all(sum(a * x for a, x in zip(row, v)) % p == 0 for row in matrix)
        yield v


def possible_totals(n, ids, stats):
    # For each b the domain differences that realize it occur in +/- pairs.
    # Add total sum zero, then translate the first singleton to input zero.
    mat = [[n[(i - b) % 23] - n[(i + b) % 23] for i in ids] for b in range(1, 12)]
    mat.extend([[1] * len(ids), [int(j == 0) for j in range(len(ids))]])
    assert n[ids[0]] == 1
    for x, y in product(kernel(mat, 3), kernel(mat, 7)):
        s = tuple((7 * a + 15 * b) % 21 for a, b in zip(x, y))
        stats["totals"] += 1
        if len(set(s[: n.count(1)])) != n.count(1):
            continue
        yield s


# bit for an unordered graph pair, i.e. its difference modulo simultaneous negation
def bit(x, b):
    x %= 21
    assert x
    if x > 10:
        x, b = 21 - x, -b
    return 1 << (23 * (x - 1) + b % 23)


@lru_cache(None)
def subsets(k):
    L = [[] for _ in range(21)]
    for T in combinations(range(21), k):
        mask = 0
        for x, y in combinations(T, 2):
            v = bit(x - y, 0)
            if mask & v:
                break
            mask |= v
        else:
            L[sum(T) % 21].append((T, sum(1 << x for x in T), mask))
    return L


@lru_cache(None)
def cross(T, U, b):
    mask = 0
    for x in T:
        for y in U:
            v = bit(x - y, b)
            if mask & v:
                return -1
            mask |= v
    return mask


def place(n, ids, s, stats):
    options = [subsets(n[i])[t] for i, t in zip(ids, s)]
    placed = []

    def dfs(j, taken, used):
        stats["dfs"] += 1
        if j == len(ids):
            raise AssertionError(("full assignment", ids, placed))
        for T, occ, inside in options[j]:
            if occ & taken or inside & used:
                continue
            new = used | inside
            for k, U in enumerate(placed):
                v = cross(T, U, (ids[j] - ids[k]) % 23)
                if v == -1 or v & new:
                    break
                new |= v
            else:
                placed.append(T)
                dfs(j + 1, taken | occ, new)
                placed.pop()

    dfs(0, 0, 0)


def order23():
    stats = Counter()
    for n in profiles(stats):
        stats["profiles"] += 1
        ids = sorted((i for i in range(23) if n[i]), key=lambda i: (n[i] != 1, -n[i]))
        for s in possible_totals(n, ids, stats):
            stats["distinct"] += 1
            place(n, ids, s, stats)

    assert stats["anchored"] == 1057
    assert stats["parity"] == 5 and stats["profiles before dedup"] == 1721
    assert stats["profiles"] == 230 and stats["totals"] == 3684
    assert stats["distinct"] == 173 and stats["dfs"] == 1203670
    print("exclude 21->C23 |", dict(stats))
    cross.cache_clear()


# --- Order 21 to 24. A quotient of order k permits at most 24/k identical differences.

full = (1 << 21) - 1


def rot(x, a):
    return x >> a | ((x << (21 - a)) & full)


def binary():
    # Normalize binary supports by complement, translations and units.
    d = 21
    reps = set()
    for size in range(1, d // 2 + 1):
        if 2 * size * (d - size) < 200:
            continue
        for t in combinations(range(1, d), size - 1):
            X = 1 + sum(1 << x for x in t)
            if all((X ^ rot(X, a)).bit_count() in (10, 12) for a in range(1, 11)):
                Y = (0,) + t
                reps.add(
                    min(
                        sum(1 << ((u * (x - b)) % 21) for x in Y)
                        for u in range(1, 21)
                        if gcd(u, 21) == 1
                        for b in Y
                    )
                )
    return sorted(reps)


def lifts2(X, cyc):
    # normalize h(0)=0, use h+=g+1 so h(j)=0 at first g(j)=0.
    j = (~X & (X + 1)).bit_length() - 1
    assert j > 0
    checks = []
    for a in range(1, 11):
        z = X ^ rot(X, a)
        checks.append((z.bit_count() == 10, a, z, X & z if cyc else 0))
    checks.sort()
    for lower in range(0, 1 << j, 2):
        for y in range(lower, 1 << 21, 1 << (j + 1)):
            for _, a, z, r in checks:
                w = (y ^ rot(y, a)) ^ r
                b = (z & w).bit_count()
                if not z.bit_count() - 6 <= b <= 6:
                    break
                c = w.bit_count() - b
                if not 21 - z.bit_count() - 6 <= c <= 6:
                    break
            else:
                yield y


def lift8(X, Y, kind):
    # kind=8,4,2 for C8,C4x2,C2^3
    lo = [(X >> i & 1) + 2 * (Y >> i & 1) for i in range(21)]
    system = {}
    tests = []
    for a in range(1, 11):
        for b in range(4):
            pairs = [
                (x, (x + a) % 21)
                for x in range(21)
                if (
                    (lo[(x + a) % 21] ^ lo[x])
                    if kind == 2
                    else ((lo[(x + a) % 21] - lo[x]) % 4)
                )
                == b
            ]
            assert 3 <= len(pairs) <= 6
            carry = sum(1 << x for x, y in pairs if kind == 8 and lo[y] < lo[x])
            tests.append((a, sum(1 << x for x, y in pairs), carry, len(pairs)))
            # Six differences must split 3+3. Their high bits XOR to one.
            if len(pairs) == 6:
                coeff = 0
                for x, y in pairs:
                    coeff ^= (1 << x) ^ (1 << y)
                rhs = 1 ^ (carry.bit_count() & 1)
                while coeff:
                    j = coeff.bit_length() - 1
                    if j not in system:
                        system[j] = (coeff, rhs)
                        break
                    q, s = system[j]
                    coeff ^= q
                    rhs ^= s
                else:
                    if rhs:
                        return
    # The high bit at input 0 can be set to zero by translation.
    assert 0 not in system
    free = [1 << j for j in range(1, 21) if j not in system]
    for i in range(1 << len(free)):
        z = sum(b for j, b in enumerate(free) if i >> j & 1)
        for j, (c, r) in sorted(system.items()):
            if ((c & z).bit_count() ^ r) & 1:
                z |= 1 << j
        if all(
            n - 3 <= ((z ^ rot(z, a) ^ carry) & m).bit_count() <= 3
            for a, m, carry, n in tests
        ):
            yield z


def order24():
    reps = binary()
    assert len(reps) == 41 and Counter(x.bit_count() for x in reps) == {
        8: 3,
        9: 17,
        10: 21,
    }
    for cyclic4 in (True, False):
        count = 0
        for X in reps:
            for Y in lifts2(X, cyclic4):
                count += 1
                for kind in (8, 4) if cyclic4 else (2,):
                    assert next(lift8(X, Y, kind), None) is None
        assert count == (19 if cyclic4 else 40)
        targets = "C8 and C4 x C2" if cyclic4 else "C2 x C2 x C2"
        print(
            f"exclude 21->C3 times ({targets}) | 41 binary classes, {count} order-four lifts, 0 order-eight lifts"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument(
        "--check-map", metavar="JSON", help="literal, file path or - for stdin"
    )
    modes.add_argument(
        "--fail-control",
        choices=["all", *controls()],
        nargs="?",
        const="all",
        help="deliberately reject bad examples, returning status 1",
    )
    args = parser.parse_args()
    if args.check_map is not None:
        try:
            a, b, _ = check_map(load_map(args.check_map))
        except (ValueError, OSError, RecursionError) as exc:
            print(f"REJECT {exc}", file=sys.stderr)
            return 1
        print(f"PASS d1u | A={a} B={b} d={prod(a)} n={prod(b)}")
        return 0
    if args.fail_control is not None:
        negative(args.fail_control)
        return 1
    expected = [
        (2, 3),
        (4, 5),
        (6, 7),
        (10, 11),
        (12, 13),
        (16, 17),
        (18, 19),
        (3, 3),
        (9, 9),
        (14, 20),
        (20, 31),
        (21, 31),
        (33, 61),
    ]
    for orders, obj in zip(expected, references(), strict=True):
        a, b, f = check_map(obj)
        assert (prod(a), prod(b)) == orders
        moments(a, b, f)
    negative("all")
    exclusion_tests()
    order14()
    order23()
    order24()
    print("N(14)=20 | 23<=N(20)<=31 | 25<=N(21)<=31 | 35<=N(33)<=61")
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
