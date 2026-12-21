#!/usr/bin/env python3
"""Exact finite checks for the two proofs. No files, network or dependencies."""
import sys
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product

if not __debug__:
    raise SystemExit("Run with normal Python, without -O or -OO.")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def negative(name, operation):
    try:
        operation()
    except ValueError as failure:
        print("REJECTED negative control -", name, "-", failure)
    else:
        raise RuntimeError("Negative control passed: " + name)


def prod(values):
    result = 1
    for value in values:
        result *= value
    return result


def parity(mask):
    return bin(mask).count("1") % 2


def size(mask):
    return bin(mask).count("1")


def signs(n):
    return product((-1, 1), repeat=n)


def code(a, q):
    return tuple(1 - 2 * parity(a & j) for j in range(q))


def walsh(values):
    # Unnormalized, integer or Fraction, ordered by subset mask.
    out = list(values)
    step = 1
    while step < len(out):
        for start in range(0, len(out), 2 * step):
            for j in range(start, start + step):
                out[j], out[j + step] = out[j] + out[j + step], out[j] - out[j + step]
        step *= 2
    return out


def degree(values):
    return max((size(j) for j, v in enumerate(walsh(values)) if v), default=-1)


def decoder(u, square=True):
    return tuple(F(value, len(u)) ** (2 if square else 1) for value in walsh(u))


def distribution(weights):
    require(all(w >= 0 for w in weights) and sum(weights) == 1,
            "invalid probability vector")


def check_decoder():
    total = 0
    for q in (2, 4, 8):
        decoded = []
        for u in signs(q):
            w = decoder(u)
            distribution(w)
            decoded.append(w)
            total += 1
        for a in range(q):
            w = decoder(code(a, q))
            require(w[a] == 1, "incorrect point mass")
            require(degree([v[a] for v in decoded]) == 2, "decoder degree")
    print("PASS Walsh decoder -", total, "blocks, point masses and degree 2")
    negative("omit the square", lambda: distribution(decoder((-1,) * 4, False)))


def filter_count(z):
    return z * (z - 3) ** 2 / 4


def polynomials(s):
    return (F(1, 2) + s / 4, F(1, 2) + (3 * s - s ** 3) / 4)


def check_filters():
    # Equality on 4 distinct arguments certifies each cubic identity.
    for t in map(F, (-2, -1, 0, 1, 2, 3, 4)):
        require(1 - filter_count(t) == (4 - t) * (t - 1) ** 2 / 4, "count identity")
        for b in (-1, 1):
            require(2 - b * (3 * t - t ** 3) == (2 + b * t) * (1 - b * t) ** 2,
                    "score identity")
    for b in (0, 1):
        require(filter_count(F(b)) == b, "count endpoint")
        p, e = polynomials(F(2 * b - 1))
        require(abs(p - b) == F(1, 4) and e == b, "score endpoint")
    # Check the Chebyshev recurrence C_d(1-2c)=1-2 sin^2(d alpha)
    # on rational points cos(2 alpha) + i sin(2 alpha) of the unit circle.
    for t in (F(0), F(1, 5), F(1, 2), F(1)):
        x = (1 - t*t) / (1 + t*t)
        y = 2*t / (1 + t*t)
        left, right = F(1), x
        re, im = F(1), F(0)
        for d in range(1, 31):
            re, im = re*x - im*y, re*y + im*x
            require(re == right and re*re + im*im == 1, "Chebyshev recurrence")
            left, right = right, 2*x*right - left
    print("PASS exact filter identities and Chebyshev recurrence through degree 30")


def check_count():
    # m=2, k=3, alphabet F_2^2. Only the edge (0,0,0) has nonzero RHS.
    edges = [(i, 2+j, 4+k, int(i+j+k == 0)) for i, j, k in product(range(2), repeat=3)]
    hist = Counter()
    values = {}
    for x in product(range(4), repeat=6):
        count = sum((x[i] ^ x[j] ^ x[k]) == r for i, j, k, r in edges)
        hist[count] += 1
        values[x] = filter_count(F(count, 2))
        require(0 <= values[x] <= 1, "letter range")
        if count in (0, 2):
            require(values[x] == count // 2, "count promise")
    require(hist[0] == 480 and hist[2] == 1344 and max(hist) == 7, "finite instance")
    # Type 4 denotes the uniform distribution. All malformed blocks are included.
    types = Counter()
    for u in signs(4):
        w = decoder(u)
        if F(1) in w:
            a = w.index(1)
        else:
            require(w == (F(1, 4),) * 4, "unexpected block type")
            a = 4
        types[a] += 1
    require(types == Counter({0: 2, 1: 2, 2: 2, 3: 2, 4: 8}), "block multiplicities")

    @lru_cache(None)
    def expected(key):
        if 4 not in key:
            return values[key]
        j = key.index(4)
        return sum(expected(key[:j] + (a,) + key[j+1:]) for a in range(4)) / 4

    represented = 0
    for key in product(range(5), repeat=6):
        value = expected(key)
        require(0 <= value <= 1, "off-code range")
        represented += prod(types[j] for j in key)
    require(represented == 2**24, "incomplete binary cube")
    print("PASS count example - 4096 letter inputs, max K = 7, K=0/2 counts = 480/1344")
    print("PASS off-code range - 15625 distribution tuples cover", represented, "binary inputs")


def edge_masks(k):
    # All perfect transversal matchings on k parts of two positions.
    for offsets in product(range(2), repeat=k-1):
        offset = (0,) + offsets
        yield tuple(sum(1 << (2*j + (s ^ shift)) for j, shift in enumerate(offset))
                    for s in range(2))


def restricted_index(mask, edges):
    # Restricted characters agree up to a sign iff their indices differ by
    # a union of matched tuples. Eliminate the first bit of each tuple.
    for e in edges:
        if mask & (e & -e):
            mask ^= e
    return mask


def orthogonal(good, indices):
    images = [indices[a] for a in range(len(good)) if good[a]]
    require(len(set(images)) == len(images), "restricted characters collide")


def check_queries():
    for ell in (1, 2):
        k = 2*ell + 1
        masks = range(1 << (2*k))
        matchings = tuple(edge_masks(k))
        flips = [[0] * len(masks) for _ in range(2*k)]
        for edges in matchings:
            ids = [restricted_index(a, edges) for a in masks]
            good = [all(size(a & e) <= ell for e in edges) for a in masks]
            orthogonal(good, ids)
            for i in range(2*k):
                toggled = 1 << i
                by_direction = (set(), set())
                for a in masks:
                    b = a ^ toggled
                    if good[a] == good[b]:
                        continue
                    flips[i][a] += 1
                    e = next(e for e in edges if e & toggled)
                    require(size(e & a & ~toggled) == ell, "wrong transition threshold")
                    image = ids[b]
                    seen = by_direction[int(good[a])]
                    require(image not in seen, "nonorthogonal query errors")
                    seen.add(image)
        for row in flips:
            for a in masks:
                require(row[a] * 2**ell <= len(matchings) * size(a)**ell,
                        "transition probability")
        print("PASS restricted characters - k =", k, "matchings =", len(matchings),
              "query cases =", len(matchings) * len(masks) * 2*k)
    edges = next(edge_masks(3))
    ids = [restricted_index(a, edges) for a in range(64)]
    too_many = [all(size(a & e) <= 2 for e in edges) for a in range(64)]
    negative("allow two positions per triple", lambda: orthogonal(too_many, ids))


def check_cubic_cube():
    # Toy n=2, q=4, two spare signs. Same polynomials with M=4.
    rows = tuple(signs(2))
    blocks = {u: decoder(u) for u in signs(4)}
    valid = {code(a, 4) for a in range(4)}
    approx, exact = [], []
    promise = Counter()
    for u, v in product(blocks, repeat=2):
        for y in signs(2):
            score = sum((blocks[u][a] + blocks[v][a]) * sum(x*t for x, t in zip(r, y))
                        for a, r in enumerate(rows))
            for z in signs(2):
                s = (score + sum(z)) / 4
                p, e = polynomials(s)
                require(0 <= p <= 1 and 0 <= e <= 1, "cubic cube range")
                if u in valid and v in valid and abs(s) == 1:
                    target = int(s == 1)
                    require(e == target and abs(p - target) == F(1, 4), "cubic promise")
                    promise[target] += 1
                approx.append(p)
                exact.append(e)
    d, d2 = degree(approx), degree(exact)
    require(d == 3 and d2 <= 9 and promise[0] and promise[1], "toy cube degrees")
    print("PASS score example -", len(exact), "binary inputs, Fourier degrees", d, d2,
          "promise counts", promise[0], promise[1])


def check_flips():
    p = 8
    totals = 0
    for z in signs(p):
        for d in range(-p, p+1, 2):
            delta = sum(z) - d
            eligible = [j for j, value in enumerate(z) if value*delta > 0]
            k = abs(delta) // 2
            subsets = list(combinations(eligible, k))
            require(subsets, "unreachable correction")
            for subset in subsets:
                require(sum(-v if j in subset else v for j, v in enumerate(z)) == d,
                        "incorrect balance")
            for j in eligible:
                require(sum(j in s for s in subsets) * len(eligible) == k * len(subsets),
                        "asymmetric flip probability")
            totals += len(subsets)
    print("PASS balance correction -", totals, "subsets across all 8-sign inputs and targets")


def check_tilts():
    # Rational e^beta=9/4 so that even the halfway field is exact.
    lam, cap = F(9, 4), F(3, 2)
    ys = tuple(signs(3))
    initial = ((1, 1, 1),)
    rows = ((1, -1, 1), (1, 1, -1), (-1, 1, 1), (-1, -1, -1))
    q = len(rows)

    def fields(L):
        return tuple(lam**sum(v[j] for v in L) for j in range(3))

    def mean(a):
        return (a - 1/a) / (a + 1/a)

    def stdev(a):
        return 2 / (a + 1/a)

    def density(v, y, ratio=lam):
        return prod(1 + mean(ratio)*x*t for x, t in zip(v, y))

    def capped(v, y):
        return min(cap, density(v, y))

    @lru_cache(None)
    def mass(L, y):
        return prod(1 + mean(a)*t for a, t in zip(fields(L), y)) / len(ys)

    @lru_cache(None)
    def norm(L):
        return sum(prod(density(v, y) for v in L) for y in ys) / F(len(ys))

    @lru_cache(None)
    def basis(L, y, mask):
        return prod((t-mean(a))/stdev(a) for j, (a, t) in enumerate(zip(fields(L), y))
                    if (mask >> j) & 1)

    lists = [initial + chosen for k in range(3) for chosen in combinations(rows, k)]
    for L in lists:
        require(sum(mass(L, y) for y in ys) == 1, "tilted measure")
        for y in ys:
            require(mass(L, y) * norm(L) * len(ys) == prod(density(v, y) for v in L),
                    "product normalization")
            for j, a in enumerate(fields(L)):
                e = basis(L, y, 1 << j)
                require(y[j] == mean(a) + stdev(a)*e, "query basis column one")
                require(y[j]*e == stdev(a) - mean(a)*e, "query basis column two")
                # e = y exp(-y field), hence de/dfield = -y e.
                require(e == y[j]*a**(-y[j]) and -y[j]*e == mean(a)*e - stdev(a),
                        "basis derivative")
        for u, v in product(range(8), repeat=2):
            gram = sum(mass(L, y)*basis(L, y, u)*basis(L, y, v) for y in ys)
            require(gram == int(u == v), "tilted basis Gram matrix")
    for v, y in product(rows, ys):
        require(capped(v, y)**2 <= cap * density(v, y, F(3, 2))**2, "midpoint cap")
    print("PASS tilted coordinates -", len(lists), "product laws, Gram matrices, "
          "derivatives and query matrices")

    # Exact expansion of the squared norm in (7), including clipped terms.
    h = (1, -2, 3, -2)
    require(sum(h) == 0, "test input centered")
    mask = 3

    def value(a, y):
        return h[a]*basis(initial + (rows[a],), y, mask)

    orig = diag = off = tail = F(0)
    for y in ys:
        g = [capped(v, y) for v in rows]
        f = [density(v, y) for v in rows]
        total = sum(g[a]*value(a, y) for a in range(q)) / q
        orig += mass(initial, y) * total**2
        for a, c in product(range(q), repeat=2):
            if a == c:
                diag += mass(initial, y)*g[a]**2*value(a, y)**2/q**2
                continue
            L = initial + (rows[a], rows[c])
            wt = g[a]*g[c]/(f[a]*f[c])
            new = mass(L, y)*norm(L)/norm(initial)*wt
            require(new == mass(initial, y)*g[a]*g[c], "off-diagonal density")
            off += new*value(a, y)*value(c, y)/q**2
            tail += mass(L, y)*(1-g[a]/f[a])*basis(L, y, mask)**2/q**2
    require(orig == diag + off and diag > 0 and off != 0 and tail > 0, "erasure identity")
    print("PASS label erasure - clipped two-label expansion with nonzero diagonal, "
          "cross and tail terms")

    # Two distinct letter registers, centered conditionally on the signs.
    for y in ys:
        laws = []
        for table in (rows, rows[::-1]):
            gs = [capped(v, y) for v in table]
            laws.append([g/sum(gs) for g in gs])
        states = list(product(range(q), repeat=2))

        def average(hh, i):
            return {(a, c): sum(laws[i][s] * hh[(s, c) if i == 0 else (a, s)]
                                for s in range(q)) for a, c in states}

        def center(hh, i):
            avg = average(hh, i)
            return {x: hh[x] - avg[x] for x in states}

        def query(hh, i):
            return {x: hh[x] * (-1)**x[i] for x in states}

        test = {(a, c): F((a+1)**2 * (c+1) + 3*a) for a, c in states}
        d0, d1 = average(test, 0), average(test, 1)
        require(average(d0, 0) == d0 and average(d1, 1) == d1, "projection identity")
        constant = average(d0, 1)
        require(constant == average(d1, 0), "conditional projections commute")
        pieces = [constant, center(d1, 0), center(d0, 1), center(center(test, 0), 1)]
        for x in states:
            require(sum(piece[x] for piece in pieces) == test[x], "component sum")
        for u, v in combinations(pieces, 2):
            require(sum(laws[0][a]*laws[1][c]*u[a, c]*v[a, c] for a, c in states) == 0,
                    "conditional orthogonality")
        for i in range(2):
            require(center(query(test, i), 1-i) == query(center(test, 1-i), i),
                    "centering an unqueried label")
    print("PASS conditional centering - commuting projections, orthogonal components "
          "and letter queries")


def check_powers():
    s, c, gamma = F("1.02"), F("2.02"), F("0.86")
    a, t, h = F("0.05"), F("0.01"), F("0.04")
    tail = (gamma - s*s/2)**2 / (2*s*s)
    require(c*c/2 > 2 and 2*s > c, "score margins")
    require(gamma > s*s/2 and tail > F("0.055") > a, "clipping tail")
    require(2 - 2*a - gamma > 1 and (2-gamma)/2 > a, "normalizer exponents")
    require(2*t - F(1, 2) < -F("0.4") and 4*t-1 < -F("0.4"), "tilt expansion")
    require(gamma - 1 + 2*t < -2*a, "basis-change squared error")
    require(t < a/4 and 2*t < F(1, 2) and 2*t < h < a, "total hybrid errors")
    require(t/3 == F(1, 300), "binary length exponent")
    for ell in range(1, 101):
        k = 2*ell + 1
        R = 2*k - 2
        require((k-1)*R - (2*k+2)*(R-k) == 6 - 2*k <= 0, "union bound")
        exponent = F(ell, ell+2)
        require(exponent + (exponent - 1)*F(ell, 2) == 0, "matching balance")
    require(F(1, 3)*F(1, 9) == F(1, 27), "tripartite exponent")
    print("PASS rational power comparisons - clipping exponent", tail,
          "and total query error power", t-a/4)
    negative("increase query exponent to 1/70",
             lambda: require(F(1, 70) < a/4, "accumulated error need not decay"))


def main():
    check_decoder()
    check_filters()
    check_count()
    check_queries()
    check_cubic_cube()
    check_tilts()
    check_flips()
    check_powers()
    print("All finite checks passed. Asymptotic claims require the proof.")


if __name__ == "__main__":
    main()
