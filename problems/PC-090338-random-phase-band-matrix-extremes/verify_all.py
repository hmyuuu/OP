#!/usr/bin/env python3
"""Finite exact checks for PC-90338. No simulation or network access."""
import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

import sys
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


def equal(got, expected, name):
    if got != expected:
        raise ArithmeticError(f"{name}: got {got}, expected {expected}")


def negative(bad, expected, name):
    try:
        equal(bad, expected, name)
    except ArithmeticError:
        print(f"PASS negative control rejected {name} ({bad} != {expected})")
    else:
        raise ArithmeticError("Negative control did not fail: " + name)


def direct_counts(w, n):
    """Enumerate linearly nonbacktracking balanced walks from zero."""
    counts = Counter()
    flow = Counter()
    steps = tuple(a for a in range(-w, w + 1) if a)

    def visit(last, x, length):
        if x == 0 and length % 2 == 0 and not any(flow.values()):
            counts[length] += 1
        if length == n or abs(x) > (n - length) * w:
            return
        for a in steps:
            if a == -last:
                continue
            y = x + a
            key = (min(x, y), max(x, y))
            sign = 1 if y > x else -1
            flow[key] += sign
            visit(a, y, length + 1)
            flow[key] -= sign

    visit(0, 0, 0)
    return counts


def matchings(ids):
    if not ids:
        yield ()
        return
    i = ids[0]
    for index, j in enumerate(ids[1:], 1):
        if j == i + 1:
            continue  # forced reversal, with the starting corner exempt
        for tail in matchings(ids[1:index] + ids[index + 1:]):
            yield ((i, j),) + tail


def canonical(labels):
    names = {}
    return tuple(names.setdefault(x, len(names)) for x in labels)


def polygon_vertices(n, pairs):
    labels = list(range(n))
    for i, j in pairs:
        for a, b in ((i, (j + 1) % n), ((i + 1) % n, j)):
            u, v = labels[a], labels[b]
            labels = [u if x == v else x for x in labels]
    return canonical(labels)


def partitions(n):
    if n == 0:
        yield ()
        return
    for smaller in partitions(n - 1):
        for new in range(max(smaller, default=-1) + 2):
            yield smaller + (new,)


def refines(a, b):
    return all(a[i] != a[j] or b[i] == b[j]
               for i, j in combinations(range(len(a)), 2))


@lru_cache(None)
def lattice(v):
    parts = sorted(partitions(v), key=lambda p: -max(p))
    return [(p, [q for q in parts if q != p and refines(q, p)]) for p in parts]


def face_weight(face, pairs, p, correct=True):
    f = tuple(p[v] for v in face) + (p[0],)
    if any(a == b for a, b in zip(f, f[1:])):
        return F(0)
    if any(a == b for a, b in zip(f, f[2:])):
        return F(0)
    counts = Counter(tuple(sorted((f[i], f[i + 1]))) for i, j in pairs)
    return F(1, prod(factorial(m) for m in counts.values()) if correct else 1)


def embeddings(face, w):
    """Assign labels to abstract vertices, allowing coincidences."""
    v = 1 + max(face)
    neighbors = [set() for _ in range(v)]
    for a, b in zip(face, face[1:] + (0,)):
        if a == b:
            return Counter()
        neighbors[max(a, b)].add(min(a, b))
    labels = [0]
    multiplicity = Counter()

    def assign(i):
        if i == v:
            multiplicity[canonical(labels)] += 1
            return
        earlier = [labels[x] for x in neighbors[i]]
        for y in range(max(earlier) - w, min(earlier) + w + 1):
            if y not in earlier:
                labels.append(y)
                assign(i + 1)
                labels.pop()

    assign(1)
    return multiplicity


def maps_count(w, n):
    total, raw, mobius = F(0), F(0), F(0)
    for pairs in matchings(tuple(range(n))):
        face = polygon_vertices(n, pairs)
        v = 1 + max(face)
        g, rem = divmod(n // 2 - v + 1, 2)
        equal((rem, g >= 1), (0, True), "Euler genus")
        degree = Counter(face)
        d0 = degree[0] - 1 + sum(max(0, degree[i] - 3) for i in range(1, v))
        reduced = 1 + sum(degree[i] >= 3 for i in range(1, v))
        equal(reduced, 4 * g - d0, "scheme vertex deficit")
        mult = embeddings(face, w)
        if not mult:
            continue
        coeff = {}
        for p, lower in lattice(v):
            value = face_weight(face, pairs, p)
            coeff[p] = value - sum(coeff[q] for q in lower)
            if p in mult:
                total += mult[p] * value
                mobius += mult[p] * (coeff[p] + sum(coeff[q] for q in lower))
                raw += mult[p] * face_weight(face, pairs, p, False)
    equal(mobius, total, "partition inversion")
    return total, raw


def walk_tests():
    row = direct_counts(2, 12)
    for length in range(2, 13, 2):
        value, raw = maps_count(2, length)
        equal(value, row[length], "polygon count")
    print("PASS W=2 line counts at lengths 2,4,...,12 =", [row[n] for n in range(2, 13, 2)])
    negative(raw, value, "dropping bond factorials")


def rooted_cubic(v):
    """Fixed vertex rotations. Name vertices on discovery from dart zero."""
    n = 3 * v
    match = [-1] * n
    rotate = [i - 2 if i % 3 == 2 else i + 1 for i in range(n)]

    def extend(known):
        i = next((k for k in range(known) if match[k] < 0), known)
        if i == known:
            if known < n:
                return
            j = 0
            for size in range(1, n + 1):
                j = rotate[match[j]]
                if j == 0:
                    if size == n:
                        yield tuple((x // 3, y // 3) for x, y in enumerate(match) if x < y)
                    return
            raise ArithmeticError("non-permutation")
        for j in range(i + 1, known + (known < n)):
            if match[j] >= 0 or i // 3 == j // 3:
                continue
            match[i], match[j] = j, i
            yield from extend(known + 3 if j == known else known)
            match[i] = match[j] = -1

    yield from extend(3)


def integral(v, edges):
    """Sum ordered-gap weights by a subset recursion."""
    size = 1 << v
    dp = [F(0)] * size
    dp[0] = F(1)
    for mask in range(1, size):
        cut = sum(((mask >> i) ^ (mask >> j)) & 1 for i, j in edges)
        dp[mask] = sum(dp[mask ^ (1 << i)] for i in range(v) if (mask >> i) & 1)
        if mask != size - 1:
            dp[mask] /= cut
    return dp[-1]


def coefficient_tests():
    u = [F(1)]
    for g in (1, 2):
        u.append(F(25 * (g - 1) ** 2 - 1, 48) * u[-1]
                 - sum((u[i] * u[g - i] for i in range(1, g)), F(0)) / 2)
        v, m = 4 * g - 2, 6 * g - 3
        graphs = list(rooted_cubic(v))
        rooted_sum = sum(integral(v, edges) for edges in graphs)
        c = rooted_sum / (2 * m)
        h = F(2 * (5 * g - 3) * 6 ** g, 2 ** m) * c
        equal(h, -(2 ** (5 * g - 1)) * u[g], "cubic coefficient")
        # Independent integral with a new subdivision vertex on the root edge.
        subdivided = F(0)
        for edges in graphs:
            (i, j), rest = edges[0], edges[1:]
            subdivided += integral(v + 1, rest + ((i, v), (v, j)))
        equal(subdivided * F(6 ** g, 2 ** (m + 1)), h, "root subdivision")
        print(f"PASS genus {g}: {len(graphs)} rooted cores, C={c}, H={h}, u={u[g]}")


def step_formula(w, l, x):
    total = 0
    for i in range(l + 1):
        count = int(x == 0) if i == 0 else 0
        for j in range(i + 1) if i else ():
            d = x + (i - 2 * j) * w
            if d < 0 or (d == 0 and j == i):
                continue
            count += (-1) ** j * comb(i, j) * comb(d - j + i - 1, i - 1)
        total += (-1) ** (l - i) * comb(l, i) * count
    return total


def step_tests():
    checked = 0
    for w in range(1, 10):
        sums = Counter({0: 1})
        for l in range(1, 10):
            updated = Counter()
            for x, number in sums.items():
                for a in range(-w, w + 1):
                    if a:
                        updated[x + a] += number
            sums = updated
            for x in range(l * w + 2):
                equal(step_formula(w, l, x), sums[x], "short kernel")
                checked += 1
    print("PASS inclusion-exclusion at", checked, "lattice displacements")


def interpolate(xs, ys, x):
    return sum(y * prod(F(x - z, t - z) for z in xs if z != t)
               for t, y in zip(xs, ys))


def gap_tests():
    # Three marked gaps, a product with support crossing integer planes.
    # Grid includes ties. Fractional-order pieces have polynomial weights
    # in the integer coordinates of degree 3, so their sums have degree <= 6.
    def example(w, omit_ties=False):
        result = 0
        for a, b, c in product(range(w + 1), repeat=3):
            if b == 0 or a + b > w or b + c > w or a + b + c < w:
                continue
            pts = (0, a % w, (a + b) % w, (a + b + c) % w)
            if omit_ties and len(set(pts)) != len(pts):
                continue
            result += (w + a) * (2 * w - b - c) * (w + c)
        return result

    grids = list(range(1, 8))
    values = [example(w) for w in grids]
    for w in range(8, 23):
        equal(interpolate(grids, values, w), example(w), "gap polynomial")
    print("PASS marked-gap lattice polynomial on 15 held-out grids")
    negative(example(10, True), example(10), "discarding ties")

    # Check ordering once per labelled position, including ties at the pin.
    edges = ((0, 1), (1, 2), (1, 2), (2, 0), (1, 1))
    m = 5
    by_position = Counter()
    for x, y in product(range(-m, m + 1), repeat=2):
        p = (0, x, y)
        if max(p) - min(p) <= m:
            by_position[sum(abs(p[i] - p[j]) for i, j in edges)] += 1
    by_gaps = Counter()
    for order in permutations(range(3)):
        d = [sum((i in order[:k]) != (j in order[:k]) for i, j in edges)
             for k in (1, 2)]
        starts = [int(x > y) for x, y in zip(order, order[1:])]
        for a in range(starts[0], m + 1):
            for b in range(starts[1], m - a + 1):
                by_gaps[d[0] * a + d[1] * b] += 1
    equal(by_gaps, by_position, "ordered gaps")
    print("PASS ordered gaps with ties, loop and parallel edges")


def heat_tests():
    # Compare Chebyshev recurrence with the Laurent contour on powers of 2a-2.
    row = {0: 1}
    for k in range(41):
        for n in range(k + 1):
            c = (-1) ** (k - n) * (comb(2 * k, k + n) - comb(2 * k, k + n + 2))
            equal(row.get(n, 0), c, "Laurent coefficient")
        new = Counter()
        for n, value in row.items():
            new[n + 1] += value
            new[n] -= 2 * value
            if n:
                new[n - 1] += value
        row = new
    print("PASS heat Laurent identity through Taylor order 40")

    # Use exact fifth-power bandwidths so all interpolation nodes are rational.
    for degree in range(1, 13):
        nodes = [F(1, 32 * i) for i in range(1, degree + 2)]
        target = F(1, 32 ** 2)
        coeff = [(-1) ** j * (17 ** j + 1) for j in range(degree + 1)]

        def polynomial(x):
            return sum(c * x ** j for j, c in enumerate(coeff))

        equal(interpolate(nodes, list(map(polynomial, nodes)), target),
              polynomial(target), "bandwidth interpolation")
    print("PASS bandwidth interpolation for 12 polynomial degrees")


def connected(v, edges):
    seen = {0}
    for _ in range(v):
        for i, j in edges:
            if i in seen or j in seen:
                seen.update((i, j))
    return len(seen) == v


def deletion_tests():
    for g in (1, 2):
        v = 4 * g - 2
        total = deleted = F(0)
        count = 0
        for edges in rooted_cubic(v):
            total += integral(v, edges)
            (i, j), rest = edges[0], edges[1:]
            if not connected(v, rest):
                continue
            count += 1
            mass = integral(v, rest)
            leaves = rest + ((i, v), (j, v + 1))
            equal(integral(v + 2, leaves), 4 * mass, "two marked leaves")
            equal((len(leaves) + (v + 2) - 1), 10 * g - 3, "two-face homogeneity")
            deleted += mass
        print(f"PASS genus {g}: {count} deletable roots, weighted ratio {deleted/total}")


def two_walk_tests():
    # Compare direct joint phase averaging with the ballot reduction,
    # retaining open phase currents in each individual closed walk.
    w = 2
    d = 2 * w
    steps = (-2, -1, 1, 2)

    def currents(length, nb):
        result = Counter()
        for word in product(steps, repeat=length):
            if sum(word) or (nb and any(a == -b for a, b in zip(word, word[1:]))):
                continue
            x = 0
            flow = Counter()
            for a in word:
                y = x + a
                flow[min(x, y), max(x, y)] += 1 if x < y else -1
                x = y
            result[tuple(sorted((e, z) for e, z in flow.items() if z))] += 1
        return result

    def pair(left, right):
        return sum(n * right[tuple((e, -z) for e, z in key)]
                   for key, n in left.items())

    ordinary = {}
    stack = {}
    for length in range(0, 9, 2):
        ordinary[length] = currents(length, False)
        stack[length] = currents(length, True)
    reconstructed = {}
    for k in range(1, 5):
        coefficients = Counter()
        path_counts = Counter()
        for word in product((-1, 1), repeat=2 * k):
            height = 0
            pending = []
            choices = 1
            for step in word:
                if step == 1:
                    pending.append(d if height == 0 else d - 1)
                elif not pending:
                    break
                else:
                    choices *= pending.pop()
                height += step
            else:
                coefficients[height] += choices
                path_counts[height] += 1
        row = Counter()
        for length, coefficient in coefficients.items():
            r = k - length // 2
            expected = comb(2 * k, r) - (comb(2 * k, r - 1) if r else 0)
            equal(path_counts[length], expected, "ballot multiplicity")
            for current, number in stack[length].items():
                row[current] += coefficient * number
        equal(row, ordinary[2 * k], "stack reconstruction with phase currents")
        reconstructed[2 * k] = row
    joint = []
    for k1 in (2, 3, 4):
        a, b = 2 * k1, 12 - 2 * k1
        exact = pair(ordinary[a], ordinary[b])
        equal(pair(reconstructed[a], reconstructed[b]), exact, "joint power split")
        joint.append(exact)
    print("PASS two-walk counts for total length 12 =", joint)
    negative(ordinary[6][()] ** 2, joint[1], "ignoring cross currents")


def ballot_convolution_tests():
    def b(m, l):
        if m < l or (m - l) % 2:
            return 0
        r = (m - l) // 2
        return comb(m, r) - (comb(m, r - 1) if r else 0)

    count = 0
    for k in range(1, 15):
        for total in range(0, 2 * k + 1, 2):
            for left in range(total + 1):
                right = total - left
                got = sum(b(j, left) * b(2 * k - j, right) for j in range(2 * k + 1))
                equal(got, b(2 * k + 1, total + 1), "last departure bijection")
                count += 1
    print("PASS", count, "ballot convolutions including odd perimeters")
    # Check the exact coefficient ratio for the two map sums
    # after squaring to remove the square root from the two-face factor.
    for g in (1, 2):
        v = 4 * g - 2
        roots = list(rooted_cubic(v))
        total = sum(integral(v, edges) for edges in roots)
        deleted = sum(integral(v, edges[1:]) for edges in roots if connected(v, edges[1:]))
        ratio = deleted / total
        equal(ratio, {1: F(3, 2), 2: F(923, 448)}[g], "weighted ratio")
        h = {1: F(1, 3), 2: F(49, 9)}[g]
        squared = F(3, 2) ** (6 * g - 2) * F(6) ** (1 - 4 * g) * (4 * deleted / h) ** 2
        equal(squared, F(4, 6) * (F(6 * g - 3, 5 * g - 3) * ratio) ** 2,
              "two-face integral coefficient")
    equal(F(2, 6) * F(6, 5) * F(5, 2), 1, "conditional saddle threshold")
    print("PASS two-face coefficient ratios and conditional threshold normalization")


if __name__ == "__main__":
    walk_tests()
    coefficient_tests()
    step_tests()
    gap_tests()
    heat_tests()
    deletion_tests()
    two_walk_tests()
    ballot_convolution_tests()
    print("All finite checks passed. The asymptotic estimates require proof review.")
