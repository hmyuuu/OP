#!/usr/bin/env python3
"""Exact finite checks for the d=9 minimal-support AME bound.

No files, input, network, or third-party packages are needed.  Two alternative
published classification inputs are used in the proof. Either suffices.
Neither original global classification search is repeated here.
Egan and Wanless, Table 6, https://arxiv.org/abs/1406.3681
Lam, Kolesova and Thiel, https://doi.org/10.1016/0012-365X(91)90280-F
"""

import sys
from collections import Counter
from itertools import combinations, product
from operator import itemgetter

if not __debug__:
    raise SystemExit("Run without -O or -OO.")

F = range(9)
STAR = tuple(range(1, 9))
ALL = tuple(F)
INF = 9


def check(ok, context):
    if not ok:
        raise ValueError(context)


# a + b*i is a + 3*b in the program.  In the field i^2 = -1.
def add(x, y):
    return (x % 3 + y % 3) % 3 + 3 * ((x // 3 + y // 3) % 3)


def mul(x, y):
    a, b = x % 3, x // 3
    c, d = y % 3, y // 3
    return (a * c - b * d) % 3 + 3 * ((a * d + b * c) % 3)


INV = {x: next(y for y in F if mul(x, y) == 1) for x in STAR}
SQUARES = {mul(x, x) for x in F}


def dot(a, b):
    check(len(a) == len(b), "dot product dimensions")
    s = 0
    for x, y in zip(a, b):
        s = add(s, mul(x, y))
    return s


def evaluate(c, x):
    if x == INF:
        return c[-1]
    y = 0
    for v in reversed(c):
        y = add(mul(y, x), v)
    return y


def rs(points, k):
    return [tuple(evaluate(c, x) for x in points) for c in product(F, repeat=k)]


def check_oa(rows, n, k):
    check(len(rows) == 9**k, "number of rows")
    check(all(len(w) == n and all(x in F for x in w) for w in rows), "shape or alphabet")
    for cols in combinations(range(n), k):
        project = itemgetter(*cols)
        check(len({project(w) for w in rows}) == len(rows), ("failed projection", cols))


# Construct the 14 other representatives.  Only their OA tests and
# invariants matter, so no facts about finite planes are assumed here.
def twist(x, b):
    return mul(x if b in SQUARES else mul(mul(x, x), x), b)


def h_blocks():
    blocks = [tuple(range(81, 91))]
    for x in F:
        blocks.append(tuple(9 * x + y for y in F) + (90,))
    for m, b in product(F, repeat=2):
        blocks.append(tuple(9 * x + add(twist(x, m), b) for x in F) + (81 + m,))
    return blocks


def dual(blocks):
    return [tuple(j for j, line in enumerate(blocks) if x in line) for x in range(91)]


def u_points():
    points = [(x, y, 1) for x, y in product(F, repeat=2)]
    points += [(x, 1, 0) for x in F] + [(1, 0, 0)]
    return points


def u_blocks():
    points = u_points()
    forms = [[dot(c, p) for p in points] for c in product(range(3), repeat=3)]
    blocks = set()
    for a, b in product(forms, repeat=2):
        if any(a) or any(b):
            blocks.add(tuple(i for i in range(91) if add(a[i], twist(3, b[i])) == 0))
    return sorted(blocks)


# Independent coverage check conditional on the four-plane theorem of
# Lam, Kolesova and Thiel. Only the images of small generating sets
# are specified. Every alleged permutation is checked on every block.
def line_permutation(blocks, p):
    check(sorted(p) == list(range(91)), "point permutation")
    index = {frozenset(l): i for i, l in enumerate(blocks)}
    action = tuple(index[frozenset(p[t] for t in l)] for l in blocks)
    check(sorted(action) == list(range(91)), "line permutation")
    return action


def hall_action(h, data):
    # Affine map on F_3^4, then extend to directions.
    image = []
    for i in range(81):
        digits = (1, (i // 9) % 3, i // 27, i % 3, (i // 3) % 3)
        x = dot(digits, [a // 9 for a in data])
        y = dot(digits, [a % 9 for a in data])
        image.append(9 * x + y)
    index = {frozenset(l[:-1]): l[-1] for l in h[1:]}
    for t in range(81, 91):
        line = next(l for l in h if t in l and 0 in l)
        image.append(index[frozenset(image[i] for i in line[:-1])])
    return tuple(image)


def u_actions():
    p = u_points()
    index = {tuple(twist(x, b) for x in v): i for i, v in enumerate(p) for b in STAR}
    check(len(index) == 728, "point normalization")
    yield tuple(index[y, z, x] for x, y, z in p)
    yield tuple(index[add(x, y), y, z] for x, y, z in p)
    yield tuple(index[tuple(add(x % 3, mul(4, x // 3)) for x in v)] for v in p)


def test_orbits(tag, blocks, perms, expected):
    actions = [(p, line_permutation(blocks, p)) for p in perms]
    unseen = {(b, x, y) for b, line in enumerate(blocks) for x, y in combinations(line, 2)}
    check(len(unseen) == 4095, "marked lines")
    sizes = []
    for b, i, j in expected:
        root = (b, blocks[b][i], blocks[b][j])
        check(root in unseen, ("same orbit", root))
        todo = [root]
        unseen.remove(root)
        size = 0
        while todo:
            l, x, y = todo.pop()
            size += 1
            for p, a in actions:
                new = (a[l], min(p[x], p[y]), max(p[x], p[y]))
                if new in unseen:
                    unseen.remove(new)
                    todo.append(new)
        sizes.append(size)
    check(not unseen, ("missed marked lines", tag))
    print(f"{tag} marked-line orbit sizes:", *sizes)


def cross_check(h, d, u, choices):
    print("Alternative classification input: Lam-Kolesova-Thiel, at most four planes.")
    hp = [hall_action(h, a) for a in [(78, 50, 60, 68, 33), (12, 44, 52, 20, 30)]]
    dp = [line_permutation(h, p) for p in hp]
    for tag, lines, perms in (("H", h, hp), ("D", d, dp), ("U", u, u_actions())):
        expected = [(b, i, j) for t, _, b, pairs in choices if tag == t for i, j in pairs]
        test_orbits(tag, lines, perms, expected)


def representatives():
    yield "F", rs(STAR, 2)
    h, u = h_blocks(), u_blocks()
    d = dual(h)
    for blocks in (h, d, u):
        check(len(blocks) == 91 and all(len(l) == 10 for l in blocks), "block sizes")
        check(all(len(set(l) & set(m)) == 1 for l, m in combinations(blocks, 2)), "intersection")
    choices = [
        ("H", h, 0, [(0, 1), (0, 9)]),
        ("H", h, 1, [(0, 1), (0, 9)]),
        ("D", d, 0, [(0, 1), (0, 2)]),
        ("D", d, 81, [(0, 1), (1, 2)]),
        ("U", u, 0, [(0, 1), (0, 3), (3, 4), (3, 6)]),
        ("U", u, 4, [(0, 1), (1, 2)]),
    ]
    cross_check(h, d, u, choices)
    for name, blocks, b, omissions in choices:
        base = blocks[b]
        columns = []
        for x in base:
            symbol = {}
            other = [l for l in blocks if x in l and l != base]
            check(len(other) == 9, "pencil size")
            for j, l in enumerate(other):
                for t in l:
                    if t != x:
                        check(t not in symbol and t not in base, "pencil overlap")
                        symbol[t] = j
            columns.append(symbol)
        for i, j in omissions:
            cols = [col for k, col in enumerate(columns) if k not in (i, j)]
            yield f"{name}{b}/{i}{j}", [
                tuple(col[t] for col in cols) for t in range(91) if t not in base
            ]


def subarrays(rows, cols, r):
    """Count r-by-r subarrays using exactly r symbols in each chosen column."""
    a, b, *rest = cols
    # Use columns a,b as a grid.  Fix r grid columns.  For each grid row,
    # record the set of symbols in each remaining coordinate as a bit set.
    grid = [[None] * 9 for _ in F]
    for w in rows:
        grid[w[a]][w[b]] = tuple(1 << w[t] for t in rest)
    total = 0
    for js in combinations(F, r):
        groups = Counter()
        for row in grid:
            masks = [0] * len(rest)
            for j in js:
                for i, bit in enumerate(row[j]):
                    masks[i] |= bit
            groups[tuple(masks)] += 1
        # A group has at most r rows by the Latin property in a fixed column.
        check(max(groups.values()) <= r, "subarray multiplicity")
        total += sum(count == r for count in groups.values())
    return total


def signature(rows):
    triples = sum(subarrays(rows, c, 2) for c in combinations(range(8), 3))
    quads = sum(subarrays(rows, c, 3) == 36 for c in combinations(range(8), 4))
    return triples, quads


def outside(rows, k):
    """All words agreeing at most k times with every row, by prefix search."""
    masks = []
    for col in zip(*rows):
        bucket = [0] * 9
        for i, v in enumerate(col):
            bucket[v] |= 1 << i
        masks.append(bucket)
    counts = [0] * (len(masks) + 1)
    words = set()

    def visit(w, seen):
        # Bit i of seen[t-1] means row i agrees at least t times so far.
        j = len(w)
        counts[j] += 1
        if j == len(masks):
            words.add(w)
            return
        for x, hit in enumerate(masks[j]):
            if hit & seen[-1]:
                continue
            new = (seen[0] | hit,) + tuple(
                seen[t] | (hit & seen[t - 1]) for t in range(1, k)
            )
            visit(w + (x,), new)

    visit((), (0,) * k)
    check(len(words) == counts[-1], "duplicate search output")
    return words, counts


# The last entry is the number of distinct initial triples attained outside.
EXPECTED = {
    "F":      (0, 10, 1296, 648),
    "H0/01":  (0, 3, 0, 0),
    "H0/09":  (0, 6, 0, 0),
    "H1/01":  (1968, 0, 384, 304),
    "H1/09":  (1536, 0, 408, 272),
    "D0/01":  (1920, 0, 192, 120),
    "D0/02":  (1776, 0, 384, 312),
    "D81/01": (3456, 0, 1080, 504),
    "D81/12": (2160, 5, 432, 72),
    "U0/01":  (1512, 0, 324, 252),
    "U0/03":  (1188, 0, 270, 252),
    "U0/34":  (1080, 1, 0, 0),
    "U0/36":  (1152, 1, 0, 0),
    "U4/01":  (1152, 0, 84, 75),
    "U4/12":  (1224, 0, 192, 165),
}


def test_slices():
    cases = list(representatives())
    print("Direct classification input: Egan-Wanless Table 6, at most 15 classes.")
    print("slice     I   J  outside  initial_triples")
    seen = set()
    survivors = []
    for name, a in cases:
        check_oa(a, 8, 2)
        i, j = signature(a)
        check((i, j) not in seen, ("repeated signature", name))
        seen.add((i, j))
        w, counts = outside(a, 2)
        triples = {v[:3] for v in w}
        check(triples.isdisjoint({v[:3] for v in a}), "forbidden triple")
        check((i, j, len(w), len(triples)) == EXPECTED[name], ("slice", name))
        print(f"{name:6} {i:4} {j:3} {len(w):8} {len(triples):16}")
        if len(triples) == 729 - 81:
            survivors.append((name, a, w, counts))
    check(len(seen) == 15, "need 15 inequivalent examples")
    check([row[0] for row in survivors] == ["F"], "survivors")
    _, a, w, counts = survivors[0]
    print("F prefix counts:", *counts)
    return set(a), w


def triple_graph(a, w):
    p = set(rs(STAR, 3))
    q = {tuple(mul(y, INV[x]) for x, y in zip(STAR, v)) for v in p}
    check(p & q == a and (p | q) - a == w, "two quadratic families")
    left, right = p - a, q - a
    check(len(left) == len(right) == 648, "part sizes")
    adj = {v: set() for v in w}
    for cols in combinations(range(8), 3):
        project = itemgetter(*cols)
        first = {project(v): v for v in left}
        second = {project(v): v for v in right}
        check(len(first) == 648 and first.keys() == second.keys(), ("triples", cols))
        check(set(first).isdisjoint(map(project, a)), "base triple repeated")
        for key, u in first.items():
            v = second[key]
            adj[u].add(v)
            adj[v].add(u)
    reached = {min(w)}
    todo = list(reached)
    while todo:
        for v in adj[todo.pop()]:
            if v not in reached:
                reached.add(v)
                todo.append(v)
    check(reached == w and all(len(s) == 56 for s in adj.values()), "triple graph")
    print("Triple graph: 648 + 648 vertices, 36288 edges, reached", len(reached))


def normalized_counts(points, k, target):
    """Independent search by interpolation after translation and scaling."""
    n = len(points)
    # On each (k+1)-set of finite points, the degree k coefficient of
    # the interpolating polynomial must be nonzero (Lagrange formula).
    tests = []
    for cols in combinations(range(n), k + 1):
        weights = []
        for j in cols:
            w = 1
            for h in cols:
                if j != h:
                    w = mul(w, INV[add(points[j], mul(2, points[h]))])
            if j >= k:
                weights.append((j, tuple(mul(w, t) for t in F)))
        tests.append(weights)
    tests.sort(key=len)

    def allowed(v):
        for test in tests:
            s = 0
            for j, table in test:
                s = add(s, table[v[j]])
            if s == 0:
                return False
        return True

    base = (0,) * k + (1,)
    survivors = [base + w for w in product(F, repeat=n - k - 1) if allowed(base + w)]
    check(len(survivors) * 8 * 9**k == target, ("normalized count", k))
    print(f"Interpolation check (n={n}, k={k}): {len(survivors)} normalized, {target} total.")


def surviving_normals(points, k, expected):
    # Projective representatives with last nonzero entry one.
    dirs = [c + (1,) + (0,) * (k - 1 - j) for j in range(k) for c in product(F, repeat=j)]
    roots = [h for h in dirs if sum(evaluate(h, x) == 0 for x in points) == k - 1]
    allowed = [b for b in dirs if all(dot(b, h) != 0 for h in roots)]
    check(len(dirs) == (9**k - 1) // 8, "normalization")
    check(len(roots) == len(list(combinations(points, k - 1))), "directions")
    check(allowed == expected, ("uncovered normals", k, allowed))
    print(f"Length {len(points)}, dimension {k}: {len(dirs)} normals, {len(roots)} root directions, survivors {allowed}")


def nonsingular(rows):
    mat = [list(row) for row in rows]
    n = len(mat)
    for j in range(n):
        pivot = next((i for i in range(j, n) if mat[i][j]), None)
        if pivot is None:
            return False
        mat[j], mat[pivot] = mat[pivot], mat[j]
        v = INV[mat[j][j]]
        for i in range(j + 1, n):
            z = mul(2, mul(v, mat[i][j]))
            for t in range(j, n):
                mat[i][t] = add(mat[i][t], mul(z, mat[j][t]))
    return True


def lower_bound():
    forms = [tuple(evaluate(c, x) for c in unit_vectors(5)) for x in ALL + (INF,)]
    subsets = list(combinations(range(10), 5))

    def test(matrix):
        bad = [s for s in subsets if not nonsingular([matrix[i] for i in s])]
        if bad:
            raise ValueError(len(bad), bad[0])

    test(forms)
    check(len(subsets) == 252, "projection count")
    print("Lower bound: all 252 five-coordinate projections invertible.")
    # Same finite evaluations, but report the cubic coefficient at infinity.
    try:
        test(forms[:-1] + [(0, 0, 0, 1, 0)])
    except ValueError as exc:
        check(exc.args[0] == 14, "unexpected negative control")
        print("Negative control rejected: 14 singular projections, first", exc.args[1])
    else:
        raise RuntimeError("negative control was accepted")


def unit_vectors(k):
    return [tuple(int(j == i) for i in range(k)) for j in range(k)]


def main():
    lower_bound()
    a, w = test_slices()
    triple_graph(a, w)
    surviving_normals(STAR, 3, [(1, 0, 0), (0, 0, 1)])
    b = rs(ALL, 3)
    check_oa(b, 9, 3)
    w, counts = outside(b, 3)
    check(w == set(rs(ALL, 4)) - set(b) and len(w) == 5832, "cubic family")
    print("Finite quadratics prefix counts:", *counts)
    surviving_normals(ALL, 4, [(0, 0, 0, 1)])
    c = rs(ALL + (INF,), 4)
    check_oa(c, 10, 4)
    w, counts = outside(c, 4)
    check(not w, "an outside word exists for the extended cubics")
    print("Extended cubics prefix counts:", *counts)
    normalized_counts(STAR, 2, 1296)
    normalized_counts(ALL, 3, 5832)
    normalized_counts(ALL, 4, 52488)
    print("Additional normals for the fixed-strength consequence:")
    surviving_normals(ALL, 3, [(0, 0, 1)])
    surviving_normals(ALL + (INF,), 3, [])
    surviving_normals(ALL + (INF,), 4, [])
    print("All finite checks passed. With either cited classification, N(9) = 10.")


if __name__ == "__main__":
    main()
