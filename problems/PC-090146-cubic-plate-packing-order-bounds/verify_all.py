#!/usr/bin/env python3
"""Exact finite checks for the reflection bounds. Python 3, standard library."""
import sys
from fractions import Fraction as F
from itertools import permutations, product

if not __debug__:
    raise SystemExit("Run with optimization disabled (no -O or -OO).")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def expect_failure(description, test):
    try:
        test()
    except ValueError as exc:
        print("Negative control rejected:", description, "-", exc)
    else:
        raise RuntimeError("Negative control passed unexpectedly: " + description)


LAM = F(23, 40)
S = F(3, 28)


def certificate():
    # Write the lower bound for R + f Q as C*a - s^2.
    k = (2 * LAM + LAM**2) / 2
    f = k - 2 * S + 2 * S**2
    c = k + 2 * LAM * S + 6 * S**2
    d = (1 - f) / (2 * c)
    require(c > 0 and d == F(6429, 26582), "bad test parameters")

    # Independent evaluations on the affine basis in (Q,R,a).
    def after_two(q, r, a):
        t = u = (q - a) / 2
        w = 1 - 4 * a + 4 * u
        return r + 2 * LAM * t + LAM**2 * u - 2 * S * (q + LAM * a) + S**2 * w

    for q, r, a in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)):
        actual = after_two(F(q), F(r), F(a))
        require(actual == r + f * q - c * a + S**2, "two-layer elimination")
    coef = 1 + c * (2 * d - 2 * d**2)
    bound = (c * (2 * d / 3 - d**2) - S**2) / coef
    for q, r in ((0, 0), (0, 1), (1, 0)):
        p = F(1, 3) - 2 * q - r
        a = 2 * d * p - d**2 * (1 - 2 * (q + r))
        require(after_two(q, r, a) == coef * (q + r - bound), "unequal coefficients")
    require(coef > 0 and bound == F(702887321, 11186515214), "wrong lower endpoint")
    h = F(1, 6) - bound
    ratio = (h / F(25, 186))**6
    require(h == F(1742297822, 16779772821), "wrong upper endpoint")
    require(h**6 < F(1254, 10**9) and ratio < F(2126, 10000), "comparison")
    print("Certificate: Q+R >=", bound, "in the limit, h =", h)
    print("Exact comparisons: h^6 < 1254/10^9 and h^6 / (25/186)^6 < 2126/10000")


def lower_checks():
    require(2 * F(1, 8) * F(1, 12) - F(1, 8)**2 * F(2, 3) == F(1, 96),
            "one-cut bound")
    # Sum the squared multilinear projection directly over all normal triples.
    value = 0
    for normals in product(range(3), repeat=3):
        total = 0
        for perm in permutations(range(3)):
            term = 1
            for cube, axis in enumerate(perm):
                term *= F(normals[cube] == axis) - F(1, 3)
            total += term
        value += total**2
    value /= 27
    require(value == F(8, 81), "third-order projection")
    lower = 64 * value / 6 / 256**3
    require(lower == F(1, 15925248), "lower coefficient")

    def direction(signs, i, j):
        def contrib(normal, axis):
            return 2 * signs[axis] * (normal != axis)
        return tuple(contrib(j, axis) - contrib(i, axis) for axis in range(3))

    base = (1, 1, 1)
    a, b = direction(base, 0, 1), direction(base, 1, 2)

    def determinant(c):
        return sum(a[i] * (b[(i+1) % 3] * c[(i+2) % 3]
                           - b[(i+2) % 3] * c[(i+1) % 3]) for i in range(3))

    det = determinant(direction((-1, 1, 1), 0, 1))
    require(abs(det) == 16, "independent increments")
    print("Lower checks: triple moment =", value, "one-partition coefficient =", lower,
          "absolute determinant =", abs(det))
    expect_failure("only one parity for all increments",
                   lambda: require(determinant(direction(base, 0, 2)) != 0, "rank loss"))


def overlap_check():
    """Unnormalized products for three separated flippable cubes."""
    axes = range(3)
    perms = list(permutations(axes))
    signs = list(product((-1, 1), repeat=3))
    choices = list(product(range(4), repeat=3))  # 3 means no displacement
    vertices = list(product((0, 2), repeat=3))

    def h(rows, n):
        return sum(rows[0][i] * (3 * (n[0] == i) - 1)
                   * rows[1][j] * (3 * (n[1] == j) - 1)
                   * rows[2][k] * (3 * (n[2] == k) - 1)
                   for i, j, k in perms)

    table = {}
    # Normalize the first row and the first entry of the remaining rows.
    unit = (1, 1, 1)
    for a, b in product([row for row in signs if row[0] == 1], repeat=2):
        rows = (unit, a, b)
        coefs = {}
        for d in choices:
            moved = [[s[j] * (-1 if j == direction else 1) for j in axes]
                     for s, direction in zip(rows, d)]
            allowed = [axes if i == 3 else [i] for i in d]
            coefs[d] = sum(h(rows, n) * h(moved, n) for n in product(*allowed))
        best = max(sum(value * x[i] * y[j] * z[k]
                       for (i, j, k), value in coefs.items())
                   for x, y, z in product([v + (1,) for v in vertices], repeat=3))
        key = (coefs[3, 3, 3], best)
        table[key] = table.get(key, 0) + 1
    require(table == {(864, 2432): 6, (1512, 1992): 9, (1944, 2424): 1},
            "overlap polynomial maxima")
    require(sum(u * n for (u, _), n in table.items()) == 16 * 1296,
            "uniform sign average")
    bound = F(64, 3**9) * F(1296**2, 6 * 2432 * 32**3)
    require(bound == F(1, 87552), "all-partitions lower bound")
    print("Overlap table (diagonal, maximum, count):",
          sorted((u, v, n) for (u, v), n in table.items()))
    print("All-partitions liminf coefficient =", bound)


def sites(head, axes, length):
    return frozenset(tuple((head[j] + (bits[axes.index(j)] if j in axes else 0)) % length
                           for j in range(3))
                     for bits in product(range(2), repeat=len(axes)))


def shift(head, axis, step, length):
    return tuple((v + step * (axis == j)) % length for j, v in enumerate(head))


def geometry():
    # Reindex the two adjacent cubes as a normal-j stack across every seam.
    checked = 0
    axes = (0, 1, 2)
    for length in (4, 6, 8):
        for i, j, k in permutations(axes):
            for head in product(range(length), repeat=3):
                center = sites(head, axes, length)
                neighbors = [sites(shift(head, j, step, length), axes, length)
                             for step in (-1, 1)]
                lft, rgt = neighbors
                require(not (lft & rgt) and len(lft & center) == len(rgt & center) == 4,
                        "shifted cube intersection")
                faces = [sites(shift(head, j, step, length), (i, k), length)
                         for step in (-1, 0, 1, 2)]
                require(lft == faces[0] | faces[1] and rgt == faces[2] | faces[3],
                        "four-layer reindexing")
                checked += 1
    print("Periodic geometry:", checked, "ordered cut/axis/head cases")

    # Enumerate open 2 x 2 x 4 by actual faces.
    dims = (4, 2, 2)
    box = frozenset(product(*(range(n) for n in dims)))
    options = []
    for head in sorted(box):
        for normal in axes:
            span = tuple(j for j in axes if j != normal)
            if all(head[j] + 1 < dims[j] for j in span):
                options.append((sites(head, span, 4), normal, head[0]))

    def covers(left, chosen):
        if not left:
            yield chosen
            return
        x = min(left)
        for mask, normal, start in options:
            if x in mask and mask <= left:
                yield from covers(left - mask, chosen + [(normal, start)])

    fillings = list(covers(box, []))
    require(len(fillings) == 11, "open strip count")
    cube_pairs = {}
    triples = rotations = 0
    for fill in fillings:
        # A normal-0 plate at layer zero and a choice of the next pair.
        if (0, 0) in fill:
            triples += int((0, 1) in fill and (0, 2) in fill)
            rotations += int(any(fill.count((i, 1)) == 2 for i in (1, 2)))
        normals = []
        for start in (0, 2):
            if (0, start) in fill and (0, start+1) in fill:
                normals.append(0)
            for i in (1, 2):
                if fill.count((i, start)) == 2:
                    normals.append(i)
        if len(normals) == 2:
            key = tuple(normals)
            cube_pairs[key] = cube_pairs.get(key, 0) + 1
    require(triples > 0 and rotations == 2 * triples, "triple rotation multiplicity")
    require(cube_pairs == {pair: 1 for pair in product(axes, repeat=2)}, "cube rotations")
    both = sum(cube_pairs[i, j] for i in (0, 1) for j in (0, 1))
    require(both == 4 * cube_pairs[0, 0], "blocking intersection multiplicity")
    print("Open strip: 11 fillings, 9 independent pairs, rotation factors 2 and 4")


def multiply(a, b):
    cols = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def power(a, n):
    out = [[int(i == j) for j in range(len(a))] for i in range(len(a))]
    for _ in range(n):
        out = multiply(out, a)
    return out


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def transfer_check():
    # Open 2 x 2 footprint, periodic long direction. The two perfect
    # matchings of a cut are distinct states even with the same occupied mask.
    states = [0, 3, 12, 5, 10, 15, 15]
    t = [[int(not (a & b) and (a | b) in (0, 15)) for b in states] for a in states]
    scale = 280
    h = []
    for outer, row in enumerate(t):
        values = []
        for central in range(len(states)):
            value = 0
            for mid, x in enumerate(row):
                if x and t[mid][central]:
                    first = central == mid == 0
                    second = mid == 0 and outer == 0
                    value += first + LAM * first * second - S * (central == 0)
            require((scale * value).denominator == 1, "half-path scaling")
            values.append(int(scale * value))
        h.append(values)
    gram = multiply(h, list(zip(*h)))
    unit = 4 * scale**2
    plain = power(t, 4)

    def test(length, sign):
        m = length // 4
        if m % 2 == 0:
            m -= 1
        r = length - 4 * m
        block = [[unit * v + sign * g for v, g in zip(row, grow)]
                 for row, grow in zip(plain, gram)]
        require(min(map(min, block)) >= 0, "negative block entry")
        weighted = trace(multiply(power(block, m), power(t, r)))
        count = trace(power(t, length))
        # Cyclic monomers/dimers with two colors, and four further constant
        # singleton-state alternations along the length.
        require(count == 2**length + 1 + 4, "periodic strip count")
        require(0 <= weighted <= unit**m * count, "weighted trace exceeds unweighted trace")

    for length in (6, 8, 12, 14, 16, 18, 20, 22):
        test(length, -1)
    print("Transfer: exact weighted trace inequalities for 8 even periodic lengths")
    expect_failure("reversed sign of reflected product", lambda: test(14, 1))


def torus_four():
    # Fix the xy face headed at (0,0,0). Search the remaining sites in bit order.
    # No cache of tilings or states is needed.
    side = 4
    v = side**3
    by_vertex = [[] for _ in range(v)]
    anchor = adjacent = None

    def index(x):
        return x[0] + side * x[1] + side**2 * x[2]

    for head in product(range(side), repeat=3):
        for normal in range(3):
            axes = tuple(j for j in range(3) if j != normal)
            vertices = sites(head, axes, side)
            mask = sum(1 << index(x) for x in vertices)
            signs = tuple((-1)**x for x in head)
            if normal == 2 and head == (0, 0, 0):
                anchor = mask
            if normal == 2 and head == (0, 0, 1):
                adjacent = mask
            for x in vertices:
                by_vertex[index(x)].append((mask,) + signs)
    require(all(len(row) == 12 for row in by_vertex), "torus incidence count")
    require(anchor is not None and adjacent is not None, "missing fixed faces")
    count = moment = doubled = 0

    def enumerate_covers(left, x, y, z, pair):
        nonlocal count, moment, doubled
        if left == 0:
            count += 1
            moment += (x * y * z)**2
            doubled += pair
            return
        first = (left & -left).bit_length() - 1
        for mask, a, b, c in by_vertex[first]:
            if mask & left == mask:
                enumerate_covers(left ^ mask, x + a, y + b, z + c, pair or mask == adjacent)

    enumerate_covers(((1 << v) - 1) ^ anchor, 1, 1, 1, False)
    expectation = F(moment, count * v**6)
    prob = F(doubled, 12 * count)
    require(count * 12 == 23441184, "wrong full 4^3 count")
    require(expectation == F(9711925, 16386575302656), "wrong full 4^3 moment")
    require(prob >= F(1, 96), "one-cut double lower bound violated")
    print("Torus 4^3: Z =", count * 12, "E[M] =", expectation,
          "specified normal double probability =", prob)


def main():
    certificate()
    lower_checks()
    overlap_check()
    geometry()
    transfer_check()
    torus_four()
    print("All finite checks passed.")


if __name__ == "__main__":
    main()

