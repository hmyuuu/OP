"""Offline, exact PC-1434 check. Python 3, integer arithmetic, no dependencies.

Real coordinates are (Re a0, Im a0, Re a1, Im a1, ...).
Each matrix G is -iH. All nonzero pulse areas used here are pi/2.
"""

DIM = 4
SIZE = 2 * DIM
LAYER = ("X23", "Y23", "X12", "Y12", "X01", "Y01", "Z01", "Z12", "Z23")


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def apply(matrix, v):
    return [dot(row, v) for row in matrix]


def generator(label):
    """Realification of -i times a two-level Pauli matrix, zero elsewhere."""
    kind, left, right = label
    a, b = 2 * int(left), 2 * int(right)
    g = [[0] * SIZE for _ in range(SIZE)]
    if kind == "X":
        g[a][b + 1] = g[b][a + 1] = 1
        g[a + 1][b] = g[b + 1][a] = -1
    elif kind == "Y":
        g[a][b] = g[a + 1][b + 1] = -1
        g[b][a] = g[b + 1][a + 1] = 1
    elif kind == "Z":
        g[a][a + 1] = g[b + 1][b] = 1
        g[a + 1][a] = g[b][b + 1] = -1
    else:
        raise ValueError(label)
    return g


def rank(rows):
    """Eliminate over the rationals by cross multiplication."""
    pivots = {}
    for row in rows:
        v = list(row)
        for j, x in enumerate(v):
            if not x:
                continue
            if j not in pivots:
                pivots[j] = v
                break
            p = pivots[j]
            v[:] = [p[j] * a - x * b for a, b in zip(v, p)]
    return len(pivots)


def bracket(a, b):
    return [[dot(row_a, col_b) - dot(row_b, col_a)
             for col_a, col_b in zip(zip(*a), zip(*b))]
            for row_a, row_b in zip(a, b)]


def lie_dimension():
    basis = [generator(name) for name in LAYER]

    def dimension(matrices):
        return rank([x for row in mat for x in row] for mat in matrices)

    check(dimension(basis) == len(LAYER), "dependent layer generators")
    # Each newly appended matrix is paired with all earlier ones in turn.
    for j, a in enumerate(basis):
        for b in basis[:j]:
            c = bracket(a, b)
            if dimension(basis + [c]) > len(basis):
                basis.append(c)
    return len(basis)


def quarter_turn(g, v):
    # G^2 is minus the projector onto the active pair, so U = I + G + G^2.
    gv = apply(g, v)
    return [x + y + z for x, y, z in zip(v, gv, apply(g, gv))]


def fisher(depth, turns, order=LAYER):
    state = [1] + [0] * (SIZE - 1)
    tangent = []
    support = {0}
    for layer in range(1, depth + 1):
        for name in order:
            pair = {int(name[1]), int(name[2])}
            if name[0] != "Z" and support & pair:
                support.update(pair)  # bound for every choice of the angles
            g = generator(name)
            if (layer, name) in turns:
                state = quarter_turn(g, state)
                tangent = [quarter_turn(g, v) for v in tangent]
            # Differentiate the current gate even when its angle is zero.
            tangent.append(apply(g, state))

    check(dot(state, state) == 1, "normalization")
    # Remove the two real directions along psi and i psi (Eq. 6).
    phase = [v for x, y in zip(state[::2], state[1::2]) for v in (-y, x)]
    projected = []
    for v in tangent:
        a, b = dot(v, state), dot(v, phase)
        projected.append([x - a * y - b * z for x, y, z in zip(v, state, phase)])
    f = [[4 * dot(u, v) for v in projected] for u in projected]
    return sorted(support), f


def main():
    d = lie_dimension()
    check(d == 15, "Lie dimension")
    print(f"Independent generators per layer = {len(LAYER)}")
    print(f"Real dynamical Lie algebra dimension = {d}")
    witnesses = (set(), {(1, "X01")}, {(1, "X01"), (2, "X12"), (3, "X12")})
    ranks = []
    for depth, turns in enumerate(witnesses, 1):
        support, f = fisher(depth, turns)
        cap = 2 * (len(support) - 1)
        r = rank(f)
        check(r == cap == 2 * depth, "unmatched support bound")
        ranks.append(r)
        print(f"L={depth}  M={len(f)}  support={support}  rank cap={cap}  attained={r}")
    start = 2 * len(LAYER)
    block = [row[start:start + 6] for row in f[start:start + 6]]
    check(block == [[4 * (i == j) for j in range(6)] for i in range(6)], "QFIM minor")
    check(2 * len(LAYER) > d and ranks[1] < ranks[2], "threshold comparison")
    print("Layer 3 QFIM block for X23,Y23,X12,Y12,X01,Y01 = 4 I_6")
    ascending = LAYER[4:6] + LAYER[2:4] + LAYER[:2] + LAYER[6:]
    check(sorted(ascending) == sorted(LAYER), "changed generator set")
    _, other = fisher(1, {(1, "X01"), (1, "X12")}, ascending)
    check([row[:6] for row in other[:6]] == block, "ascending order Fisher block")
    print("Same nine controls, ascending pairs: rank 6 at L=1, M=9")
    print("PASS: 18 > 15 but maximum rank 4 < 6. First full rank at 27 parameters.")


if __name__ == "__main__":
    main()
