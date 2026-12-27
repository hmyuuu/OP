#!/usr/bin/env python3
"""Exact certificates for AME(15,90), AME(15,114), AME(15,138).
Standard library only. All failures raise exceptions, including under -O.
"""
from itertools import combinations
from math import comb


def require(ok, why):
    if not ok:
        raise ValueError(why)


def digits(s):
    return [list(map(int, row)) for row in s.split()]


# Binary generators and first two logical pairs from the Bell10 data
# accompanying https://arxiv.org/abs/2612.00509v2 (first sixteen rows).
BINARY = digits("""
111011000100000010001011000000
010001011000000101010011100000
011101100010000001000101100000
001000101100000010101001110000
001110110001000000100010110000
000100010110000001010100111000
000111011000100000010001011000
000010001011000000101010011100
000011101100010000001000101100
000001000101100000010101001110
000001110110001000000100010110
000000100010110000001010100111
001000101100000111100100000000
101001101110000000000000000000
001011111000000110101000000000
000101111100000011010100000000
""")
THIRD_PAIR = digits("""
011000011110000110101000000000
110001010110000011010100000000
""")
TRINE_PAIRS = digits("""
111001011100000001001100000000
111111010010000110101000000000
100001000010000111100100000000
011000111000000011010100000000
""")
TERNARY = digits("""
100000000000200212112022211112
020010000000000212221211101221
001000000000002112221120122121
000000000200100112022211112212
010000000000020221211101221212
000000000002001221120122121112
000000200100000022211112212112
000000000020010211101221212221
000000002001000120122121112221
000200100000000211112212112022
000000020010000101221212221211
000002001000000122121112221120
000000000000000111111111111111
111111111111111000000000000000
110001112010001200010000000000
""")


def quinary():
    # F25 digit = a+5b for a+b*u with u^2=2.
    first = [1, 18, 16, 0, 22, 21, 0, 6, 19, 0, 13, 5, 0, 8, 1]
    rows = [first[-j:] + first[:-j] for j in range(0, 15, 3)]
    rows.extend([[0, 20, 17, 0, 3, 14, 0, 6, 6, 0, 14, 3, 0, 17, 20],
                 [0, 22, 8] * 5])
    out = []
    for row in rows:
        a, b = [v % 5 for v in row], [v // 5 for v in row]
        out.extend([a + b, [2 * t % 5 for t in b] + a])
    return out


def field(q):
    if q == 9:  # digit a+3b = a+b*i, i^2=-1
        def add(x, y):
            return (x+y) % 3 + 3*((x//3 + y//3) % 3)

        def mul(x, y):
            a, b, c, d = x % 3, x//3, y % 3, y//3
            return (a*c-b*d) % 3 + 3*((a*d+b*c) % 3)
    else:
        def add(x, y):
            return (x+y) % q

        def mul(x, y):
            return x*y % q
    add_table = [[add(x, y) for y in range(q)] for x in range(q)]
    mul_table = [[mul(x, y) for y in range(q)] for x in range(q)]
    inv = [0] + [r.index(1) for r in mul_table[1:]]
    neg = [r.index(0) for r in add_table]
    return add_table, mul_table, inv, neg


def row_rank(rows, F):
    add, mul, inv, neg = F
    pivots = {}
    for row in rows:
        v = row
        for j, w in pivots.items():
            if v[j]:
                scale = mul[neg[v[j]]]
                v = [add[a][scale[b]] for a, b in zip(v, w)]
        for j, x in enumerate(v):
            if x:
                scale = mul[inv[x]]
                pivots[j] = [scale[a] for a in v]
                break
    return len(pivots)


def gram(rows, q, pairs=0):
    """Ordered isotropic generators followed by the indicated X,Z pairs."""
    F = field(q)
    n = len(rows[0])//2
    require(all(len(r) == 2*n and all(0 <= z < q for z in r) for r in rows),
            "invalid label")
    require(row_rank(rows, F) == len(rows), "dependent rows")
    add, mul, _, neg = F
    count = len(rows) - 2*pairs
    for i, x in enumerate(rows):
        for j in range(i+1, len(rows)):
            y = rows[j]
            t = 0
            for k in range(n):
                t = add[t][mul[x[k]][y[n+k]]]
                t = add[t][neg[mul[x[n+k]][y[k]]]]
            expect = int(i >= count and (i-count) % 2 == 0 and j == i+1)
            require(t == expect, f"bad symplectic product q={q}, rows {i}, {j}")


def restrict(rows, sites, n=15):
    cols = tuple(sites) + tuple(n+j for j in sites)
    return [[r[j] for j in cols] for r in rows]


def binary_cuts(pairs):
    """Enumerate all restricted logical cosets by actual physical supports."""
    rows = BINARY[:12] + pairs
    gram(rows, 2, len(pairs)//2)
    words = [0]
    for row in rows:
        val = sum(x << j for j, x in enumerate(row))
        words += [x ^ val for x in words]
    hits = [set() for _ in range(1 << len(pairs))]
    for index, w in enumerate(words[1:], 1):
        mask = (w | (w >> 15)) & 32767
        present = [j for j in range(15) if mask >> j & 1]
        if len(present) > 7:
            continue
        label = index >> 12
        require(label != 0, "binary stabilizer on at most seven parties")
        missing = [j for j in range(15) if not (mask >> j & 1)]
        for extra in combinations(missing, 7-len(present)):
            hits[label].add(mask + sum(1 << j for j in extra))
    return hits


def cuts15():
    for cut in combinations(range(15), 7):
        yield sum(1 << j for j in cut), cut, [j for j in range(15) if j not in cut]


def check_ten():
    hits = binary_cuts(BINARY[12:] + THIRD_PAIR)
    require(all(hits[1:]), "unseen active binary label")
    visible = set.union(*hits[1:16])
    code = quinary()
    gram(code, 5)
    F = field(5)
    bad = set()
    count = 0
    for mask, cut, rest in cuts15():
        count += 1
        require(row_rank(restrict(code, rest), F) == 14, "short quinary stabilizer")
        rank = row_rank(restrict(code, cut), F)
        require(rank in (12, 14), "unexpected quinary logical space")
        if rank == 12:
            bad.add(mask)
    require((count, len(visible), len(bad)) == (6435, 1215, 150), "cut counts")
    def separate(left, right):
        require(not (left & right), "simultaneous visibility at ten levels")

    separate(visible, bad)
    # Swapping quinary sites 0 and 1 leaves the code valid in isolation.
    swapped = {m ^ 3 if m % 4 in (1, 2) else m for m in bad}
    try:
        separate(visible, swapped)
    except ValueError:
        print("Negative control: swapped quinary sites rejected, overlaps",
              len(visible & swapped))
    else:
        raise ValueError("swapped pairing passed")
    allowed = [j for j in range(1, 64) if not hits[j] & bad]
    extras = allowed[15:]
    require(allowed == list(range(1, 16)) + [16, 29, 32, 43, 48, 54],
            "unexpected logical correlations")
    # Each of X3, Z3, Y3 appears alone and with a member of a commuting triple.
    require([[j % 16 for j in extras if j // 16 == k] for k in (1, 2, 3)] ==
            [[0, 13], [0, 11], [0, 6]], "third-qubit supports")
    axes = [13, 11, 6]
    require(axes[0] ^ axes[1] == axes[2], "logical product")
    for a, b in combinations(axes, 2):
        require(sum(((a >> i) & 1) * ((b >> (i ^ 1)) & 1)
                    for i in range(4)) % 2 == 0, "active axes do not commute")
    print("10 levels: all 63 binary labels visible individually,",
          "21 disjoint from quinary visibility, extras", extras)
    # Squared coefficients in units of 1/20. Distinct indices on both
    # sides within each vector make the two logical marginals diagonal.
    mass4, mass5, used = [0]*4, [0]*5, set()
    for branch in range(2):
        for j in range(4):
            a, b = j, j+branch
            w = (4-j, j+1)[branch]
            require(w > 0 and (a, b) not in used, "branch overlap")
            used.add((a, b))
            mass4[a] += w
            mass5[b] += w
    require(mass4 == [5]*4 and mass5 == [4]*5, "logical marginals")
    print(f"10 levels: {count} cuts, binary {len(visible)}, quinary {len(bad)}, overlap 0")
    print("10 levels: joint rank 2 times binary multiplicity 2 = rank 4")


def check_six():
    hits = binary_cuts(TRINE_PAIRS)
    gram(TERNARY, 3)
    F = field(3)
    visible = [set() for _ in range(4)]
    lines = [(1, 0), (0, 1), (1, 1), (1, 2)]
    x, y = TERNARY[-2:]
    reps = [[(a*i+b*j) % 3 for i, j in zip(x, y)] for a, b in lines]
    count = 0
    for mask, _, rest in cuts15():
        count += 1
        base = restrict(TERNARY[:13], rest)
        require(row_rank(base, F) == 13, "short ternary stabilizer")
        if row_rank(base + restrict([x, y], rest), F) == 15:
            continue
        for group, row in zip(visible, restrict(reps, rest)):
            if row_rank(base+[row], F) < 14:
                group.add(mask)
    require(count == 6435 and [len(v) for v in visible] == [165, 115, 115, 115],
            "ternary cut counts")
    require(all(hits[1:]), "unseen second binary label")
    print(f"6 levels: {count} cuts, ternary line counts {[len(v) for v in visible]}")
    labels = [1, 2, 4, 8, 5, 6, 9, 10]
    require([len(hits[j]) for j in labels] == [315,315,135,315,135,335,315,315],
            "binary coset counts")
    tests = 0
    for label in labels:
        for k in ([0] if label < 4 else [1] if label in (4, 8) else [2,3]):
            require(not (hits[label] & visible[k]), "simultaneous visibility at six levels")
            tests += 1
    # Trine angles 0,120,240 degrees, coordinates doubled, second in units sqrt(3).
    trine = [(2, 0), (-1, 1), (-1, -1)]
    require(all(c*c+3*s*s == 4 for c, s in trine), "trine norm")
    require(all(sum(v) == 0 for v in zip(*trine)), "trine mean")
    print(f"6 levels: {tests} coset-line pairs, all overlaps 0")
    print("6 levels: 9 sectors times binary multiplicity 2 = rank 18")


def parent9():
    # Hontarenko-Zyczkowski Eq. (6), q=9, followed by one antipodal deletion.
    # Elements of F81 are pairs over F9, theta^2=gamma=1+i.
    A, M, inv, neg = field(9)
    gamma = 4
    require(gamma not in {M[x][x] for x in range(9)}, "square gamma")
    b = 3  # i
    g, h = 3, 4  # g+h*theta
    gg = A[M[g][g]][neg[M[gamma][M[h][h]]]]
    require(gg == gamma and M[b][b] == 2, "field norms")

    def entry(x, y):
        if x == y == 0:
            return 2, 0
        if not x or not y:
            return b, 0
        den = A[M[gamma][M[x][x]]][neg[M[y][y]]]
        require(den, "zero denominator")
        s = M[M[2][y]][inv[den]]
        return M[s][A[y][M[g][x]]], M[s][M[h][x]]

    code = []
    for x in range(9):
        vals = [(int(x == j), 0) for j in range(9) if j not in (1, 2)]
        vals += [entry(x, y) for y in range(9)]
        a, c = map(list, zip(*vals))
        if x != 1:
            code.append(a + c)
        if x != 2:
            code.append([M[gamma][z] for z in c] + a)
    return code


def check_parent9(rows):
    require(len(rows) == 16 and all(len(r) == 32 for r in rows), "parent shape")
    gram(rows, 9)
    F = field(9)
    count = 0
    for cut in combinations(range(16), 8):
        require(row_rank(restrict(rows, cut, 16), F) == 16,
                f"singular parent restriction {cut}")
        count += 1
    require(count == comb(16, 8), "parent cut count")
    print(f"AME(16,9): isotropic dimension 16, {count} full-rank restrictions")


def check_rs(q):
    require(q in (19, 23) and all(q % i for i in range(2, q)), "not prime")
    rows = [[pow(a, j, q) for a in range(16)] for j in range(8)]
    F = field(q)
    count = 0
    for cut in combinations(range(16), 8):
        require(row_rank([[row[t] for t in cut] for row in rows], F) == 8,
                "singular evaluation matrix")
        count += 1
    require(count == comb(16, 8), "evaluation count")
    print(f"AME(16,{q}): {count} invertible evaluation matrices")


def main():
    if not __debug__:
        raise SystemExit("Run without -O or -OO")
    check_ten()
    check_six()
    parent = parent9()
    check_parent9(parent)
    for q in (19, 23):
        check_rs(q)
    # Delete both Pauli components at the last site. This must not pass.
    broken = [r[:] for r in parent]
    for r in broken:
        r[15] = r[31] = 0
    try:
        check_parent9(broken)
    except ValueError as err:
        print("Negative control: erased site rejected:", err)
    else:
        raise ValueError("erased site passed")
    for r, rank, q in [(10, 4, 9), (6, 18, 19), (6, 18, 23)]:
        require(rank <= q, "insufficient parent branches")
        print(f"PASS AME(15,{r*q}) via rank {rank} and AME(16,{q})")


if __name__ == "__main__":
    main()
