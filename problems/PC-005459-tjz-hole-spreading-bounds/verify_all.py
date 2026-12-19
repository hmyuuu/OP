#!/usr/bin/env python3
"""Exact finite checks accompanying PC-5459. No filesystem inputs or packages."""
import os
import sys

if not __debug__:
    raise SystemExit("Run without -O or -OO.")
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod


def require(condition, label):
    if not condition:
        raise ValueError(label)


def reject(label, test):
    try:
        test()
    except ValueError as exc:
        print("PASS negative control:", label, "rejected (" + str(exc) + ")")
    else:
        raise RuntimeError("Negative control accepted: " + label)


O = (0, 0)
DIR = ((1, 0), (0, 1), (-1, 0), (0, -1))


def plus(x, y):
    return x[0] + y[0], x[1] + y[1]


def neighbors(x):
    return [plus(x, h) for h in DIR]


def parity(x):
    return 1 - 2 * (sum(x) % 2)


def edge(x, y):
    return (x, y) if x < y else (y, x)


def local_formulas():
    # Signs on the hopping edge and its six external neighbors are arbitrary.
    # Outside these eight sites set the reference staggered field to +1.
    x, y = O, (1, 0)
    sites = sorted(set(neighbors(x) + neighbors(y)))
    edges = sorted({edge(i, j) for i in sites for j in neighbors(i)})
    tests = 0
    most = 0
    for bits in product((-1, 1), repeat=len(sites)):
        ref = dict(zip(sites, bits))  # physical signs
        pairs = {(a, b) for a, b in edges
                 if ref.get(a, parity(a)) == ref.get(b, parity(b))}
        undoped = 2 * len(pairs) - len(edges)  # energies in J/4

        def diagonal(hole, spins):
            wrong = {i for i in sites if i != hole and spins[i] != ref[i]}
            inc = {e for e in edges if hole in e}
            cut = {(a, b) for a, b in edges if hole not in (a, b)
                   and ((a in wrong) != (b in wrong))}
            formula = 2 * len(cut) - 4 * len(cut & pairs) - 2 * len(inc & pairs)
            actual = sum(spins.get(a, parity(a)) * spins.get(b, parity(b))
                         for a, b in edges)
            require(actual - undoped - 4 == formula, "magnetic energy (5)")
            return wrong, actual

        for values in product((-1, 1), repeat=7):
            old = dict(zip([i for i in sites if i != x], values))
            old[x] = 0
            new = dict(old)
            new[x], new[y] = old[y], 0
            before, en0 = diagonal(x, old)
            after, en1 = diagonal(y, new)
            predicted = before - {y}
            if (y in before) == (edge(x, y) in pairs):
                predicted.add(x)
            require(after == predicted, "defect update")
            require(abs(en1 - en0) <= 6, "hop energy")
            most = max(most, abs(en1 - en0))
            tests += 1
    require(most == 6, "attainment of maximal hop cost")
    print("PASS local signs:", tests, "updates, max absolute hop energy", Q(most, 4))


def check_spin_sums():
    # Sum of raisings or lowerings commutes with transporting the occupied
    # spins. Also check strict energy slack and the q convention.
    x, y = O, (1, 0)
    cells = sorted(set(neighbors(x) + neighbors(y)))
    indices = {z: i for i, z in enumerate(cells)}

    def shift(state):
        out = list(state)
        i, j = indices[x], indices[y]
        out[i], out[j] = out[j], out[i]
        return tuple(out)

    def charge(state):
        h = cells[state.index(0)]
        return int(parity(h) < 0) - sum(parity(z) for z, s in zip(cells, state)
                                         if s and s != parity(z))

    def flipped(state, sign):
        values = dict(zip(cells, state))
        for i, before in enumerate(state):
            if before != -sign:
                continue
            site = cells[i]
            cost4 = -2 * before * sum(values.get(j, parity(j)) for j in neighbors(site))
            require(cost4 <= (6 if cells[state.index(0)] in neighbors(site) else 8),
                    "flip cost and strict inequality at hole")
            out = state[:i] + (sign,) + state[i+1:]
            require(charge(out) == charge(state) + sign, "flip sector")
            yield out

    n = 0
    for spins in product((-1, 1), repeat=7):
        k = indices[x]
        u = spins[:k] + (0,) + spins[k:]
        require(charge(shift(u)) == charge(u), "hop sector")
        for sign in (-1, 1):
            require(Counter(map(shift, flipped(u, sign))) ==
                    Counter(flipped(shift(u), sign)), "spin/hop intertwining")
            n += 1
    print("PASS spin sums:", n, "sector and intertwining checks")


def clean_paths():
    # Track the actual physical signs, independently of the update by sets.
    def walk(hole, values, history):
        depth = len(history)
        if depth:
            paths[depth] += 1
            if hole != O and all(s == parity(i) for i, s in values.items() if i != hole):
                solved.append((hole, history))
        if depth == 6:
            return
        for y in neighbors(hole):
            f = dict(values)
            f[hole] = f.get(y, parity(y))
            f[y] = 0
            changed = {i for i, s in f.items() if i != y and s != parity(i)}
            broken = sum(j not in changed and j != y
                         for i in changed for j in neighbors(i))
            require(int(parity(y) < 0) == sum(map(parity, changed)), "path charge")
            walk(y, f, history + (Q(broken, 2),))

    paths = Counter()
    solved = []
    walk(O, {O: 0}, ())
    require(all(paths[d] == 4**d for d in range(1, 7)), "walk completeness")
    counts = [sum(len(h) == d for _, h in solved) for d in range(1, 7)]
    require(counts == [0, 0, 0, 0, 0, 8], "first translating order")
    diag = set(product((-1, 1), repeat=2))
    require(Counter(x for x, _ in solved) == Counter({x: 2 for x in diag}), "multiplicity")
    reference = (Q(3, 2), Q(5, 2), Q(3), Q(5, 2), Q(3, 2), Q(0))
    require(all(h == reference for _, h in solved), "Trugman energies")
    coefficient = -sum(1 / prod(h[:-1]) for _, h in solved)
    require(coefficient == -Q(128, 675), "dispersion coefficient")
    print("PASS clean walks:", sum(paths.values()), "prefixes, translating counts", counts)
    print("PASS sixth-order cos(k1) cos(k2) coefficient:", coefficient)
    # Parseval for the squared velocity, from the four displacement weights.
    weights = Counter()
    for h, hist in solved:
        weights[h] -= 1 / prod(hist[:-1])
    speed2 = sum((h[0]**2 + h[1]**2) * val**2 for h, val in weights.items())
    require(speed2 == Q(128, 675)**2 / 2, "limiting velocity average")
    print("PASS mean square of the limiting velocity:", speed2)
    reject("one missing translating path",
           lambda: require(-sum(1 / prod(h[:-1]) for _, h in solved[:-1])
                           == coefficient, "wrong dispersion coefficient"))


# Physical coordinates for the two squares in Section 7. A has basis
# (1,1), (1,-1); B labels are the dual centers in physical coordinates.
COORD = [(1, 0), (0, 1), (2, 1), (2, -1), (0, -1),
         (1, 2), (-1, 2), (-1, 0), (1, 1), (2, 0),
         (1, -1), (0, 2), (-1, 1), (0, 0)]
SQUARE = [(13, 8, 9, 10, 13), (13, 8, 11, 12, 13)]
WORD = "VUvUVuuvuu"


def physical_step(state, a, b):
    x, y = COORD[a], COORD[b]
    require(state[a] == 13, "hole at start of diagonal step")
    require(all(abs(i-j) == 1 for i, j in zip(x, y)), "diagonal")
    p, q = COORD.index((x[0], y[1])), COORD.index((y[0], x[1]))
    expected = list(state)
    expected[a], expected[b] = expected[b], expected[a]
    expected[p], expected[q] = expected[q], expected[p]
    cur = a
    for nxt in [p, b, q, a, p, b]:
        require(COORD[nxt] in neighbors(COORD[cur]), "physical neighbor")
        state[nxt], state[cur] = state[cur], state[nxt]
        cur = nxt
    require(state == expected, "six-hop labeled permutation")


def execute(word):
    state = list(range(14))
    for letter in word:
        cycle = SQUARE["UV".index(letter.upper())]
        if letter.islower():
            cycle = cycle[::-1]
        for a, b in zip(cycle, cycle[1:]):
            physical_step(state, a, b)
    return state


def gadget(word):
    require(execute(word) == [2, 0, 1] + list(range(3, 14)), "repair permutation")


def check_repair():
    gadget(WORD)
    inverse = WORD[::-1].swapcase()
    require(execute(inverse) == [1, 2, 0] + list(range(3, 14)), "inverse permutation")
    transitions = []
    for word in ("", WORD, inverse):
        state = execute(word)
        physical_step(state, 13, 8)
        transitions.append(state)
    for colors in product((0, 1), repeat=8):
        require(any(tuple(colors[label] for label in state[:8]) == colors and
                    state[8:] == [13, 9, 10, 11, 12, 8] for state in transitions),
                "color repair")
    print("PASS repair: labeled 240-hop word, inverse, 256 colorings, <=41 diagonal steps")
    reject("deleted last circuit", lambda: gadget(WORD[:-1]))


def check_row_bound():
    # Rational unitary toy example for (9). Two internal labels per site.
    # Construct a covariant family by translating the same orthogonal matrix.
    # There is one marked site per sample; enumerate all translations.
    n = 6
    rows = 2*n
    v = list(range(1, rows+1))
    norm2 = sum(a*a for a in v)
    unitary = [[int(i == j) - Q(2*v[i]*v[j], norm2)
                for j in range(rows)] for i in range(rows)]
    require(all(sum(a*b for a, b in zip(unitary[i], unitary[j])) == int(i == j)
                for i in range(rows) for j in range(rows)), "exact orthogonality")
    for h, internal in product(range(n), range(2)):
        left = sum(unitary[2*((x+h-mark) % n)+internal][2*((-mark) % n)]**2
                   for x in range(n) for mark in range(n) if mark == x) / n
        right = sum(unitary[2*h+internal][2*y]**2 for y in range(n)) / n
        require(left == right and right <= Q(1, n), "translated row bound")
    print("PASS translated-row identity:", rows, "exact rational model checks")

    # Test (14) for the alternating character on an even ring. A second
    # unitary represents U(r+s), the first represents U(r). Their product
    # U(r)^* U(r+s) supplies the separation matrix.
    later = [unitary[(i+3) % rows] for i in range(rows)]
    def col(matrix, site, mark):
        j = 2*((site-mark) % n)
        return [matrix[2*((i//2-mark) % n) + i%2][j] for i in range(rows)]
    lhs = first = second = left_cost = right_cost = Q(0)
    phase = [(-1)**(i//2) for i in range(rows)]
    for m in range(n):
        vr, vt = col(unitary, 0, m), col(later, 0, m)
        left_cost += sum(((1-p)*a)**2 for a, p in zip(vr, phase))
        right_cost += sum(((1-p)*a)**2 for a, p in zip(vt, phase))
        for x in range(n):
            vx = col(unitary, x, m)
            terms = [a*b for a, b in zip(vx, vt)]
            left = sum(((-1)**x-p)*t for p, t in zip(phase, terms))
            right = sum((p-1)*t for p, t in zip(phase, terms))
            value = ((-1)**x-1)*sum(terms)
            require(value == left+right, "character decomposition")
            lhs += value**2
            first += left**2
            second += right**2
    require(0 < first <= left_cost and 0 < second <= right_cost, "Bessel estimates")
    require(0 < lhs <= 2*(left_cost+right_cost), "two-time separation")
    print("PASS two-time separation: rational orthogonal matrices, alternating phase")


def main():
    local_formulas()
    check_spin_sums()
    clean_paths()
    check_repair()
    check_row_bound()
    print("PASS all finite checks. Infinite-volume and asymptotic claims require the proof.")


if __name__ == "__main__":
    main()
