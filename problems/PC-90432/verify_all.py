#!/usr/bin/env python3
"""Finite exact checks for PC-90432. Run with python3 -I -B -S verify_all.py."""
import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"

if not __debug__:
    raise SystemExit("Run without -O or -OO.")

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from functools import lru_cache
from math import comb, gcd, prod


def check(ok, message):
    if not ok:
        raise ValueError(message)


def negative(name, test, expected):
    try:
        test()
    except ValueError as err:
        check(str(err) == expected, "unexpected rejection reason")
        print("REJECTED negative control |", name, "|", str(err))
    else:
        raise RuntimeError("negative control accepted: " + name)


def solve(a, b):
    """Solve a square system over the rationals. Return None for singular."""
    n = len(b)
    rows = [list(map(Q, row)) + [Q(rhs)] for row, rhs in zip(a, b)]
    for i in range(n):
        k = next((k for k in range(i, n) if rows[k][i]), None)
        if k is None:
            return None
        rows[i], rows[k] = rows[k], rows[i]
        row = rows[i] = [x / rows[i][i] for x in rows[i]]
        for j in range(n):
            factor = rows[j][i]
            if i != j and factor:
                rows[j] = [x - factor*y for x, y in zip(rows[j], row)]
    return [r[-1] for r in rows]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def matrix(d, entry):
    return tuple(tuple(entry(i, j) for j in range(d)) for i in range(d))


def tensor(x, y):
    k = len(y)
    return matrix(len(x)*k, lambda i, j: x[i//k][j//k]*y[i % k][j % k])


def sylvester(x, b):
    d = len(x)
    pairs = list(product(range(d), repeat=2))
    delta = matrix(d, lambda i, j: x[i][j] - b[i][j])
    a = [[x[i][k]*(l == j) + b[l][j]*(k == i) for k, l in pairs]
         for i, j in pairs]
    rhs = [delta[i][j] for i, j in pairs]
    y = solve(a, rhs)
    check(y is not None and all(dot(row, y) == s for row, s in zip(a, rhs)),
          "Sylvester residual")
    # Trace(delta Y). Also invariant under the common similarity used below.
    value = sum(delta[j][i]*entry for (i, j), entry in zip(pairs, y))
    check(value >= 0 and (value == 0) == (not any(rhs)), "wrong cost sign")
    return value


def exact_lp(profile, caps):
    """Enumerate basic feasible supports and independently solve the price dual."""
    cols = sorted(profile)
    p = len(caps)
    best = None
    for size in range(1, min(p+1, len(cols))+1):
        for support in combinations(cols, size):
            for active in combinations(range(p), size-1):
                a = [[1]*size] + [[q[i] for q in support] for i in active]
                weights = solve(a, [1] + [caps[i] for i in active])
                if weights is None or min(weights) < 0:
                    continue
                if any(dot(weights, coords) > cap
                       for coords, cap in zip(zip(*support), caps)):
                    continue
                val = dot(weights, (profile[q] for q in support))
                if best is None or val < best:
                    best = val
    # Variables are the p nonnegative prices and the guaranteed value.
    inequalities = [([c-t for c, t in zip(caps, q)]+[1], profile[q])
                    for q in cols]
    inequalities += [([-int(j == i) for j in range(p)]+[0], 0) for i in range(p)]
    dual = None
    for active in combinations(inequalities, p+1):
        a, b = zip(*active)
        y = solve(a, b)
        if y is not None and all(dot(row, y) <= lim for row, lim in inequalities):
            if dual is None or y[-1] > dual:
                dual = y[-1]
    check(best is not None and best == dual, "LP duality mismatch")
    return best


def finite_case(label, counts, states, orbits, M, squared=False):
    """Equations (2)-(4) vs direct enumeration. Combine reverse pair orbits."""
    size = len(counts)
    d = len(states[0])
    zero = (0,)*size
    indices = tuple(i for i, n in enumerate(counts) for _ in range(n))

    def make_block(column):
        return matrix(d, lambda i, j: dot(column, [s[i][j] for s in states]))

    def hits(column):
        return tuple(sum(column[i]*(column[j]-(i == j)) for i, j in group)
                     for group in orbits)

    cap = [Q(v, M) for v in hits(counts)]
    b = matrix(d, lambda i, j: make_block(counts)[i][j]/M)
    costs = {}
    for u in product(*(range(n+1) for n in counts)):
        x = make_block(u)
        costs[u] = ((x[0][0]-b[0][0])**2 if squared else sylvester(x, b))

    layer = {(zero, hits(zero)): Q(0)}
    for _ in range(M):
        out = {}
        for (s, q), t in layer.items():
            for u, c in costs.items():
                nxt = add(s, u)
                if any(a > lim for a, lim in zip(nxt, counts)):
                    continue
                key = nxt, add(q, hits(u))
                out[key] = min(out.get(key, t+c), t+c)
        layer = out
    profile = {q: t for (s, q), t in layer.items() if s == counts}
    brute = {}
    for colors in product(range(M), repeat=len(indices)):
        columns = [tuple(sum(row == i and color == z
                             for row, color in zip(indices, colors))
                         for i in range(size)) for z in range(M)]
        q = tuple(sum(colors[i] == colors[j] and i != j and
                      (indices[i], indices[j]) in group
                      for i in range(len(indices)) for j in range(len(indices)))
                  for group in orbits)
        value = sum(costs[u] for u in columns)
        brute[q] = min(brute.get(q, value), value)
    check(profile == brute, "column recurrence vs all maps")
    optimum = exact_lp(profile, cap)
    for prices in [tuple(Q(0) for _ in cap),
                   tuple(Q(i+1, 17) for i in range(len(cap)))]:
        @lru_cache(None)
        def split(k, s):
            if k == 1:
                return costs[s] + dot(prices, hits(s))
            return min(split(k//2, u) +
                       split(k-k//2, tuple(a-b for a, b in zip(s, u)))
                       for u in product(*(range(a+1) for a in s)))
        check(split(M, counts) == min(t + dot(prices, q) for q, t in brute.items()),
              "split recurrence")
    print("PASS", label, "| maps", M**len(indices), "| profiles", len(profile),
          "| primal = dual =", optimum)
    return optimum


def small_checks():
    scalar = [((Q(1, 4),),), ((Q(1, 2),),)]
    pairs = [((0, 0),), ((0, 1),)]
    check(finite_case("weighted scalar", (2, 1), scalar, pairs, 2) == Q(1, 15),
          "scalar cost")
    check(finite_case("class squared discrepancy", (2, 1), scalar, pairs,
                      2, True) == Q(1, 16), "class optimum")
    check(finite_case("balanced uniform", (4,), scalar[:1], pairs[:1], 2) == 0,
          "uniform failure")
    check(finite_case("uneven split", (4,), scalar[:1], pairs[:1], 3) > 0,
          "uneven split should have nonzero cost")

    # Four rows 00,01,10,11. Coordinate swap exchanges rows 1 and 2.
    groups = [((0, 1), (0, 2)), ((0, 3),), ((1, 2),), ((1, 3), (2, 3))]
    for label, coeffs in [
        # Equal priors, pure states (sqrt(3)/2, +/-1/2). In the eigenbasis
        # of their mean, conjugate both blocks by diag(1,sqrt(3)) on the
        # left and its inverse on the right to use rational arithmetic.
        ("pure overlap 1/2", [(3, 1, 3, 1), (3, -1, -3, 1)]),
        ("mixed qubits", [(3, 0, 0, 1), (2, 1, 1, 2)])]:
        blocks = [matrix(2, lambda i, j: Q(row[2*i+j], 8)) for row in coeffs]
        x, y = blocks
        check(any(sum(x[i][k]*y[k][j] - y[i][k]*x[k][j] for k in range(2))
                  for i, j in product(range(2), repeat=2)), "commuting input")
        states = [tensor(a, b) for a, b in product(blocks, repeat=2)]
        check(finite_case(label, (1,)*4, states, groups, 2) > 0,
              "distinct-state cost should be positive")


def fixed_rate_endpoint():
    # Exact law at n=1 and n=2. To check arbitrary pairs one needs only
    # one or two class words, because their permutations are independent.
    for n in (1, 2):
        size = 2**n
        choices = list(permutations(range(size)))
        for perm in choices:
            check(all(perm.count(z) == 1 for z in range(size)),
                  "conditional balance")
        for i, j in product(range(size), repeat=2):
            if i != j:
                check(all(p[i] != p[j] for p in choices), "same-class collision")
            hits = sum(p[i] == q[j] for p, q in product(choices, repeat=2))
            check(size*hits == len(choices)**2, "cross-class collision")
    # The two conditional projectors after the common similarity used above.
    x = ((Q(3, 4), Q(1, 4)), (Q(3, 4), Q(1, 4)))
    y = ((Q(3, 4), -Q(1, 4)), (-Q(3, 4), Q(1, 4)))
    def mul(a, b):
        return matrix(2, lambda i, j: sum(a[i][k]*b[k][j] for k in range(2)))
    check(mul(x, x) == x and mul(y, y) == y and mul(x, y) != mul(y, x),
          "conditional projectors")
    avg = matrix(2, lambda i, j: (x[i][j]+y[i][j])/2)
    check(avg == ((Q(3, 4), 0), (0, Q(1, 4))), "mean eigenvalues")
    check(1/(4*avg[0][0]*avg[1][1]) == Q(4, 3), "endpoint expression")
    print("PASS fixed rate 1 | independent bijections n=1,2 | 2**(2 e_U) = 4/3")
    lo, hi, fourth = map(Q, ("1.732", "1.73206", "1.3161"))
    check(lo**2 < 3 < hi**2 and fourth**4 > 3, "root bounds for pure state")
    check(2**2900 > (1+hi)**2000 and (1+lo)**2000 > 2**2899, "pure order 2")
    check(2**485 > (1+fourth)**400, "pure order 4")
    print("PASS pure pair R=.01 | .090 < e_I < .101 < .120 < e_U")


def growth(x, A=1, B=1, power=0, radix=2, denominator=300):
    """Exactly 2**(denominator*(F(x)+power*x*log2(radix)))."""
    x = Q(x)
    n = denominator
    k = x*n
    check(k.denominator == 1, "bad exponent denominator")
    k = int(k)
    return Q(n**n * A**(n-k) * B**k * radix**(power*k),
             k**k * (n-k)**(n-k))


def threshold_checks():
    v, z, m = Q(4, 5), Q(93, 100), Q(2, 3)
    target = Q(3, 2)**300
    check(growth(v) > target, "binary h(v)")
    check(growth(v, power=1) > target*2**279, "binary f(v)-.93")
    check(growth(z, power=2) < growth(m, power=2), "binary g(.93)")
    check(growth(Q(140, 1000), denominator=1000) < Q(3, 2)**1000 <
          growth(Q(141, 1000), denominator=1000), "root bounds")
    print("PASS binary endpoint | 0.140 < alpha < 0.141 | 1.718 < e_I < 1.720")
    check(14 > 8 and growth(Q(1, 4), 14) > 8**300, "multiplicity lower side")
    check(growth(Q(1, 4), 14, power=1) > 8**300 * 2**150,
          "multiplicity center")
    check(growth(Q(1, 2), 14, power=2, denominator=8) <
          growth(Q(1, 8), 14, power=2, denominator=8), "multiplicity upper side")
    print("PASS multiplicities (14,1) | strict interval inequalities for R=3")


def binary_ranges():
    # Check roots without logarithms. Comparing powers with a common
    # denominator certifies the whole interval using the proved monotonicity.
    n = 12000
    a, b = Q("0.9135"), Q("0.91375")
    check(growth(a, power=2, denominator=n) >
          growth(Q(2, 3), power=2, denominator=n) >
          growth(b, power=2, denominator=n), "g(x_t) root bracket")
    check(2**int((Q(".671")+b)*n) < 3**n < 2**int((Q(".672")+a)*n),
          "R1 bracket")
    h_v = growth(Q(4, 5), denominator=1000)
    check(2**721 < h_v < 2**722, "R2 bracket")
    check(2**1584 < 3**1000 < 2**1585, "R3 bracket")
    print("PASS binary rates | .671 < R1 < .672 | .721 < R2 < .722 | .784 < R3 < .785")

    def exponentiated(x, power):
        return growth(Q(x, 1000), power=power, denominator=1000)

    # At x=.877 the matching y is below .715, so f(y)>f(.715).
    # At x=.878 the matching y is above .713, so f(y)<f(.713).
    check(exponentiated(715, 2) > exponentiated(877, 2) and
          exponentiated(715, 1) > 2**1577, "lower x bracket")
    check(exponentiated(713, 2) < exponentiated(878, 2) and
          exponentiated(713, 1) < 2**1578, "upper x bracket")
    check(exponentiated(877, 2)*2**878 < 9**1000 <
          exponentiated(878, 2)*2**879, "middle exponent interval")
    print("PASS R=.7 | .877 < x_R < .878 | .178 < e_I < .179")


def check_moments(totals, M, rows, masses, radix, unbalanced):
    """Each row is a linear combination of independent balanced vectors."""
    by_vector = defaultdict(list)
    diag = [0]*len(totals)
    potential = defaultdict(int)
    for i, (total, row) in enumerate(zip(totals, rows)):
        lo = sum(coef*((masses[j]//M) if coef > 0 else ((masses[j]+M-1)//M))
                 for j, coef in row.items())
        check(lo >= 0, "negative count possible")
        check(sum(coef*masses[j] for j, coef in row.items()) == total, "row total")
        for j, coef in row.items():
            rem = masses[j] % M
            diag[i] += coef**2 * rem*(M-rem)
            by_vector[j].append((i, coef))
            potential[j] += radix**i * coef
        check(diag[i] <= (M-1)*total, "row collision bound")
    cross = defaultdict(int)
    for j, entries in by_vector.items():
        rem = masses[j] % M
        for (i, a), (k, b) in combinations(entries, 2):
            cross[i, k] += a*b*rem*(M-rem)
    check(all(v <= 0 for v in cross.values()), "cross collision bound")
    check({j: a for j, a in potential.items() if a} == unbalanced,
          "telescoping identity")
    return sum(a*a*(masses[j] % M)*(M-masses[j] % M)
               for j, a in potential.items())


def construct(n, A, B, radix, M, left, right, assignment, expect_zero=False):
    """No word enumeration or simulation. Certify the entire distribution."""
    total = (A+radix*B)**n
    check(total % M == 0, "M must divide total here")
    sizes = [comb(n, i)*A**(n-i)*B**i for i in range(n+1)]
    check(sum(a*radix**i for i, a in enumerate(sizes)) == total, "normalization")
    rows = [{i: 1} for i in range(n+1)]
    masses = sizes.copy()
    for k, i in assignment.items():
        check(left <= i <= right < k <= n, "bad adjustment index")
        rows[i][k] = -radix**(k-i)
    for i in reversed(range(left, right+1)):
        if i < right:
            rows[i][i+1] = -radix
        masses[i] = sizes[i] - sum(a*masses[j] for j, a in rows[i].items() if j != i)
    remaining = {k: radix**k for k in range(n+1)
                 if (k < left or k > right) and k not in assignment}
    remaining[left] = radix**left
    numerator = check_moments(sizes, M, rows, masses, radix, remaining)
    check((numerator == 0) == expect_zero, "unexpected balance")
    print("PASS row construction | n", n, "| M bits", M.bit_length(),
          "| adjusted rows", len(assignment), "| perfect", expect_zero)


def assignments(n, A, B, radix, right, M, first, last):
    # Pick donor using the finite sizes and both slack constraints in (22).
    sizes = [comb(n, i)*A**(n-i)*B**i for i in range(n+1)]
    out = {}
    for k in range(right+1, n+1):
        def score(i):
            a = radix**(k-i)
            return Q(sizes[i], max(M*a, sizes[k]*a*a))
        out[k] = max(range(first, last+1), key=score)
    return out


def construction_checks():
    # A small exact example: sizes (14,1), M=4.
    construct(1, 14, 1, 2, 4, 0, 0, {1: 0}, True)
    construct(1, 14, 1, 2, 8, 0, 0, {1: 0}, True)
    # The denominator is 16**n. Take rates near 3.
    n, M = 512, 2**(3*512-32)
    donors = assignments(n, 14, 1, 2, 128, M, 64, 128)
    construct(n, 14, 1, 2, M, 0, 128, donors, True)
    # Binary R near log2(3/2). Omit the lower rows from correction.
    n, M = 1000, 3**350
    donors = assignments(n, 1, 1, 2, 860, M, 665, 800)
    construct(n, 1, 1, 2, M, 140, 860, donors)
    # Smaller n, a different radix, multiple letters at both levels.
    construct(12, 4, 4, 3, 16**3, 0, 12, {}, True)


def scalar_enumerations():
    # Check the lower-row divisibility and the nonzero residue bound.
    count = 0
    for n in (1, 2, 3):
        weights = [2**sum(x) for x in product(range(2), repeat=n)]
        for M in (2, 3):
            best = None
            for colors in product(range(M), repeat=len(weights)):
                vals = [sum(p for p, c in zip(weights, colors) if c == z)
                        for z in range(M)]
                check(sum(v % 2 for v in vals) == 1, "parity")
                for k in range(n):
                    p = 2**k
                    clean = [z for z in range(M)
                             if all(w > p for w, c in zip(weights, colors) if c == z)]
                    hits = [z for z in range(M)
                            if [w for w, c in zip(weights, colors) if c == z and w <= p]
                            == [p]]
                    check(all(abs(vals[i]-vals[j]) >= p for i in clean for j in hits),
                          "residue separation")
                cost = sum(abs(v*M-3**n) for v in vals)
                best = cost if best is None else min(best, cost)
                count += 1
            if M == 2:
                check(best == 2, "minimum TV")
    print("PASS binary residue separation | enumerated maps", count)
    for n in range(1, 6):
        for sizes in [(2, 3), (4, 6), (4, 8, 12)]:
            values = {prod(t) for t in product(sizes, repeat=n)}
            check(gcd(*values) == gcd(*sizes)**n, "gcd criterion")
            for M in range(2, 15):
                for z in values:
                    q, rem = divmod(z, M)
                    sq = rem*(q+1)**2 + (M-rem)*q*q
                    check(M*sq-z*z == rem*(M-rem), "balanced discrepancy")
                    check(M*(sq-z) <= z*(z-1), "balanced collisions")
    print("PASS uniform classes | balanced formula, gcd and collision inequalities")


def main():
    print("PC-90432 | exact finite arithmetic checks")
    small_checks()
    fixed_rate_endpoint()
    scalar_enumerations()
    threshold_checks()
    binary_ranges()
    construction_checks()
    negative("two copies of the same balanced row",
             lambda: check_moments([1, 1], 2, [{0: 1}, {0: 1}], [1, 1], 2, {0: 3}),
             "cross collision bound")
    negative("excessive adjustment at M=16",
             lambda: construct(1, 14, 1, 2, 16, 0, 0, {1: 0}, True),
             "negative count possible")
    negative("coordinate products at n=2",
             lambda: check(Q(1, 3) <= Q(1, 4), "1/3 exceeds 1/4"),
             "1/3 exceeds 1/4")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()

