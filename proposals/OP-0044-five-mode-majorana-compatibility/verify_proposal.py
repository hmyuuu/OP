#!/usr/bin/env python3
"""Exact five-mode benchmarks. Python 3.8+ standard library, one process.

Run without arguments for self-tests. Optional --signs HEX compares another
signing with the benchmark, on both parity sectors. The first four-subset
in lexicographic order uses bit 209, with one meaning +1 and zero meaning -1.
This routine does not perform a global search or certify global optimality.
"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations

WITNESS = "353cdf6d2f5934dea295409865435597a278bcfeb022068c2c064"
F = (1, -36, -792, -1008, 7056)
G = (1, 12, -8, -432, -944)
LO = Fraction(5165811618, 10**8)
HI = Fraction(5165811619, 10**8)
PAIRS = list(combinations(range(10), 2))
FOURS = list(combinations(range(10), 4))
DIM = 16
M = len(FOURS)
TRACE2 = DIM * M
PHASES = ((1, 0), (0, 1), (-1, 0), (0, -1))


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def parity(b):
    return bin(b).count("1") % 2


def action(indices, b):
    """Return output ket and exponent of i. Mode 1 is the low bit."""
    k = len(indices)
    power = k * (k - 1) // 2
    for j in reversed(indices):
        mode, y = divmod(j, 2)
        bit = 1 << mode
        power += 2 * parity(b & (bit - 1))
        if y:
            power += 1 + 2 * bool(b & bit)
        b ^= bit
    return b, power % 4


def check_clifford():
    for j in range(10):
        for k in range(10):
            for b in range(32):
                c, p = action((j,), b)
                t, q = action((k,), c)
                d, r = action((k,), b)
                u, s = action((j,), d)
                if j == k:
                    check((t, (p + q) % 4) == (b, 0), "Majorana square")
                else:
                    check(t == u and (p + q - r - s) % 4 == 2, "anticommutator")


def basis_maps(sector):
    """Check the full orthogonal basis of one parity block by sparse traces."""
    states = [b for b in range(32) if parity(b) == sector]
    pos = {b: i for i, b in enumerate(states)}
    maps = []
    for subset in [()] + PAIRS + FOURS:
        cols = [(pos[t], p) for b in states for t, p in [action(subset, b)]]
        for j, (k, p) in enumerate(cols):
            check(cols[k] == (j, (-p) % 4), "Hermitian involution")
        for other in maps:
            re = im = 0
            for (a, p), (b, q) in zip(cols, other):
                if a == b:
                    x, y = PHASES[(q - p) % 4]
                    re += x
                    im += y
            check(re == im == 0, "basis orthogonality")
        maps.append(cols)
    check(len(maps) == DIM**2, "incomplete basis")
    return maps[-M:]


def signed_matrix(maps, word):
    check(0 <= word < 1 << M, "expected an unsigned 210-bit integer")
    h = [[(0, 0) for _ in range(DIM)] for _ in range(DIM)]
    for j, cols in enumerate(maps):
        shift = 0 if (word >> (M - 1 - j)) & 1 else 2
        for col, (row, phase) in enumerate(cols):
            a, b = h[row][col]
            c, d = PHASES[(phase + shift) % 4]
            h[row][col] = (a + c, b + d)
    return h


def dot(row, column):
    x = y = 0
    for (a, b), (c, d) in zip(row, column):
        x += a*c - b*d
        y += a*d + b*c
    return x, y


def characteristic(h):
    """Newton identities from exact Gaussian-integer power traces."""
    power = [[(int(i == j), 0) for j in range(DIM)] for i in range(DIM)]
    traces = []
    coeff = [1]
    for k in range(1, DIM + 1):
        columns = list(zip(*power))
        power = [[dot(row, col) for col in columns] for row in h]
        diag = [power[i][i] for i in range(DIM)]
        check(sum(y for x, y in diag) == 0, "non-real trace")
        traces.append(sum(x for x, y in diag))
        v = -sum(x*y for x, y in zip(traces, reversed(coeff)))
        check(v % k == 0, "nonintegral Newton coefficient")
        coeff.append(v // k)
    check(traces[:2] == [0, TRACE2], "trace identities")
    return tuple(coeff)


def multiply(p, q):
    result = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i + j] += a*b
    return tuple(result)


def evaluate(p, x):
    value = 0
    for a in p:
        value = value*x + a
    return value


def common_factor(p, q):
    a, b = list(map(Fraction, p)), list(map(Fraction, q))
    while b:
        while len(a) >= len(b):
            factor = a[0] / b[0]
            for i, c in enumerate(b):
                a[i] -= factor*c
            while a and a[0] == 0:
                a.pop(0)
        a, b = b, a
    return a


def compare_top(p):
    """Compare the largest root to alpha, the unique F-root in (LO, HI).

    Here p is a 16-dimensional Hermitian characteristic polynomial, or
    its reflection. At most one eigenvalue in total has magnitude >= 50.
    A shared root in the bracket is simple. Otherwise bisection terminates.
    """
    common = common_factor(p, F)
    if evaluate(common, LO) * evaluate(common, HI) < 0:
        return 0
    left, right = LO, HI
    while True:
        if evaluate(p, left) >= 0:
            return -1
        if evaluate(p, right) <= 0:
            return 1
        mid = (left + right) / 2
        if evaluate(F, mid) < 0:
            left = mid
        else:
            right = mid


def compare_norm(p):
    reflected = tuple((-1)**i * c for i, c in enumerate(p))
    return max(compare_top(p), compare_top(reflected))


def require_benchmark(p):
    check(compare_norm(p) >= 0, "block norm below alpha")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--signs", help="optional signing as a hexadecimal integer")
    args = parser.parse_args()
    check(M == 210 and len(PAIRS) == 45, "wrong family")
    check_clifford()
    blocks = [basis_maps(s) for s in (0, 1)]
    print("PASS  10 Majoranas on 32 kets, all Clifford relations")
    print("PASS  even and odd sectors each have 1 + 45 + 210 orthogonal involutions")
    check(TRACE2 == 3360 < 2*50**2, "root count argument")
    check(50 < LO < HI and evaluate(F, LO) < 0 < evaluate(F, HI), "root bracket")
    p = characteristic(signed_matrix(blocks[0], int(WITNESS, 16)))
    check(p == multiply(F, multiply(G, multiply(G, G))), "factorization mismatch")
    require_benchmark(p)
    check(compare_top(p) == 0, "incorrect eigenvalue sign")
    print("PASS  even witness charpoly = F G^3, coefficients in descending order")
    print("      F =", F)
    print("      G =", G)
    print("PASS  tr(H^2) = 3360 < 2*50^2, F changes sign from - to +")
    print("      51.65811618 < alpha < 51.65811619")
    low, high = LO / M, HI / M
    check(Fraction(2459910294, 10**10) < low < high < Fraction(2459910295, 10**10),
          "sharpness bracket")
    check(21*low**2 > 1 and 15*high**2 < 1, "comparison with analytic bounds")
    print("PASS  0.2459910294 < alpha/210 < 0.2459910295")
    print("PASS  1/sqrt(21) < alpha/210 < 1/sqrt(15)")
    for sector, maps in enumerate(blocks):
        bad = characteristic(signed_matrix(maps, (1 << M) - 1))
        try:
            require_benchmark(bad)
        except ValueError as error:
            check(str(error) == "block norm below alpha", "unexpected control error")
            print("EXPECTED FAIL  all-plus control, parity", sector, "-", error)
        else:
            raise ValueError("negative control incorrectly accepted")
    if args.signs is not None:
        word = int(args.signs, 16)
        comparisons = [compare_norm(characteristic(signed_matrix(b, word))) for b in blocks]
        print("INPUT  full signing norm", {-1: "<", 0: "=", 1: ">"}[max(comparisons)], "alpha")
    print("PASS  local benchmarks only. The global maximum remains unverified.")


if __name__ == "__main__":
    main()
