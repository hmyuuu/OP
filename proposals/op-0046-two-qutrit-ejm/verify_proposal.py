#!/usr/bin/env python3
"""Check two-qutrit bases and compare their common local distance to 4/(3 sqrt(3)).

Run with no arguments for exact benchmarks. Optional argument: a JSON array
of nine rows, each containing nine entries in order 00,01,02,10,...,22.
An entry is an integer or a pair [a,b] meaning a + b*omega, omega^2+omega+1=0.
The common normalization 1/sqrt(K) is inferred from the first row.
Exit 0 for a feasible basis (read the comparison), 1 for a rejected input.
Only the optional input format restricts coefficients. The question concerns
all complex bases. Python 3.8+ standard library, no floating-point arithmetic.
"""

import json
import sys
from fractions import Fraction as F
from itertools import combinations, permutations, product
from typing import NamedTuple


class Z(NamedTuple):
    """Eisenstein integer in the basis (1, omega)."""

    a: int
    b: int = 0

    def __add__(self, z):
        return Z(self.a + z.a, self.b + z.b)

    def __sub__(self, z):
        return Z(self.a - z.a, self.b - z.b)

    def __mul__(self, z):
        return Z(self.a * z.a - self.b * z.b,
                 self.a * z.b + self.b * z.a - self.b * z.b)

    def bar(self):
        return Z(self.a - self.b, -self.b)

    def real(self):
        require(self.b == 0, "non-real invariant")
        return self.a


ZERO, ONE, W = Z(0), Z(1), Z(0, 1)
PHASES = (ONE, W, W.bar())
D = range(3)
LABELS = range(9)
PAIRS = tuple(combinations(LABELS, 2))
THRESHOLD_SQ = F(16, 27)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def inner(x, y):
    return sum((a.bar() * b for a, b in zip(x, y)), ZERO)


def marginal(v, side):
    # Row-major coefficients. Contract over the coordinate that is discarded.
    slices = ([v[3*r:3*r+3] for r in D] if side == "A"
              else [v[r::3] for r in D])
    return [[inner(slices[s], slices[r]) for s in D] for r in D]


def trace(m):
    return sum((m[i][i] for i in D), ZERO).real()


def det(m):
    total = ZERO
    for i, j, k in permutations(D):
        term = m[0][i] * m[1][j] * m[2][k]
        total = total + term if j == (i + 1) % 3 else total - term
    return total.real()


def distance_data(m, n, norm):
    """Return A and B for x^3 - A*x - B, with B = |det((m-n)/norm)|.

    The trace distance of two qutrit states is the spectral radius of their
    traceless Hermitian difference. Choose its sign so the determinant is
    nonnegative. Its largest eigenvalue is then the spectral radius. The
    polynomial has just one positive root unless the difference vanishes.
    """
    h = [[m[r][s] - n[r][s] for s in D] for r in D]
    require(trace(h) == 0, "difference has nonzero trace")
    require(all(h[r][s] == h[s][r].bar() for r, s in product(D, repeat=2)),
            "difference is not Hermitian")
    tr2 = sum(inner(row, row).real() for row in h)
    return F(tr2, 2 * norm**2), F(abs(det(h)), norm**3)


def same_root(p, q):
    a, b = p
    c, d = q
    if a == c:
        return b == d
    # Subtract the two monic cubics. Their only possible common positive
    # root is rational. Zero is spurious for a nonzero rank-two difference.
    x = (d - b) / (a - c)
    return x > 0 and x**3 == a*x + b


def compare_squared(p, y):
    """Sign of distance(p) - sqrt(y) for rational y > 0."""
    a, b = p
    require(y > 0, "comparison point must be positive")
    if y < a:
        return 1
    # At sqrt(y), the cubic has sign of sqrt(y)*(y-a) - b.
    diff = b*b - y*(y-a)**2
    return (diff > 0) - (diff < 0)


def check(rows):
    require(len(rows) == 9 and all(len(v) == 9 for v in rows), "expected 9 by 9")
    norm = inner(rows[0], rows[0]).real()
    require(norm > 0, "zero norm")
    for i, j in product(LABELS, repeat=2):
        require(inner(rows[i], rows[j]) == Z(norm if i == j else 0),
                "Gram entry ({},{}) is wrong".format(i, j))
    common = None
    for side in ("A", "B"):
        ms = [marginal(v, side) for v in rows]
        require(all(trace(m) == norm for m in ms), "marginal trace")
        for r, s in product(D, repeat=2):
            require(sum((m[r][s] for m in ms), ZERO) == Z(3*norm if r == s else 0),
                    "marginals do not sum to 3I")
        for i, j in PAIRS:
            p = distance_data(ms[i], ms[j], norm)
            if common is None:
                common = p
            require(same_root(common, p),
                    "unequal distance on {} at pair ({},{})".format(side, i, j))
    return norm, common


def benchmark():
    # v is unnormalized. P = v v^*/2. Flatten 6P - I without the sqrt(27).
    vectors = []
    for k, w in product(D, PHASES):
        v = [ZERO] * 3
        v[k], v[(k+1) % 3] = ONE, ZERO - w
        vectors.append(v)
    for i, j in product(LABELS, repeat=2):
        z = inner(vectors[i], vectors[j])
        require(z * z.bar() == Z(4 if i == j else 1), "SIC overlap")
    return [[Z(3)*v[r]*v[s].bar() - Z(int(r == s)) for r, s in product(D, repeat=2)]
            for v in vectors]


def bell():
    return [[PHASES[(r*k) % 3] if s == (r+j) % 3 else ZERO
             for r, s in product(D, repeat=2)] for j, k in product(D, repeat=2)]


def reject(rows, label, reason):
    try:
        check(rows)
    except ValueError as error:
        require(reason in str(error), "unexpected rejection: " + str(error))
        print("PASS negative control ({}): rejected, {}".format(label, error))
        return
    raise RuntimeError("negative control unexpectedly passed: " + label)


def tests():
    basis = benchmark()
    k, p = check(basis)
    require(k == 27 and p == (THRESHOLD_SQ, 0), "benchmark spectrum")
    require(compare_squared(p, THRESHOLD_SQ) == 0, "benchmark threshold")
    # The second seed is (1,-omega,0). Verify that complex entries on
    # the two sides have the right conjugation, independently of distances.
    target = [[Z(13), Z(-12)*W.bar(), ZERO],
              [Z(-12)*W, Z(13), ZERO],
              [ZERO, ZERO, ONE]]
    require(marginal(basis[1], "A") == target, "incorrect A contraction")
    require(marginal(basis[1], "B") == [list(row) for row in zip(*target)],
            "incorrect B contraction")
    print("PASS SIC basis: K=27, Gram=27I, both normalized marginal sums=3I")
    print("PASS complex seed: A and B match the predicted transposed marginals")
    print("PASS 36 pairs per side: all 72 distances have L^2=16/27, L=4/(3 sqrt(3))")
    k, p = check(bell())
    require(k == 3 and p == (0, 0) and compare_squared(p, THRESHOLD_SQ) < 0,
            "Bell control")
    print("PASS Bell basis: all 72 distances vanish")
    # A rank-three difference diag(4,-3,-1)/5 and a rank-two difference
    # diag(4,-4,0)/5 have equal distances, despite different spectra.
    def diag(vals):
        return [[Z(vals[r]) if r == s else ZERO for s in D] for r in D]
    m = diag([5, 0, 0])
    f = distance_data(m, diag([1, 3, 1]), 5)
    g = distance_data(m, diag([1, 4, 0]), 5)
    require(f == (F(13, 25), F(12, 125)) and same_root(f, g), "common root")
    require(not same_root(g, (F(1), F(0))), "spurious zero root")
    require([compare_squared(f, y) for y in (THRESHOLD_SQ, F(16, 25), F(1))] ==
            [1, 0, -1], "threshold comparison")
    print("PASS pair test only: rank-three and rank-two differences both give D=4/5")
    reject([[Z(int(i == j)) for j in LABELS] for i in LABELS],
           "product basis", "unequal distance")
    reject([basis[0]] + basis[:-1], "repeated vector", "Gram entry")
    print("Benchmark checks only. Global optimality remains untested.")


def parse_entry(e):
    if type(e) is int:
        return Z(e)
    require(isinstance(e, list) and len(e) == 2 and all(type(t) is int for t in e),
            "expected integer or [integer, integer]")
    return Z(*e)


def main():
    if len(sys.argv) == 1:
        tests()
        return
    require(len(sys.argv) == 2, "usage: python3 verify_proposal.py [basis.json]")
    with open(sys.argv[1], encoding="utf-8") as stream:
        data = json.load(stream)
    require(isinstance(data, list) and len(data) == 9 and
            all(isinstance(row, list) and len(row) == 9 for row in data),
            "expected nine rows of length nine")
    k, p = check([[parse_entry(e) for e in row] for row in data])
    sign = compare_squared(p, THRESHOLD_SQ)
    print("Feasible: K={}, A={}, B={} for x^3 - A*x - B".format(k, *p))
    print("L {} 4/(3 sqrt(3))".format({-1: "<", 0: "=", 1: ">"}[sign]))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as exc:
        sys.exit("REJECT: " + str(exc))
