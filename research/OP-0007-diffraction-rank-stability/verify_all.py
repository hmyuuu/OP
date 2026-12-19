#!/usr/bin/env python3
"""Exact finite checks for the Zhang-Zhang random-support question.

Default: run the self-tests. With --check: read one integer minor witness
from stdin (JSON, flat indices in row-major order with the last axis fastest).
No data files, numerical packages, network, or randomness are needed.
"""

import json
import sys
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod

if not __debug__:
    raise RuntimeError("Run without -O or -OO")


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


class Grid:
    def __init__(self, shape):
        self.shape = tuple(shape)
        self.points = list(product(*(range(n) for n in shape)))
        self.n = len(self.points)
        self.index = {p: j for j, p in enumerate(self.points)}
        self.reps = [i for i in range(self.n) if i <= self.shift(0, i, -1)]
        self.bound = (self.n + prod(1 + (n % 2 == 0) for n in shape)) // 2
        require(len(self.reps) == self.bound, "wrong orbit count")

    def shift(self, i, v, sign):
        p, q = self.points[i], self.points[v]
        return self.index[tuple((a + sign * b) % n
                                for a, b, n in zip(p, q, self.shape))]

    def jacobian(self, support, values, rows):
        x = dict(zip(support, values))
        return [[x.get(self.shift(i, v, -1), 0) + x.get(self.shift(i, v, 1), 0)
                 for i in support] for v in rows]

    def autocorrelation(self, x):
        # Independent ordered-pair construction. No inversion-orbit compression.
        a = [0] * self.n
        for i, xi in enumerate(x):
            for j, xj in enumerate(x):
                a[self.shift(i, j, -1)] += xi * xj
        return a


def determinant(matrix):
    """Fraction-free elimination with row pivoting and checked exact division."""
    a = [row[:] for row in matrix]
    n = len(a)
    require(n > 0 and all(len(row) == n for row in a), "not square")
    previous = sign = 1
    for j in range(n - 1):
        pivot = next((r for r in range(j, n) if a[r][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            a[pivot], a[j] = a[j], a[pivot]
            sign = -sign
        for r in range(j + 1, n):
            for c in range(j + 1, n):
                value = a[j][j] * a[r][c] - a[r][j] * a[j][c]
                a[r][c], remainder = divmod(value, previous)
                require(remainder == 0, "inexact Bareiss step")
        previous = a[j][j]
    return sign * a[-1][-1]


def polynomial(grid, support):
    """At t=R expand the single compressed determinant over Z.

    Keys are sorted tuples of variable indices. For the next row append one
    unused column and count inversions with the columns already selected.
    Repeated terms of an entry (a self-inverse shift) are counted twice.
    """
    t = len(support)
    require(t == grid.bound, "symbolic test needs t=R")
    loc = {i: j for j, i in enumerate(support)}
    partial = {0: {(): 1}}
    for v in grid.reps:
        new = {}
        for mask, poly in partial.items():
            for j, i in enumerate(support):
                if mask & (1 << j):
                    continue
                sign = (-1) ** bin(mask >> (j + 1)).count("1")
                out = new.setdefault(mask | (1 << j), {})
                for s in (-1, 1):
                    variable = loc.get(grid.shift(i, v, s))
                    if variable is None:
                        continue
                    for monomial, coefficient in poly.items():
                        key = tuple(sorted(monomial + (variable,)))
                        out[key] = out.get(key, 0) + sign * coefficient
        partial = new
    return {m: c for m, c in partial[(1 << t) - 1].items() if c}


def unique_object(pairs):
    require(len(dict(pairs)) == len(pairs), "duplicate JSON key")
    return dict(pairs)


def check(raw):
    obj = json.loads(raw, object_pairs_hook=unique_object)
    require(type(obj) is dict and set(obj) == {"shape", "support", "values", "rows", "det"},
            "wrong fields")
    for name in ("shape", "support", "values", "rows"):
        a = obj[name]
        require(type(a) is list and all(type(z) is int for z in a),
                name + " must be an integer list")
    shape, support, values, rows = (obj[k] for k in ("shape", "support", "values", "rows"))
    # Resource limits for this optional finite checker only.
    require(1 <= len(shape) <= 12 and all(n >= 1 for n in shape)
            and prod(shape) <= 4096, "bad or oversized grid")
    grid = Grid(shape)
    t = len(support)
    require(1 <= t <= grid.bound, "outside the rank bound")
    require(t <= 64 and len(values) == len(rows) == t, "bad minor size")
    for indices in (support, rows):
        require(len(set(indices)) == t and all(0 <= i < grid.n for i in indices),
                "invalid indices")
    require(type(obj["det"]) is int and obj["det"] != 0, "need a nonzero integer determinant")
    value = determinant(grid.jacobian(support, values, rows))
    require(value != 0, "singular minor")
    require(value == obj["det"], "wrong determinant")
    return value


def fourier_2_by_4(x, k):
    # Unnormalized transform with negative sign, using exact fourth roots of unity.
    a, b = divmod(k, 4)
    roots = ((1, 0), (0, -1), (-1, 0), (0, 1))
    real = imag = 0
    for i, value in enumerate(x):
        r, s = divmod(i, 4)
        u, v = roots[(2*a*r + b*s) % 4]
        real += value * u
        imag += value * v
    return real, imag


def check_differences(grid, x, jac):
    for i in range(grid.n):
        xp, xm = x[:], x[:]
        xp[i] += 1
        xm[i] -= 1
        ap, am = grid.autocorrelation(xp), grid.autocorrelation(xm)
        for v in range(grid.n):
            require(ap[v] - am[v] == 2 * jac[v][i], "wrong derivative")


def identities():
    g = Grid([2, 4])
    x = [2, -3, 0, 1, 5, 2, -1, 0]
    a = g.autocorrelation(x)
    for k in range(g.n):
        u, v = fourier_2_by_4(x, k)
        require(fourier_2_by_4(a, k) == (u*u + v*v, 0), "Fourier identity")
    j = g.jacobian(range(g.n), x, range(g.n))
    check_differences(g, x, j)
    print("Z2 x Z4: all 8 Fourier identities and 64 Jacobian entries verified")
    return g, x, j


def census(shape, expected, min_abs):
    grid = Grid(shape)
    t = grid.bound
    found = total = 0
    missing = []
    values = [1, 2, 4, 7, 11, 16][:t]
    magnitudes = []
    for support in combinations(range(grid.n), t):
        total += 1
        poly = polynomial(grid, support)
        if not poly:
            missing.append(tuple(i for i in range(grid.n) if i not in support))
        value = sum(c * prod(values[j] for j in m) for m, c in poly.items())
        require(determinant(grid.jacobian(support, values, grid.reps)) == value,
                "symbolic and integer determinants disagree")
        require(bool(poly) == bool(value), "nonzero polynomial needs a different witness")
        if value:
            record = dict(shape=shape, support=support, values=values,
                          rows=grid.reps, det=value)
            check(json.dumps(record))
            magnitudes.append(abs(value))
            found += 1
    require(total == comb(grid.n, t) and found == expected, "wrong census")
    require(min(magnitudes) == min_abs, "wrong minimum nonzero absolute determinant")
    label = " x ".join("Z" + str(n) for n in shape)
    print(f"{label}, t=R={t}: {found}/{total} nonsingular, {len(missing)} zero polynomials")
    print(f"  Values {values}, smallest nonzero |det| = {min_abs}")
    if shape == [2, 4]:
        require(sorted(missing) == [(0, 2), (1, 3), (4, 6), (5, 7)], "wrong missing pairs")
        print("  Singular supports omit exactly one pair from (0,2), (1,3), (4,6), (5,7)")


def probability_example():
    # Appendix A, Eq. (41) at d=2, epsilon=1/2, C=1.
    d, r, n, t = 2, 2, 10**12, 10**6
    k = (2 + 2**d) * r
    require(k == 12 and k <= t and t*t == n and k < n, "bad parameters")
    failure = (Fraction(3*k**4, n) + Fraction(k**3 * (t-k), n-k)
               + n * comb(2*k*k, r) * Fraction(t, n)**(r+1))
    require(failure == Fraction(3822446863592335161, 88778409089843750000),
            "incorrect failure bound")
    require(failure < Fraction(431, 10000), "bound too weak")
    print("Eq. (41), d=2, N=10^12, t=10^6, r=2, k=12")
    print(f"  Failure bound {failure} < 431/10000")


def reject(label, test, reason):
    try:
        test()
    except ValueError as error:
        require(str(error) == reason, "unexpected rejection: " + str(error))
        print(f"REJECT {label} ({reason})")
    else:
        raise AssertionError("negative control passed: " + label)


def controls(g, x, j):
    good = dict(shape=[5], support=[0, 1, 2], values=[1, 0, 0], rows=[0, 1, 2], det=2)
    check(json.dumps(good))
    print("Z5, t=R=3: delta witness accepted with determinant 2")

    def mutate(label, reason, **changes):
        reject(label, lambda: check(json.dumps(dict(good, **changes))), reason)

    mutate("sign flip", "wrong determinant", det=-2)
    mutate("zero claim", "need a nonzero integer determinant", det=0)
    mutate("deficient sample on a good support", "singular minor", values=[1, 1, 1])
    mutate("opposite rows", "singular minor", rows=[0, 1, 4])
    mutate("above R", "outside the rank bound", support=[0, 1, 2, 3],
           rows=[0, 1, 2, 3], values=[1, 2, 3, 4])
    mutate("repeated site", "invalid indices", support=[0, 0, 1])
    mutate("index out of bounds", "invalid indices", rows=[0, 1, 5])
    mutate("Boolean amplitude", "values must be an integer list", values=[True, 0, 0])
    mutate("short signal", "bad minor size", values=[1, 0])
    mutate("extra field", "wrong fields", tolerance=1)
    reject("duplicate key", lambda: check('{"det":1,"det":2}'), "duplicate JSON key")
    bad = [row[:] for row in j]
    bad[2][2] //= 2  # Drop a copy of x[0] at the self-inverse shift (0, 2).
    reject("lost self-inverse factor", lambda: check_differences(g, x, bad), "wrong derivative")


def main():
    if sys.argv[1:] == ["--check"]:
        value = check(sys.stdin.read())
        print(f"ACCEPT finite nonsingularity witness, determinant {value}")
        return
    require(len(sys.argv) == 1, "usage: verify_all.py [--check]")
    print("Scope: exact finite witnesses, small-grid census and published bound arithmetic.")
    print("The asymptotic conjecture requires a proof or a counterexample sequence.")
    g, x, jac = identities()
    probability_example()
    census([8], 56, 3000)
    census([2, 4], 24, 537264)
    census([3, 3], 126, 23000)
    controls(g, x, jac)
    print("PASS: all finite checks passed and all negative controls failed as expected.")


if __name__ == "__main__":
    try:
        main()
    except ValueError as exc:
        sys.exit("REJECT: " + str(exc))
