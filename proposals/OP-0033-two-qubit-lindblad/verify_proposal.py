#!/usr/bin/env python3
"""Exact finite tests for Malvetti's two-qubit velocity conjecture.

Run with Python 3.8+ and no dependencies. The optional --negative-control
deliberately submits a nonphysical rate matrix and should exit with code 1.
All matrix entries before normalization are pairs of integers (real, imag).
"""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import gcd
import sys

I = range(4)
PERMS = tuple(permutations(I))
ZERO = (0, 0)


def require(ok, why):
    if not ok:
        raise AssertionError(why)


def inner(x, y):
    """Complex inner product, conjugate-linear in x."""
    z = list(zip(x, y))
    return (sum(a*c + b*d for (a, b), (c, d) in z),
            sum(a*d - b*c for (a, b), (c, d) in z))


def rates(rows):
    """With U = rows / sqrt(D), check unitarity and return |U* V U|^2."""
    cols = list(zip(*rows))
    D = inner(cols[0], cols[0])[0]
    require(D > 0 and all(inner(cols[i], cols[j]) == (D*(i == j), 0)
                          for i in I for j in I), "nonunitary control")
    # V = |0><1| tensor I moves the lower half of a column to the top.
    return tuple(tuple(Q(sum(t*t for t in inner(x[:2], y[2:])), D*D)
                       for y in cols) for x in cols)


def outer_bounds(J):
    return (all(a >= 0 for row in J for a in row)
            and all(J[i][i] <= Q(1, 4) and
                    sum(J[i]) + sum(row[i] for row in J) == 1 for i in I))


def velocity(J, lam):
    return tuple(sum(J[i][j]*lam[j] - J[j][i]*lam[i] for j in I)
                 for i in I)


def controls():
    eye = [[(int(i == j), 0) for j in I] for i in I]
    phases = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    fourier = [[phases[(i*j) % 4] for j in I] for i in I]
    # Householder matrices D I - 2 z z* with genuinely complex directions.
    seeds = [eye, fourier]
    for z in [[(1, 0), (0, 1), (1, 1), (2, -1)],
              [(2, 1), (1, 1), (1, -1), (-2, 3)],
              [(1, 0), (0, 0), (1, 0), (0, 1)]]:
        D = inner(z, z)[0]
        def entry(i, j):
            a, b = inner([z[j]], [z[i]])
            return (D*(i == j) - 2*a, -2*b)
        seeds.append([[entry(i, j) for j in I] for i in I])
    for seed in seeds:
        yield {rates([[row[j] for j in p] for row in seed]) for p in PERMS}


def matchings(lam):
    """Enumerate directed perfect matchings independently of matrix algebra."""
    out = set()
    for i, j, k, l in PERMS:
        v = [None]*4
        v[i], v[j], v[k], v[l] = lam[j], -lam[j], lam[l], -lam[l]
        out.add(tuple(v))
    return out


def dot(n, x):
    return sum(a*b for a, b in zip(n, x))


def primitive(values):
    scale = 1
    for x in values:
        scale = scale*x.denominator // gcd(scale, x.denominator)
    ints = [int(scale*x) for x in values]
    g = 0
    for x in ints:
        g = gcd(g, x)
    return tuple(x//g for x in ints)


def facets(vertices):
    """Discover all supporting planes in the zero-sum hyperplane.

    Drop coordinate 4. An affinely independent triple on each facet
    supplies a normal. Strict inequality at another point certifies 3D.
    """
    points = sorted({v[:3] for v in vertices})
    planes = set()
    for p, q, r in combinations(points, 3):
        a, b, c = (x-y for x, y in zip(q, p))
        d, e, f = (x-y for x, y in zip(r, p))
        n = (b*f-c*e, c*d-a*f, a*e-b*d)
        if not any(n):
            continue
        h = dot(n, p)
        scores = [dot(n, x)-h for x in points]
        if max(scores) == 0 and min(scores) < 0:
            planes.add(primitive((*n, h)))
        if min(scores) == 0 and max(scores) > 0:
            planes.add(primitive(tuple(-x for x in (*n, h))))
    require(planes, "permutation hull lacks dimension three")
    return planes


def expected_facets(lam):
    """Lemma 6.4 for positive distinct populations, projected to 3D."""
    planes = set()
    for i in I:
        j, k, l = sorted((t for t in I if t != i), key=lam.__getitem__,
                         reverse=True)
        b, c, d = lam[j], lam[k], lam[l]
        u, w = [0]*4, [0]*4
        u[i] = -1
        w[i], w[j] = b+d, b-c
        for n, h in [(u, lam[i]), (w, b*(c+d))]:
            planes.add(primitive((n[0]-n[3], n[1]-n[3], n[2]-n[3], h)))
    return planes


def inside(v, planes):
    return sum(v) == 0 and all(dot(p[:3], v[:3]) <= p[3] for p in planes)


def benchmark():
    lam = tuple(Q(a, 10) for a in (4, 3, 2, 1))
    vertices = matchings(lam)
    planes = facets(vertices)
    counts = sorted(sum(dot(p[:3], v[:3]) == p[3] for v in vertices)
                    for p in planes)
    require(len(vertices) == 12 and counts == [3]*4 + [6]*4 and
            planes == expected_facets(lam), "incorrect benchmark facets")
    print("Benchmark (4,3,2,1)/10: 12 matching velocities, 4 triangles, 4 hexagons")
    return lam, vertices, planes


def negative(lam, vertices, planes):
    J = tuple(tuple(Q(x, 4) for x in row) for row in
              [(0, 3, 1, 0), (0, 0, 1, 0), (0, 0, 0, 2), (0, 0, 0, 1)])
    require(outer_bounds(J), "negative control should pass Lemma 6.6")
    v = velocity(J, lam)
    n = (4, 1, 0, 0)
    best = max(dot(n, x) for x in vertices)
    gap = dot(n, v) - best
    require(best == Q(9, 10) and gap == Q(1, 40) and not inside(v, planes),
            "negative control was not separated")
    # A^2 = 0 for A = U* V U. Here (A^2)[0,2] has one nonzero summand.
    paths = [k for k in I if J[0][k]*J[k][2] > 0]
    require(paths == [1], "nilpotence obstruction missing")
    print(f"Negative control: Lemma 6.6 passes, score {dot(n, v)} > {best}, gap {gap}")
    print("REJECT: outside the hull and unrealizable since (A^2)[0,2] cannot vanish")


def main():
    case = benchmark()
    if sys.argv[1:] == ["--negative-control"]:
        negative(*case)
        return 1
    if sys.argv[1:]:
        raise SystemExit("usage: python3 verify_proposal.py [--negative-control]")
    perms, *others = controls()
    matrices = perms.union(*others)
    require(len(perms) == 12 and len(matrices) > 12, "control coverage")
    require(all(outer_bounds(J) for J in matrices), "outer bounds violated")
    print(f"Controls: 24 permutations give {len(perms)} rate matrices, "
          f"{len(matrices)-len(perms)} more distinct matrices from mixed bases")
    spectra = {tuple(Q(x, 12) for x in (a, b, c, 12-a-b-c))
               for a, b, c in product(range(13), repeat=3)
               if a >= b >= c >= 12-a-b-c >= 0}
    spectra.add(case[0])
    checked = 0
    for lam in sorted(spectra):
        vertices = matchings(lam)
        require(vertices == {velocity(J, lam) for J in perms}, "matching mismatch")
        planes = facets(vertices)
        if min(lam) > 0 and len(set(lam)) == 4:
            require(planes == expected_facets(lam), "facet mismatch")
        for J in matrices:
            require(inside(velocity(J, lam), planes), f"failed at {lam}, {J}")
            checked += 1
    print(f"Exact hull tests: {checked} passed over {len(spectra)} spectra "
          f"({sum(min(x) == 0 for x in spectra)} rank deficient, "
          f"{sum(len(set(x)) < 4 for x in spectra)} with ties)")
    negative(*case)
    print("PASS: finite sanity checks only. The universal equality remains untested beyond these cases.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
