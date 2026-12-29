#!/usr/bin/env python3
"""Exact checks for OP-0088. Python 3.8+, standard library, no network.
Without arguments, replay the baseline and adversarial tests.
With --candidate FILE, check a 16-row JSON array of triples with lengths 3, 3, 4 (see sources.md).
"""
import argparse
import json
import sys
from itertools import combinations, product
from math import comb, gcd, prod

DIMS = (3, 3, 4)
THREES = (3, 3, 3)
ZERO = (0, 0)
CUTS = ("A|BC", "B|AC", "C|AB")


def require(test, why):
    if not test:
        raise ValueError(why)


# A scalar is (real, imaginary) in the Gaussian integers.
def scalar(x):
    if type(x) is int:
        return (x, 0)
    require(type(x) is list and len(x) == 2 and all(type(a) is int for a in x),
            "coordinate must be an integer or [real, imaginary] integers")
    return tuple(x)


def mul(a, b):
    x, y = a
    u, v = b
    return x*u - y*v, x*v + y*u


def inner(a, b):
    re = im = 0
    for (x, y), (u, v) in zip(a, b):
        re += x*u + y*v
        im += x*v - y*u
    return re, im


def tensor(a, b):
    return tuple(mul(x, y) for x in a for y in b)


def primitive(row):
    g = 0
    for x, y in row:
        g = gcd(gcd(g, x), y)
        if g == 1:
            return row
    if not g:
        return row
    return tuple((x//g, y//g) for x, y in row)


def reduce_row(row, basis):
    # basis rows are kept in insertion order. Each vanishes at all earlier pivots.
    for pivot, b in basis:
        a = row[pivot]
        if a == ZERO:
            continue
        p = b[pivot]
        updated = []
        for z, w in zip(row, b):
            x, y = mul(p, z)
            u, v = mul(a, w)
            updated.append((x-u, y-v))
        row = primitive(tuple(updated))
    return row


def nonzero(row):
    return any(z != ZERO for z in row)


def echelon(rows):
    basis = []
    for r in rows:
        r = reduce_row(r, basis)
        for j, z in enumerate(r):
            if z != ZERO:
                basis.append((j, r))
                break
        if len(basis) == len(r):
            break
    return basis


def rank(rows):
    return len(echelon(rows))


def parse(rows, n, dims):
    require(isinstance(rows, list) and len(rows) == n, "wrong number of states")
    out = []
    for i, row in enumerate(rows, 1):
        require(isinstance(row, (list, tuple)) and len(row) == 3,
                "expected three factors at row %d" % i)
        triple = []
        for v, d in zip(row, dims):
            require(isinstance(v, (list, tuple)) and len(v) == d,
                    "wrong local dimension at row %d" % i)
            w = tuple(map(scalar, v))
            require(nonzero(w), "zero local vector at row %d" % i)
            triple.append(w)
        out.append(tuple(triple))
    return out


def edges(rows):
    graphs = [set() for _ in range(3)]
    for i, j in combinations(range(len(rows)), 2):
        hits = [k for k in range(3) if inner(rows[i][k], rows[j][k]) == ZERO]
        require(hits, "nonorthogonal rows %d and %d" % (i+1, j+1))
        for k in hits:
            graphs[k].add((i, j))
    return graphs


def cut_data(rows, k):
    i, j = [s for s in range(3) if s != k]
    return [t[k] for t in rows], [tensor(t[i], t[j]) for t in rows]


def cut_check(rows, k):
    # Every maximal deficient local set is the closure of d-1 independent
    # factors when the full local family spans. Equal rows retain multiplicity.
    local, pair = cut_data(rows, k)
    d = len(local[0])
    unique = list(dict.fromkeys(local))
    require(rank(unique) == d, CUTS[k] + " deficient local span")
    seen = set()
    widest = 0
    for seed in combinations(unique, d-1):
        basis = echelon(seed)
        if len(basis) < d-1:
            continue
        flat = frozenset(i for i, v in enumerate(local)
                         if not nonzero(reduce_row(v, basis)))
        if flat in seen:
            continue
        seen.add(flat)
        widest = max(widest, len(flat))
        r = rank(v for i, v in enumerate(pair) if i not in flat)
        require(r == len(pair[0]), "%s hyperplane rows %s leave rank %d of %d" %
                (CUTS[k], sorted(i+1 for i in flat), r, len(pair[0])))
    require(seen, "no spanning hyperplane seeds")
    return len(seen), widest


def certify(raw, n, dims):
    require(0 < n < prod(dims), "family must be incomplete")
    rows = parse(raw, n, dims)
    graphs = edges(rows)
    checks = [cut_check(rows, k) for k in range(3)]
    return [len(g) for g in graphs], checks


def test_counts():
    total = prod(DIMS)
    joint = tuple(total//d for d in DIMS)
    require(joint == (12,12,9), "opposite dimensions")
    feasible = [m for m in range(1, total) if m-1 <= sum(m-b for b in joint)]
    require(min(feasible) == 16 and sum(joint)-1 == 32, "size lower bound")
    require(total-16 == 20 and total-17 == 19 and comb(16,2) == 120,
            "target rank or pair count")
    seeds = [comb(16,d-1) for d in DIMS]
    require(seeds == [120,120,560] and sum(seeds) == 800, "seed counts")
    caps = tuple(16-b for b in joint)
    profiles = [t for t in product(*(range(r+1) for r in caps)) if sum(t) >= 15]
    require(profiles == [(4,4,7)] and sum(caps) == 15, "degree saturation")
    require([16*r//2 for r in caps] == [32,32,56], "edge partition sizes")
    print("PASS  m >= 16, target rank 20, 120 pairs, <= 800 hyperplane seeds")
    print("PASS  degrees (4,4,7) force an edge partition with sizes (32,32,56)")

    # In a vertex separation U,T,V, both residual sides have independent
    # joint factors. Their dimensions must add to at most the joint dimension.
    checked = 0
    for degree, b in zip(caps, joint):
        for t in range(degree):
            for u in range(1, 16-t):
                v = 16-t-u
                require(u+v > b, "unexcluded separator")
                checked += 1
    require(checked == 192, "separator split count")
    print("PASS  vertex connectivity lower bounds (4,4,7), %d size splits excluded" % checked)

    # A graph-only control. Difference classes cover K_16 exactly once
    # with allowed degrees, but the first graph never changes parity.
    classes = ({2,4}, {1,3}, {5,6,7,8})
    graphs = [{(i,j) for i,j in combinations(range(16), 2)
               if min(j-i, 16-j+i) in ds} for ds in classes]
    require(len(set.union(*graphs)) == sum(map(len, graphs)) == 120, "coverage")
    for i in range(16):
        require([sum(i in e for e in g) for g in graphs] == [4,4,7], "degrees")
    require(all((i-j) % 2 == 0 for i,j in graphs[0]) and 8+8 > 12,
            "parity separator should fail")
    print("REJECT  graph partition with correct degrees but separated even/odd vertices")


# Unnormalized local coordinates from Shi et al., arXiv:2608.12785, Table I.
SEED = [
    [(0,-1,2), (0,0,1), (1,0,0)],
    [(1,0,0), (1,-1,-2), (2,1,-1)],
    [(0,2,-1), (1,0,0), (2,1,-1)],
    [(0,1,0), (0,-1,2), (0,1,0)],
    [(1,2,1), (1,0,-1), (1,0,2)],
    [(1,0,0), (1,-1,1), (1,3,0)],
    [(1,-1,1), (1,0,0), (3,-1,5)],
    [(1,0,-1), (1,0,-1), (0,1,1)],
    [(0,0,1), (0,1,0), (1,1,0)],
    [(1,0,-1), (1,1,0), (-1,1,-1)],
    [(1,-1,-2), (1,-1,1), (0,0,1)],
    [(1,-1,1), (0,2,-1), (0,0,1)],
    [(1,1,0), (1,2,1), (0,1,1)],
    [(0,1,0), (0,1,0), (1,0,0)],
]


def unit(i, d):
    return tuple(int(j == i) for j in range(d))


def padded():
    embedded = [[a,b,c+(0,)] for a,b,c in SEED]
    shell = [[unit(i,3),unit(j,3),unit(3,4)] for i,j in product(range(3),repeat=2)]
    require(len(shell) == 36-27 == 9 and len(embedded+shell) == 23, "padding count")
    return embedded + shell


def projector_test(raw):
    # For the real padded example form Q = L times the complementary
    # projector. All tests below use integer matrix entries.
    vecs = [[a*b*c for a,b,c in product(*row)] for row in raw]
    norms = [sum(x*x for x in w) for w in vecs]
    L = 1
    for s in norms:
        L = L*s//gcd(L,s)
    Q = [[L*int(i == j) for j in range(36)] for i in range(36)]
    for w, s in zip(vecs, norms):
        nz = [(i, x) for i, x in enumerate(w) if x]
        for i, x in nz:
            for j, y in nz:
                Q[i][j] -= (L//s)*x*y
    require(sum(Q[i][i] for i in range(36)) == 13*L, "trace")
    for i, j in product(range(36), repeat=2):
        require(Q[i][j] == Q[j][i], "symmetry")
        require(sum(x*y for x,y in zip(Q[i], Q[j])) == L*Q[i][j], "idempotence")
        for stride, d in zip((12,4,1), DIMS):
            delta = ((j//stride)%d - (i//stride)%d)*stride
            require(Q[i][j] == Q[i+delta][j-delta], "partial transpose")
    print("PASS  padded complement has rank 13 and is invariant under all three partial transposes")


def reject(name, expected, function, *args):
    try:
        function(*args)
    except ValueError as exc:
        require(expected in str(exc), "wrong rejection reason for " + name + ": " + str(exc))
        print("REJECT  %s (%s)" % (name, exc))
        return
    raise ValueError("false acceptance: " + name)


# Adjacent case only. Mariano Millañanco Fernández, doi:10.5281/zenodo.25164734,
# Table 1 (CC BY 4.0). These coordinates have three FOUR-dimensional factors.
FOURS = [
    [(1, 0, 0, 0), (1, 0, 0, 0), (0, 1, -1, 1)],
    [(0, 5, -2, 5), (1, 0, 0, 0), (2, -1, -2, -5)],
    [(1, 0, 1, -2), (0, 1, 0, 0), (1, -2, 0, 0)],
    [(2, 1, -2, 0), (0, 1, 0, 0), (2, -1, 1, 1)],
    [(0, 0, 0, 1), (3, 4, 4, -4), (0, 0, 5, -2)],
    [(5, -2, -5, 0), (3, 4, 4, -4), (3, 1, -2, -3)],
    [(5, 0, 5, 2), (1, -1, 0, 2), (6, 3, -2, -5)],
    [(0, 1, 0, 0), (1, -1, 0, 2), (0, 1, 2, -1)],
    [(2, -4, 0, -5), (0, 1, 1, 2), (0, 0, 1, 2)],
    [(5, 0, -1, 2), (0, 1, 1, 2), (1, 2, -4, 4)],
    [(2, 5, 0, -5), (1, 0, 1, -2), (1, 0, 0, 0)],
    [(0, 0, 1, 0), (1, 0, 1, -2), (4, -4, 1, 2)],
    [(0, 0, 2, 1), (4, -3, 4, 4), (1, -1, -6, 3)],
    [(1, -12, -5, 10), (4, -3, 4, 4), (2, 1, -2, -3)],
    [(4, 2, 5, 0), (2, 4, 0, 1), (2, 1, 2, 1)],
    [(0, 5, -2, -1), (2, 4, 0, 1), (1, 2, 0, 0)],
    [(1, -2, 0, 0), (0, 2, -4, 1), (0, 0, 3, -2)],
    [(10, 5, 8, 9), (0, 2, -4, 1), (4, 1, -2, -5)],
    [(12, 1, -10, -5), (4, 0, -2, 1), (2, -1, 2, 3)],
    [(0, 0, 1, -2), (4, 0, -2, 1), (1, -1, -1, 1)],
    [(0, 1, 2, 1), (4, -4, -3, -4), (1, 1, -2, 1)],
    [(1, -2, 0, 2), (4, -4, -3, -4), (0, 0, 1, 1)],
    [(5, -10, 9, -8), (0, 0, 1, 0), (1, 1, 0, 0)],
    [(2, 1, 0, 0), (0, 0, 1, 0), (0, 2, 1, 0)],
]


def test_examples():
    e, seed_checks = certify(SEED, 14, THREES)
    require(comb(len(SEED), 2) == 91 and e == [32,32,31], "seed edge counts")
    require(seed_checks == [(23,5),(23,5),(27,5)], "seed hyperplanes")
    print("PASS  14 qutrit rows, edges %s, (hyperplanes, largest size) %s" %
          (e, seed_checks))
    phased = [[[v[0], [0,v[1]], v[2]] for v in row] for row in SEED]
    require(certify(phased, 14, THREES) == (e, seed_checks), "complex phase test")
    print("PASS  complex phase on each middle coordinate preserves all three checks")
    e4, checks4 = certify(FOURS, 24, (4,4,4))
    require(e4 == [96,96,84] and checks4 == [(448,8),(166,8),(780,7)],
            "adjacent case")
    require(sum(t[0] for t in checks4) == 1394, "adjacent rank test count")
    require(min(m for m in range(1,64) if m-1 <= 3*(m-16)) == 24, "ququart count")
    print("PASS  neighboring 4 x 4 x 4 minimum 24, 1394 rank tests %s" % checks4)
    shell = padded()
    e, checks = certify(shell, 23, DIMS)
    require(checks == [(23,11),(23,11),(28,14)], "mixed hyperplanes")
    require(e == [104,104,157], "mixed edge counts")
    print("PASS  23 mixed rows, edges %s, (hyperplanes, largest size) %s" % (e,checks))
    projector_test(shell)
    reject("padding mislabelled as target", "number of states", certify, shell, 16, DIMS)
    reject("one missing shell row", "hyperplane", certify, shell[:-1], 22, DIMS)

    # For the first 12 rows each pair projection spans the full joint side.
    grid = [[unit(i,3), unit((i+k+s)%3,3), unit(k,4)]
            for s in range(2) for i in range(3-2*s) for k in range(4)]
    rows = parse(grid, 16, DIMS)
    edges(rows)
    reject("full 16-row grid", "A|BC hyperplane", certify, grid, 16, DIMS)
    for k, d in enumerate(DIMS):
        local, pair = cut_data(rows, k)
        require((rank(local), rank(pair)) == (d,36//d), "grid spans")
        reject("16 orthogonal rows with full marginal spans", CUTS[k]+" hyperplane",
               cut_check, rows, k)
    reject("duplicate product row", "nonorthogonal", certify, grid[:-1]+[grid[0]], 16, DIMS)
    reject("zero factor", "zero local", certify, [[(0,)*3]+grid[0][1:]]+grid[1:], 16, DIMS)
    reject("swapped dimensions", "local dimension", certify,
           [r[::-1] for r in grid], 16, DIMS)
    for bad in (True, 0.5, [1,False], [1], "1"):
        reject("invalid coordinate "+repr(bad), "coordinate", scalar, bad)

    # A pentagon on AB tensored with an orthogonal C basis. The failing
    # cut is deliberately moved through all three positions.
    p = [(1,0,0),(0,1,0),(1,0,1),(1,1,-1),(0,1,1)]
    v = [tuple(map(scalar, w)) for w in p]
    require(all(inner(v[i], v[(i+1)%5]) == ZERO for i in range(5)), "pentagon edges")
    require(all(rank(c) == 3 for c in combinations(v, 3)), "pentagon triples")
    family = [(p[i],p[(2*i)%5],unit(j,3)) for i,j in product(range(5),range(3))]
    for order in ((0,1,2),(0,2,1),(2,0,1)):
        raw = [[row[k] for k in order] for row in family]
        rows = parse(raw, 15, THREES)
        edges(rows)
        bad = order.index(2)
        require(rank(cut_data(rows, bad)[1]) == 5, "bad side of pentagon control")
        for k in range(3):
            if k != bad:
                cut_check(rows, k)
        reject("two cuts pass, third fails", CUTS[bad]+" hyperplane", certify, raw, 15, THREES)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidate", metavar="FILE")
    args = parser.parse_args()
    if args.candidate is not None:
        with open(args.candidate, encoding="utf-8") as f:
            raw = json.load(f)
        e, checks = certify(raw, 16, DIMS)
        print("ACCEPT  16-state candidate, edge counts %s, cut checks %s" % (e,checks))
    else:
        test_counts()
        test_examples()
        print("PASS  baseline 16 <= minimum <= 23. Existence at 16 remains undecided.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, RecursionError) as error:
        print("FAIL  "+str(error), file=sys.stderr)
        sys.exit(1)
