#!/usr/bin/env python3
"""Exact finite checks for the four-vertex forest connectivity conjecture.

No arguments: run regressions and deliberately false controls.
--check path.json (or --check -): test a proposed rational counterexample.
No downloads, source imports from this directory, or third-party libraries.
"""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

import argparse
from fractions import Fraction
from itertools import combinations, product
import json
from math import gcd
import sys


LIMIT = 20   # only the optional example checker is bounded
MARKS = (1, 2, 3, 4)
CROSS = ((1, 3), (1, 4), (2, 3), (2, 4))


def unique_object(items):
    result = {}
    for k, v in items:
        if k in result:
            raise ValueError("duplicate key")
        result[k] = v
    return result


def parse(raw):
    """The JSON carries inputs only. Never trust submitted totals or signs."""
    doc = json.loads(raw, object_pairs_hook=unique_object)
    if type(doc) is not dict or set(doc) != {"n", "terminals", "edges"}:
        raise ValueError("expected exactly n, terminals, edges")
    n, t, rows = doc["n"], doc["terminals"], doc["edges"]
    if type(n) is not int or n < 4:
        raise ValueError("n must be an integer >= 4")

    def ints4(x):
        return type(x) is list and len(x) == 4 and all(type(v) is int for v in x)

    if not ints4(t) or len(set(t)) != 4 or not all(1 <= i <= n for i in t):
        raise ValueError("need four distinct terminal labels in 1..n")
    if type(rows) is not list or len(rows) > LIMIT:
        raise ValueError("expected a list of at most 20 edges")
    seen = set()
    for row in rows:
        if not ints4(row):
            raise ValueError("edge must be [u,v,numerator,denominator] with integers")
        u, v, p, q = row
        if not 1 <= u < v <= n or (u, v) in seen:
            raise ValueError("endpoints out of order, repeated, or out of range")
        if min(p, q) <= 0 or gcd(p, q) != 1:
            raise ValueError("weight must be a reduced positive fraction")
        seen.add((u, v))
    return tuple(t), tuple(map(tuple, rows))


def totals(terminals, edges):
    """Sum Z, U, V, W by rollback union-find, all scaled by D = product of denominators."""
    vertices = set(terminals)
    for u, v, _, _ in edges:
        vertices.update((u, v))
    parent = {v: v for v in vertices}  # unnamed isolated vertices have no effect
    sums = [0, 0, 0, 0]
    a, b, c, d = terminals

    def root(v):
        while parent[v] != v:
            v = parent[v]
        return v

    def visit(i, w):
        if i == len(edges):
            left, right = root(a) == root(b), root(c) == root(d)
            sums[0] += w
            sums[1] += w * left
            sums[2] += w * right
            sums[3] += w * (left and right)
            return
        u, v, p, q = edges[i]
        visit(i + 1, w * q)  # edge absent
        x, y = root(u), root(v)
        if x != y:
            parent[x] = y
            visit(i + 1, w * p)
            parent[x] = x

    visit(0, 1)
    scale = 1
    for _, _, _, q in edges:
        scale *= q
    return tuple(Fraction(w, scale) for w in sums)


def reference(n, terminals, edges):
    """Independent tiny-instance oracle. Traverse all subsets and use |F| = n - k(F)."""
    result = [0, 0, 0, 0]
    a, b, c, d = terminals
    for mask in range(1 << len(edges)):
        adj = [[] for _ in range(n + 1)]
        size, num, den = 0, 1, 1
        for j, (u, v, p, q) in enumerate(edges):
            if mask & (1 << j):
                adj[u].append(v)
                adj[v].append(u)
                num *= p
                den *= q
                size += 1
        groups = {}
        count = 0
        for i in range(1, n + 1):
            if i in groups:
                continue
            count += 1
            stack = [i]
            groups[i] = count
            while stack:
                for v in adj[stack.pop()]:
                    if v not in groups:
                        groups[v] = count
                        stack.append(v)
        if size != n - count:
            continue
        w = Fraction(num, den)
        x, y = groups[a] == groups[b], groups[c] == groups[d]
        result[0] += w
        if x:
            result[1] += w
        if y:
            result[2] += w
        if x and y:
            result[3] += w
    return tuple(result)


def gamma(s):
    z, u, v, w = s
    return z * w - u * v


def require_negative(s):
    if gamma(s) >= 0:
        raise ValueError("requires strictly negative connectivity covariance")


def baseline(actual, expected):
    if actual != expected:
        raise ValueError("baseline mismatch: got %s, expected %s" % (actual, expected))


def reject(label, fn, *args):
    try:
        fn(*args)
    except ValueError:
        print("REJECT (expected) | " + label)
        return
    raise RuntimeError("false control passed: " + label)


def unit(pairs):
    return tuple((u, v, 1, 1) for u, v in pairs)


def display(label, s):
    print("%s | Z,U,V,W=%s | Gamma=%s | cov=%s" %
          (label, ",".join(map(str, s)), gamma(s), gamma(s) / (s[0] ** 2)))


def marked_edges(available, edges):
    """Split the forests after adjoining two marked edges according to occupation.

    Return the edge-occupancy sums and the weight of configurations in which the
    marked edges are admissible individually but form a cycle if added together.
    This check uses disjoint non-edges 12 and 34 of the input graph.
    """
    z, u, v, w = available
    e, f = (1, 2, 1, 1), (3, 4, 1, 1)
    only_e = totals(MARKS, edges + (e,))[0] - z
    only_f = totals(MARKS, edges + (f,))[0] - z
    combined = totals(MARKS, edges + (e, f))[0]
    both = combined - z - only_e - only_f
    baseline((only_e, only_f), (z - u, z - v))
    joint_bridge = z - u - v + w - both
    occupancy = (combined, only_e + both, only_f + both, both)
    baseline(gamma(occupancy), gamma(available) - z * joint_bridge)
    return occupancy, joint_bridge


def run():
    print("Four distinct terminals | exact unrooted spanning-forest sums")
    print("OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1")
    cycle = unit(CROSS)
    opposite = totals(MARKS, cycle)
    baseline(opposite, (15, 6, 6, 4))
    baseline(gamma(opposite), 24)
    display("C4 opposite vertex pairs", opposite)
    side = totals((1, 3, 2, 4), cycle)
    baseline(side, (15, 8, 8, 5))
    baseline(gamma(side), 11)
    display("C4 two opposite sides as connections", side)
    # The 4-cycle has all subsets except the full cycle. Of those containing
    # a fixed edge, 2^3-1 survive. For two fixed edges, 2^2-1 survive.
    edge_stats = (2**4-1, 2**3-1, 2**3-1, 2**2-1)
    baseline(gamma(edge_stats), -4)
    print("C4 edge occupancy only | numerator=-4 | distinct observable")
    path = totals(MARKS, unit(((1, 2), (2, 3), (3, 4))))
    baseline(path, (8, 4, 4, 2))
    display("P4 disjoint end edges", path)

    # Each side of Example 6.4 has degree at most two in each variable.
    # The full 3 x 3 x 3 x 3 grid is therefore an identity check.
    for x, y, z, t in product((1, 2, 3), repeat=4):
        edges = tuple((u, v, k, 1) for (u, v), k in zip(CROSS, (x, y, z, t)))
        s = totals(MARKS, edges)
        baseline(s, reference(4, MARKS, edges))
        expected = (y*z*(x+t)*(1+y)*(1+z) + x*t*(y+z)*(1+x)*(1+t)
                    + x*y*z*t*(4+x+y+z+t))
        baseline(gamma(s), expected)
        # The two ways to join 12 and 34 across the same two components are
        # 13|24 or 14|23. This independently checks the bridge contribution.
        occupation, bridge = marked_edges(s, edges)
        baseline(bridge, x*t + y*z)
        rayleigh = x*t*(1+x)*(1+t) + y*z*(1+y)*(1+z) - 2*x*y*z*t
        baseline(gamma(occupation), -rayleigh)
    print("PASS | Example 6.4 multivariate identity, 81/81 grid nodes, two enumerators")
    print("PASS | Corollary 3.3 and Example 6.4 edge/path distinction, 81/81 nodes")

    # The full K4 numerator has degree at most 6, since a forest has <=3 edges.
    for k in range(1, 8):
        s = totals(MARKS, tuple((u, v, k, 1) for u, v in combinations(MARKS, 2)))
        baseline(gamma(s), 8*k**3 + 30*k**4 + 32*k**5)
    print("PASS | K4 common weight, 7/7 nodes, Gamma=8t^3+30t^4+32t^5")

    # Every placement of the four labels is represented by relabelling the graph.
    for n in (4, 5):
        full = unit(combinations(range(1, n + 1), 2))
        pos = zero = 0
        for mask in range(1 << len(full)):
            e = tuple(edge for j, edge in enumerate(full) if mask & (1 << j))
            s = totals(MARKS, e)
            baseline(s, reference(n, MARKS, e))
            if gamma(s) < 0:
                raise RuntimeError("unexpected negative result on %r" % (e,))
            pos += gamma(s) > 0
            zero += gamma(s) == 0
        baseline((pos, zero), {4: (26, 38), 5: (590, 434)}[n])
        print("PASS | n=%d unit labelled graphs, fixed pairs, positive=%d zero=%d negative=0" %
              (n, pos, zero))

    # Heterogeneous example. Removing the terminals leaves a 7-cycle touching all four.
    rim = [(i, i + 1) for i in range(5, 11)] + [(5, 11)]
    links = [(1, 5), (1, 8), (2, 6), (2, 9), (3, 7), (3, 10), (4, 8), (4, 11)]
    rows = [[u, v, j + 1, j + 2] for j, (u, v) in enumerate(rim + links)]
    doc = {"n": 11, "terminals": list(MARKS), "edges": rows}
    marks, edges = parse(json.dumps(doc))
    exact = totals(marks, edges)
    baseline(exact, reference(11, marks, edges))
    baseline(gamma(exact) > 0, True)
    baseline(gamma(exact), Fraction(685316871121003953189082247, 752015283270451200000))
    display("11 vertices, 15 rational weights, two enumerators", exact)

    print("Negative controls")
    reject("altered C4 joint sum", baseline, opposite, (15, 6, 6, 5))
    reject("edge occupation substituted for paths", baseline, edge_stats, side)
    reject("positive instance claimed negative", require_negative, opposite)
    reject("equality claimed negative", require_negative, path)
    for label, override in [
        ("coincident terminals", {"terminals": [1, 2, 2, 4]}),
        ("terminal out of range", {"terminals": [1, 2, 3, 12]}),
        ("false submitted Gamma", {"Gamma": -1}),
        ("loop", {"edges": [[1, 1, 1, 2]]}),
        ("duplicate edge", {"edges": [rows[0], rows[0]]}),
        ("boolean label", {"terminals": [True, 2, 3, 4]}),
        ("floating numerator", {"edges": [[1, 2, 1.0, 1]]}),
        ("zero weight", {"edges": [[1, 2, 0, 1]]}),
        ("negative weight", {"edges": [[1, 2, -1, 1]]}),
        ("zero denominator", {"edges": [[1, 2, 1, 0]]}),
        ("unreduced fraction", {"edges": [[1, 2, 2, 2]]}),
        ("incorrect arity", {"edges": [[1, 2, 1]]}),
    ]:
        reject(label, parse, json.dumps(dict(doc, **override)))
    reject("duplicate JSON key", parse, '{"n":11,' + json.dumps(doc)[1:])
    print("PASS | all finite checks and 17 negative controls")
    print("Scope: finite examples only. The universal inequality is not verified by this run.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", metavar="FILE", help="candidate JSON file, or - for stdin")
    args = parser.parse_args()
    if args.check is None:
        run()
        return 0
    try:
        if args.check == "-":
            raw = sys.stdin.read()
        else:
            with open(args.check, encoding="utf-8") as source:
                raw = source.read()
        terminals, edges = parse(raw)
    except (ValueError, OSError, RecursionError) as e:
        print("INVALID INPUT |", e, file=sys.stderr)
        return 2
    s = totals(terminals, edges)
    display("candidate", s)
    try:
        require_negative(s)
    except ValueError as e:
        print("REJECT |", e)
        return 1
    print("STRICT COUNTEREXAMPLE | independently reproduce before reporting")
    return 0


if __name__ == "__main__":
    sys.exit(main())
