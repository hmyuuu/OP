#!/usr/bin/env python3
"""Exact finite checks for PC-90125. These do not test Wiener measure."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
import sys


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def step(path, v):
    if v in path:
        return path[:path.index(v) + 1]
    return path + (v,)


def erase(w):
    out = ()
    for v in w:
        out = step(out, v)
    return out


def join_arms(u, v):
    # Both are simple, oriented toward the same endpoint.
    i = next(i for i, x in enumerate(u) if x in v)
    j = v.index(u[i])
    check(u[i:] == v[j:], "after meeting the suffix must be shared")
    return u[:i] + v[:j+1][::-1]


def weighted_graph(n, edges):
    g = [dict() for _ in range(n)]
    for i, j, c in edges:
        g[i][j] = g[j][i] = c
    return g


def connected(g):
    seen = {0}
    for _ in g:
        seen |= {y for x in seen for y in g[x]}
    return len(seen) == len(g)


def solve_flow(start, transition):
    # Enumerate all transient states. Build I - Q^T and solve for expected
    # visit counts from start, then compute the exit law. No time truncation.
    states = [start]
    index = {start: 0}
    moves = []
    for s in states:
        row = list(transition(s))
        check(sum(p for p, _, _ in row) == 1, "transition normalization")
        for p, t, result in row:
            if t is not None and t not in index:
                index[t] = len(states)
                states.append(t)
        moves.append(row)
    n = len(states)
    matrix = [[F(i == j) for j in range(n)] + [F(i == 0)] for i in range(n)]
    for j, row in enumerate(moves):
        for p, t, _ in row:
            if t is not None:
                matrix[index[t]][j] -= p
    for i in range(n):
        pivot = matrix[i][i]
        check(pivot > 0, "singular transient flow")
        matrix[i] = [x / pivot for x in matrix[i]]
        for k in range(n):
            m = matrix[k][i]
            if k != i and m:
                matrix[k] = [x - m*y for x, y in zip(matrix[k], matrix[i])]
    law = defaultdict(F)
    for i, row in enumerate(moves):
        check(matrix[i][-1] >= 0, "negative expected visits")
        for p, t, result in row:
            if t is None:
                law[result] += matrix[i][-1] * p
    check(sum(law.values()) == 1, "exit total")
    return dict(law), n


def paired_stacks(g):
    # Start at a=0. Start the second stack on hitting b=1. Kill at root=2.
    def transition(state):
        u, v = state
        x = u[-1]
        for y, c in g[x].items():
            p = F(c, sum(g[x].values()))
            a = step(u, y)
            b = step(v, y) if v or y == 1 else ()
            if y == 2:
                yield p, None, join_arms(a, b) if b else ()
            else:
                yield p, (a, b), None
    return solve_flow(((0,), ()), transition)


def first_hit(g):
    def transition(u):
        x = u[-1]
        for y, c in g[x].items():
            p = F(c, sum(g[x].values()))
            a = step(u, y)
            if y in (1, 2):
                yield p, None, a if y == 1 else ()
            else:
                yield p, a, None
    return solve_flow((0,), transition)[0]


def forest_law(g):
    # A second calculation by rooted spanning forests, with roots 1 and 2.
    vertices = [x for x in range(len(g)) if x not in (1, 2)]
    counts = Counter()
    for choices in product(*(g[x] for x in vertices)):
        arrows = dict(zip(vertices, choices))
        path0 = ()
        for v in vertices:
            path = (v,)
            while path[-1] in arrows and arrows[path[-1]] not in path:
                path += (arrows[path[-1]],)
            if path[-1] in arrows:
                break
            if v == 0 and path[-1] == 1:
                path0 = path
        else:
            counts[path0] += prod(g[x][y] for x, y in arrows.items())
    total = sum(counts.values())
    return {k: F(v, total) for k, v in counts.items()}


def test_chains():
    graphs = Counter()
    peak = 0
    for n in (3, 4, 5):
        edges = list(combinations(range(n), 2))
        for bits in range(1 << len(edges)):
            g = weighted_graph(n, [(x, y, 1) for i, (x, y) in enumerate(edges)
                                   if bits & (1 << i)])
            if not connected(g):
                continue
            graphs[n] += 1
            law, nstates = paired_stacks(g)
            peak = max(peak, nstates)
            check(law == first_hit(g) == forest_law(g), ("unweighted", n, bits))
    check(list(graphs.values()) == [4, 38, 728], "connected graph catalogue")
    print("PASS paired stacks = first-hit erasure = rooted forest, connected graphs",
          dict(graphs))
    for k in range(1, 9):
        g = weighted_graph(5, [(x, y, 1+((x+2)*(y+1)+k*y) % 11)
                               for x, y in combinations(range(5), 2)])
        law, nstates = paired_stacks(g)
        peak = max(peak, nstates)
        check(law == first_hit(g) == forest_law(g), ("weighted", k))
    print("PASS 8 weighted networks, largest paired transient system", peak)

    # Negative control: substituting the unrestricted UST path on a triangle.
    g = weighted_graph(3, [(0, 1, 1), (1, 2, 1), (2, 0, 1)])
    law, _ = paired_stacks(g)
    conditional = law[(0, 1)] / (1-law[()])
    check(conditional == 1, "triangle conditional path")
    try:
        check(conditional == F(2, 3), "unrestricted UST substitution failed")
    except ValueError as exc:
        print("PASS negative control rejected,", exc, "(1 versus 2/3)")
    else:
        raise RuntimeError("negative control was accepted")


def test_prefixes():
    # Exhaust walks on the unit-conductance complete graph up to length 8
    # edges, with first arrival at vertex 4 on the final step.
    count = 0
    replacements = 0
    todo = [(0,)]
    while todo:
        w = todo.pop()
        if len(w) < 8:
            todo.extend(w + (x,) for x in range(4) if x != w[-1])
        path = w + (4,)
        count += 1
        last = dict(zip(path, path[1:]))
        reverse = path[::-1]
        parent = {}
        for u, v in zip(reverse, reverse[1:]):
            parent.setdefault(v, u)
        check(last == parent, "first entrance under reversal")
        for u in set(w):
            tail = (u,)
            while tail[-1] != 4:
                tail += (last[tail[-1]],)
                check(len(tail) <= 5, "last-exit cycle")
            for j, v in enumerate(w):
                if v == u:
                    check(erase(path[j:]) == tail, "suffix consistency")
        for k in range(1, 5):
            for pre in product(range(4), repeat=k-1):
                stack = pre + (0,)
                if len(set(stack)) != k:
                    continue
                i = next(i for i, x in enumerate(stack) if x in last)
                y = stack[:i+1]
                while y[-1] != 4:
                    y += (last[y[-1]],)
                check(y == erase(stack + path[1:]), "arbitrary prefix")
                replacements += 1
    print("PASS reversal and suffix checks on", count, "walks and",
          replacements, "prefix replacements")



def test_matching_starts():
    # Complete finite check of the routing claim on the perimeter of Q.
    perimeter = ((1, 1), (0, 1), (-1, 1), (-1, 0),
                 (-1, -1), (0, -1), (1, -1), (1, 0))
    origin = (0, 0)
    cases = 0
    for i in range(1, 8):  # index 0 is the prescribed common start
        x = perimeter[i]
        routes = (perimeter[:i+1], (perimeter[0],) + perimeter[:i-1:-1])
        if 0 in x:
            choices = [(origin, x)]
        else:
            choices = [(origin, (x[0], 0), x), (origin, (0, x[1]), x)]
        for h in choices:
            for j in range(1, 8):
                if i == j:
                    continue
                y = perimeter[j]
                for walk in ((x, "X", "join", "Y", y, "Y", "join", "out"),
                             (x, "far", y, "out"),
                             (x, y, "far", x, "out"),
                             (x, y, x, "far", y, "out")):
                    # Symbols outside Q represent an arbitrary common suffix.
                    # Unique pointers at x,y decide all routes outside Q.
                    exc = set(walk)
                    check(exc.intersection(perimeter) == {x, y}, "forbidden hit")
                    for route in routes:
                        entire = route + h[-2::-1] + h[1:] + walk[1:]
                        a = y if y in route else x
                        arm = erase(walk[walk.index(a):])
                        out = erase(entire)
                        check(out[out.index(a):] == arm, "matching start routing")
                    cases += 1
    print("PASS same-start perimeter routing,", cases, "cases")


def test_marks():
    # Toy law with maximal dependence of size and ambiguity in each layer.
    # Compare renewal-threshold conditioning to direct finite enumeration.
    n = 10
    threshold = 14
    atoms = [(1, 0, F(2, 3)), (5, 1, F(1, 3))]
    direct = Counter()
    for w in product(atoms, repeat=n):
        p = prod(a[2] for a in w)
        s = m = 0
        for size, mark, _ in w:
            if s <= threshold:
                m += mark
            s += size
        direct[m] += p
    survival = {0: F(1)}
    total = F(0)
    for _ in range(n):
        total += sum(survival.values())
        nxt = Counter()
        for s, mass in survival.items():
            for size, _, p in atoms:
                if s + size <= threshold:
                    nxt[s + size] += mass*p
        survival = nxt
    mean = sum(m*p for m, p in direct.items())
    check(mean == total / 3, "mark count up to crossing")
    print("PASS dependent mark and size, truncated expected count", mean)


if __name__ == "__main__":
    if sys.flags.optimize:
        raise SystemExit("Run without -O or -OO.")
    test_chains()
    test_prefixes()
    test_matching_starts()
    test_marks()
    print("Finite identities only. No estimate of the Brownian ambiguity probability.")
