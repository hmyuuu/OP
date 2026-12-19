#!/usr/bin/env python3
"""Exact finite checks for PC-90182. Standard library only."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def zeros(n, m):
    return [[F(0) for j in range(m)] for i in range(n)]


def sub(a, rows, cols):
    return [[a[i][j] for j in cols] for i in rows]


def mul(a, b):
    return [[sum((x*y for x, y in zip(row, col)), F(0))
             for col in zip(*b)] for row in a]


def minus(a, b):
    return [[x-y for x, y in zip(s, t)] for s, t in zip(a, b)]


def identity(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def eliminate(a, b=None):
    """Return determinant and solution with several RHS columns."""
    n = len(a)
    m = [r[:] + ([] if b is None else b[i]) for i, r in enumerate(a)]
    det = F(1)
    for j in range(n):
        pivot = next((i for i in range(j, n) if m[i][j]), None)
        if pivot is None:
            check(b is None, "singular Dirichlet system")
            return F(0), None
        if pivot != j:
            m[pivot], m[j] = m[j], m[pivot]
            det = -det
        p = m[j][j]
        det *= p
        m[j] = [x/p for x in m[j]]
        for i in range(n):
            if i != j and m[i][j]:
                m[i] = [x-m[i][j]*y for x, y in zip(m[i], m[j])]
    return det, [r[n:] for r in m]


def det(a):
    return eliminate(a)[0]


def hits(lap, src, dest, kill=()):
    outside = [i for i in range(len(lap)) if i not in dest and i not in kill]
    rhs = [[-lap[i][j] for j in dest] for i in outside]
    sol = eliminate(sub(lap, outside, outside), rhs)[1]
    rows = dict(zip(outside, sol))
    rows.update(zip(dest, identity(len(dest))))
    return [rows.get(i, [F(0)]*len(dest)) for i in src]


def response(lap, b, ground):
    rest = [i for i in range(len(lap)) if i not in b and i not in ground]
    coupling = [[-lap[i][j] for j in rest] for i in b]
    return minus(sub(lap, b, b), mul(coupling, hits(lap, rest, b, ground)))


def trees(n, edges, inside, wire):
    """Enumerate labelled edge subsets, including parallel edges after wiring."""
    vertex = [wire[0] if i in wire else i for i in range(n)]
    size = len(set(vertex)) - 1
    mass = defaultdict(int)
    count = 0
    for ids in combinations(range(len(edges)), size):
        comp = vertex[:]
        weight = 1
        for k in ids:
            i, j, w = edges[k]
            u, v = comp[i], comp[j]
            if u == v:
                break
            comp = [v if x == u else x for x in comp]
            weight *= w
        else:
            count += 1
            mass[frozenset(ids) & inside] += weight
    total = sum(mass.values())
    return count, total, {s: F(w, total) for s, w in mass.items()}


def tail(prob, s):
    return sum((p for t, p in prob.items() if t >= s), F(0))


def experiment(name, n, edges, a, b):
    lap = zeros(n, n)
    internal = frozenset(k for k, (i, j, w) in enumerate(edges) if i in a and j in a)
    for i, j, w in edges:
        lap[i][i] += w
        lap[j][j] += w
        lap[i][j] -= w
        lap[j][i] -= w
    nf, zf, f = trees(n, edges, internal, ())
    nw, zw, w = trees(n, edges, internal, b)
    for ground, z in [([0], zf), (b, zw)]:
        ids = [i for i in range(n) if i not in ground]
        check(det(sub(lap, ids, ids)) == z, "tree mass")
    down = hits(lap, b, a)
    k0 = mul(down, hits(lap, a, b))
    eye = identity(len(b))
    q0 = minus(eye, k0)
    sa = response(lap, b, a)
    check(mul(sa, q0) == response(lap, b, ()), "free response")
    # Sum of principal minors of order |B|-1 = -p_0'(1).
    d0 = F(0)
    for i in range(len(b)):
        keep = [j for j in range(len(b)) if i != j]
        d0 += det(sub(q0, keep, keep))
    cap = sum(map(sum, sa))
    pi = [sum(row)/cap for row in sa]
    check(mul([pi], k0) == [pi] and sum(pi) == 1, "stationarity")
    check(zf == zw*det(sa)*d0/cap, "free normalizer")
    check(0 < d0 <= 1, "reduced determinant range")
    for s, p in f.items():
        check(p <= w.get(s, 0)/d0, "exact configuration domination")
    tests = 0
    bad = []
    for m in range(1, len(a)):
        for ids in combinations(sorted(internal), m):
            s = frozenset(ids)
            t = sorted({v for k in s for v in edges[k][:2]})
            pf, pw = tail(f, s), tail(w, s)
            if len(t) != m+1 or not pw:
                continue
            kt = mul(down, hits(lap, a, b, t))
            q = minus(eye, kt)
            st = response(lap, b, t)
            check(st == mul(sa, q), "grounded response")
            loss = sum(mul([pi], q)[0])
            check(loss == sum(map(sum, st))/cap, "capacity ratio")
            ratio = det(q)/(loss*d0)
            check(pf == pw*ratio, "tree inclusion likelihood")
            tests += 1
            if loss != 1:
                bad.append((ids, pf/pw, det(q)/d0))
    check(tests and bad, "insufficient test cases")
    print(f"{name}: free {nf} trees (mass {zf}), wired {nw} trees (mass {zw})")
    print(f"  D0={d0}, configurations={len(f)}, inclusion ratios={tests}")
    ids, actual, wrong = bad[0]
    try:
        check(actual == wrong, "omitted capacity ratio")
    except ArithmeticError as exc:
        print(f"  negative control rejected ({exc}) on edges {ids}: {wrong} != {actual}")
    else:
        raise RuntimeError("negative control unexpectedly passed")


def routes(n, pairs, indices, root):
    """Record vertex sequences in the component of root in a forest."""
    adj = [[] for _ in range(n)]
    for e in indices:
        a, b = pairs[e]
        adj[a].append(b)
        adj[b].append(a)
    paths = {root: (root,)}
    stack = [root]
    while stack:
        v = stack.pop()
        for u in adj[v]:
            if u not in paths:
                paths[u] = paths[v] + (u,)
                stack.append(u)
    return paths


def geometry_checks(edges):
    """The 3 by 3 grid has four square faces and the outside face."""
    pairs = [(i, j) for i, j, _ in edges]
    face_edges = []
    for i in [0, 1, 3, 4]:
        face_edges.append({(i, i+1), (i, i+3), (i+1, i+4), (i+3, i+4)})
    dual = []
    for e in pairs:
        faces = [i for i, face in enumerate(face_edges) if e in face]
        if len(faces) == 1:
            faces.append(4)
        check(len(faces) == 2, "invalid face adjacency")
        dual.append(tuple(faces))
    ids = frozenset(range(len(edges)))
    cnt, _, distribution = trees(9, edges, ids, ())
    check(cnt == len(distribution) == 192, "grid tree count")
    cuts = 0
    projections = 0
    for tree in distribution:
        paths = [routes(9, pairs, tree, v) for v in range(9)]
        check(all(len(p) == 9 for p in paths), "disconnected primal")
        cotree = ids - tree
        check(len(cotree) == 4 and len(routes(5, dual, cotree, 4)) == 5,
              "dual complement is not a tree")
        for e in cotree:
            i, j = pairs[e]
            path = paths[i][j]
            cycle = {tuple(sorted(p)) for p in zip(path, path[1:])}
            cycle.add(pairs[e])
            side = routes(5, dual, cotree - {e}, 4)
            crossing = {pairs[k] for k, (x, y) in enumerate(dual)
                        if (x in side) != (y in side)}
            check(cycle == crossing, "cycle and dual cut disagree")
            cuts += 1
        for i, j in combinations(range(9), 2):
            arc = paths[i][j]
            for q in range(9):
                # First contact with the arc, computed without metric identities.
                meet = next(v for v in paths[q][i] if v in arc)
                check(next(v for v in paths[q][j] if v in arc) == meet,
                      "projection not unique")
                twice = (len(paths[i][q]) + len(arc) - len(paths[j][q]) - 1)
                check(2*arc.index(meet) == twice, "projection time")
                projections += 1
    print(f"grid geometry: {cnt} dual trees, {cuts} cycle/cut checks, "
          f"{projections} projection times")


def main():
    experiment("irregular", 10, [
        (0,1,2), (1,2,3), (2,3,5), (3,0,7), (0,2,1),
        (1,4,4), (2,4,2), (3,5,3), (4,5,5), (4,6,3),
        (4,7,1), (5,8,2), (6,9,3), (7,9,5), (8,9,7),
    ], [0,1,2,3], [6,7,8,9])
    grid = [
        (i, i+d, 1) for i in range(9) for d in (1,3)
        if i+d < 9 and (d == 3 or i % 3 < 2)
    ]
    experiment("square grid", 9, grid, [0,1,3,4], [2,5,8])
    geometry_checks(grid)
    print("PASS: exact finite identities only. No asymptotic claim tested.")


if __name__ == "__main__":
    main()
