#!/usr/bin/env python3
"""Exact finite tests for directed-edge nonbacktracking Kemeny constants.

No arguments runs the regression suite. With --check, read one JSON example
from stdin. A valid finite score says nothing about optimality in general.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial, gcd
import json
import sys


class Reject(ValueError):
    """Malformed example or false numerical claim."""


def require(test, message):
    if not test:
        raise RuntimeError(message)


def validate(n, r, edges):
    if type(n) is not int or n < 4 or type(r) is not int or r < 2:
        raise Reject("bad order or rank")
    if len(edges) != n + r - 1:
        raise Reject("wrong edge count")
    seen = set()
    adj = [set() for _ in range(n)]
    for a, b in edges:
        if type(a) is not int or type(b) is not int or not (0 <= a < n and 0 <= b < n):
            raise Reject("bad endpoint")
        if a == b:
            raise Reject("loop")
        edge = min(a, b), max(a, b)
        if edge in seen:
            raise Reject("repeated edge")
        seen.add(edge)
        adj[a].add(b)
        adj[b].add(a)
    if min(map(len, adj)) < 2:
        raise Reject("small degree")
    reached, todo = {0}, [0]
    while todo:
        for v in adj[todo.pop()] - reached:
            reached.add(v)
            todo.append(v)
    if len(reached) != n:
        raise Reject("disconnected")
    return adj


def transitions(adj):
    arcs = [(a, b) for a, row in enumerate(adj) for b in sorted(row)]
    index = {edge: i for i, edge in enumerate(arcs)}
    succ = [[index[b, c] for c in sorted(adj[b] - {a})] for a, b in arcs]
    mass = [F(0)] * len(arcs)
    for i, row in enumerate(succ):
        a, b = arcs[i]
        require(len(row) == len(adj[b]) - 1 and len(set(row)) == len(row), "row")
        for j in row:
            require(arcs[j][0] == b and arcs[j][1] != a, "illegal step")
            mass[j] += F(1, len(row))
    require(all(x == 1 for x in mass), "column sums")
    return succ


def spectral(succ):
    """Newton identities for the integer matrix Q = scale * P."""
    q = len(succ)
    scale = 1
    for row in succ:
        scale = scale * len(row) // gcd(scale, len(row))
    weights = [scale // len(row) for row in succ]
    power = [[int(i == j) for j in range(q)] for i in range(q)]
    traces, coeffs = [0], [1]
    for k in range(1, q + 1):
        power = [[w * sum(col) for col in zip(*(power[j] for j in row))]
                 for row, w in zip(succ, weights)]
        traces.append(sum(power[i][i] for i in range(q)))
        num = -sum(coeffs[k - j] * traces[j] for j in range(1, k + 1))
        c, rem = divmod(num, k)
        require(rem == 0, "nonintegral characteristic polynomial")
        coeffs.append(c)
    # Horner evaluation of chi(scale+x) through degree two.
    a = b = c = 0
    for h in coeffs:
        a, b, c = a * scale + h, b * scale + a, c * scale + b
    require(a == 0 and b != 0, "stationary eigenvalue must be simple")
    return F(scale * c, b)


def hitting(adj):
    """Build the first-step equations directly, without the spectral code."""
    arcs = [(u, v) for v, row in enumerate(adj) for u in sorted(row)]
    q = len(arcs)
    totals = [F(0)] * q
    for target in range(q):
        # Row for target sets h_target=0. All other rows have
        # (d(v)-1) * h_uv - sum_{w != u} h_vw = d(v)-1.
        rows = []
        for i, (u, v) in enumerate(arcs):
            d = len(adj[v]) - 1
            row = [0] * (q + 1)
            if i == target:
                row[i] = 1
            else:
                row[i] = row[q] = d
                for j, (x, y) in enumerate(arcs):
                    if x == v and y != u:
                        row[j] -= 1
            rows.append(row)
        # Integer elimination followed by rational back substitution.
        for j in range(q):
            pivot = next((i for i in range(j, q) if rows[i][j]), None)
            require(pivot is not None, "singular first-step system")
            rows[pivot], rows[j] = rows[j], rows[pivot]
            for i in range(j + 1, q):
                a, b = rows[j][j], rows[i][j]
                if b:
                    g = gcd(a, b)
                    rows[i] = [(a // g) * x - (b // g) * y
                               for x, y in zip(rows[i], rows[j])]
        h = [F(0)] * q
        for i in reversed(range(q)):
            row = rows[i]
            h[i] = (F(row[-1]) - sum(row[j] * h[j] for j in range(i+1, q))) / row[i]
            require(h[i] == 0 if i == target else h[i] >= 1, "hitting convention")
            totals[i] += h[i]
    require(len(set(totals)) == 1, "start dependence")
    return totals[0] / q


def score(n, r, edges, cross=False):
    adj = validate(n, r, edges)
    k = spectral(transitions(adj))
    if cross:
        require(k == hitting(adj), "spectral and hitting values disagree")
    q = 2 * len(edges)
    require(F(q-1, 2) <= k <= min(18 * n * len(edges),
                                   (q-1) * (2*r-1)**(6*r-6)), "bound violation")
    return k


def canonical(adj):
    """Minimize the edge list within invariant degree/neighborhood groups."""
    groups = {}
    for i, row in enumerate(adj):
        key = len(row), tuple(sorted(len(adj[v]) for v in row))
        groups.setdefault(key, []).append(i)
    edges = [(u, v) for u, row in enumerate(adj) for v in row if u < v]
    best = None
    for blocks in product(*(permutations(groups[k]) for k in sorted(groups))):
        label = {v: i for i, v in enumerate(v for group in blocks for v in group)}
        rep = tuple(sorted((min(label[u], label[v]), max(label[u], label[v]))
                           for u, v in edges))
        if best is None or rep < best:
            best = rep
    return best


def orbit_size(n, edges):
    """Independent count of distinct labelings, without degree pruning."""
    pairs = set(edges)
    aut = sum(all((min(p[a], p[b]), max(p[a], p[b])) in pairs for a, b in edges)
              for p in permutations(range(n)))
    size, rem = divmod(factorial(n), aut)
    require(rem == 0, "orbit size")
    return size


def cycle(a, size):
    return [(a+i, a+(i+1) % size) for i in range(size)]


def bicyclic(n):
    # Theorem 5.7 and equation (5.7) of arXiv:2612.12817v1.
    if n == 4:
        return F(301, 30), list(combinations(range(4), 2))[:-1]
    if n == 5:
        return F(49, 4), cycle(0, 3) + cycle(2, 3)
    a = n // 2
    return (F(11*n*n + 14*n + 2 - n % 2, 4*(n+1)),
            cycle(0, a) + cycle(a, n-a) + [(0, a)])


def census(n, r):
    classes = Counter()
    for edges in combinations(combinations(range(n), 2), n + r - 1):
        try:
            adj = validate(n, r, edges)
        except Reject:
            continue
        classes[canonical(adj)] += 1
    for rep, count in classes.items():
        require(orbit_size(n, rep) == count, "class size disagrees with orbit")
    scores = {e: score(n, r, e, cross=True) for e in classes}
    best = max(scores.values())
    winners = [e for e in scores if scores[e] == best]
    if r == 2:
        expected, graph = bicyclic(n)
        require(best == expected and winners == [canonical(validate(n, r, graph))],
                "bicyclic baseline or equality graph")
    print(f"n={n} r={r} labeled={sum(classes.values())} classes={len(classes)} "
          f"max={best} winning_classes={len(winners)}")
    if r == 3:
        prior = {4: (1, 1, F(133, 12)), 5: (100, 3, F(2741, 210)),
                 6: (2805, 11, F(769, 48)), 7: (59955, 31, F(302, 15))}
        require((sum(classes.values()), len(classes), best) == prior[n]
                and len(winners) == 1, "rank-three regression")
        for e in sorted(winners):
            raw = json.dumps(dict(n=n, r=r, edges=e, K=[best.numerator, best.denominator]),
                             separators=(",", ":"))
            require(check(raw) == best, "witness round trip")
            print("  witness", raw)


def unique_keys(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise Reject("duplicate key")
    return obj


def check(raw):
    obj = json.loads(raw, object_pairs_hook=unique_keys)
    if type(obj) is not dict or set(obj) != {"n", "r", "edges", "K"}:
        raise Reject("fields")
    edges, k = obj["edges"], obj["K"]
    if type(edges) is not list or any(type(e) is not list or len(e) != 2 for e in edges):
        raise Reject("edge format")
    if len(edges) > 100:
        raise Reject("finite demo limit of 100 edges")
    if (type(k) is not list or len(k) != 2 or any(type(v) is not int for v in k)
            or k[1] <= 0 or gcd(*k) != 1):
        raise Reject("rational format")
    actual = score(obj["n"], obj["r"], edges)
    if actual != F(*k):
        raise Reject("incorrect K")
    return actual


def controls():
    base = dict(n=4, r=2, edges=bicyclic(4)[1], K=[301, 30])
    require(check(json.dumps(base)) == F(301, 30), "valid example rejected")
    bad = [
        ("shifted baseline", dict(K=[331, 30]), "incorrect K"),
        ("vertex score on K4", dict(r=3, edges=list(combinations(range(4), 2)),
                                    K=[7, 4]), "incorrect K"),
        ("unreduced", dict(K=[602, 60]), "rational format"),
        ("zero denominator", dict(K=[301, 0]), "rational format"),
        ("decimal", dict(K=10.033), "rational format"),
        ("unknown key", dict(note="test"), "fields"),
        ("rank mismatch", dict(r=3), "wrong edge count"),
        ("cycle", dict(r=1, edges=cycle(0, 4)), "bad order or rank"),
        ("reversed duplicate", dict(edges=base["edges"][:-1]+[(1, 0)]), "repeated edge"),
        ("loop", dict(edges=base["edges"][:-1]+[(0, 0)]), "loop"),
        ("bad endpoint", dict(edges=base["edges"][:-1]+[(0, 4)]), "bad endpoint"),
        ("Boolean", dict(edges=base["edges"][:-1]+[(False, 3)]), "bad endpoint"),
        ("malformed pair", dict(edges=[[0]]), "edge format"),
        ("leaf", dict(n=5, edges=base["edges"]+[(0, 4)]), "small degree"),
        ("two components", dict(n=7, edges=base["edges"]+cycle(4, 3)), "disconnected"),
        ("duplicate key", '{"n":4,"n":4}', "duplicate key"),
    ]
    for name, change, reason in bad:
        raw = change if isinstance(change, str) else json.dumps({**base, **change})
        try:
            check(raw)
        except Reject as exc:
            require(str(exc) == reason, f"{name} failed for the wrong reason")
            print(f"REJECT {name} ({exc})")
        else:
            raise RuntimeError(f"negative control accepted: {name}")
    print(f"PASS valid baseline and {len(bad)} negative controls")


def main():
    if sys.argv[1:] == ["--check"]:
        try:
            value = check(sys.stdin.read())
        except (ValueError, RecursionError) as exc:
            print(f"REJECT {exc}")
            return 1
        print(f"PASS finite score K={value} (optimality unchecked)")
        return 0
    if sys.argv[1:]:
        print("usage: python3 verify_all.py [--check]")
        return 2
    print("Exact directed-edge census, spectral score checked by first hitting times")
    for n in range(4, 7):
        for r in range(2, (n-1)*(n-2)//2 + 1):
            census(n, r)
    census(7, 3)
    for n in (7, 8, 9, 10, 15, 16):
        k, graph = bicyclic(n)
        require(score(n, 2, graph, cross=True) == k, "balanced barbell")
        print(f"PASS r=2 barbell n={n} K={k}")
    controls()
    print("PASS finite checks only. No general extremum certified.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
