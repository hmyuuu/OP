#!/usr/bin/env python3
"""Exact finite tests for directed-edge nonbacktracking Kemeny constants.

No arguments runs the regression suite. With --check, read one JSON example
from stdin. A valid finite score says nothing about optimality in general.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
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


def hub(lengths):
    """Join one new vertex (0) by a single edge to each disjoint cycle."""
    edges = []
    start = 1
    for length in lengths:
        require(length >= 3, "cycle too short")
        edges.extend(cycle(start, length))
        edges.append((0, start))
        start += length
    return edges


def hub_mean(lengths):
    """First-step calculation in sources.md, for at least three arms."""
    r = len(lengths)
    require(r >= 3 and min(lengths) >= 3, "invalid hub")
    durations = [2 * (a + 1) for a in lengths]
    q = sum(durations)
    squares = sum(d*d for d in durations)
    return ((2 - F(1, r))*q*q + (F(1, 2) - 2*r)*q - r
            - (F(3, 4) - F(1, r))*squares) / q


def tricyclic(n):
    """The Omega Institute, trureturing, 'Evidence' (snapshot bdb9e9b)."""
    require(n >= 4, "rank three requires at least four vertices")
    if n == 4:
        return F(133, 12), list(combinations(range(4), 2))
    if n == 5:
        return F(2741, 210), cycle(0, 3) + cycle(2, 3) + [(0, 3)]
    if n == 6:
        return F(769, 48), cycle(0, 3) + cycle(3, 3) + [(0, 3), (0, 4)]
    if n in (7, 8):
        a = n - 4
        diamond = list(combinations(range(a, n), 2))[:-1]  # omit (a+2,a+3)
        return (F(302, 15) if n == 7 else F(1151, 50),
                cycle(0, a) + diamond + [(0, a)])  # a has degree 3 before joining
    if n == 9:
        return (F(611, 22), cycle(0, 3) + cycle(3, 3) + cycle(6, 3)
                + [(0, 3), (0, 6)])
    m = n + 2
    a, rem = divmod(n - 1, 3)
    epsilon = int(rem != 0)
    value = F(55*m*m - 99*m - 27 - 10*epsilon, 18*m)
    lengths = [a] * (3-rem) + [a+1] * rem
    require(hub_mean(lengths) == value, "rank-three residue formula")
    return value, hub(lengths)


def rank_four_small(n):
    """Reference graphs for three finite censuses, no all-order claim."""
    if n == 5:
        return F(14089, 960), [e for e in combinations(range(5), 2)
                               if e not in ((0, 1), (0, 2))]
    require(n in (6, 7), "unlisted rank-four census")
    edges = cycle(0, 3) + list(combinations(range(n-4, n), 2))
    if n == 6:
        return F(1337, 78), edges
    return F(835, 38), edges + [(2, 3)]


def strand_key(size, strands):
    """Canonical multiset of (unordered endpoints, length) on branch vertices."""
    return min(tuple(sorted((min(p[u], p[v]), max(p[u], p[v]), length)
                            for u, v, length in strands))
               for p in permutations(range(size)))


def cores():
    """All rank-three cores, including loops and repeated edge occurrences."""
    result = set()
    for size in range(1, 5):
        pairs = combinations_with_replacement(range(size), 2)
        for edges in combinations_with_replacement(pairs, size + 2):
            degree = Counter(v for e in edges for v in e)
            if any(degree[i] < 3 for i in range(size)):
                continue
            reached = {0}
            for _ in range(size - 1):
                for u, v in edges:
                    if u in reached or v in reached:
                        reached.update((u, v))
            if len(reached) == size:
                key = strand_key(size, [(u, v, 1) for u, v in edges])
                result.add(tuple((u, v) for u, v, _ in key))
    require(len(result) == 15, "rank-three core count")
    return sorted(result)


def subdivisions(n, core_list):
    """Positive length compositions of m, modulo core and strand permutations."""
    m = n + 2
    keys = set()
    for core in core_list:
        size = len(core) - 2
        for cuts in combinations(range(1, m), len(core)-1):
            lengths = [b-a for a, b in zip((0,) + cuts, cuts + (m,))]
            # Occurrences of an endpoint pair are consecutive. Sort their
            # lengths and forbid a second length-one edge in the same bundle.
            if any((u == v and lengths[i] < 3) or
                   (i and core[i-1] == (u, v) and lengths[i] < max(2, lengths[i-1]))
                   for i, (u, v) in enumerate(core)):
                continue
            keys.add(strand_key(size, [(u, v, length)
                                      for (u, v), length in zip(core, lengths)]))
    return sorted(keys)


def expand(key):
    fresh = len(key) - 2  # rank-three core has two more edges than vertices
    edges = []
    for u, v, length in key:
        path = [u] + list(range(fresh, fresh+length-1)) + [v]
        edges.extend(zip(path, path[1:]))
        fresh += length - 1
    return edges


def suppress(adj):
    """Recover the weighted core independently by following degree-two paths."""
    branch = [v for v, row in enumerate(adj) if len(row) != 2]
    label = {v: i for i, v in enumerate(branch)}
    used = set()
    strands = []
    for start in branch:
        for first in sorted(adj[start]):
            if (start, first) in used:
                continue
            u, v, length = start, first, 0
            while True:
                require((u, v) not in used, "overlapping strands")
                used.update(((u, v), (v, u)))
                length += 1
                if v in label:
                    break
                u, v = v, next(iter(adj[v] - {u}))
            strands.append((label[start], label[v], length))
    require(len(used) == sum(map(len, adj)), "unvisited strand")
    return strand_key(len(branch), strands)


def witness(n, r, edges, k):
    raw = json.dumps(dict(n=n, r=r, edges=edges, K=[k.numerator, k.denominator]),
                     separators=(",", ":"))
    require(check(raw) == k, "witness round trip")
    print("  witness", raw)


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
    winners = {e for e in scores if scores[e] == best}
    if r in (2, 3, 4):
        expected, graph = {2: bicyclic, 3: tricyclic, 4: rank_four_small}[r](n)
        require(best == expected and winners == {canonical(validate(n, r, graph))},
                f"census value or equality class at n={n} r={r}")
    print(f"n={n} r={r} labeled={sum(classes.values())} classes={len(classes)} "
          f"max={best} winning_classes={len(winners)}")
    if r == 3:
        prior = {4: (1, 1, F(133, 12)), 5: (100, 3, F(2741, 210)),
                 6: (2805, 11, F(769, 48)), 7: (59955, 31, F(302, 15))}
        require((sum(classes.values()), len(classes), best) == prior[n]
                and len(winners) == 1, "rank-three regression")
    if r >= 4:
        for e in sorted(winners):
            witness(n, r, e, best)
    return scores


def rank_three_suite(labeled):
    core_list = cores()
    print(f"Rank-three subdivision census, cores={len(core_list)}")
    for n in range(4, 13):
        expected, graph = tricyclic(n)
        target = suppress(validate(n, 3, graph))
        scores = {}
        for key in subdivisions(n, core_list):
            edges = expand(key)
            adj = validate(n, 3, edges)
            require(suppress(adj) == key, "subdivision round trip")
            scores[key] = score(n, 3, edges)
        if n in labeled:
            independent = {suppress(validate(n, 3, e)): k for e, k in labeled[n].items()}
            require(len(independent) == len(labeled[n]) and independent == scores,
                    "labeled and subdivision censuses disagree")
        best = max(scores.values())
        winners = {key for key, k in scores.items() if k == best}
        require(best == expected and winners == {target},
                f"rank-three maximum or equality classification at n={n}")
        require(score(n, 3, graph, cross=True) == best, "rank-three attainment")
        print(f"PASS n={n} r=3 classes={len(scores)} max={best} winning_classes=1")
        witness(n, 3, graph, best)
    for n in (13, 14, 15, 19):
        expected, graph = tricyclic(n)
        require(score(n, 3, graph, cross=True) == expected, "rank-three hub score")
        print(f"PASS n={n} r=3 hub K={expected} (attainment only)")


def higher_rank_witnesses():
    for lengths, expected in [((3, 3, 3, 3), F(355, 8)),
                              ((3, 3, 3, 4), F(809, 17)),
                              ((3, 3, 3, 3, 3), F(2319, 40))]:
        n, r = 1 + sum(lengths), len(lengths)
        graph = hub(lengths)
        require(hub_mean(lengths) == expected, "higher-rank hub formula")
        require(score(n, r, graph, cross=True) == expected, "higher-rank hub score")
        print(f"PASS n={n} r={r} hub K={expected} (lower bound only)")
        witness(n, r, graph, expected)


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
    other_five = [e for e in combinations(range(5), 2) if e not in ((0, 1), (2, 3))]
    bad = [
        ("shifted baseline", dict(K=[331, 30]), "incorrect K"),
        ("vertex score on K4", dict(r=3, edges=list(combinations(range(4), 2)),
                                    K=[7, 4]), "incorrect K"),
        ("bridge at degree two", dict(n=7, r=3, edges=tricyclic(7)[1][:-1]+[(0, 5)],
                                      K=[302, 15]), "incorrect K"),
        ("separate bridge endpoints", dict(n=9, r=3, edges=tricyclic(9)[1][:-1]+[(1, 6)],
                                           K=[611, 22]), "incorrect K"),
        ("missing residue correction", dict(n=11, r=3, edges=tricyclic(11)[1],
                                            K=[7981, 234]), "incorrect K"),
        ("unbalanced cycles", dict(n=12, r=3, edges=hub([3, 3, 5]),
                                    K=[3119, 84]), "incorrect K"),
        ("other rank-four class", dict(n=5, r=4, edges=other_five,
                                        K=[14089, 960]), "incorrect K"),
        ("shifted rank-four hub", dict(n=13, r=4, edges=hub([3]*4),
                                       K=[363, 8]), "incorrect K"),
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
    if sys.flags.optimize:
        print("REJECT optimized Python (-O or -OO)", file=sys.stderr)
        return 2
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
    labeled = {}
    for n in range(4, 7):
        for r in range(2, (n-1)*(n-2)//2 + 1):
            scores = census(n, r)
            if r == 3:
                labeled[n] = scores
    labeled[7] = census(7, 3)
    census(7, 4)
    rank_three_suite(labeled)
    higher_rank_witnesses()
    for n in (7, 8, 9, 10, 15, 16):
        k, graph = bicyclic(n)
        require(score(n, 2, graph, cross=True) == k, "balanced barbell")
        print(f"PASS r=2 barbell n={n} K={k}")
    controls()
    print("PASS finite checks only. No general extremum certified.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
