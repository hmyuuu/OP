#!/usr/bin/env python3
"""Offline exact checks for Shapiro, https://arxiv.org/pdf/2610.14373v1.

The default run includes the full n <= 9 check. No graph file, floating point
eigenvalues, scientific packages or network access are used.
"""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

import json
from itertools import combinations, permutations
from math import comb, factorial
import sys


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def simple(n, edges):
    """External labels 1..n; accept either order, reject repeated pairs."""
    check(type(n) is int and n >= 1, "invalid order")
    check(type(edges) is list, "expected edge list")
    seen = set()
    for pair in edges:
        check(type(pair) is list and len(pair) == 2, "invalid edge shape")
        a, b = pair
        check(type(a) is int and type(b) is int, "non-integer endpoint")
        check(1 <= a <= n and 1 <= b <= n, "endpoint out of range")
        check(a != b, "loop")
        edge = (min(a, b) - 1, max(a, b) - 1)
        check(edge not in seen, "repeated edge")
        seen.add(edge)
    return tuple(sorted(seen))


def graph_pair(raw):
    def unique(pairs):
        check(len(pairs) == len(dict(pairs)), "duplicate JSON key")
        return dict(pairs)
    data = json.loads(raw, object_pairs_hook=unique)
    check(type(data) is dict and set(data) == {"n", "G", "H"}, "expected n,G,H")
    n = data["n"]
    return n, simple(n, data["G"]), simple(n, data["H"])


def graph_stats(n, edges):
    adj = [set() for _ in range(n)]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    triangles = sum(len(adj[i] & adj[j]) for i, j in edges) // 3
    wedges = sum(comb(len(row), 2) for row in adj)
    return triangles, wedges


def moments(n, edges, order):
    """W_2j = tr(A^(2j))/n! = sum_sigma (# words of length j at sigma)^2.

    Store a permutation as n fixed-width fields. Swapping field positions
    multiplies on the right. Inversion relates this to left multiplication.
    """
    bits = max(1, (n - 1).bit_length())
    mask = (1 << bits) - 1
    identity = sum(i << (bits * i) for i in range(n))
    steps = [(i * bits, j * bits) for i, j in edges]
    counts = {identity: 1}
    out = []
    for _ in range(order):
        nxt = {}
        for p, count in counts.items():
            for a, b in steps:
                diff = ((p >> a) ^ (p >> b)) & mask
                q = p ^ (diff << a) ^ (diff << b)
                nxt[q] = nxt.get(q, 0) + count
        counts = nxt
        out.append(sum(x * x for x in counts.values()))
    return tuple(out)


def fourth(m, triangles, wedges):
    return m + 6 * comb(m, 2) - 2 * wedges + 12 * triangles


def screen(n, g, h):
    """Only reject or defer. Equal low moments can never trigger acceptance."""
    check(graph_stats(n, g)[0] != graph_stats(n, h)[0], "same triangle count")
    for j, (a, b) in enumerate(zip(moments(n, g, 5), moments(n, h, 5)), 1):
        check(a == b, f"different W{2*j}")
    return "UNRESOLVED: full characteristic-polynomial proof required"


def negative(label, expected, operation):
    try:
        operation()
    except ValueError as exc:
        check(str(exc) == expected, f"{label}: unexpected error {exc}")
        print(f"  rejected {label} ({exc})")
        return
    raise RuntimeError(f"negative control accepted: {label}")


def baseline():
    print("Proposition 7(c) | normalized even traces W2..W10")
    def pairs(s):
        return [[int(x), int(y)] for x, y in s.split()]
    raw = dict(n=9, G=pairs("16 17 19 26 28 29 37 38 39 48 49 59 69 79"),
               H=pairs("15 17 26 27 28 36 38 39 48 49 59 67 69 79"))
    n, g, h = graph_pair(json.dumps(raw))
    prefix = (14, 528, 30010, 2176660)
    for name, edges, t, w, last in (("G5", g, 4, 40, 186799374),
                                    ("G6", h, 3, 34, 187065334)):
        counts = moments(n, edges, 5)
        check(graph_stats(n, edges) == (t, w), "triangles or wedges")
        check(counts == prefix + (last,), "trace mismatch")
        check(counts[1] == fourth(len(edges), t, w), "fourth-moment formula")
        print(f"  {name}: triangles={t}, wedges={w}, W={counts}")
    print("Negative controls")
    negative("low-moment collision as full answer", "different W10",
             lambda: screen(n, g, h))
    negative("same graph twice", "same triangle count", lambda: screen(n, g, g))
    negative("raw trace substituted for W4", "normalization",
             lambda: check(factorial(n) * prefix[1] == moments(n, g, 2)[1],
                           "normalization"))
    negative("omit the triangle term", "wrong W4",
             lambda: check(fourth(14, 0, 40) == prefix[1], "wrong W4"))
    for label, error, change in (
        ("loop", "loop", {"G": [[1, 1]]}),
        ("reverse duplicate", "repeated edge", {"G": [[1, 2], [2, 1]]}),
        ("out-of-range label", "endpoint out of range", {"H": [[1, 10]]}),
        ("boolean", "non-integer endpoint", {"G": [[True, 2]]}),
        ("float", "non-integer endpoint", {"H": [[2.0, 3]]}),
        ("weighted edge", "invalid edge shape", {"G": [[1, 2, 1]]}),
        ("nonpositive order", "invalid order", {"n": 0}),
        ("extra field", "expected n,G,H", {"claim": True}),
    ):
        negative(label, error, lambda: graph_pair(json.dumps(dict(raw, **change))))
    negative("repeated JSON key", "duplicate JSON key",
             lambda: graph_pair('{"n":2,"n":3,"G":[],"H":[]}'))
    # If Q triples induce exactly two edges then P=3T+Q. Every edge
    # on nine vertices belongs to seven triples, as does each nonedge.
    bound = sum(1 + 7*m + min(7*m // 2, 7*(36-m)) for m in range(37))
    check(bound == 6205, "pair-prefix cap")
    negative("printed n=9 count of (W2,W4) classes", "7308 exceeds 6205",
             lambda: check(TABLE[9][1] <= bound, "7308 exceeds 6205"))


# The rest verifies the low-order moment separation in Theorem 9.
# Encode the edge {i,j}, i<j, in bit binom(j,2)+i. Adding a final
# vertex appends an n-bit neighbourhood to an n-vertex encoding.
def pairs_of(n):
    return [(i, j) for j in range(n) for i in range(j)]


def edges_of(n, code):
    return tuple(e for k, e in enumerate(pairs_of(n)) if (code >> k) & 1)


def cumulants(values):
    """Even derivatives of log(1 + sum W_2j t^2j/(2j)!), odd traces zero."""
    out = []
    for j, v in enumerate(values, 1):
        out.append(v - sum(comb(2*j-1, 2*i-1) * out[i-1] * values[j-i-1]
                           for i in range(1, j)))
    return tuple(out)


def lookup(vertices, weights):
    """Map every induced labelled edge pattern on vertices to its weight."""
    bits = [1 << (comb(j, 2) + i) for j in vertices for i in vertices if i < j]
    encodings = [0]
    for b in bits:
        encodings += [x | b for x in encodings]
    return sum(bits), dict(zip(encodings, weights[len(vertices)]))


def local_weights():
    """Vertex-subset inclusion-exclusion on all labelled graphs of order <= 5.

    The log series is additive for disjoint unions, so its monomials have
    connected support. A returning word supported on a connected set of s
    vertices needs at least s-1 cycle merges and as many splits. The same
    bound holds for products of returning words with connected union, by
    concatenation. Hence through order 8 the weight vanishes above s=5.
    """
    weights = {}
    for n in range(2, 6):
        smaller = [lookup(S, weights) for k in range(2, n)
                   for S in combinations(range(n), k)]
        weights[n] = []
        for code in range(1 << comb(n, 2)):
            edges = edges_of(n, code)
            traces = moments(n, edges, 4)
            check(traces[1] == fourth(len(edges), *graph_stats(n, edges)),
                  "fourth trace on small graph")
            total = list(cumulants(traces))
            for mask, table in smaller:
                for i, v in enumerate(table[code & mask]):
                    total[i] -= v
            weights[n].append(tuple(total))
    return weights


def extensions(n, weights):
    return [lookup(S + (n - 1,), weights) for k in range(1, min(n, 5))
            for S in combinations(range(n - 1), k)]


def add_vertex(code, parent, tables):
    a, b, c, d = parent
    for mask, table in tables:
        w, x, y, z = table[code & mask]
        a += w
        b += x
        c += y
        d += z
    return a, b, c, d


def unlabeled_count(n):
    """Burnside average. A fixed graph is any union of edge orbits."""
    total = 0
    edges = pairs_of(n)
    for p in permutations(range(n)):
        unseen = set(edges)
        orbits = 0
        while unseen:
            i, j = unseen.pop()
            orbits += 1
            while True:
                i, j = p[i], p[j]
                if i > j:
                    i, j = j, i
                if (i, j) not in unseen:
                    break
                unseen.remove((i, j))
        total += 1 << orbits
    count, remainder = divmod(total, factorial(n))
    check(not remainder, "Burnside integrality")
    return count


def candidates(n, parent):
    """Append a minimum-degree vertex. Any graph permits such a deletion."""
    old = n - 1
    degrees = [0] * old
    for i, j in edges_of(old, parent):
        degrees[i] += 1
        degrees[j] += 1
    low = min(degrees)
    mandatory = sum(1 << i for i, d in enumerate(degrees) if d == low)
    shift = comb(old, 2)
    for neighbors in range(1 << old):
        d = neighbors.bit_count()
        if d <= low or (d == low + 1 and neighbors & mandatory == mandatory):
            yield parent | (neighbors << shift)


def hint(n, code):
    """Cheap deduplication only. Burnside equality guards against any loss."""
    rows = [0] * n
    for i, j in edges_of(n, code):
        rows[i] |= 1 << j
        rows[j] |= 1 << i
    neighbors = [[j for j in range(n) if row >> j & 1] for row in rows]
    labels = []
    for i, row in enumerate(rows):
        paths2 = [(row & r).bit_count() for r in rows]
        # Sorted neighbor degree and numbers of two- and three-step walks.
        entries = sorted((len(neighbors[j]), paths2[j],
                          sum(paths2[t] for t in neighbors[j]))
                         for j in neighbors[i])
        labels.append(bytes(x for entry in entries for x in entry))
    return tuple(sorted(labels))


# Distinct prefix counts from Table 1. Empty cells there are filled by
# monotonicity once all classes have separated.
TABLE = {5: (11, 32, 34, 34, 34), 6: (16, 111, 156, 156, 156),
         7: (22, 341, 1022, 1044, 1044), 8: (29, 856, 10118, 12341, 12346),
         9: (37, 7308, 234228, 274642, 274668)}


def census():
    weights = local_weights()
    print("Corollary 4 | W4 verified on every labelled graph of order 2..5")
    print("Theorem 9 | distinct even-trace prefixes through 2,4,6,8,10")
    parents = {0: (0, 0, 0, 0)}
    print("  n=1: (1, 1, 1, 1, 1), Burnside=1")
    for n in range(2, 10):
        tables = extensions(n, weights)
        first, duplicates, signatures = {}, {}, {}
        for parent, key in parents.items():
            for code in candidates(n, parent):
                k = add_vertex(code, key, tables)
                if k not in first:
                    first[k] = code
                    continue
                if k not in signatures:
                    signatures[k] = {hint(n, first[k])}
                sig = hint(n, code)
                if sig not in signatures[k]:
                    signatures[k].add(sig)
                    duplicates.setdefault(k, []).append(code)
        del signatures
        parents = {code: k for k, code in first.items()}
        # Only possible prefix collisions require W10. Check the fast
        # cumulant computation independently here using whole-graph words.
        for k, others in duplicates.items():
            seen = set()
            for code in [first[k]] + others:
                w = moments(n, edges_of(n, code), 5)
                check(cumulants(w[:4]) == k, "local vs direct traces")
                check(w[4] not in seen, "unexpected W10 collision")
                parents[code] = k
                seen.add(w[4])
        # The prefix transforms are triangular with unit diagonal.
        # Thus we have len(parents) provably distinct spectra. If this is
        # already the number of isomorphism types, no type was missed.
        count = unlabeled_count(n)
        counts = tuple(len({k[:r] for k in first}) for r in range(1, 4))
        counts += (len(first), len(parents))
        print(f"  n={n}: {counts}, Burnside={count}", flush=True)
        check(len(parents) == count, f"incomplete separation at n={n}")
        if n in TABLE and n < 9:
            check(counts == TABLE[n], f"Table 1 disagreement at n={n}")
        if n == 9:
            check(counts == (37, 1838, 101654, 274295, 274668),
                  "changed exact census")
            check(counts[4] == TABLE[9][4], "Theorem 9 separation")
            print(f"  Table 1 n=9 as printed: {TABLE[9]}")
            print("  DISCREPANCY: columns r=2,3,4. Separation at r=5 confirmed.")
            sizes = [1 + len(d) for d in duplicates.values()]
            print(f"  W2..W8 non-singleton classes={len(sizes)}, "
                  f"graphs directly checked={sum(sizes)}")
            for code, k in parents.items():
                e = edges_of(n, code)
                t, p = graph_stats(n, e)
                check(k[0] == len(e) and k[1] + 3*k[0]**2 == fourth(len(e), t, p),
                      "independent W2,W4 cross-check")
            print("  W2,W4 independently checked by edge/wedge/triangle counts.")


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--quick"]), "expected no arguments or --quick")
    baseline()
    if sys.argv[1:]:
        print("PASS | examples and controls only. Census skipped.")
    else:
        census()
        print("PASS | finite checks through n=9 only. General question unresolved.")
