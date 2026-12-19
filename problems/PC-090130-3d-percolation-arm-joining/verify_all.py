#!/usr/bin/env python3
"""Exact, finite checks for the PC-90130 partial proof. No simulation."""
import os
import sys
from fractions import Fraction as Q
from itertools import combinations, product
from collections import defaultdict
from math import prod

if not __debug__:
    raise SystemExit("Refusing optimized Python. Use python3 verify_all.py")
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"


def check(value, message):
    if not value:
        raise ArithmeticError(message)


def negative(name, test):
    try:
        test()
    except ArithmeticError:
        print("Negative control rejected:", name)
    else:
        raise ArithmeticError("False statement accepted: " + name)


def adjacency(size, edges, state):
    neighbors = [[] for _ in range(size)]
    for index, (u, v) in enumerate(edges):
        if state & (1 << index):
            neighbors[u].append((v, 1 << index))
            neighbors[v].append((u, 1 << index))
    return neighbors


def component(graph, seeds, forbidden=0):
    seen = seeds & ~forbidden
    todo = seen
    while todo:
        b = todo & -todo
        todo ^= b
        for nxt, _ in graph[b.bit_length() - 1]:
            bit = 1 << nxt
            if bit & (seen | forbidden) == 0:
                seen |= bit
                todo |= bit
    return seen


def path_distribution(graph, ends, path=(0,), visited=1):
    """Law of the random path on a configuration known to reach ends."""
    u = path[-1]
    if (1 << u) & ends:
        yield path, Q(1)
        return
    options = [v for v, _ in graph[u]
               if component(graph, 1 << v, visited) & ends]
    check(1 <= len(options) <= 2, "path choices in degree-three graph")
    for v in options:
        for route, weight in path_distribution(graph, ends, path+(v,),
                                               visited | (1 << v)):
            yield route, weight / len(options)


def disjoint_masses(hist):
    """For every target mask, sum histogram entries disjoint from that mask."""
    result = list(hist)
    b = 1
    while b < len(result):
        for mask in range(len(result)):
            if mask & b:
                result[mask] += result[mask ^ b]
        b *= 2
    return result[::-1]


def parity_routes(size, edges, ends):
    """Enumerate all subsets satisfying the appendix parity conditions."""
    valid = {}
    for mask in range(1 << len(edges)):
        graph = adjacency(size, edges, mask)
        odd = sum(1 << v for v in range(size) if len(graph[v]) % 2)
        if odd & ~ends != 1:
            continue
        path = [0]
        while not (1 << path[-1]) & ends:
            options = [w for w, _ in graph[path[-1]] if w not in path]
            check(len(options) == 1, "unique parity path")
            path.extend(options)
        valid[mask] = tuple(path)
    return valid


def compare_laws(valid, state, graph, ends):
    counts = defaultdict(int)
    for subset, path in valid.items():
        if subset & ~state == 0:
            counts[path] += 1
    total = sum(counts.values())
    law = {path: Q(count,total) for path,count in counts.items()}
    check(law == dict(path_distribution(graph, ends)), "parity vs local sampling")
    for path, prob in law.items():
        removed = {frozenset(pair) for pair in zip(path, path[1:])}
        off = [[(v, bit) for v, bit in nbrs if frozenset((u,v)) not in removed]
               for u, nbrs in enumerate(graph)]
        clusters = {component(off, 1 << u) for u in path[:-1]}
        b = sum(not (c & ends) for c in clusters)
        check(prob == Q(2**b, 2**(len(path)-1)), "parity tilt exponent")
    return law


def check_comparison():
    # Leaf root 0, leaf targets 6 and 7, cycles, branch at 8, extra leaf 9.
    edges = [(0,1), (1,2), (1,3), (2,4), (2,5), (3,4), (3,5),
             (4,8), (5,7), (8,6), (8,9)]
    n, ends = 10, (1 << 6) | (1 << 7)
    valid = parity_routes(n, edges, ends)
    connected = 0
    numerators = [1,2,3,4,2,3,1,4,3,2,4]
    graphs = []
    conditional = defaultdict(lambda: [0] * (1 << n))
    success = 0
    for state in range(1 << len(edges)):
        graph = adjacency(n, edges, state)
        weight = prod(v if state >> i & 1 else 5-v
                      for i, v in enumerate(numerators))
        graphs.append((graph, weight))
        cluster = component(graph, 1)
        if cluster & ends:
            success += weight
            connected += 1
            for path, prob in compare_laws(valid, state, graph, ends).items():
                conditional[path][cluster] += prob * weight
    total = 5 ** len(edges)
    check(sum(w for _, w in graphs) == total, "state normalization")
    check(sum(map(sum, conditional.values())) == success, "path normalization")
    tests = 0
    for path, hist in conditional.items():
        mass = sum(hist)
        seeds = sum(1 << u for u in path)
        unconditional = [0] * (1 << n)
        for graph, weight in graphs:
            unconditional[component(graph, seeds)] += weight
        for a, b in zip(disjoint_masses(hist), disjoint_masses(unconditional)):
            check(a**3 * total <= b * mass**3, "per-path miss inequality")
            tests += 1
    check(len(conditional) == 8, "all routes represented")
    print("Parity sampling, local choices and tilt agree in all",
          connected, "successful states")
    print("Path comparison:", len(graphs), "states,", len(conditional),
          "routes,", tests, "route/target inequalities")

    # Four-cycle, opposite target 3, A={1,2}. Compare misses with exponent 1.
    cycle = [(0,1), (0,2), (1,3), (2,3)]
    counts = [0,0,0]
    for state in range(16):
        graph = adjacency(4, cycle, state)
        cluster = component(graph, 1)
        counts[0] += bool(cluster & 6)
        counts[1] += bool(cluster & 6) and not cluster & 8
        counts[2] += not component(graph, 3) & 8
    given, fixed = Q(counts[1], counts[0]), Q(counts[2], 16)
    check((given, fixed) == (Q(5,12), Q(3,8)), "cycle calibration")
    negative("exponent 1 in (4) on C4 (5/12 > 3/8)",
             lambda: check(given <= fixed, "cycle"))


def minimal_paths(graph, start, targets):
    """All simple first-hit witnesses, encoded as sets of edge bits."""
    def visit(v, seen, used):
        if 1 << v & targets:
            yield used
            return
        for w, edge in graph[v]:
            if not (1 << w) & seen:
                yield from visit(w, seen | (1 << w), used | edge)
    return sorted(set(visit(start, 1 << start, 0)))


def check_witnesses():
    # Width-two ladder. End plane and a singleton target give different trees.
    edges = [(i, i+1) for i in range(10) if i % 5 != 4]
    edges += [(i, i+5) for i in range(5)]
    n = 10
    full = adjacency(n, edges, (1 << len(edges))-1)
    tests = 0
    def dist(a, b):
        return max(abs(a%5 - b%5), abs(a//5 - b//5))
    for targets in [(1 << 4) | (1 << 9), 1 << 7]:
        paths = [minimal_paths(full, i, targets) for i in range(5)]
        for i, j in combinations(range(5), 2):
            r = (j-i+1)//2
            arms = {v: minimal_paths(full, v, sum(1 << u for u in range(n)
                                               if dist(v, u) == r))
                    for v in (i,j)}
            for a, b in product(paths[i], paths[j]):
                config = a | b
                # The pair of paths can require re-routing within their union.
                possible = any(not first & second and not (first | second) & ~config
                               for v, w in ((i,j),(j,i))
                               for first in arms[v] for second in paths[w])
                check(possible, "missing disjoint short arm and hit")
                tests += 1
    print("Disjoint-witness extraction:", tests, "ladder path pairs")


def check_shells():
    points = [(0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),
              (2,0,0),(0,2,0),(0,0,2),(2,1,0)]
    edges = [(i,j) for i,j in combinations(range(len(points)),2)
             if sum(abs(a-b) for a,b in zip(points[i],points[j])) == 1]
    radius = list(map(max,points))
    inner = sum(1 << e for e,(i,j) in enumerate(edges)
                if min(radius[i],radius[j]) < 1)
    outer = sum(1 << e for e,(i,j) in enumerate(edges)
                if max(radius[i],radius[j]) > 1)
    check(not inner & outer, "disjoint shells")
    shell, far = (sum(1 << i for i,r in enumerate(radius) if r == k)
                  for k in (1,2))
    def reach(state, starts):
        return component(adjacency(len(points),edges,state), starts)
    left = right = both = joined = missed = 0
    total = 1 << len(edges)
    for state in range(total):
        a = reach(state & inner,1) & shell
        b = reach(state & outer,far) & shell
        direct = bool(reach(state,1) & far)
        check(bool(a) == bool(reach(state,1) & shell), "first hit")
        check(bool(b) == bool(reach(state,far) & shell), "last departure")
        check(not direct or (a and b), "necessary arms")
        left += bool(a)
        right += bool(b)
        both += bool(a and b)
        joined += direct
        missed += direct and not a & b
    check(both*total == left*right and joined < both, "shell factorization")
    print("Three-dimensional shell subgraph:", total, "states,",
          both, "two-arm successes,", joined, "joined")
    negative("requiring common first-hit and last-departure vertices",
             lambda: check(not missed, "overly strong matching condition"))


def projected_walk(steps):
    x = y = 0
    points = [(x, y)]
    for dx, dy in steps:
        x += dx
        y += dy
        points.append((x, y))
    return tuple(points)


def check_cosets(a, b):
    # Cramer's rule modulo |det| labels the cosets of the displacement lattice.
    (x, y), (z, w) = a[-1], b[-1]
    det = abs(x*w-y*z)
    if not det:
        return 0
    labels = {(((i-k)*w - (j-l)*z) % det, (x*(j-l)-y*(i-k)) % det)
              for i, j in a for k, l in b}
    check(len(labels) == det, "projected integer cosets")
    return 1


def check_geometry():
    moves = [(0,0), (0,1), (0,-1), (1,0), (-1,0)]
    walks = [projected_walk(s) for s in product(moves, repeat=4)]
    count = sum(check_cosets(a, b) for a, b in combinations(walks, 2))
    print("Translation geometry:", len(walks), "projected walks,",
          count, "nonparallel pairs checked modulo their lattice")
    negative("dropping the unit-step hypothesis from (9)",
             lambda: check_cosets(((0,0),(3,0)), ((0,0),(0,3))))
    # Exhaust all extremal values of the affine/bilinear bounds in §4.
    # Units of t, minimal m/t=10. Check larger ratios independently too.
    for m in (10,11,21,100):
        for y1 in range(-m,m+1):
            b = y1 + 8
            check(m+9-abs(b) >= 1, "piece must fit after chosen level")
            for p, d in product((-6,6), (-1,1)):
                check(-15 <= y1+p-(b+d) <= 0, "one-sided shifts")
            check(m+6+m+9 <= 4*m, "transverse shifts")
    for v2, a, b, c, d, e in product((0,1), (-1,1), (-1,1), (-1,1),
                                     (-1,1), (-5,0)):
        w1, w2 = a-b+e, c-d+5
        check(w2 - v2*w1 >= 1, "transverse determinant")
    print("Shift box and transverse determinant: extremal inequalities passed")


def contraction(k, lam):
    check(k*lam > 1, "divergent tail")
    check(Q(1,6)*(1-Q(9,k)) >= Q(1,8), "first moment")
    check(1-Q(1,576)+5/(36*lam*(k*lam-1)) <= lam, "recurrence")


def check_blocks():
    k, lam = 1024, Q(1151,1152)
    contraction(k, lam)
    negative("using K=64 with unchanged lambda",
             lambda: contraction(64, lam))
    # Exact unrolling with equality at every step in the linear upper bound.
    p, tail = Q(1), Q(0)
    for j in range(1, 129):
        p, tail = Q(575,576)*p + Q(5,36)*tail, (tail+p)/k
        check(0 < p <= lam**j, "unrolled recurrence")
    print("Truncation recurrence: exact infinite-tail inequality and 128 steps passed")

    # For telescoping, test every decreasing Boolean step function q on each
    # range. These generate the cone of nonnegative nonincreasing sequences.
    cases = 0
    for u in range(1, 21):
        for h in range(1, u+1):
            for s in range(h, u+1):
                for v in (8*u, 9*u+1, 16*u):
                    start = 8*u
                    check(start-4*s >= 4*s and -4*s < -3*s, "cut separation")
                    for threshold in range(v+h+1):
                        # q(d)=1[d<=threshold]. Count terms directly by ranges.
                        shifted = len(range(start, min(v, threshold+4*s)+1))
                        base = len(range(start, min(v, threshold-h)+1))
                        check(0 <= shifted-base <= 5*s*(threshold >= s),
                              "telescoping loss")
                        cases += 1
    print("Truncation sums:", cases, "step-function checks")


def check_optimization():
    # Balance by cross multiplication in the polynomial ring Q[alpha].
    # For q=5/(7-4a), require q-2=1/2-q(5/2-2a).
    left = (5-2*7, 2*4)
    right = (Q(7,2)-Q(25,2), -2+10)
    check(left == right and Q(2)-Q(5,7) == Q(9,7), "balance identity")
    for a in (Q(0), Q(1,2)):
        q = 5/(7-4*a)
        check(0 < q <= 1 and 1 <= 2-q <= Q(9,7), "endpoint exponent")
    # Simultaneous envelope bounds on finite monotone profiles. Integer scale
    # factors cancel. 55 > exp(4), so 55 is a rational proxy in these tests.
    profiles = 0
    for m in range(1, 15):
        for switches in range(1 << (m-1)):
            total, height, maximum = 2**m, 2**m, Q(0)
            sums = [total]
            for j in range(1,m+1):
                if switches >> (j-1) & 1:
                    height //= 2
                total += height
                sums.append(total)
                maximum = max(maximum, Q(j**3 * height**2, total**2))
            lower = -(-maximum.numerator // maximum.denominator)
            check(total <= 55*sums[lower], "envelope sum")
            check(m**3*height**2 <= maximum*total**2, "envelope endpoint")
            profiles += 1
    print("Exponent identity: beta(0)=9/7, beta(1/2)=1;",
          profiles, "monotone envelope checks")


def main():
    print("PC-90130 | exact finite checks | single process, single thread")
    check_comparison()
    check_shells()
    check_witnesses()
    check_geometry()
    check_blocks()
    check_optimization()
    print("PASS. These checks neither certify the infinite-lattice proof nor settle the uniform conjecture.")


if __name__ == "__main__":
    main()

