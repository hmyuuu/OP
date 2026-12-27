#!/usr/bin/env python3
"""Exact finite checks for the Hamiltonian routing question. Python 3.9+, stdlib.

Run without arguments for the suite. Run with --negative-control to send a
phase-corrupted four-site reversal straight to the validator (expected exit 1).
All times use the SWAP=1 convention of Bapat et al., PRX Quantum 4, 010313.
"""
from collections import deque
from fractions import Fraction
from heapq import heappop, heappush
from itertools import combinations
from math import factorial
import sys


def require(ok, message):
    if not ok:
        raise ValueError(message)


def cz_table():
    # Exponents in units of pi/4. The ZZ term has strength 3*pi/4
    # for 1/3 time. The other terms are local Z rotations and a phase.
    signs = {}
    for a in (0, 1):
        for b in (0, 1):
            za, zb = 1 - 2*a, 1 - 2*b
            power = (-1 + za + zb - za*zb) % 8
            require(power == 4*a*b, "incorrect controlled-Z phase")
            signs[a, b] = 1 if power == 0 else -1
    return signs


def hadamards(v):
    # In-place, omitting the common factor 1/sqrt(2) for each qubit.
    h = 1
    while h < len(v):
        for i in range(0, len(v), 2*h):
            for j in range(i, i+h):
                v[j], v[j+h] = v[j]+v[j+h], v[j]-v[j+h]
        h *= 2


def verify_mirror(n, corrupt=False):
    # Raussendorf, Phys. Rev. A 72, 052301, Eqs. (1), (3).
    # Sites are ordered from the least to the most significant bit.
    cz = cz_table()
    diagonal = []
    for y in range(1 << n):
        sign = 1
        for j in range(n-1):
            sign *= cz[(y >> j) & 1, (y >> (j+1)) & 1]
        diagonal.append(sign)
    # n(n+1) is even, so restoring the common normalization is integral.
    scale = 1 << (n*(n+1)//2)
    phase = None
    for x in range(1 << n):
        v = [0] * (1 << n)
        v[x] = 1
        for _ in range(n+1):
            hadamards(v)
            v = [s*a for s, a in zip(diagonal, v)]
        if corrupt:  # a final Z on the most significant site
            v = [-a if y >> (n-1) else a for y, a in enumerate(v)]
        target = int(f"{x:0{n}b}"[::-1], 2)
        require(abs(v[target]) == scale and v.count(0) == len(v)-1,
                f"incorrect output support or norm on input {x}")
        if phase is None:
            phase = v[target]
        require(v[target] == phase, f"input-dependent phase on input {x}")
    return phase // scale


def layers(start, n):
    # Partition the path into intervals. A singleton idles. Other intervals
    # reverse in parallel, with the shorter protocols padded by idle time.
    if start == n:
        yield (), 0
        return
    for end in range(start+1, n+1):
        segment = tuple(reversed(range(start, end)))
        ticks = 0 if end == start+1 else end-start+1
        for tail, duration in layers(end, n):
            yield segment + tail, max(ticks, duration)


def path_bound(n):
    # States are tuples of input labels at output sites. Distances are
    # optimal only for this finite gate library. One tick is 1/3 SWAP.
    identity = tuple(range(n))
    moves = [(p, t) for p, t in layers(0, n) if t]
    require(len(dict(moves)) == (1 << (n-1))-1, "layer count")
    distances = {identity: 0}
    queue = [(0, identity)]
    while queue:
        t, state = heappop(queue)
        if distances[state] != t:
            continue
        for move, cost in moves:
            nxt = tuple(state[i] for i in move)
            candidate = t + cost
            if nxt not in distances or candidate < distances[nxt]:
                distances[nxt] = candidate
                heappush(queue, (candidate, nxt))
    require(len(distances) == factorial(n), "missing a permutation")
    require(distances[identity[::-1]] <= n+1, "missing mirror layer")
    worst = max(distances.values())
    require(worst <= 3*n, "odd-even transposition bound violated")
    return len(distances), Fraction(worst, 3)


def metrics(n, edges):
    adj = [set() for _ in range(n)]
    for i, j in edges:
        require(0 <= i < n and 0 <= j < n and i != j, "invalid edge")
        require(j not in adj[i], "parallel edge")
        adj[i].add(j)
        adj[j].add(i)
    diameter = 0
    for u in range(n):
        dist = {u: 0}
        queue = deque([u])
        while queue:
            v = queue.popleft()
            for w in adj[v]:
                if w not in dist:
                    dist[w] = dist[v]+1
                    queue.append(w)
        require(len(dist) == n, "disconnected")
        diameter = max(diameter, max(dist.values()))
    expansion = Fraction(n)
    for size in range(1, n//2+1):
        for side in combinations(range(n), size):
            left = set(side)
            boundary = sum(len(adj[i]-left) for i in left)
            expansion = min(expansion, Fraction(boundary, size))
    return diameter, max(map(len, adj)), expansion


def negative(label, expected, test):
    try:
        test()
    except ValueError as exc:
        if str(exc) != expected:
            raise
        print(f"Rejected {label} as expected ({exc})")
    else:
        raise ValueError(f"negative control accepted: {label}")


def main():
    print("Exact path tests. Times in SWAP units. D = graph diameter.")
    print(" n   columns   sign   mirror time   targets   worst library time   D")
    for n in range(2, 8):
        sign = verify_mirror(n)
        count, upper = path_bound(n)
        d, degree, h = metrics(n, [(i, i+1) for i in range(n-1)])
        require((d, degree, h) == (n-1, min(2, n-1), Fraction(1, n//2)),
                "path invariants")
        print(f"{n:2} {1<<n:9} {sign:+6} {str(Fraction(n+1,3)):>13}"
              f" {count:9} {str(upper):>20} {d:3}")
    print("Chains of 2k cliques of m sites. D/Delta and 1/h omit theorem constants.")
    print(" k   m   n   D   Delta     h   D/Delta   1/h")
    for k, m in [(2, 2), (2, 3), (2, 4), (3, 2), (4, 2), (3, 3)]:
        n = 2*k*m
        edges = [(i, j) for i, j in combinations(range(n), 2)
                 if j//m - i//m <= 1]
        d, degree, h = metrics(n, edges)
        require((d, degree, h) == (2*k-1, 3*m-1, Fraction(m, k)),
                "clique-chain invariants")
        print(f"{k:2} {m:3} {n:3} {d:3} {degree:7} {str(h):>5}"
              f" {str(Fraction(d, degree)):>9} {str(1/h):>5}")
    negative("mirror followed by Z", "input-dependent phase on input 1",
             lambda: verify_mirror(4, corrupt=True))
    negative("duplicate interaction", "parallel edge",
             lambda: metrics(2, [(0, 1), (1, 0)]))
    print("PASS. Finite upper bounds and checks only. The asymptotic question remains.")


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--negative-control"]:
            verify_mirror(4, corrupt=True)
        elif sys.argv[1:]:
            raise SystemExit("usage: python3 verify_proposal.py [--negative-control]")
        else:
            main()
    except ValueError as error:
        raise SystemExit("FAIL: " + str(error))
