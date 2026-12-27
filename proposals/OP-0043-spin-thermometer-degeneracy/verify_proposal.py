"""Exact checks for first-level degeneracy in an Ising thermometer.

Python 3.8+ standard library. Run with no arguments for the benchmarks.
With --witness, read one JSON object on stdin. Give all local fields in h
and a list of [i,j,coefficient] terms in J (one-based i < j, no repeats).
Coefficients are integers or quoted fractions. Missing pairs have weight 0.
Example (a tie, hence rejected):
    {"h":[0,1,1],"J":[[1,2,1],[1,3,1]]}
Witness verification takes exponential time in len(h).
"""

import json
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def bound(n):
    return 2 ** (n - 1) + n - 1


def energies(h, bonds):
    """Count entire eigenspaces by adding one entry per bit string."""
    counts = Counter()
    for s in product((-1, 1), repeat=len(h)):
        local = sum(x * z for x, z in zip(h, s))
        pair = sum(x * s[i] * s[j] for i, j, x in bonds)
        counts[local + pair] += 1
    return counts


def levels(counts):
    e0 = min(counts)
    if counts[e0] != 1:
        raise ValueError("ground multiplicity is %d" % counts[e0])
    e1 = min(e for e in counts if e > e0)
    return e0, e1 - e0, counts[e1]


def star(n, a, b=1):
    return energies([a] + [b] * (n - 1), [(0, j, b) for j in range(1, n)])


def verify_stars():
    print("Star spectra at b=1 and a=N-3")
    for n in range(2, 13):
        spec = star(n, n - 3)
        # The k=1 branch coincides with the entire switch-off sector.
        predicted = Counter({-n - 1 + 4*k: comb(n - 1, k) for k in range(n)})
        predicted[3 - n] += 2 ** (n - 1)
        require(spec == predicted, "full spectrum mismatch")
        e0, gap, g = levels(spec)
        require((e0, gap, g) == (-n - 1, 4, bound(n)), "wrong star levels")
        print(f"N={n:2d}  states={sum(spec.values()):4d}  E0={e0:3d}  gap={gap}  g1={g}")
    # Move the switch-off sector below or above the k=1 energy.
    n = 6
    for a, expected in [(n - 2, (2, 32)), (n - 4, (4, 5))]:
        require(levels(star(n, a))[1:] == expected, "incorrect split level")
    require(levels(energies([1] * n, []))[1:] == (2, n), "free spins")
    print("N=6 split levels (gap,g1) at a=4 and 2: (2,32), (4,5). Free spins: (2,6).")


def forbidden_triples(n):
    """Each vertex S is a nonempty flip mask. Bit S labels that vertex.

    For disjoint nonempty A,B,C the third difference of a quadratic is
    zero. With energy measured from the unique ground state this gives
    E(AB)+E(AC)+E(BC) = E(A)+E(B)+E(C)+E(ABC), where AB means union.
    The RHS is at least four gaps. Thus at least one of AB,AC,BC lies
    above the first excitation. Store this three-vertex set as a bit mask.
    """
    edges = set()
    for a, b, c in combinations(range(1, 1 << n), 3):
        if (a & b) or (a & c) or (b & c):
            continue
        edges.add((1 << (a | b)) | (1 << (a | c)) | (1 << (b | c)))
    return sorted(edges)


def coverable(edges, budget):
    """Can at most budget vertices hit all edges? Exact binary branching."""
    if budget < 0:
        return False
    if not edges:
        return True
    if budget == 0 or edges[0] == 0:  # sorted list, empty edge impossible
        return False
    used = 0
    left = budget
    degree = {}
    for edge in edges:
        if (used & edge) == 0:
            # Each disjoint edge requires a different vertex in the cover.
            used |= edge
            left -= 1
            if left < 0:
                return False
        rest = edge
        while rest:
            bit = rest & -rest
            degree[bit] = degree.get(bit, 0) + 1
            rest ^= bit
    v = max(degree, key=degree.get)
    # Include v and drop hit edges, or exclude v from all future choices.
    if coverable([e for e in edges if not (e & v)], budget - 1):
        return True
    return coverable(sorted(e & ~v for e in edges), budget)


def verify_upper_bounds():
    print("All real fields and couplings, using the necessary triple constraints")
    for n in range(2, 7):
        edges = forbidden_triples(n)
        # Unordered partitions of n spins plus a reference into four blocks.
        partitions = (4**(n+1) - 4*3**(n+1) + 6*2**(n+1) - 4) // 24
        require(len(edges) == partitions, "missing or duplicate triples")
        need = (1 << n) - 1 - bound(n)
        require(coverable(edges, need), "sharp cover missing")
        require(not coverable(edges, need - 1), "upper test inconclusive")
        print(f"N={n}  triples={len(edges):3d}  min above first={need:2d}  max g1={bound(n)}")


def coefficient(x):
    if type(x) not in (int, str):
        raise ValueError("use integers or quoted fractions")
    return Fraction(x)


def witness(data):
    if type(data) is not dict or set(data) != {"h", "J"}:
        raise ValueError("expected only h and J")
    if type(data["h"]) is not list or type(data["J"]) is not list:
        raise ValueError("h and J must be lists")
    h = list(map(coefficient, data["h"]))
    n = len(h)
    if n < 2:
        raise ValueError("need at least two spins")
    bonds = []
    seen = set()
    for term in data["J"]:
        if type(term) is not list or len(term) != 3:
            raise ValueError("expected a pair term [i,j,value]")
        i, j, x = term
        if type(i) is not int or type(j) is not int or not 1 <= i < j <= n:
            raise ValueError("invalid pair index")
        if (i, j) in seen:
            raise ValueError("duplicate pair")
        seen.add((i, j))
        bonds.append((i - 1, j - 1, coefficient(x)))
    e0, gap, g = levels(energies(h, bonds))
    if g <= bound(n):
        raise ValueError(f"g1={g} does not exceed {bound(n)}")
    return f"COUNTEREXAMPLE N={n} E0={e0} gap={gap} g1={g} bound={bound(n)}"


def negative_controls():
    tests = [
        ("tie at half scale", {"h": [0, "1/2", "1/2"],
                               "J": [[1, 2, "1/2"], [1, 3, "1/2"]]},
         "g1=6 does not exceed 6"),
        ("closed gap", {"h": [2, 1, 1], "J": [[1, 2, 1], [1, 3, 1]]},
         "ground multiplicity is 5"),
        ("three-body input", {"h": [1, 1, 1], "J": [[1, 2, 3, 1]]},
         "expected a pair term [i,j,value]"),
    ]
    for label, data, reason in tests:
        try:
            witness(data)
        except ValueError as err:
            require(str(err) == reason, "unexpected rejection")
            print(f"Negative control ({label}) REJECTED: {err}")
        else:
            raise AssertionError(f"accepted invalid witness: {label}")


if __name__ == "__main__":
    if sys.argv[1:] == ["--witness"]:
        try:
            print(witness(json.load(sys.stdin)))
        except (ValueError, ZeroDivisionError) as exc:
            sys.exit(f"REJECTED: {exc}")
    elif sys.argv[1:]:
        sys.exit("Usage: python3 verify_proposal.py [--witness]")
    else:
        verify_stars()
        verify_upper_bounds()
        negative_controls()
        print("PASS. Upper check stops at N=6. No general upper bound proved.")
