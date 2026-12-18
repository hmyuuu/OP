"""Exhaust all twelfth-root diagonal phasings of F6 tensor F2 in five MUBs."""

import json
import sys
from collections import defaultdict
from itertools import combinations, product
from pathlib import Path

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from check_witness import check, require
from witnesses import W12, phased_fourier

# Each representative includes the unphased Fourier basis. The other three
# tuples give row phases as powers of exp(i*pi/3) (sixth roots suffice).
SECOND = (
    (0,) * 12,
    (0, 0, 0, 1, 0, 2, 2, 5, 0, 4, 2, 3),
    (0, 0, 0, 2, 4, 0, 2, 2, 0, 2, 0, 4),
    (0, 0, 0, 3, 4, 2, 0, 3, 0, 0, 2, 1),
)
REPRESENTATIVES = (W12, SECOND)

# Arithmetic in Z[z], z=exp(i*pi/6), with basis (1,z,z^2,z^3).
# z^4=z^2-1. Squared norms are given as integer pairs a + b*sqrt(3).
ROOTS = [(1, 0, 0, 0)]
for _ in range(11):
    a, b, c, d = ROOTS[-1]
    ROOTS.append((-d, a, b + d, c))


def norm(v):
    a, b, c, d = v
    return (a * a + b * b + c * c + d * d + a * c + b * d, a * b + b * c + c * d)


def omega(v):
    a, b, c, d = v
    return -a - c, -b - d, a, b


def total(*vectors):
    return tuple(map(sum, zip(*vectors)))


def walsh(block):
    """All four unnormalized Fourier coefficients on Z2 x Z2."""
    return tuple(
        total(*(ROOTS[(x + 6 * (i & k).bit_count()) % 12] for i, x in enumerate(block)))
        for k in range(4)
    )


def allowed_triples(values):
    # For one Walsh frequency, enumerate all length-3 transforms of norm 12
    # at every output, using Parseval as a necessary filter.
    by_norm = defaultdict(list)
    for x in values:
        by_norm[norm(x)].append(x)
    allowed = defaultdict(list)
    for a in values:
        r, s = norm(a)
        for b in values:
            t, u = norm(b)
            for c in by_norm.get((12 - r - t, -s - u), ()):
                if (
                    norm(total(a, b, c))
                    == norm(total(a, omega(b), omega(omega(c))))
                    == norm(total(a, omega(omega(b)), omega(c)))
                    == (12, 0)
                ):
                    allowed[a, b].append(c)
    return allowed


def bent_vectors():
    """List dephased vectors w with every unnormalized Fourier magnitude sqrt(12)."""
    # CRT coordinates of (i,j) are i mod 3, then (i mod 2, j).
    blocks = {walsh(x): x for x in product(range(12), repeat=4)}
    require(len(blocks) == 12**4, "Walsh map is not one-to-one")
    values = {b[0] for b in blocks}
    require(all(set(b) <= values for b in blocks), "incomplete sum table")
    triples = allowed_triples(values)
    by_start = defaultdict(list)
    for b in blocks:
        by_start[b[0]].append(b)
    partners = defaultdict(list)
    for x, y in triples:
        partners[x].append(y)
    for a, s in blocks.items():
        if s[0] != 0:
            continue
        for first in partners[a[0]]:
            for b in by_start[first]:
                options = [triples.get(key, ()) for key in zip(a, b)]
                for c in product(*options):
                    if c in blocks:
                        t, u = blocks[b], blocks[c]
                        yield s[:2] + t[2:] + u[:2] + s[2:] + t[:2] + u[2:]


def diff(x, y):
    return tuple((a - b) % 12 for a, b in zip(x, y, strict=True))


def quotient(bent):
    # Multiplication by a character permutes columns. Our dephasing removes
    # the common scalar before taking this quotient.
    chars = [
        tuple((2 * x * i + 6 * y * j) % 12 for x, y in product(range(6), range(2)))
        for i, j in product(range(6), range(2))
    ]
    representatives = {}
    for v in sorted(bent):
        if v not in representatives:
            for c in chars:
                representatives[diff(v, c)] = v
    require(set(representatives) == bent, "character action")
    return representatives


def plus(i, j):
    return 2 * ((i // 2 + j // 2) % 6) + (i + j) % 2


def affines():
    """All affine permutations on G=Z6 x Z2. Images of the two generators suffice."""

    def times(i, k):
        return 2 * (i // 2 * k % 6) + i * k % 2

    for x in range(12):
        for y in range(12):
            if plus(y, y) != 0:
                continue
            f = [plus(times(x, k // 2), times(y, k % 2)) for k in range(12)]
            if len(set(f)) == 12:
                for h in range(12):
                    yield tuple(plus(k, h) for k in f)


def orbit(phases, reps):
    # Affine relabeling of rows permutes Fourier columns up to phases.
    # Re-anchoring at any one of the four phased bases uses a common
    # diagonal unitary. Complex conjugation also preserves all MUB tests.
    result = set()
    for anchor in phases:
        others = [diff(w, anchor) for w in phases if w != anchor]
        for f in affines():
            for sign in (1, -1):

                def transform(w, sign=sign, f=f):
                    return tuple(2 * sign * (w[i] - w[f[0]]) % 12 for i in f)

                result.add(tuple(sorted(reps[transform(w)] for w in others)))
    return result


def enumerate_families():
    bent = set(bent_vectors())
    reps = quotient(bent)
    vertices = sorted(set(reps.values()))
    graph = {v: set() for v in vertices}
    for x, y in combinations(vertices, 2):
        if diff(x, y) in bent:
            graph[x].add(y)
            graph[y].add(x)
    triangles = {
        (x, y, z)
        for x in vertices
        for y in graph[x]
        if x < y
        for z in graph[x] & graph[y]
        if y < z
    }
    require(
        all(not (graph[x] & graph[y] & graph[z]) for x, y, z in triangles),
        "four-clique found",
    )
    require(
        all(not any(e % 2 for w in t for e in w) for t in triangles),
        "a triangle requires twelfth roots",
    )
    orbits = []
    for w in REPRESENTATIVES:
        require(check(phased_fourier((6, 2), 6, w))["count"] == 5, "bad seed")
        orbits.append(orbit(w, reps))
    require(
        orbits[0].isdisjoint(orbits[1]) and set.union(*orbits) == triangles,
        "orbit coverage",
    )
    return {
        "dephased_12": len(bent),
        "dephased_6": sum(all(x % 2 == 0 for x in v) for v in bent),
        "classes": len(vertices),
        "edges": sum(map(len, graph.values())) // 2,
        "triangles": len(triangles),
        "four_cliques": 0,
        "orbits": list(map(len, orbits)),
    }


if __name__ == "__main__":
    print(json.dumps(enumerate_families()))
