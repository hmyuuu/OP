"""Exact dimension-12 nonextension test. See proof.md for the rank transfer."""

import json
import sys
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from check_obstruction import POWERS
from check_witness import check, require
from enumerate12 import REPRESENTATIVES, plus
from linear import echelon, restrict_to_kernel
from witnesses import phased_fourier

D = range(12)
SIX = range(6)


def pairs(xs):
    return combinations_with_replacement(xs, 2)


def matched_rows(phases):
    # Fourier row ratios have only signs precisely for order-two differences.
    result = [
        (u, v)
        for u, v in combinations(D, 2)
        if plus(u, u) == plus(v, v) and all((w[u] - w[v]) % 3 == 0 for w in phases)
    ]
    require(sorted(sum(result, ())) == list(D), "row pairs do not form a matching")
    require(
        sorted(Counter(plus(u, u) for u, v in result).values()) == [2, 2, 2],
        "unexpected doubled row labels",
    )
    return result


def system(phases, p, z):
    matching = matched_rows(phases)
    tags = {
        x: (i, (-1) ** j) for i, edge in enumerate(matching) for j, x in enumerate(edge)
    }
    blocks = [[a for a in pairs(D) if plus(*a) == r] for r in D]
    # s, b_i, q_ij, followed by oriented off-diagonal entries of M_r.
    s = 0
    b = list(range(1, 7))
    q = {ij: k for k, ij in enumerate(pairs(SIX), 7)}
    off = [(a, c) for block in blocks for a in block for c in block if a != c]
    index = {key: k for k, key in enumerate(off, 28)}
    size = 28 + len(off)

    def moment(a, c):
        if a != c:
            return {index[a, c]: 1}
        i, u = tags[a[0]]
        j, v = tags[a[1]]
        result = Counter({s: 1, q[tuple(sorted((i, j)))]: u * v})
        result[b[i]] += u
        result[b[j]] += v
        return dict(result)

    # Independently check all eighteen complex solutions at s=0. Squaring
    # these points gives independent symmetric matrices on the q_ii entries.
    def verify_point(support):
        entries = {
            (a, c): sum(v for k, v in moment(a, c).items() if k in support)
            for block in blocks
            for a in block
            for c in block
        }
        for block in blocks:
            for h, k in combinations(block, 2):
                for l1, l2 in combinations(block, 2):
                    require(
                        entries[h, l1] * entries[k, l2]
                        == entries[h, l2] * entries[k, l1],
                        "point fails a minor",
                    )
        for t, w, j in product(range(1, 12), phases, D):
            real = imag = 0
            for i in D:
                a = tuple(sorted((plus(i, t), j)))
                c = tuple(sorted((i, plus(j, t))))
                u, v = POWERS[(w[i] - w[plus(i, t)]) % 6]
                real += u * entries[a, c]
                imag += v * entries[a, c]
            require((real, imag) == (0, 0), "point fails autocorrelation")

    directions = [
        {q[i, i], index[(u, u), (v, v)], index[(v, v), (u, u)]}
        for i, (u, v) in enumerate(matching)
    ]
    labels = [plus(u, u) for u, _ in matching]
    points = directions + [
        directions[i] | directions[j]
        for i, j in combinations(SIX, 2)
        if labels[i] != labels[j]
    ]
    require(len(points) == 18, "unexpected point count")
    for point in points:
        verify_point(point)

    linear = []
    for t in range(1, 12):
        for w in phases:
            for j in D:
                row = Counter()
                for i in D:
                    a = tuple(sorted((plus(i, t), j)))
                    c = tuple(sorted((i, plus(j, t))))
                    factor = pow(z, (w[i] - w[plus(i, t)]) % 6, p)
                    for k, v in moment(a, c).items():
                        row[k] += factor * v
                linear.append(dict(row))
    forms = restrict_to_kernel(linear, size, p)
    dim = len(forms[0])
    variables = list(pairs(range(dim)))

    def form(a, c):
        return tuple(
            sum(v * forms[j][k] for j, v in moment(a, c).items()) % p
            for k in range(dim)
        )

    def relation(x, y, u, v):
        # Coefficients of xy-uv on the symmetric square of the kernel.
        return {
            n: r
            for n, (i, j) in enumerate(variables)
            if (
                r := (
                    x[i] * y[j] - u[i] * v[j] + (i != j) * (x[j] * y[i] - u[j] * v[i])
                )
                % p
            )
        }

    def quadratics():
        for (i, j), n in q.items():
            yield relation(forms[s], forms[n], forms[b[i]], forms[b[j]])
        for block in blocks:
            m = {(a, c): form(a, c) for a in block for c in block}
            for a, b1 in combinations(block, 2):
                for c, d in combinations(block, 2):
                    yield relation(m[a, c], m[b1, d], m[a, d], m[b1, c])

    rank = len(echelon(quadratics(), p))
    return {
        "variables": size,
        "equations": len(linear),
        "linear_rank": size - dim,
        "kernel": dim,
        "symmetric": len(variables),
        "restricted_rank": rank,
        "remaining": len(variables) - rank,
        "row_pairs": matching,
    }


def certify(p=31, z=6):
    require(
        p in (7, 13, 31, 37, 43, 61, 67, 73, 97) and (z * z - z + 1) % p == 0,
        "choose a supported prime and an image of zeta_6",
    )
    results = []
    for w in REPRESENTATIVES:
        check(phased_fourier((6, 2), 6, w))
        result = system(w, p, z)
        require(result["remaining"] == 18, f"inconclusive at p={p}: {result}")
        results.append(result)
    return results


if __name__ == "__main__":
    print(json.dumps(certify()))
