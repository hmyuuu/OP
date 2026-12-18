"""Exact cyclotomic check of the dimension-12 root-of-unity MUB quintuple."""

import json
import sys
from itertools import combinations
from pathlib import Path

# Nonzero coefficients of monic cyclotomic polynomials below the lead term:
# Phi_6 = X^2 - X + 1, Phi_12 = X^4 - X^2 + 1.
PHI = {
    6: (2, {1: -1, 0: 1}),
    12: (4, {2: -1, 0: 1}),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def zero(poly):
    degree, terms = PHI[len(poly)]
    for i in reversed(range(degree, len(poly))):
        for j, coef in terms.items():
            poly[i - degree + j] -= coef * poly[i]
    return not any(poly[:degree])


def check(witness):
    d, m, bases = (witness[key] for key in ("d", "order", "columns"))
    require(type(d) is int and d == 12, "dimension")
    require(type(m) is int and m in PHI, "root order")
    require(type(bases) is list and 1 <= len(bases) <= d, "basis count")
    for basis in bases:
        require(type(basis) is list and len(basis) == d, "column count")
        for col in basis:
            require(
                type(col) is list
                and len(col) == d
                and all(type(e) is int and 0 <= e < m for e in col),
                "phase vector",
            )

    def inner(x, y):
        counts = [0] * m
        for a, b in zip(x, y):
            counts[(b - a) % m] += 1
        return counts

    orthogonal = cross = 0
    for i, basis in enumerate(bases):
        for x, y in combinations(basis, 2):
            require(zero(inner(x, y)), f"nonorthogonal columns in basis {i}")
            orthogonal += 1
    for (i, a), (j, b) in combinations(enumerate(bases), 2):
        for x in a:
            for y in b:
                c = inner(x, y)
                norm = [0] * m
                for r, u in enumerate(c):
                    for s, v in enumerate(c):
                        norm[(r - s) % m] += u * v
                norm[0] -= d
                require(zero(norm), f"bases {i},{j} are not unbiased")
                cross += 1
    # Each column is automatically normalized and unbiased to I after
    # division by sqrt(d), since it has d entries of unit modulus.
    return {
        "d": d,
        "count": 1 + len(bases),
        "orthogonality": orthogonal,
        "cross": cross,
    }


if __name__ == "__main__":
    paths = list(map(Path, sys.argv[1:])) or [Path(__file__).with_name("d12.json")]
    for path in paths:
        print(json.dumps(check(json.loads(path.read_text()))))
