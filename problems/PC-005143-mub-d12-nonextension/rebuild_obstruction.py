"""Optional deterministic reconstruction of obstruction12.json in memory."""

import json
import sys
from fractions import Fraction
from itertools import product
from math import lcm
from pathlib import Path

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from check_obstruction import CERTIFICATE, TARGET, add, reduce_monomial, verify
from check_witness import require
from linear import echelon
from witnesses import W12


def weights(p, z):
    # Solve the transposed system with the earliest independent columns.
    # Variable zero is the affine constant, set to one after elimination.
    columns = list(product(range(1, 12), range(4), range(12)))
    equations = {TARGET: {0: -1}}
    for n, (t, a, j) in enumerate(columns):
        w = W12[a]
        for i in range(12):
            it = add(i, t)
            key = reduce_monomial((it, j), (i, add(j, t)))
            row = equations.setdefault(key, {})
            col = len(columns) - n
            row[col] = row.get(col, 0) + pow(z, (w[i] - w[it]) % 6, p)
    piv = echelon(equations.values(), p)
    require(0 not in piv, "unsolvable coefficient system")
    x = [1]
    for j in range(1, len(columns) + 1):
        x.append(-sum(v * x[i] for i, v in piv.get(j, {}).items()) % p)
    return dict(zip(columns, reversed(x[1:]), strict=True))


def rational(x, p):
    a, b, u, v = x, p, 1, 0
    while 2 * a * a > p:
        q = b // a
        a, b = b - q * a, a
        u, v = v - q * u, u
    return Fraction(a, u)


def restore_identity():
    p = 2**521 - 1
    z = next(
        -pow(k, (p - 1) // 3, p) % p
        for k in range(2, 100)
        if pow(k, (p - 1) // 3, p) != 1
    )
    a = weights(p, z)
    b = weights(p, p + 1 - z)
    terms = []
    scale = 1
    for key in a:
        if a[key] or b[key]:
            y = (a[key] - b[key]) * pow(2 * z - 1, -1, p) % p
            u, v = rational((a[key] - y * z) % p, p), rational(y, p)
            scale = lcm(scale, u.denominator, v.denominator)
            terms.append((key, u, v))
    cert = {
        "scale": scale,
        "terms": [[*k, int(scale * u), int(scale * v)] for k, u, v in terms],
    }
    verify(cert)
    return cert


if __name__ == "__main__":
    require(
        restore_identity() == json.loads(CERTIFICATE.read_text()), "identity mismatch"
    )
    print("obstruction12.json reproduced")
