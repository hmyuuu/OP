"""Rational enclosure of the fit to the pinned L3 data. No floating point."""

import hashlib
import json
import sys
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from exact_local import check, grams

order = [[3, 0, 1, 2, 5, 4], [3, 2, 1, 4, 0, 5], [2, 4, 1, 0, 3, 5]]
tan = [
    [None, -325526727, -3676373, -98655210, 135923895, -457750985],
    [-41612879, -40517436, -9292073, -25829748, -54415599, -111216168],
    [-2381743, 90983916, -1441349616, 20190875, 31437164, 104799845],
]


def phase(n):
    if n is None:
        return -1, 0
    t = F(n, 10**8)
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def times(z, w):
    a, b = z
    c, d = w
    return a * c - b * d, a * d + b * c


def conj(z):
    return z[0], -z[1]


def dot(x, y):
    p = [times(conj(a), b) for a, b in zip(x, y)]
    return tuple(map(sum, zip(*p)))


def verify():
    here = Path(__file__).resolve().parent
    file = here / "inputs/L3_challenger.json"
    if not file.is_file():
        file = here / "approx-mub-coherence/submissions/L3_challenger.json"
    raw = file.read_bytes()
    check(
        hashlib.sha256(raw).hexdigest()
        == "f7b8a718ce56519c8d9a30f5048a04eaf4eea0e67b765a0412ed4a38b4209d8e",
        "not pinned L3",
    )
    data = json.loads(raw, parse_float=F)["instances"]["easy_d6_k4"]["bases"]
    A = [
        [[times(conj(z), phase(t)) for z in U[j]] for j, t in zip(q, ts)]
        for U, q, ts in zip(data, order, tan)
    ]
    q = 10**25
    roots = [F(isqrt(i * q * q), q) for i in (1, 3, 11, 33)]

    def upper(z, x):
        center = sum(t * w for t, w in zip(roots, x)) / 96
        return abs(z - center) + F(sum(map(abs, x)), 96 * q)

    for a, G in enumerate(grams()):
        for i in range(6):
            for j in range(6):
                x, y = dot(A[a][i], A[a][j])
                check((x - int(i == j)) ** 2 + y * y < F(1, 10**30), "unitarity")
                z = dot(A[a][i], A[(a + 1) % 3][j])
                err = sum(upper(t, v) ** 2 for t, v in zip(z, G[i][j]))
                check(err < F(1, 4 * 10**6) ** 2, "alignment")
    print(
        "EXACT rational L3 fit: all Gram defects < 1e-15 and cyclic entry errors < 2.5e-7"
    )


if __name__ == "__main__":
    verify()
