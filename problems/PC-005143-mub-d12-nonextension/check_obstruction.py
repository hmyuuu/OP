"""Replay a d=12 nonextension identity over Z[exp(i*pi/3)]. No solver needed."""

import json
import sys
from collections import defaultdict
from pathlib import Path

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from check_witness import check, require
from witnesses import HERE, W12, phased_fourier

CERTIFICATE = HERE / "obstruction12.json"
FREE = {1, 6}  # untouched variables for the pair rotated in Eq. S.1.3
TARGET = ((2, 9), (3, 8))
# A pair (a,b) denotes a + b*z, z^2 = z - 1.
POWERS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def check_family():
    witness = phased_fourier((6, 2), 6, W12)
    require(check(witness)["count"] == 5, "base quintuple")
    # All columns restrict to multiples of (1,1) or (1,-1) on the chosen pair.
    # A phase on the antisymmetric component therefore preserves flatness.
    for basis in witness["columns"]:
        for v in basis:
            require((v[1] - v[6]) % 3 == 0, "deformation changes entry magnitudes")
    require(set(sum(TARGET, ())).isdisjoint(FREE), "target depends on rotated rows")


def add(i, t):
    return 2 * ((i // 2 + t // 2) % 6) + (i + t) % 2


def reduce_monomial(pos, neg):
    """Cancel only factors x_k conjugate(x_k)=1 away from the two rotated rows."""
    left, right = list(pos), list(neg)
    for k in pos:
        if k not in FREE and k in right:
            left.remove(k)
            right.remove(k)
    return tuple(sorted(left)), tuple(sorted(right))


def verify(cert):
    check_family()
    n = cert["scale"]
    require(type(n) is int and n > 0, "invalid scale")
    result = defaultdict(lambda: [0, 0])
    seen = set()
    for t, a, j, u, v in cert["terms"]:
        require(all(type(k) is int for k in (t, a, j, u, v)), "noninteger")
        require(1 <= t < 12 and 0 <= a < 4 and 0 <= j < 12, "row index")
        require((t, a, j) not in seen, "duplicate row")
        seen.add((t, a, j))
        w = W12[a]
        # Multiply the t-th autocorrelation by x_j conjugate(x_{j+t}).
        for i in range(12):
            r, s = POWERS[(w[i] - w[add(i, t)]) % 6]
            key = reduce_monomial((add(i, t), j), (i, add(j, t)))
            result[key][0] += u * r - v * s
            result[key][1] += u * s + v * r + v * s
    terms = {k: v for k, v in result.items() if v != [0, 0]}
    require(terms == {TARGET: [n, 0]}, "identity failed")
    return {"nonzero_weights": len(seen), "scale": n, "surviving_monomial": TARGET}


if __name__ == "__main__":
    print(json.dumps(verify(json.loads(CERTIFICATE.read_text()))))
