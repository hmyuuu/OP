"""Dimension-12 phased Fourier MUB quintuple generator for PC-5143."""

import json
import sys
from itertools import product
from pathlib import Path

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from check_witness import require

HERE = Path(__file__).resolve().parent

# Powers of exp(i*pi/3), from Cardenes Wuttig & Tindall, arXiv:2609.40311,
# equations (8)-(10). The standard basis I is implicit in the witness.
W12 = (
    (0,) * 12,
    (0, 2, 5, 2, 2, 4, 5, 0, 0, 0, 5, 4),
    (0, 5, 5, 2, 4, 3, 5, 0, 0, 3, 1, 0),
    (0, 3, 5, 5, 2, 3, 3, 3, 2, 5, 5, 3),
)


def phased_fourier(factors, m, phases):
    """Store each nonstandard basis by columns of exponents, omitting 1/sqrt(d)."""
    require(all(m % p == 0 for p in factors), "root order")
    group = list(product(*(range(p) for p in factors)))
    base = [
        [sum(x * y * (m // p) for x, y, p in zip(row, col, factors)) for row in group]
        for col in group
    ]
    bases = [
        [[(e + v) % m for e, v in zip(col, w, strict=True)] for col in base]
        for w in phases
    ]
    return {"d": len(group), "order": m, "columns": bases}


def generate_d12():
    return phased_fourier((6, 2), 6, W12)


if __name__ == "__main__":
    path = HERE / "d12.json"
    path.write_text(json.dumps(generate_d12(), separators=(",", ":")) + "\n")
