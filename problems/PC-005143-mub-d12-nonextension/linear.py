"""Modular Gaussian elimination for the dimension-12 PC-5143 certificates."""

import sys
from pathlib import Path

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from check_witness import require


def echelon(rows, p):
    """Sparse elimination. Store normalized pivot rows without their pivots."""
    pivots = {}
    for source in rows:
        row = {j: v % p for j, v in source.items() if v % p}
        while row:
            i = max(row)
            c = row.pop(i)
            if i not in pivots:
                inv = pow(c, -1, p)
                pivots[i] = {j: v * inv % p for j, v in row.items()}
                break
            for j, v in pivots[i].items():
                x = (row.get(j, 0) - c * v) % p
                if x:
                    row[j] = x
                else:
                    row.pop(j, None)
    return pivots


def restrict_to_kernel(rows, size, p):
    pivots = echelon(rows, p)
    free = [i for i in range(size) if i not in pivots]
    forms = []
    for i in range(size):
        if i in pivots:
            forms.append(
                tuple(
                    -sum(v * forms[j][k] for j, v in pivots[i].items()) % p
                    for k in range(len(free))
                )
            )
        else:
            forms.append(tuple(int(i == j) for j in free))
    for row in rows:
        require(
            all(
                sum(v * forms[j][k] for j, v in row.items()) % p == 0
                for k in range(len(free))
            ),
            "kernel check",
        )
    return forms
