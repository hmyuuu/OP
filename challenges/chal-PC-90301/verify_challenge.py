"""Exact checks for the two distinct strict inclusions cited on PC-90301.

Default mode is offline and uses only the standard library. Optional snapshots
identify the sources for manual inspection. They do not prove an attribution.
"""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path

PDF_DIGESTS = {
    "1006.2502.pdf": "99f3fc3dc2ca87632c83b429c290782ac3870b9f8298472c12d8a686609af1fa",
    "1110.3757.pdf": "582043ff367f829546808e6a5d02f71e5b32800a99958be81436de5507b831f7",
    "1310.4790.pdf": "1ae9d7680cf015b362c281760a0d7d5cdc1ebccc6811d8739a36300c403139bf",
}
BEST_KNOWN = "35620b0279346e92bf1e0e6e6d1203255e00a79867a7f5e2d1e21dc7c1e78044"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def snapshots(shard, pdf_dir):
    if shard:
        card = json.loads(shard.read_bytes())["PC-090301"]
        field = card["best_known"]
        check(card["no"] == 90301 and "1006.2502" in field, "Wrong card or citation")
        check(sha256(field.encode()).hexdigest() == BEST_KNOWN, "Reinspect changed card")
        print("MATCH  PC-90301 best_known field")
    if pdf_dir:
        for name, digest in PDF_DIGESTS.items():
            data = (pdf_dir / name).read_bytes()
            check(sha256(data).hexdigest() == digest, "Reinspect changed " + name)
            print("MATCH ", name)


def image_on_units(parameters, entries):
    """Apply a tensor product of qubit depolarizers to a sparse input matrix.

    Entries are keyed by pairs of bit strings. On |a><b|, D_t returns
    t |a><b| + [a=b](1-t) I/2. No floating point operations are used.
    """
    result = {}
    for (row, col), coefficient in entries.items():
        factors = []
        for t, a, b in zip(parameters, row, col):
            if a == b:
                factors.append([(a, a, (1 + t) / 2), (1-a, 1-a, (1 - t) / 2)])
            else:
                factors.append([(a, b, t)])
        for term in product(*factors):
            indices = tuple(x[0] for x in term), tuple(x[1] for x in term)
            value = coefficient
            for _, _, factor in term:
                value *= factor
            result[indices] = result.get(indices, 0) + value
    return result


def minus_expectation(state, a, b):
    """Expectation of the first-qubit partial transpose on (|a>-|b>)/sqrt(2)."""
    def pt(x, y):
        return state.get(((y[0],) + x[1:], (x[0],) + y[1:]), 0)
    return (pt(a, a) + pt(b, b) - pt(a, b) - pt(b, a)) / 2


def cat_projector(n):
    return {(a, b): F(1, 2) for a, b in product([(0,) * n, (1,) * n], repeat=2)}


def two_but_not_three():
    q = F(4, 7)
    # Schmidt form sqrt(s)|00> + sqrt(1-s)|11>. The off-diagonal
    # coupling after partial transpose is q^2 sqrt(s(1-s)) <= q^2/2.
    margin = (1 - q*q) / 4 - q*q / 2
    pair = image_on_units((q, q), cat_projector(2))
    check(margin == minus_expectation(pair, (0, 1), (1, 0)) == F(1, 196),
          "Two-party PPT margin mismatch")
    triple = image_on_units((q,) * 3, cat_projector(3))
    ghz = minus_expectation(triple, (1, 0, 0), (0, 1, 1))
    check(ghz == (1 - q*q - 4*q**3) / 8 == F(-25, 2744), "GHZ witness mismatch")
    print(f"q={q}  p={1-q}  worst two-qubit PPT margin={margin}  GHZ PT value={ghz}")
    print("PASS  2-LEA, fails 3-LEA")


def three_but_not_eb():
    q = F(7, 15)
    identity, plus, minus = F(1), F(1, 3), F(-1, 3)
    # Each +/- channel measures a uniformly chosen Pauli axis and
    # prepares the same/opposite eigenstate. Only one site can be untouched.
    mixture = []
    for weight, factors in [(108, (identity, plus, plus)),
                            (16, (plus, minus, minus)),
                            (1, (identity, minus, minus))]:
        for perm in permutations(factors):
            check(sum(t in (plus, minus) for t in perm) >= 2, "Too few EB factors")
            mixture.append((F(weight, 125 * 6), perm))
    check(all(w > 0 for w, _ in mixture) and sum(w for w, _ in mixture) == 1,
          "Invalid convex combination")
    basis = list(product((0, 1), repeat=3))
    count = 0
    for row, col in product(basis, repeat=2):
        unit = {(row, col): F(1)}
        lhs = image_on_units((q,) * 3, unit)
        rhs = {}
        for weight, factors in mixture:
            for index, value in image_on_units(factors, unit).items():
                rhs[index] = rhs.get(index, 0) + weight * value
        check(lhs == rhs, f"Decomposition fails on {row}, {col}")
        count += 1
    check(count == 64, "Incomplete matrix-unit basis")
    choi = image_on_units((identity, q), cat_projector(2))
    value = minus_expectation(choi, (0, 1), (1, 0))
    check(value == (1 - 3*q) / 4 == F(-1, 10), "Choi witness mismatch")
    print(f"q={q}  p={1-q}  convex identity={count}/64 matrix units  Choi PT value={value}")
    print("PASS  3-LEA, fails EB")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shard", type=Path, help="Optional copy of 4515.json")
    parser.add_argument("--pdf-dir", type=Path, help="Optional directory of the three PDFs")
    args = parser.parse_args()
    snapshots(args.shard, args.pdf_dir)
    two_but_not_three()
    three_but_not_eb()
