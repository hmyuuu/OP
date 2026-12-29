#!/usr/bin/env python3
"""PC-3286. Exact two-photon output-mode test. Python 3, standard library only."""

import argparse
from fractions import Fraction as Q
from itertools import product


CZ = (1, 1, 1, -1)  # 00, 01, 10, 11
PAIRS = tuple(product(range(3), repeat=2))
U = tuple(Q(1, 3) for _ in PAIRS)  # two identical flat three-bin pulses
CASES = ("witness", "ideal", "wrong-phase", "orthogonal", "bad-norm")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def dot(a, b):
    """Real vectors throughout. The spectral bound also covers complex targets."""
    return sum(x * y for x, y in zip(a, b))


def outputs(case):
    """Each row is the full spectral vector accompanying one unchanged path label."""
    s = (1, 1, 1) if case == "ideal" else (1, -1, 1)
    v = tuple(Q(s[j] * s[k], 3) for j, k in PAIRS)
    if case == "orthogonal":
        # Symmetric, unit norm, zero overlap with U.
        v = tuple(Q((1, -1, 0)[j] * (1, -1, 0)[k], 2) for j, k in PAIRS)
    if case == "bad-norm":
        v = tuple(2 * x for x in v)
    phase = 1 if case == "wrong-phase" else -1
    return (U, U, U, tuple(phase * x for x in v))


def scores(case):
    rows = outputs(case)
    # Different logical outputs are orthogonal by their paths. Thus these
    # are exactly the four nontrivial entries of the isometry test V*V = I.
    require(all(dot(r, r) == 1 for r in rows), "output map is not an isometry")
    coherence = dot(rows[0], rows[3])
    # Remove the ideal path CZ. For p_i = |psi_i|^2 the residual spectral
    # amplitude is sum_i p_i b_i. Compute its second moment in all 9 modes.
    b = [tuple(sign * x for x in r) for sign, r in zip(CZ, rows)]
    d = len(b)
    bins = range(len(U))
    # Complex Haar input probabilities are uniform on the simplex.
    moments = [[Q(1 + (i == j), d * (d + 1)) for j in range(d)] for i in range(d)]
    kernel = [
        [sum(moments[i][j] * b[i][m] * b[j][n]
             for i, j in product(range(d), repeat=2)) for n in bins]
        for m in bins
    ]
    path = sum(kernel[m][m] for m in bins)
    fixed = dot(U, [dot(row, U) for row in kernel])
    # For any unit joint output pulse w, (w* K w)^2 <= Tr(K^2).
    cap2 = sum(kernel[m][n] * kernel[n][m] for m, n in product(bins, repeat=2))
    # Independent check from the diagonal Kraus operators indexed by bins.
    process = sum((sum(column) / d) ** 2 for column in zip(*b))
    require((d + 1) * path == d * process + 1, "Kraus cross-check failed")
    require(0 <= fixed <= path <= 1 and fixed**2 <= cap2 <= path**2,
            "inconsistent moment matrix")
    return coherence, path, fixed, cap2, process


def certify(case):
    coherence, path, fixed, cap2, process = scores(case)
    require(coherence < 0, "no nonzero pi-phase coherence")
    require(2 * path**2 > 1, "path fidelity does not pass")
    require(2 * cap2 < 1, "strict common-mode failure is not certified")
    require(2 * process**2 < 1, "process fidelity does not fail")
    return coherence, path, fixed, cap2, process


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASES, default="witness",
                        help="selecting a negative control should exit nonzero")
    case = parser.parse_args().case
    try:
        result = certify(case)
    except ValueError as error:
        parser.exit(1, f"REJECTED {case}: {error}\n")
    require(case == "witness", "a negative control was accepted")
    require(result == (Q(-1, 9), Q(11, 15), Q(257, 405), Q(313, 675), Q(2, 3)),
            "computed values differ from the written certificate")
    coherence, path, fixed, cap2, process = result
    print("PC-3286 | exact rational arithmetic | 4 paths x 9 joint spectral bins")
    print(f"Isometry verified. 00/11 coherence multiplier = {coherence} (phase pi)")
    print(f"Path Haar fidelity = {path}, squared = {path**2} > 1/2: PASS")
    print(f"Input-pulse Haar fidelity = {fixed}: FAIL")
    print(f"Every common pulse: fidelity squared <= Tr(K^2) = {cap2} < 1/2: FAIL")
    print(f"Path Choi overlap = {process}. Haar relation verified.")
    controls = {
        "ideal": "strict common-mode failure is not certified",
        "wrong-phase": "no nonzero pi-phase coherence",
        "orthogonal": "no nonzero pi-phase coherence",
        "bad-norm": "output map is not an isometry",
    }
    for name, expected in controls.items():
        try:
            certify(name)
        except ValueError as error:
            require(str(error) == expected, f"unexpected failure for {name}")
            print(f"Negative control {name}: REJECTED ({error})")
        else:
            raise RuntimeError(f"negative control passed: {name}")
    print("RESULT: CHALLENGE CONFIRMED")


if __name__ == "__main__":
    main()
