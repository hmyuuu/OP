#!/usr/bin/env python3
"""Exact finite checks for the PC-7284 counterexample. See challenge.md for the proof."""

import os
from fractions import Fraction
from itertools import combinations, product

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rank(rows):
    """Gaussian elimination over the rationals, including rectangular matrices."""
    a = [list(map(Fraction, row)) for row in rows]
    r = 0
    for col in range(len(a[0])):
        pivot = next((i for i in range(r, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[pivot], a[r] = a[r], a[pivot]
        for i in range(r + 1, len(a)):
            ratio = a[i][col] / a[r][col]
            if ratio:
                a[i] = [x - ratio * y for x, y in zip(a[i], a[r])]
        r += 1
    return r


# One-based indices. A sparse entry (r,s) means the Gaussian integer r + i*s.
def hermitian_basis(indices):
    for i in indices:
        yield {(i, i): (1, 0)}
    for i, j in combinations(indices, 2):
        yield {(i, j): (1, 0), (j, i): (1, 0)}
        yield {(i, j): (0, -1), (j, i): (0, 1)}


def trace_product(x, y):
    real = imag = 0
    for (i, j), (a, b) in x.items():
        c, d = y.get((j, i), (0, 0))
        real += a*c - b*d
        imag += a*d + b*c
    return real, imag


def functional(x, h):
    a, b = trace_product(x, h)
    check(b == 0, "non-real Hermitian pairing")
    return a


def commutator_form(x, y, spectrum):
    # Im Tr(DXY) = Tr(D[X,Y])/(2i) on Hermitian arguments.
    total = 0
    for (i, j), (a, b) in x.items():
        c, d = y.get((j, i), (0, 0))
        total += spectrum[i-1] * (a*d + b*c)
    return total


def gram_imag(x, y, jumps):
    value = 0
    for jump in jumps:
        a, b = trace_product(x, jump)
        c, d = trace_product(y, jump)
        value += a*d - b*c
    return value


def check_witness():
    jumps = [{(a, b): (scale, 0)} for a, scale in [(3, 1), (4, 2), (5, 2)]
             for b in range(1, 6)]
    jumps.append({(3, 3): (1, 0), (1, 3): (0, 1), (3, 1): (0, 1)})
    diagonal = (0, 0, 1, 4, 4)
    b = {(3, 3): (1, 0)}
    c = {(1, 3): (1, 0), (3, 1): (1, 0)}
    basis = list(hermitian_basis(range(1, 6)))
    check(rank([[functional(x, y) for y in basis] for x in basis]) == 25,
          "incomplete Hermitian basis")
    print("PC-7284 | exact integer and rational arithmetic")
    print("Plant dimension 5 | jumps 16 | required protected dimension >= 3")

    def wedge(x, y):
        return (functional(x, b) * functional(y, c)
                - functional(x, c) * functional(y, b))

    for x, y in product(basis, repeat=2):
        check(gram_imag(x, y, jumps) == commutator_form(x, y, diagonal) + wedge(x, y),
              "Gram identity failed")
    print("Imaginary Gram identity verified on all 625 Hermitian basis pairs.")
    check(rank([[wedge(x, y) for y in basis] for x in basis]) == 2, "wedge rank")
    print("Extra jump gives a rank-2 form, hence rank <= 2 on any subspace.")

    # In an eigenbasis of the compression, every off-diagonal pair gives an
    # independent 2x2 alternating block with entry lambda_i - lambda_j.
    # Check its coefficients for each diagonal matrix unit, so this holds
    # for arbitrary real eigenvalues. The two diagonal directions vanish.
    pairs = list(combinations(range(1, 4), 2))
    traceless = [{(i, i): (1, 0), (3, 3): (-1, 0)} for i in (1, 2)]
    traceless.extend(list(hermitian_basis(range(1, 4)))[3:])
    check(rank([[functional(x, y) for y in traceless] for x in traceless]) == 8,
          "incomplete traceless basis")
    for k in (1, 2, 3):
        d = tuple(int(k == i) for i in (1, 2, 3))
        model = [[0]*8 for _ in range(8)]
        for p, (i, j) in enumerate(pairs):
            t = 2 + 2*p
            model[t][t+1] = d[i-1] - d[j-1]
            model[t+1][t] = -model[t][t+1]
        actual = [[commutator_form(x, y, d) for y in traceless] for x in traceless]
        check(actual == model, "incorrect eigenvalue block")
    # Labels encode equality patterns of three ordered eigenvalues.
    patterns = [(0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 2)]
    ranks = [2*sum(d[i-1] != d[j-1] for i, j in pairs) for d in patterns]
    check(ranks == [0, 4, 4, 6], "multiplicities")
    print("All spectral coefficients verified. Ranks for aaa, aab, abb, abc =", ranks)
    print("Cancellation requires a scalar compression of D.")

    # A rank-3 compression intersects both three-dimensional spectral halves.
    # With scalar value 1, a vector supported on 1,2,3 must lie along e3.
    # Projection to 1,2,3 is injective, hence onto, since 4,5 have values > 1.
    low, high = diagonal[:3], diagonal[2:]
    check(3 + len(low) > 5 and 3 + len(high) > 5, "intersection")
    check(max(low) == min(high) == 1, "median")
    check(max(diagonal[:2]) < 1 < min(diagonal[3:]), "strict sides")
    print("Scalar value 1 forces e3 and a vector w = e1 + z, z in span(e4,e5).")

    # For every such complex z, ww* lies in Herm{1,4,5}. Both B,C vanish
    # there. The z-dependent part of Y also pairs to zero with both.
    invisible = list(hermitian_basis([1, 4, 5]))
    for j in (4, 5):
        invisible.extend(list(hermitian_basis([3, j]))[2:])
    check(all(functional(a, h) == 0 for a in invisible for h in (b, c)),
          "residual depends on free coordinates")
    # X = B - ww*/||w||^2, Y = e3 w* + w e3*. Only B,C contribute.
    check(wedge(b, c) == 2, "missing obstruction")
    print("All free coordinates cancel. Required zero imaginary pairing equals 2.")
    print("PASS | No protected three-plane under the stated diffusive feedback model.")


if __name__ == "__main__":
    check_witness()
