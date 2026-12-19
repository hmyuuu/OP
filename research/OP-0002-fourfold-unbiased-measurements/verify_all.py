#!/usr/bin/env python3
"""Exact checks for nonbinary algebraic fourfold unbiasedness. See README.md."""

if not __debug__:
    raise RuntimeError("Run without -O")

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
import json
from math import factorial
import sys


def require(test, message):
    if not test:
        raise ValueError(message)


# Matrices over Z[i]. Every entry (x,y) denotes x + i*y. No machine floats.
ZERO, ONE, IM = (0, 0), (1, 0), (0, 1)


def matrix(d, entry):
    return tuple(tuple(entry(i, j) for j in range(d)) for i in range(d))


def eye(d, value=1):
    return matrix(d, lambda i, j: (value, 0) if i == j else ZERO)


def scale(k, a):
    return tuple(tuple((k*x, k*y) for x, y in row) for row in a)


def add(*args):
    def total(cells):
        return sum(x for x, _ in cells), sum(y for _, y in cells)
    return tuple(tuple(total(xs) for xs in zip(*rows)) for rows in zip(*args))


def adjoint(a):
    return tuple(tuple((x, -y) for x, y in col) for col in zip(*a))


def dot(row, col):
    # Bilinear, including for complex arguments.
    x = y = 0
    for (a, b), (c, d) in zip(row, col):
        x += a*c - b*d
        y += a*d + b*c
    return x, y


def mul(a, b):
    cols = tuple(zip(*b))
    return tuple(tuple(dot(row, col) for col in cols) for row in a)


def trace(a):
    diag = [row[i] for i, row in enumerate(a)]
    return sum(x for x, _ in diag), sum(y for _, y in diag)


def pvm_checks(settings, den):
    """Numerators of the effects have common positive denominator den."""
    n, d = len(settings[0]), len(settings[0][0])
    require(d >= n and d % n == 0, "dimension must be a positive multiple of n")
    rank = d // n
    for s, pvm in enumerate(settings):
        require(add(*pvm) == eye(d, den), f"setting {s} is incomplete")
        for a, p in enumerate(pvm):
            tag = f"setting {s}, outcome {a}"
            require(adjoint(p) == p, f"non-Hermitian effect at {tag}")
            require(mul(p, p) == scale(den, p), f"non-projector at {tag}")
            require(trace(p) == (den*rank, 0), f"incorrect rank at {tag}")
            for b in range(a):
                require(mul(p, pvm[b]) == eye(d, 0), f"nonorthogonal outcomes at {tag}, {b}")


def check_order(settings, den, order):
    """Check all anchors of every subtuple of the indicated size, Eq. (4)."""
    n = len(settings[0])
    count = 0
    for subset in combinations(range(len(settings)), order):
        for outcomes in product(range(n), repeat=order):
            chosen = [settings[s][a] for s, a in zip(subset, outcomes)]
            for fixed, p in enumerate(chosen):
                others = chosen[:fixed] + chosen[fixed+1:]
                terms = []
                for word in permutations(others):
                    term = p
                    for item in word:
                        term = mul(term, item)
                    terms.append(mul(term, p))
                # The sandwich has order+1 factors. Clear both denominators.
                lhs = scale(n**(order-1), add(*terms))
                rhs = scale(factorial(order-1) * den**order, p)
                if lhs != rhs:
                    raise ValueError(f"order {order} failed at settings {subset}, "
                                     f"outcomes {outcomes}, anchor {subset[fixed]}")
                count += 1
    return count


# E = (I, i sigma_x, -i sigma_y, i sigma_z) in Eq. (14).
I2 = eye(2)
EX = ((ZERO, IM), (IM, ZERO))
EY = ((ZERO, (-1, 0)), (ONE, ZERO))
EZ = ((IM, ZERO), (ZERO, (0, -1)))
H = ((1, 1, 1, 1), (1, -1, 1, -1),
     (1, 1, -1, -1), (1, -1, -1, 1))


def hadamard_pvm(blocks):
    result = []
    for b in range(4):
        # W is twice the isometry in Eq. (11), so WW* = 4 times the effect.
        w = tuple(row for a in range(4) for row in scale(H[a][b], blocks[a]))
        result.append(mul(w, adjoint(w)))
    return tuple(result)


def reference():
    p = tuple(matrix(8, lambda i, j: (4, 0) if i == j and i//2 == a else ZERO)
              for a in range(4))
    q = hadamard_pvm((I2,)*4)
    r = hadamard_pvm((I2, EX, EY, EZ))
    t = hadamard_pvm((I2, EY, EZ, EX))
    return p, q, r, t


def moments(settings):
    hist = Counter()
    for chosen in product(*settings):
        s = add(*chosen)
        s2 = mul(s, s)
        x, y = trace(mul(s2, s2))
        assert y == 0
        hist[Fraction(x, 4**4)] += 1
    # Count cyclic words using one, two, three or four distinct settings.
    n, rank = 4, 2
    forced = rank * (4 + 6*(Fraction(12, n) + Fraction(2, n*n))
                     + 4*Fraction(36, n*n) + Fraction(24, n**3))
    assert forced == Fraction(257, 4)
    assert hist == {64: 192, 65: 64} and forced not in hist
    print(f"Eq. (C3) fourth moments: 64 x {hist[64]}, 65 x {hist[65]}; required {forced}")


def binary_test():
    # Four anticommuting involutions X⊗I, Y⊗I, Z⊗X, Z⊗Y.
    x = ((ZERO, ONE), (ONE, ZERO))
    y = ((ZERO, (0, -1)), (IM, ZERO))
    z = ((ONE, ZERO), (ZERO, (-1, 0)))

    def kron(a, b):
        return matrix(4, lambda i, j: dot((a[i//2][j//2],), (b[i%2][j%2],)))

    settings = tuple((add(eye(4), g), add(eye(4), scale(-1, g)))
                     for g in (kron(x, I2), kron(y, I2), kron(z, x), kron(z, y)))
    pvm_checks(settings, 2)
    assert [check_order(settings, 2, k) for k in (2, 3, 4)] == [48, 96, 64]
    print("Binary positive control only: all 64 fourth-order identities verified")


def bareiss(rows):
    """Integer determinant by fraction-free elimination with exact division."""
    a = [list(row) for row in rows]
    size = len(a)
    assert size and all(len(row) == size for row in a)
    sign = previous = 1
    for k in range(size-1):
        pivot = next((i for i in range(k, size) if a[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign *= -1
        diag = a[k][k]
        for row in a[k+1:]:
            left = row[k]
            for j in range(k+1, size):
                row[j], remainder = divmod(diag*row[j] - left*a[k][j], previous)
                assert remainder == 0
            row[k] = 0
        previous = diag
    return sign*a[-1][-1]


def extension_matrix(qs, left, right):
    """Rows (a,b,i,j), columns (s,t). Apply the six words to matrix unit (s,t).

    q, left and right are 4 times the projectors. The anchor selects block a.
    A mixed block Y maps the right irreducible summand to the left one.
    """
    rows = []
    for a, q in product(range(4), qs):
        bl = add(mul(q, left), mul(left, q))
        br = add(mul(q, right), mul(right, q))
        for i, j in product((2*a, 2*a+1), repeat=2):
            rows.append([dot((bl[i][s], ONE if i == s else ZERO, q[i][s], left[i][s]),
                             (ONE if j == t else ZERO, br[t][j], right[t][j], q[t][j]))
                         for s, t in product(range(8), repeat=2)])
    assert len(rows) == 64 and all(len(row) == 64 for row in rows)
    return rows


def crosscheck(m, qs, left, right):
    """Compare one dense probe with a direct expansion of all six products."""
    y = matrix(8, lambda i, j: (8*i+j+1, i*j-3*j+2))
    v = tuple(x for row in y for x in row)
    expected = []
    for q in qs:
        expected.append(add(mul(mul(q, left), y), mul(mul(left, q), y),
                            mul(mul(q, y), right), mul(mul(left, y), q),
                            mul(mul(y, q), right), mul(mul(y, right), q)))
    got = [dot(row, v) for row in m]
    assert got == [a[i][j] for k in range(4) for a in expected
                   for i, j in product((2*k, 2*k+1), repeat=2)]


def pilot(qs):
    # Include arbitrary off-diagonal maps between opposite signs. See pilot.md.
    blocks = {}
    for sign in (1, -1):
        e = (I2, EX, EY, scale(sign, EZ))
        for u, v in product(e, repeat=2):
            assert add(mul(u, adjoint(v)), mul(v, adjoint(u))) == eye(2, 2*int(u == v))
        blocks[sign] = hadamard_pvm(e)
    for a, b in product(blocks, repeat=2):
        m = []
        for left, right in zip(blocks[a], blocks[b]):
            part = extension_matrix(qs, left, right)
            crosscheck(part, qs, left, right)
            m.extend(part)
        assert len(m) == 256
        gram = mul(adjoint(m), m)
        assert gram == adjoint(gram) and all(y == 0 for row in gram for _, y in row)
        det = bareiss([[x for x, _ in row] for row in gram])
        if a == b:
            assert det == 2**384 * 3**47 * 11**18 * 19**15
            factors = "2^384 * 3^47 * 11^18 * 19^15"
        else:
            assert det == 2**452 * 3**28 * 5**12 * 61**12
            factors = "2^452 * 3^28 * 5^12 * 61^12"
        print(f"Pilot signs ({a:+d},{b:+d}): rank 64/64, det(M* M) = {factors}")


def distinct_keys(items):
    value = dict(items)
    require(len(value) == len(items), "duplicate JSON key")
    return value


def parse_witness(raw):
    w = json.loads(raw, object_pairs_hook=distinct_keys)
    require(type(w) is dict and set(w) == {"denominator", "settings"}, "unexpected schema")
    den = w["denominator"]
    require(type(den) is int and den > 0, "positive integer denominator required")
    settings = w["settings"]
    require(type(settings) is list and len(settings) == 4, "four settings required")
    require(type(settings[0]) is list and len(settings[0]) >= 3, "need n >= 3")
    n = len(settings[0])
    require(type(settings[0][0]) is list, "matrix required")
    d = len(settings[0][0])
    require(d >= n and d % n == 0, "invalid dimension")
    for pvm in settings:
        require(type(pvm) is list and len(pvm) == n, "inconsistent outcome counts")
        for mat in pvm:
            require(type(mat) is list and len(mat) == d, "bad matrix height")
            for row in mat:
                require(type(row) is list and len(row) == d, "bad matrix width")
                for z in row:
                    require(type(z) is list and len(z) == 2 and all(type(t) is int for t in z),
                            "entry must be an integer pair")
    return tuple(tuple(tuple(tuple(map(tuple, row)) for row in mat)
                       for mat in pvm) for pvm in settings), den


def verify_witness(raw):
    settings, den = parse_witness(raw)
    pvm_checks(settings, den)
    for k in (2, 3, 4):
        count = check_order(settings, den, k)
        print(f"Candidate order {k}: {count} identities verified")
    print(f"Nonbinary witness verified for n={len(settings[0])}, d={len(settings[0][0])}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--candidate", metavar="PATH", help="check a Gaussian-rational witness")
    mode.add_argument("--fail-control", action="store_true", help="reject Eq. (C3) as order four")
    mode.add_argument("--example", action="store_true", help="print Eq. (C3) as JSON and exit")
    args = parser.parse_args()
    ref = reference()
    example = json.dumps({"denominator": 4, "settings": ref}, separators=(",", ":"))
    if args.example:
        print(example)
        return
    if args.candidate is not None:
        with open(args.candidate, encoding="utf-8") as stream:
            verify_witness(stream.read())
    elif args.fail_control:
        verify_witness(example)
        raise RuntimeError("negative control unexpectedly accepted")
    else:
        assert parse_witness(example) == (ref, 4)
        pvm_checks(ref, 4)
        assert check_order(ref, 4, 2) == 192
        assert check_order(ref, 4, 3) == 768
        print("Eq. (C3): 4 PVMs, n=4, d=8, r=2; 192 pair and 768 triple identities verified")
        moments(ref)
        try:
            check_order(ref, 4, 4)
        except ValueError as error:
            assert str(error).startswith("order 4 failed")
            print("Expected rejection:", error)
        else:
            raise AssertionError("Eq. (C3) passed order four")
        binary_test()
        pilot(ref[1])
    print("PASS")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        print(f"REJECT: {exc}", file=sys.stderr)
        sys.exit(1)
