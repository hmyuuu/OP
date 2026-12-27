"""Offline, single-threaded check of the three-trit qutrit code.

Run with python3 -B -IS -W error verify_proposal.py. All matrix entries
below are integers in Z[w], w^2+w+1=0. Matrices store 3 times each effect.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from typing import NamedTuple

if not __debug__:
    raise RuntimeError("Run without -O or -OO so all verification checks execute")


class E(NamedTuple):
    """a + b*w, with w a nonreal cube root of unity."""

    a: int
    b: int = 0

    def __add__(self, other):
        return E(self.a + other.a, self.b + other.b)

    def __mul__(self, other):
        a, b = self
        c, d = other
        return E(a*c - b*d, a*d + b*c - b*d)

    def conj(self):
        return E(self.a - self.b, -self.b)


R = range(3)
PHASE = E(1), E(0, 1), E(-1, -1)
WORDS = tuple(product(R, repeat=3))


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in R) for i in R)


def add(*terms):
    return matrix(lambda i, j: sum((a[i][j] for a in terms), E(0)))


def mul(a, b):
    return matrix(lambda i, j: sum((a[i][k]*b[k][j] for k in R), E(0)))


def trace(a):
    return sum((a[i][i] for i in R), E(0))


def three(a):
    return matrix(lambda i, j: E(3)*a[i][j])


IDENTITY = matrix(lambda i, j: E(int(i == j)))
ZERO = matrix(lambda i, j: E(0))
COMPUTATIONAL = tuple(matrix(lambda i, j: E(3*int(i == j == b))) for b in R)


def basis(a):
    # 3 |v><v| for v_j = w^(a j^2 + b j) / sqrt(3).
    def projector(b):
        v = [PHASE[(a*j*j + b*j) % 3] for j in R]
        return matrix(lambda i, j: v[i]*v[j].conj())

    return tuple(projector(b) for b in R)


def check_bases(bases):
    for setting in bases:
        assert len(setting) == 3
        assert add(*setting) == three(IDENTITY), "incomplete measurement"
        for p in setting:
            assert matrix(lambda i, j: p[j][i].conj()) == p
            assert mul(p, p) == three(p) and trace(p) == E(3)
        for p, q in combinations(setting, 2):
            assert mul(p, q) == ZERO
    for left, right in combinations(bases, 2):
        for p, q in product(left, right):
            assert trace(mul(p, q)) == E(3), "biased pair"


def coefficients(m):
    """Return (trace, sum of principal 2-minors, determinant) of m/3."""
    (a, b, c), (d, e, f), (g, h, i) = m
    minor = a*e + a*i + e*i + E(-1)*(b*d + c*g + f*h)
    det = a*e*i + b*f*g + c*d*h + E(-1)*(c*e*g + b*d*i + a*f*h)
    values = (trace(m), minor, det)
    assert all(v.b == 0 for v in values), "nonreal characteristic polynomial"
    return tuple(Q(v.a, 3**k) for k, v in enumerate(values, 1))


def histogram(settings):
    return Counter(coefficients(add(*picks)) for picks in product(*settings))


def score_coefficients(counts):
    # For det=0 the eigenvalues are 0,1,2. For det=1/3 the top is
    # 1+r, with r the unique root above 1 of 3*r^3-3*r-1.
    low, high = (3, 2, 0), (3, 2, Q(1, 3))
    assert set(counts) == {low, high} and sum(counts.values()) == len(WORDS)
    n, m = counts[low], counts[high]
    denom = 3*len(WORDS)
    coeffs = Q(2*n + m, denom), Q(m, denom)
    assert coeffs == (Q(4, 9), Q(2, 9)), "incorrect score weights"
    return coeffs


def check_score(coeffs, lower, upper):
    offset, slope = coeffs
    lo, hi = (lower - offset)/slope, (upper - offset)/slope

    def f(t):
        return 3*t**3 - 3*t - 1

    # f'(t) >= 6 on [1,infinity), so no root lies above the one bracketed.
    assert 1 < lo < hi and f(lo) < 0 < f(hi), "invalid cubic bracket"


def check_small_cases(bases):
    # Each pair gives t(t^2-2t+2/3), hence top eigenvalue 1+1/sqrt(3).
    for pair in combinations(bases, 2):
        assert histogram(pair) == {(2, Q(2, 3), 0): 9}
    # Rational brackets for the two-letter score and the general upper
    # bound in Corollary 1, after isolating 1/sqrt(3) and squaring.
    for left, right, n, k in [(78867513, 78867514, 2, 1),
                               (71823351, 71823352, 3, 2)]:
        a, b = ((n*Q(v, 10**8) - 1)/k for v in (left, right))
        assert 0 < a < b and a*a < Q(1, 3) < b*b
    # Repeated computational basis. The top eigenvalue counts matches
    # with the most frequent letter, including the all-distinct ties.
    assert histogram((bases[0],)*3) == {(3, 0, 0): 3, (3, 2, 0): 18, (3, 3, 1): 6}
    repeated = Q(sum(max(x.count(a) for a in R) for x in WORDS), 81)
    assert repeated == Q(17, 27)

    # A classical three-symbol message selects one of three response
    # strings. Permuting message labels is immaterial. For each input
    # the best encoder selects the string matching the most coordinates.
    matches = [[sum(a == b for a, b in zip(x, y)) for y in WORDS] for x in WORDS]
    decoders = combinations_with_replacement(range(len(WORDS)), 3)
    scores = [sum(max(row[i], row[j], row[k]) for row in matches)
              for i, j, k in decoders]
    assert len(scores) == 3654 and Q(max(scores), 81) == repeated


def reject(name, reason, check, *args):
    try:
        check(*args)
    except AssertionError as exc:
        if str(exc) != reason:
            raise
        print(f"PASS negative control | {name} rejected")
    else:
        raise AssertionError(f"Mutation accepted: {name}")


def main():
    print("Scope: fixed qutrit measurements, exact achievable score and finite controls.")
    print("No optimization over all POVMs and no certification of numerical SDP output.")
    bases = (COMPUTATIONAL, basis(0), basis(1), basis(2))
    check_bases(bases)
    print("PASS 12 rank-one projectors, 4 resolutions of identity, 54 unbiased pairs")
    counts = histogram(bases[:3])
    assert counts == {(3, 2, 0): 9, (3, 2, Q(1, 3)): 18}
    for triple in combinations(bases, 3):
        assert histogram(triple) == counts
    print("PASS all 4 triples | 9 words: t^3-3t^2+2t | 18 words: t^3-3t^2+2t-1/3")
    coeffs = score_coefficients(counts)
    lower = Q("0.697146231689612")
    upper = Q("0.697146231689613")
    check_score(coeffs, lower, upper)
    print("PASS 3*r^3-3*r-1 = 0, r > 1 | score = (4+2*r)/9")
    print("PASS 0.697146231689612 < score < 0.697146231689613")
    check_small_cases(bases)
    print("PASS all 6 basis pairs | 0.78867513 < two-trit score < 0.78867514")
    print("PASS 0.71823351 < Corollary 1 upper bound < 0.71823352")
    print("PASS repeated basis and best of 3654 classical decoder multisets | 17/27")
    a, b, _ = bases[0]
    reject("duplicated outcome", "incomplete measurement", check_bases, ((a, b, a),))
    reject("duplicated setting", "biased pair", check_bases, (bases[0],)*2)
    bad = {(3, 2, 0): 18, (3, 2, Q(1, 3)): 9}
    reject("swapped multiplicities", "incorrect score weights", score_coefficients, bad)
    reject("shifted interval", "invalid cubic bracket", check_score, coeffs,
           upper, upper + (upper - lower))
    print("PASS all checks")


if __name__ == "__main__":
    main()
