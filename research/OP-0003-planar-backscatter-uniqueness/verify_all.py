#!/usr/bin/env python3
"""Exact checks for planar backscattering. No PDE solver or network access."""
import argparse
import json
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path

if not __debug__:
    raise SystemExit("Refusing optimized Python: run without -O or -OO.")

ZERO = (F(0), F(0))


def parse_rows(data):
    """Terms (c+i*d)/h times z**a conjugate(z)**b, on the unit disk."""
    if type(data) is not list or not data:
        raise ValueError("expected a nonempty list")
    terms = {}
    for row in data:
        if type(row) is not list or len(row) != 5 or any(type(t) is not int for t in row):
            raise ValueError("expected five integers")
        a, b, c, d, h = row
        if min(a, b) < 0 or h <= 0:
            raise ValueError("invalid exponent or denominator")
        if (a, b) in terms or c == d == 0:
            raise ValueError("repeated or zero term")
        terms[a, b] = F(c, h), F(d, h)
    return terms


def moments(terms):
    """Return only nonzero averages. Index m<0 denotes the test conjugate(z)**(-m)."""
    sums = {}
    for (a, b), (x, y) in terms.items():
        # Angular integration kills every test except m=b-a.
        m = b - a
        u, v = sums.get(m, ZERO)
        divisor = 1 + max(a, b)
        sums[m] = u + x / divisor, v + y / divisor
    return {m: value for m, value in sums.items() if value != ZERO}


def disk(x, y):
    """Cartesian monomial average on the unit disk, from polar integration."""
    if x % 2 or y % 2:
        return F(0)
    a, b = x // 2, y // 2
    return F(factorial(2*a)*factorial(2*b),
             4**(a+b)*factorial(a)*factorial(b)*factorial(a+b+1))


def expanded(a, b):
    """Independent binomial expansion of (x+i*y)**a (x-i*y)**b."""
    value = F(0)
    for j in range(a + 1):
        for k in range(b + 1):
            if (j+k) % 2 == 0:
                sign = (-1)**(k + (j+k)//2)
                value += sign*comb(a, j)*comb(b, k)*disk(a+b-j-k, j+k)
    return value  # Odd y powers have zero integral, so the mean is real.


def check_gram(matrix):
    basis = [(0, 0), (1, 0), (0, 1)]
    expected = [[disk(a+c, b+d) for c, d in basis] for a, b in basis]
    if matrix != expected:
        raise ValueError("wrong affine moments")
    assert matrix[0][0]*matrix[1][1]*matrix[2][2] == F(1, 16)


def average(poly):
    """Unit disk average of a polynomial in s=|z|**2, coefficients low to high."""
    return sum((F(c, j+1) for j, c in enumerate(poly)), F(0))


def product(p, q):
    out = [F(0)]*(len(p)+len(q)-1)
    for j, a in enumerate(p):
        for k, b in enumerate(q):
            out[j+k] += a*b
    return out


def radial_check(claim):
    # q=s-1/2 and w the zero-exterior logarithmic potential of q.
    q = [-F(1, 2), F(1)]
    w = [-F(1, 16), F(1, 8), -F(1, 16)]
    assert average(q) == sum(w) == sum(j*c for j, c in enumerate(w)) == 0
    assert [-4*j*j*w[j] for j in (1, 2)] == q  # -Delta w = q
    assert average(product(q, q)) == F(1, 12)
    plane = -average([0] + q)
    interaction = average(product(q, w))
    assert (plane, interaction) == (-F(1, 12), F(1, 192))
    if plane + interaction != claim:
        raise ValueError("wrong second-order coefficient")


def reject(label, function, argument, expected):
    try:
        function(argument)
    except ValueError as exc:
        if str(exc) != expected:
            raise
        print(f"REJECT {label} ({exc})")
    else:
        raise AssertionError(f"negative control passed: {label}")


def require_vanishing(rows):
    if moments(parse_rows(rows)):
        raise ValueError("nonzero harmonic moment")


def self_test():
    print("Scope: exact disk averages, moment screening and a radial coefficient.")
    print("The analytic derivations require review. Global injectivity stays open.")
    gram = [[1, 0, 0], [0, F(1, 4), 0], [0, 0, F(1, 4)]]
    check_gram(gram)
    print("PASS affine Gram diag(1, 1/4, 1/4), determinant 1/16")
    count = 0
    for a in range(5):
        for b in range(5):
            got = moments(parse_rows([[a, b, 2, -3, 7]]))
            for m in range(-5, 6):
                t = expanded(a+max(m, 0), b+max(-m, 0))
                assert got.get(m, ZERO) == (2*t/7, -3*t/7)
                count += 1
    print(f"PASS {count} Cartesian checks of signed complex moments")
    quadrupole = [[2, 0, 1, 0, 4], [0, 2, 1, 0, 4]]
    assert moments(parse_rows(quadrupole)) == {-2: (F(1, 12), 0), 2: (F(1, 12), 0)}
    print("PASS (x^2-y^2)/2 has zero affine moments and M(+2)=M(-2)=1/12")
    radial = [[1, 1, 1, 0, 1], [0, 0, -1, 0, 2]]
    require_vanishing(radial)
    radial_check(-F(5, 64))
    print("PASS |z|^2-1/2 has all harmonic moments zero, mean square 1/12")
    print("PASS radial k^2 coefficient divided by pi: -1/12 + 1/192 = -5/64")
    reject("boundary in place of disk", check_gram,
           [[1, 0, 0], [0, F(1, 2), 0], [0, 0, F(1, 2)]], "wrong affine moments")
    reject("missing y constraint", check_gram, gram[:-1], "wrong affine moments")
    reject("false equal-data candidate", require_vanishing, quadrupole,
           "nonzero harmonic moment")
    reject("omit interaction", radial_check, -F(1, 12), "wrong second-order coefficient")
    reject("claim invisible radial contrast", radial_check, F(0), "wrong second-order coefficient")
    reject("zero denominator", parse_rows, [[1, 1, 1, 0, 0]], "invalid exponent or denominator")
    reject("boolean exponent", parse_rows, [[True, 1, 1, 0, 2]], "expected five integers")
    reject("duplicate monomial", parse_rows, radial + radial[:1], "repeated or zero term")
    print("PASS all checks, 8 negative controls rejected")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--screen", type=Path, help="JSON polynomial difference on the unit disk")
    args = parser.parse_args()
    if args.screen is None:
        self_test()
        return
    try:
        result = moments(parse_rows(json.loads(args.screen.read_text(encoding="utf-8"))))
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    if not result:
        print("UNDECIDED: all harmonic moments vanish. Equality of data is unproved.")
        return
    for m, (re, im) in sorted(result.items()):
        print(f"M({m:+d}) = ({re}, {im})")
    raise SystemExit("EXCLUDED: the proposed difference contradicts equal data.")


if __name__ == "__main__":
    main()
