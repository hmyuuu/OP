"""Exact, offline checks for the two-telescope phase proposal.

Run with python3 -IS -B -W error verify_proposal.py. One thread, standard
library only. No optimizer, fitted constants, files or network access.
"""

from collections import defaultdict
from fractions import Fraction as Q
from math import comb, factorial, prod


def require(condition, message):
    if not condition:
        raise ValueError(message)


# Low degree first. A coefficient list records powers of a primitive d-th
# root of unity. Reduction modulo Phi_d gives a unique integral basis.
PHI = {1: (-1, 1), 2: (1, 1), 3: (1, 1, 1), 4: (1, 0, 1),
       5: (1, 1, 1, 1, 1), 6: (1, -1, 1)}


def inner(a, b):
    """a times conjugate(b), with exponents first reduced modulo d."""
    d = len(a)
    p = [0] * d
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            p[(i - j) % d] += x * y
    modulus = PHI[d]
    while len(p) >= len(modulus):
        top = p.pop()
        for i, x in enumerate(reversed(modulus[:-1]), 1):
            p[-i] -= top * x
    return p


def branch(d, site, *, flat=False):
    """Expand the unnormalized creation polynomial for one star location.

    Mode 0 is the star. Input j>0 adds a photon coherently at either site.
    Keys give output occupations. Values count phases of the monomials.
    """
    terms = {(0,) * (2 * d): [1] + [0] * (d - 1)}
    for j in range(d):
        after = defaultdict(lambda: [0] * d)
        ports = range(2 * d) if j else range(site * d, (site + 1) * d)
        for occupation, amplitudes in terms.items():
            for k in ports:
                out = list(occupation)
                out[k] += 1
                target = after[tuple(out)]
                shift = 0 if flat else j * k
                for power, count in enumerate(amplitudes):
                    target[(power + shift) % d] += count
        terms = after
    return terms


def rational(v):
    require(not any(v[1:]), "nonrational group weight")
    return v[0]


def counts(n, *, omit_factorials=False, flat=False):
    """Group the exact count law p = D + x*C by contrast C/D, x=r*cos(delta).

    The rationality and reality of this contrast are tested for the Fourier
    benchmark only. No such assumption is imposed on competing networks.
    """
    d = n + 1
    left, right = (branch(d, site, flat=flat) for site in (0, 1))
    keys = left.keys() | right.keys()
    require(len(keys) == comb(3*d - 1, d), "incomplete occupation set")
    width = len(PHI[d]) - 1
    groups = defaultdict(lambda: [Q(0)] * width)
    norms = [[Q(0)] * width for _ in range(2)]
    zero = [0] * d
    dark = 0
    for k in sorted(keys):
        a, b = left.get(k, zero), right.get(k, zero)
        aa, bb, ab = inner(a, a), inner(b, b), inner(a, b)
        # A creation monomial has squared norm prod(k_i!). Each photon
        # supplies 1/d in probability and each shared photon another 1/2.
        multiplicity = 1 if omit_factorials else prod(map(factorial, k))
        scale = Q(multiplicity, 2**n * d**d)
        total = [x + y for x, y in zip(aa, bb)]
        if not any(total):
            require(not any(aa + bb + ab), "nonzero dark amplitude")
            dark += 1
            continue
        first = next(i for i, x in enumerate(total) if x)
        t = Q(2 * ab[first], total[first])
        require(abs(t) <= 1 and all(t*x == 2*y for x, y in zip(total, ab)),
                "complex or nonrational contrast")
        for i in range(width):
            norms[0][i] += aa[i] * scale
            norms[1][i] += bb[i] * scale
            groups[t][i] += total[i] * scale / 2
    require(all(rational(w) == 1 for w in norms), "branch normalization")
    weights = {t: rational(v) for t, v in sorted(groups.items())}
    require(all(w > 0 for w in weights.values()), "nonpositive weight")
    require(sum(weights.values()) == 1, "probability normalization")
    require(sum(t*w for t, w in weights.items()) == 0, "branch overlap")
    return weights, len(keys), dark


def multiply(p, q):
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i+j] += x*y
    return out


# Zhang and Jennewein, Eq. (D2), after removing r^2 sin^2(delta).
# Each pair encodes a numerator and a list of denominator factors in x.
D2 = {
    1: ([1], [[2, 0, -2]]),
    2: ([3], [[1, -1], [5, 4]]),
    3: ([27, 21], [[4, 0, -4], [10, 6]]),
    4: ([160, 90], [[1, -1], [13, 12], [17, 8]]),
    5: ([395, 530, 155], [[1, 0, -1], [26, 10], [20, 16]]),
}


def check_curve(weights, reference):
    # Form sum_t w_t t^2 / (1+t*x) and compare by coefficient identity.
    num, den = [0], [1]
    for t, w in weights.items():
        if t:
            num = multiply(num, [1, t])
            for i, a in enumerate(den):
                num[i] += a*w*t*t
            den = multiply(den, [1, t])
    ref_num, factors = reference
    lhs = num
    for factor in factors:
        lhs = multiply(lhs, factor)
    rhs = multiply(ref_num, den)
    size = max(len(lhs), len(rhs))
    require(lhs + [0]*(size-len(lhs)) == rhs + [0]*(size-len(rhs)),
            "Fisher curve mismatch")


def bound(n):
    """Average the phase QFI ratios of the fixed local-number blocks."""
    result = Q(0)
    for k in range(n+2):
        a = comb(n, k-1) if k else 0
        b = comb(n, k)
        probability = Q(a+b, 2**(n+1))
        result += probability * Q(4*a*b, (a+b)**2)
    require(result == Q(n, n+1), "sector bound mismatch")
    return result


# Quadratic-field pairs stand for a + b sqrt(7).
def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def times(x, y):
    a, b = x
    c, d = y
    return a*c+7*b*d, a*d+b*c


def check_optimum():
    # q(c)=6(1-c^2)/(10-c-2c^2). The denominator is >= 7 on [-1,1].
    # Check lambda*den - num = (6 - 2 lambda)(c-c0)^2 coefficientwise.
    c0 = (8, -3)
    lam = (Q(16, 9), Q(-4, 9))
    lead = add((6, 0), times((-2, 0), lam))
    require(7**2 < 3**2 * 7 < 8**2, "c0 not interior")
    require(lead[0] > 0 and lead[1] > 0, "wrong sign of square")
    require(times(lead, times(c0, c0)) == add(times((10, 0), lam), (-6, 0)),
            "constant coefficient")
    require(times((2, 0), times(lead, c0)) == lam, "linear coefficient")
    # Order the endpoints by squaring positive rationals, not floating point.
    lo, hi = Q(601888, 10**6), Q(601889, 10**6)
    require(Q(3, 5) < lo < hi < bound(2) and 16-9*hi > 0 and
            (16-9*hi)**2 < 16*7 < (16-9*lo)**2, "bracket failed")
    print("N=2, r=1/2: c*=8-3 sqrt(7), Fourier max=(16-4 sqrt(7))/9")
    print("Exact bracket: 3/5 < 0.601888 < Fourier max < 0.601889 < 2/3")


def rejects(label, expected, test):
    try:
        test()
    except ValueError as exc:
        require(str(exc) == expected, "unexpected rejection: " + str(exc))
        print("REJECTED:", label, "->", exc)
        return
    raise RuntimeError("negative control passed: " + label)


def main():
    for n in range(6):
        weights, total, dark = counts(n)
        if n == 0:
            require(weights == {0: 1}, "no-reference test")
        else:
            check_curve(weights, D2[n])
        if n == 1:
            require(weights == {-1: Q(1,4), 0: Q(1,2), 1: Q(1,4)}, "N=1")
        if n == 2:
            require(weights == {-1: Q(1,3), 0: Q(1,4), Q(4,5): Q(5,12)}, "N=2")
            two = weights
        quadrature = sum(t*t*w for t, w in weights.items())
        require(quadrature <= bound(n), "QFI exceeded")
        print(f"N={n} patterns={total} dark={dark} quadrature={quadrature} "
              f"sector_bound={bound(n)} " + ("D2=verified" if n else "no reference"))
        if n == 2:
            print("N=2 contrast weights:", ", ".join(f"{t} -> {w}" for t,w in weights.items()))
    check_optimum()
    rejects("omit bunching factorials", "branch normalization",
            lambda: counts(2, omit_factorials=True))
    rejects("replace Fourier columns by identical columns", "branch normalization",
            lambda: counts(2, flat=True))
    rejects("give the Fourier curve a spurious 2/3 at quadrature",
            "Fisher curve mismatch", lambda: check_curve(two, ([2], [[3]])))
    rejects("reverse the sign of the visibility term", "Fisher curve mismatch",
            lambda: check_curve({-t: w for t, w in two.items()}, D2[2]))
    print("PASS: finite benchmarks only. The global passive-optics optimum is unproved.")


if __name__ == "__main__":
    main()
