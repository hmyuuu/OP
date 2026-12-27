#!/usr/bin/env python3
"""Exact small checks for the finite-copy Gaussian measurement question.

Run with Python 3. No packages, files, random numbers or network required.
--negative-control deliberately tests a false upper bound and exits 1.
All matrices use the interleaved order q1,p1,... and doubled covariance.
"""
import sys
from fractions import Fraction as F


def require(ok, why):
    if not ok:
        raise ValueError(why)


def transpose(a):
    return list(zip(*a))


def multiply(a, b):
    require(len(a[0]) == len(b), "matrix size mismatch")
    return [[sum(x*y for x, y in zip(row, col)) for col in transpose(b)]
            for row in a]


def direct_sum(*blocks):
    n = sum(map(len, blocks))
    out = [[F(0)] * n for _ in range(n)]
    start = 0
    for block in blocks:
        for i, row in enumerate(block):
            out[start+i][start:start+len(row)] = row
        start += len(block)
    return out


def diagonal(values):
    return [[F(x) if i == j else F(0) for j in range(len(values))]
            for i, x in enumerate(values)]


def identity(n):
    return diagonal([1]*n)


def conjugate(o, d):
    return multiply(multiply(o, d), transpose(o))


def passive(o):
    n = len(o)
    require(n % 2 == 0 and all(len(row) == n for row in o), "bad mode count")
    omega = direct_sum(*([[[0, 1], [-1, 0]]] * (n//2)))
    require(multiply(o, transpose(o)) == identity(n), "nonorthogonal mixer")
    require(conjugate(o, omega) == omega, "nonsymplectic mixer")


def kernel(mu, z, u=1, w=0):
    """K on one mode. (u,w) is the unit vector at twice the seed angle."""
    require(mu >= 1 and 0 <= z <= 1 and u*u+w*w == 1, "bad seed parameters")
    a = 1/(F(mu)+z)
    b = F(z)/(mu*z+1)  # includes the homodyne limit z = 0
    s, t = a+b, a-b
    return [[(s+u*t)/2, w*t/2], [w*t/2, (s-u*t)/2]]


def fisher(k, v, h):
    """Identical copies at input. Compute both terms in the original basis."""
    m = len(k)//2
    x = [[t] for t in list(v)*m]
    mean = 2*multiply(transpose(x), multiply(k, x))[0][0]
    kh = multiply(k, direct_sum(*([h]*m)))
    square = multiply(kh, kh)
    cov = sum(square[i][i] for i in range(2*m))*F(1, 2)
    return mean, cov


V = [F(1, 5)]*2
H = diagonal([1, -1])


def single_certificate(c, bound):
    """Certify max F for mu=2, H=diag(1,-1), v=(sqrt(c),sqrt(c)).

    With t=a-b and s=a+b, the angular variable r=t*sin(2*phi) lies
    in [-t,t]. Its maximizer is min(t,2*c). For t >= 2*c, substitution
    gives U(g)=2*c*s+s*s/2-g+2*c*c, g=a*b, s=(1+3*g)/2.
    This convex quadratic is bounded by its endpoint values since g
    increases and t decreases on [0,1]. The first endpoint is z=0,
    the other is the switch to the saturated branch (or z=1 for c=0).
    At the switch both formulas agree. On t <= 2*c, F=4*c*a+g.
    Check the bound after clearing (2+z)*(1+2*z) on the latter branch.
    """
    require(0 <= c <= F(1, 4), "outside the certificate range")
    require(bound >= c+F(1, 8)+2*c*c, "unsaturated endpoint exceeds cap")
    # Residual A*z^2+B*z+C. Nonpositive discriminant suffices on all R.
    A, B, C = 2*bound, 5*bound-8*c-1, 2*bound-4*c
    require(A > 0 and 4*A*C >= B*B, "saturated branch not certified")
    return 4*A*C-B*B


def four_copy():
    # Orthogonal change of copy basis. The first row adds the means.
    rows = [[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]]
    o = [[F(rows[i//2][j//2], 2) if i%2 == j%2 else F(0)
          for j in range(8)] for i in range(8)]
    passive(o)
    dark = kernel(2, 0)
    def evaluate(z):
        bright = kernel(2, z, 0, 1)
        k = conjugate(transpose(o), direct_sum(bright, dark, dark, dark))
        return fisher(k, V, H)
    return evaluate(0), evaluate(F(1, 3))


def correlated_check():
    # A phase-sensitive passive mixing of two differently squeezed seeds.
    c, s = F(3, 5), F(4, 5)
    o = [[c, 0, 0, -s], [0, c, s, 0], [0, -s, c, 0], [s, 0, 0, c]]
    passive(o)
    z, w = F(1, 3), F(2, 3)
    k = conjugate(o, direct_sum(kernel(2, z), kernel(2, w)))
    m = conjugate(o, diagonal([z, 1/z, w, 1/w]))
    total = [[m[i][j]+2*(i == j) for j in range(4)] for i in range(4)]
    require(multiply(k, total) == identity(4), "inverse covariance mismatch")
    # Bright/dark basis change omits 1/sqrt(2) on each side for a zero test.
    r = [[1, 0, 1, 0], [0, 1, 0, 1], [1, 0, -1, 0], [0, 1, 0, -1]]
    rotated = conjugate(r, k)
    require(any(row[j] for row in rotated[:2] for j in (2, 3)), "uncoupled test")
    value = sum(fisher(k, V, H))
    require(0 < value <= 2*F(841, 5000), "recheck correlated example")
    return value


def test_upper(cap, measured):
    require(measured <= cap, f"attainable FI {measured} exceeds proposed cap {cap}")


def main():
    require(sys.argv[1:] in ([], ["--negative-control"]), "unexpected option")
    base_parts, bright_parts = four_copy()
    base, achieved = sum(base_parts), sum(bright_parts)
    if sys.argv[1:]:
        test_upper(F(139, 200), achieved)
        raise RuntimeError("negative control unexpectedly passed")

    # The local homodyne witness at z=0 is specified by sin(2*phi).
    # Only its square enters the other angular term, so no roots are needed.
    local = F(841, 5000)
    cov = F(1, 8)
    bright = F(9, 25)
    for c, cap in [(F(0), cov), (F(1, 25), local), (F(4, 25), bright)]:
        margin = single_certificate(c, cap)
        print(f"one-mode cap for c={c}: {cap}   4AC-B^2={margin}")
    require(sum(fisher(kernel(2, 0), [0, 0], H)) == cov, "dark witness")
    require(sum(fisher(kernel(2, 0, 0, 1), V, diagonal([0, 0]))) == F(2, 25),
            "displacement-only normalization")
    require(sum(fisher(kernel(2, 1), V, H)) == F(37, 225), "heterodyne check")
    c = F(1, 25)
    u = 4*c   # sin(2*phi) for the optimal local homodyne direction
    require(0 < u < 1 and c*(1+u)+cov*(1-u*u) == local, "local witness")
    require(sum(fisher(kernel(2, F(1, 3), 0, 1), [F(2, 5)]*2, H)) == bright,
            "bright witness")
    require(base_parts == (F(8, 25), F(3, 8)), "homodyne decomposition")
    require(bright_parts == (F(48, 175), F(3, 35)+3*cov), "bright decomposition")
    upper = 4*(F(2, 25)+cov)
    require(4*local < base < achieved == bright+3*cov < upper, "bound ordering")
    print("homodyne, heterodyne, displacement-only and covariance-only checks passed")
    print(f"two-copy correlated seed in bright/dark coordinates: FI={correlated_check()}")
    print(f"four copies: independent optimum={4*local}, displacement homodyne + dark={base}")
    print(f"optimized product after mixing={achieved}, separate-term upper bound={upper}")
    print(f"unresolved interval width for this benchmark={upper-achieved}")
    try:
        test_upper(base, achieved)
    except ValueError as err:
        print(f"negative control rejected: {err}")
    else:
        raise RuntimeError("false cap accepted")
    bad = identity(4)
    bad[0], bad[2] = bad[2], bad[0]
    try:
        passive(bad)
    except ValueError as err:
        require(str(err) == "nonsymplectic mixer", "wrong failure")
        print(f"negative control rejected: {err}")
    else:
        raise RuntimeError("unphysical mixer accepted")
    print("PASS: exact benchmarks only. These do not determine the joint Gaussian optimum.")


if __name__ == "__main__":
    try:
        main()
    except ValueError as error:
        sys.exit(f"FAIL: {error}")
