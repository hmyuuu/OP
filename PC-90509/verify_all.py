#!/usr/bin/env python3
"""Finite exact checks for PC-90509. The analytic proof is in proof.md."""
import sys

if not __debug__:
    raise SystemExit("Optimized execution is disabled. Run without -O.")

from fractions import Fraction as F
from math import comb, factorial


class CheckFailure(Exception):
    pass


def require(test, label):
    if not test:
        raise CheckFailure(label)


def expect_failure(test, reason):
    try:
        test()
    except CheckFailure as exc:
        require(str(exc) == reason, f"unexpected negative control failure {exc}")
        print(f"EXPECTED FAILURE caught | {reason}")
    else:
        raise CheckFailure(f"negative control passed unexpectedly | {reason}")


def matmul(a, b):
    cols = list(zip(*b))
    require(len(a[0]) == len(b), "incompatible dimensions")
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def add(a, b, scale=1):
    return [[x + scale*y for x, y in zip(row, other)] for row, other in zip(a, b)]


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def inv(a):
    n = len(a)
    unit = eye(n)
    rows = [list(map(F, row)) + col for row, col in zip(a, unit)]
    for j in range(n):
        pivot = next((i for i in range(j, n) if rows[i][j]), None)
        require(pivot is not None, "singular test matrix")
        rows[j], rows[pivot] = rows[pivot], rows[j]
        value = rows[j][j]
        rows[j] = [x/value for x in rows[j]]
        for i in range(n):
            if i == j:
                continue
            value = rows[i][j]
            rows[i] = [x - value*y for x, y in zip(rows[i], rows[j])]
    out = [row[n:] for row in rows]
    require(matmul(a, out) == unit, "inverse residual")
    return out


def check_cap_identity(sign):
    # Columns of g include 2 interior points and a rim point.
    # mu has zero at the rim. The identity is algebraic in the weights.
    v = [[2, 0, 0], [0, -1, 0], [0, 0, 3]]
    base = [[F(1, 6), F(-1, 8), 0],
            [F(1, 9), F(1, 5), F(1, 8)],
            [0, F(1, 7), F(-1, 9)]]
    g = [[1, 2, 1], [0, -1, 3], [-2, 1, 2]]
    gt = list(zip(*g))
    mu = [[F(1, 13), 0, 0], [0, F(-1, 17), 0], [0, 0, 0]]
    cap = matmul(matmul(g, mu), gt)
    modified = add(base, cap, -1)

    def transfer(b):
        resolvent = inv(add(eye(3), matmul(b, v)))
        return matmul(matmul(gt, v), matmul(resolvent, g))

    t, h = transfer(base), transfer(modified)
    correction = matmul(matmul(t, mu), h)
    require(correction[2][2] != 0, "degenerate cap test")
    require(h == add(t, correction, sign), "incorrect cap resolvent sign")


def check_cap_bounds():
    # pi times the mass in (9), with rational points on a circle.
    for j in range(1, 41):
        u = F(j, 43)
        k = F(5, 3)
        r = k*2*u/(1 + u*u)
        s = k*(1 - u*u)/(1 + u*u)
        require(r*r + s*s == k*k and 0 < r < k, "rim geometry")
        mass = (k - s)/4
        require(mass == r*r/(4*(k+s)) <= r*r/(4*k), "cap area")
    z = F(1, 4)
    factor = (1-z)**(-2) - 1
    require(factor == F(7, 9) < 1, "contraction constant")
    for n in range(1, 33):
        partial = sum((j+1)*z**j for j in range(1, n+1))
        tail = z**(n+1)*((n+2) - (n+1)*z)/(1-z)**2
        require(partial + tail == factor, "telescoping sum")


def convolution(p, q):
    out = [F(0)]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i+j] += x*y
    return out


def check_ordering():
    # Direct repeated integration of a sign-changing polynomial on [0,1].
    # J_n(t) = integral_0^t V(s) J_{n-1}(s) ds, J_0 = 1.
    v = [F(1), F(-4), F(2), F(2, 3)]
    total = sum(c/(j+1) for j, c in enumerate(v))
    require(total != 0, "zero polynomial integral")
    poly = [F(1)]
    for n in range(1, 17):
        poly = [F(0)] + [c/(j+1) for j, c in enumerate(convolution(v, poly))]
        require(sum(poly) == total**n/factorial(n), "ordered half-ray factor")


def check_angular_moments():
    # Test the even-polynomial triangular map from the circle averages.
    # The uniform average of cos^(2j) has two independent formulas.
    c = F(1)
    moments = [F((-1)**j, 2*j + 3) for j in range(25)]
    recovered = []
    for j in range(25):
        if j:
            c *= F(2*j-1, 2*j)
        require(c == F(comb(2*j, j), 4**j) > 0, "circle moment")
        row = [(-1)**i*comb(j, i) for i in range(j+1)]
        average = c*sum(x*y for x, y in zip(row, moments))
        known = sum(x*y for x, y in zip(row, recovered))
        recovered.append((average/c - known)/row[j])
    require(recovered == moments, "great-circle inversion")


def certify_affine_margins():
    # K = 1, d = m-1 >= 2. Scale each strict margin by 4*d.
    # Represent it exactly as A*d+B. Nonnegative slope and positive
    # value at d_min prove positivity on the whole half-line.
    def combine(*terms):
        return tuple(sum(t*s[i] for t, s in terms) for i in range(2))

    k, c, b, mb = (4, 0), (14, 0), (0, 6), (6, 6)
    p = combine((2, k), (-F(1, 2), b))
    cases = [
        (2, combine((1, c), (-1, b), (-2, k))),  # Fourier gap
        (4, combine((1, c), (-1, b), (-3, k))),  # annulus when m >= 5
        (4, combine((4, k), (-1, c), (-1, b))),
        (2, combine((1, c), (-2, k), (-1, mb), (2, b))),  # smaller odd
        (2, combine((2, c), (-2, k), (-1, mb), (1, b))),  # smaller even
        (2, p),
        (2, combine((2, k), (-1, p))),
        (2, combine((1, mb), (-1, c), (1, p))),  # positive overlap
        (2, combine((1, c), (-1, mb))),          # uniqueness of imbalance
    ]
    for min_d, (slope, constant) in cases:
        require(slope >= 0 and min_d*slope + constant > 0, "affine margin")
    return len(cases)


def check_packets(m, radius_multiplier=1):
    # All possible imbalance counts by exact repeated addition of signs.
    # The closest point of the closed transfer ball to a packet center
    # is on the center axis, so this tests the full three-dimensional ball.
    c, b = F(7, 2), F(3, 2*(m-1))*radius_multiplier
    p = 2 - b/2
    counts = {0: 1}
    for n in range(1, m+1):
        new = {}
        for h, count in counts.items():
            for step in (-1, 1):
                new[h+step] = new.get(h+step, 0) + count
        counts = new
        require(sum(counts.values()) == 2**n, "lost sign strings")
        if n < m:
            for h in counts:
                if h:
                    require(abs(h)*c - n*b > 2, "unbalanced lower order reaches band")
        else:
            hit = [h for h in counts if abs(p - h*c) <= n*b]
            require(hit == [1] and abs(p-c) < n*b, "selected order overlap")
            require(counts[1] == comb(m, (m+1)//2), "phase coefficient")
            require(0 < p < 2, "interior transfer")
            # Unit phase i gives i^(n_plus) (-i)^(n_minus) = i.
            plus, minus = (m+1)//2, (m-1)//2
            require((plus + 3*minus) % 4 == 1, "surviving phase")


def check_barrier():
    # Laurent coefficients of exp(a*r) times (-Delta + a^2) on a radial field.
    for a in [F(1, 7), F(1), F(13, 4)]:
        for sign in (-1, 1):
            poly = {1: F(1), 2: F(sign)}

            def derivative(p):
                # Differentiate exp(-a*r) p(1/r), retaining the polynomial only.
                result = {}
                for n, x in p.items():
                    result[n] = result.get(n, 0) - a*x
                    result[n+1] = result.get(n+1, 0) - n*x
                return result

            first = derivative(poly)
            second = derivative(first)
            image = {n: a*a*poly.get(n, 0) - second.get(n, 0)
                     - 2*first.get(n-1, 0) for n in range(1, 5)}
            require(image == {1: 0, 2: 0, 3: -2*a*sign, 4: -2*sign},
                    "ground-state barrier")


def check_residue(incompatible=False):
    # In the spatial basis D and the conjugating M must commute.
    # Choose D diagonal by D phi = (H0 + a^2) phi, H0 = (2,-1)^t (2,-1).
    a, phi = F(3), [F(3, 5), F(4, 5)]
    modulation, w = [F(3), F(2, 3)], [F(2), F(1)]
    r = add([[4, -2], [-2, 1]], eye(2), a*a)
    g = [row[0] for row in matmul(r, [[x] for x in phi])]
    s = sum(x*y for x, y in zip(g, phi))
    d = [[g[0]/phi[0], F(0)], [F(0), g[1]/phi[1]]]
    green = inv(r)

    def conjugate(matrix):
        return [[modulation[i]*matrix[i][j]/modulation[j] for j in range(2)]
                for i in range(2)]

    if incompatible:
        # The same eigenvector equation, but a nonlocal rank-one potential
        # does not commute with spatial modulation as required in Section 7.
        d = [[x*y/s for y in g] for x in g]
    require(conjugate(d) == d, "noncommuting modulation and potential")
    c = conjugate(matmul(green, d))
    other = c[0][0]+c[1][1]-1
    require(0 < other < 1, "isolated eigenvalue")
    proj = [[x/(1-other) for x in row] for row in add(c, eye(2), -other)]
    require(matmul(c, proj) == matmul(proj, proj) == proj, "simple projection")
    # With M held fixed, the eigenvalue slope is tr(Pi C').
    tangent = matmul(proj, conjugate(matmul(matmul(green, green), d)))
    slope = -2*a*(tangent[0][0]+tangent[1][1])
    require(slope == -2*a/s, "eigenvalue derivative")
    numerator = matmul(matmul(matmul([w], d), proj), [[x] for x in w])[0][0]
    plus = sum(w[i]*g[i]*modulation[i] for i in range(2))
    minus = sum(w[i]*g[i]/modulation[i] for i in range(2))
    require(plus != minus and -numerator/slope == plus*minus/(2*a),
            "forward residue normalization")
    # Also test the zero-parameter product inverse identity at a subcritical scale.
    a0 = [[F(1, 10), F(1, 14)], [F(1, 18), F(1, 12)]]
    at = list(zip(*a0))
    l = matmul(matmul(at, d), a0)
    require(0 < l[0][0]+l[1][1] < 1, "subcritical example")
    left = inv(add(eye(2), matmul(matmul(a0, at), d), -1))
    right = add(eye(2), matmul(matmul(a0, inv(add(eye(2), l, -1))), matmul(at, d)))
    require(left == right, "zero-energy product inverse")


def main():
    check_cap_identity(1)
    check_cap_bounds()
    print("PASS | cap resolvent identity, 40 cap geometries, contraction 7/9")
    check_ordering()
    check_angular_moments()
    print("PASS | ordered integrals through degree 16, even circle moments through 48")
    margins = certify_affine_margins()
    print(f"PASS | {margins} affine support margins for all permitted odd orders")
    orders = range(3, 102, 2)
    for m in orders:
        check_packets(m)
    print(f"PASS | exact sign counts and phase selection for {len(orders)} odd orders 3..101")
    check_barrier()
    check_residue()
    print("PASS | radial barriers, product inverse, simple projection and forward residue")
    expect_failure(lambda: check_cap_identity(-1), "incorrect cap resolvent sign")
    expect_failure(lambda: check_packets(9, 2), "unbalanced lower order reaches band")
    expect_failure(lambda: check_residue(True), "noncommuting modulation and potential")
    print("PASS | all finite checks completed, including three negative controls")
    print("Scope | finite identities only. Analytic arguments require the written proof.")


if __name__ == "__main__":
    main()
