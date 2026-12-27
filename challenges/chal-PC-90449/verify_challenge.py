#!/usr/bin/env python3
"""Check the PC-90449 source discrepancy with exact integer and rational arithmetic.

No files, network, external libraries or randomness are required. The basis is
00,01,02,10,11,12,20,21,22. Complex integers are pairs (real, imaginary).
References to equations are to Chen and Đoković, arXiv:1602.04416v1.
"""
from fractions import Fraction as F

ZERO = (0, 0)
ONE = (1, 0)


def check(condition, msg):
    if not condition:
        raise ArithmeticError(msg)


def conj(u):
    return u[0], -u[1]


def mul(u, v):
    a, b = u
    c, d = v
    return a*c - b*d, a*d + b*c


def combination(a, x, b, y):
    """Return a*x + b*y for integer a,b and Gaussian-integer matrices x,y."""
    return [[(a*u + b*s, a*v + b*t) for (u, v), (s, t) in zip(row, col)]
            for row, col in zip(x, y)]


def outer(v):
    return [[mul(x, conj(y)) for y in v] for x in v]


def pt_b(m):
    return [[m[3*i + l][3*k + j] for k in range(3) for l in range(3)]
            for i in range(3) for j in range(3)]


def transpose(m):
    return [list(row) for row in zip(*m)]


def inertia(m):
    """Exact counts (positive, negative, zero) by symmetric elimination.

    The real block representation [[Re M,-Im M],[Im M,Re M]] doubles each
    eigenvalue. A nonzero diagonal pivot splits off one signed square. A
    completely zero residual contributes its full dimension to the nullity.
    All matrices in this check allow scalar pivots.
    """
    n = len(m)
    check(all(m[i][j] == conj(m[j][i]) for i in range(n) for j in range(n)),
          "non-Hermitian input")
    re = [[F(x) for x, _ in row] for row in m]
    im = [[F(y) for _, y in row] for row in m]
    a = [r + [-x for x in t] for r, t in zip(re, im)]
    a += [t + r for r, t in zip(re, im)]
    pos = neg = 0
    while a:
        idx = range(len(a))
        k = next((i for i in idx if a[i][i]), None)
        if k is None:
            check(not any(any(row) for row in a), "nonzero block needs two pivots")
            break
        p = a[k][k]
        pos += int(p > 0)
        neg += int(p < 0)
        keep = [i for i in idx if i != k]
        a = [[a[i][j] - a[i][k]*a[k][j]/p for j in keep] for i in keep]
    check(pos % 2 == neg % 2 == 0, "realification parity")
    return pos//2, neg//2, n - (pos + neg)//2


def expectation(m, scale, v):
    """Normalized expectation of m/scale in the ray v."""
    terms = [mul(mul(conj(x), m[i][j]), y)
             for i, x in enumerate(v) for j, y in enumerate(v)]
    check(sum(im for _, im in terms) == 0, "complex expectation")
    norm2 = sum(x*x + y*y for x, y in v)
    return F(sum(re for re, _ in terms), scale*norm2)


def run():
    # b=1, t=exp(i theta/2)=(12+5i)/13, z=t^2=(119+120i)/169.
    # 0 < theta < pi/3 follows from sin(theta)>0 and cos(theta)>1/2.
    t = (12, 5)
    check(mul(t, conj(t)) == (169, 0) and mul(t, t) == (119, 120), "phase")
    # Eq. (1) multiplied by 1728. The three pairs are oriented cyclically.
    s = [[ZERO]*9 for _ in range(9)]
    for i in (0, 4, 8):
        for j in (0, 4, 8):
            s[i][j] = (238 if i == j else -119, 0)
    for i, j in ((1, 3), (5, 7), (6, 2)):
        s[i][i] = s[j][j] = (169, 0)
        s[i][j], s[j][i] = (-119, 120), (-119, -120)

    # The paper transposes A. Its Eq. (2) is (s^T_B)^T.
    a = transpose(pt_b(s))
    check(pt_b(a) == transpose(s), "partial transpose convention")
    check(inertia(s) == (5, 0, 4) and inertia(a) == (8, 0, 1), "base ranks")
    print("PC-90449 | b=1, exp(i theta)=(119+120i)/169, epsilon=1/144")
    print("Birank (ordinary, partial transpose)")
    print("  Eq. (1) sigma       (5, 8)")
    print("  Eq. (2) sigma^T_A   (8, 5)")

    # Eq. (6) is v/338. Use this same product ray in both subtractions.
    f, g = [(13, 0), t, ZERO], [(13, 0), (-12, 5), ZERO]
    v = [mul(x, y) for x in f for y in g]
    den = 338**2
    check(sum(x*x + y*y for x, y in v) == den, "product normalization")
    p = outer(v)
    # For a base m/1728 the normalized subtraction is
    # (den*m - 12*p)/(1716*den), since 1728*epsilon = 12.
    scale = 1716*den
    src = combination(den, s, -12, p)
    alt = combination(den, a, -12, p)
    print("After subtraction | inertia = (positive, negative, zero)")
    for label, rho, expected, expected_pt in (
        ("source", src, (5, 0, 4), (8, 1, 0)),
        ("card  ", alt, (8, 0, 1), (5, 1, 3)),
    ):
        check(sum(rho[i][i][0] for i in range(9)) == scale, "trace")
        direct, pt = inertia(rho), inertia(pt_b(rho))
        check((direct, pt) == (expected, expected_pt), label + " inertia")
        print(f"  {label}  trace=1  state={direct}  partial transpose={pt}")

    # Exact certificate for the source. A Schmidt-rank <=2 unit vector
    # overlaps the normalized maximally entangled ray by at most 2/3 squared.
    omega = [ONE if i in (0, 4, 8) else ZERO for i in range(9)]
    ident = [[ONE if i == j else ZERO for j in range(9)] for i in range(9)]
    residual = combination(3, pt_b(s), -50, combination(3, ident, -1, outer(omega)))
    check(inertia(residual)[1] == 0, "PT spectral lower bound")
    eps = F(1, 144)
    margin = (F(50, 1728)/3 - eps)/(1 - eps)
    check(margin > 0, "one-copy margin")
    npt = expectation(pt_b(src), scale, omega)
    check(npt == -F(25, 507*143), "source NPT")
    print(f"Source PT expectation on normalized Omega (Schmidt rank 3) = {npt}")
    print(f"Source PT lower bound on all Schmidt ranks <= 2 = {margin}")

    # The literal birank-(8,5) choice fails the one-copy test.
    # The card tests T_B, so the transposed starting matrix is s^T.
    # w = 169|01> + (119-120i)|10> has exactly two Schmidt terms.
    w = [ZERO]*9
    w[1], w[3] = (169, 0), (119, -120)
    check(expectation(pt_b(a), 1728, w) == 0, "w outside PT kernel")
    bad = expectation(pt_b(alt), scale, w)
    check(bad == -F(25, 338*143), "rank-two witness")
    print(f"Card PT expectation on normalized w (Schmidt rank 2) = {bad}")
    print("PASS | the literal starting birank fails both required properties")


if __name__ == "__main__":
    run()
