#!/usr/bin/env python3
"""Check an NH lower certificate and a Holevo upper witness for four qutrit tangents.

Use only exact rational arithmetic. Complex scalars are represented by 2x2
real blocks a I + b J with J^2 = -I. A dagger is therefore a transpose.
No SDP solver is needed. This checks a benchmark, not global optimality.
"""
from fractions import Fraction as Q


def check(ok, message):
    if not ok:
        raise ValueError(message)


def adj(a):
    return [list(col) for col in zip(*a)]


def mul(a, b):
    check(len(a[0]) == len(b), "matrix product shape")
    cols = adj(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def add(a, b):
    check((len(a), len(a[0])) == (len(b), len(b[0])), "matrix sum shape")
    return [[x+y for x, y in zip(u, v)] for u, v in zip(a, b)]


def scale(c, a):
    return [[c*x for x in row] for row in a]


def realify(rows, imaginary=False):
    # Rows give either the real coefficients or the coefficients of i.
    out = []
    for row in rows:
        out.append([v for x in row for v in ((0, -x) if imaginary else (x, 0))])
        out.append([v for x in row for v in ((x, 0) if imaginary else (0, x))])
    return out


def diag(*v):
    return realify([[x if j == k else 0 for j in range(len(v))]
                    for k, x in enumerate(v)])


def trace(a):
    """Return the real and imaginary parts of the complex trace."""
    return (sum(a[i][i] for i in range(0, len(a), 2)),
            sum(a[i+1][i] for i in range(0, len(a), 2)))


def isometries(sign=1):
    # U_i = diag(sigma_i, -sigma_i e) for i=1,2,3. e=(1,0)^T.
    # U_4 has upper-right e and lower-left I_2, with other blocks zero.
    return [
        realify([[0, 1, 0], [1, 0, 0], [0, 0, 0], [0, 0, -1]]),
        realify([[0, -1, 0], [1, 0, 0], [0, 0, 0], [0, 0, -1]], True),
        realify([[1, 0, 0], [0, -1, 0], [0, 0, -1], [0, 0, 0]]),
        realify([[0, 0, sign], [0, 0, 0], [1, 0, 0], [0, 1, 0]]),
    ]


def check_gram(us):
    for i, u in enumerate(us):
        check(mul(adj(u), u) == diag(1, 1, 1), "isometry")
        for v in us[:i]:
            block = mul(adj(u), v)
            check(add(block, adj(block)) == diag(0, 0, 0),
                  "off-diagonal Gram block is not skew-Hermitian")


def check_local(rho, ds, xs):
    check(trace(rho) == (1, 0), "normalization")
    for j, x in enumerate(xs):
        check(adj(x) == x and trace(mul(rho, x)) == (0, 0), "centering")
        for i, d in enumerate(ds):
            check(adj(d) == d and trace(d) == (0, 0), "tangent")
            check(trace(mul(d, x)) == (int(i == j), 0), "local response")


def witness(s, t, us):
    check(0 < s < 1 and t > 0, "domain")
    x = (1+s)/2
    a, b, c = 3+s, 1+2*s, (2-s)*t
    g = diag(t, t, 1)
    n = 1+2*t*t
    g2 = mul(g, g)
    rho = scale(1/n, g2)
    xs = [
        realify([[0, x, 0], [x, 0, 0], [0, 0, 0]]),
        realify([[0, -x, 0], [x, 0, 0], [0, 0, 0]], True),
        diag(1, -s, (s-1)*t*t),
        realify([[0, 0, t], [0, 0, 0], [t, 0, 0]]),
    ]
    v = [mul(u, g) for u in us]
    f = [[0]*6 for _ in range(8)]
    for vi, xi in zip(v, xs):
        f = add(f, mul(vi, xi))
    check(f == scale(t, realify([[a, 0, 0], [0, b, 0], [0, 0, c], [0, 0, 0]])),
          "Gram contraction")
    hs = []
    for vi in v:
        y = mul(adj(vi), f)
        hs.append(scale(Q(1, 2), add(y, adj(y))))
    cs = [t*t*m for m in (x*(a+b), x*(a+b), a+s*b+(1-s)*t*c, a+t*c)]
    # Check the polynomial identities before dividing by n or c_i.
    for i, (h, xi) in enumerate(zip(hs, xs)):
        check(trace(h) == (0, 0) and cs[i] > 0, "gradient normalization")
        check(trace(mul(g2, xi)) == (0, 0), "unnormalized centering")
        for j, xj in enumerate(xs):
            check(trace(mul(h, xj)) == (cs[i] if i == j else 0, 0),
                  "gradient pairing")
            check(trace(mul(g2, mul(xi, xj)))[1] == 0, "imaginary Holevo term")
    ds = [scale(1/ci, h) for ci, h in zip(cs, hs)]
    check_local(rho, ds, xs)
    nh = trace(mul(adj(f), f))[0]
    holevo = sum(trace(mul(g2, mul(z, z)))[0] for z in xs)
    check(nh == sum(cs) == t*t*(a*a+b*b+c*c), "NH numerator")
    check(holevo == t*t*(3+2*s+2*s*s+(2-2*s+s*s)*t*t), "Holevo denominator")
    return nh/n, holevo/n, (rho, ds, xs)


def reject(name, reason, fn, *args):
    try:
        fn(*args)
    except ValueError as exc:
        check(str(exc) == reason, "unexpected rejection")
        print(f"Negative control {name} rejected as expected ({exc})")
    else:
        raise RuntimeError(f"accepted invalid control {name}")


def main():
    us = isometries()
    check_gram(us)
    print("PASS  four 4x3 isometries and six skew-Hermitian cross blocks")
    # Before normalization all identities have degrees <= 2 in s and <= 5
    # in t (G has degree 1, X degree 2, and the displayed F has degree 2
    # in t). The grid is unisolvent for those polynomials.
    for s in (Q(1, 3), Q(3, 5), Q(2, 3)):
        for r in (1, 2, 3, 4, 10, 100):
            witness(s, Q(1, r), us)
    print("PASS  3 x 6 exact grid for polynomial identities and local responses")
    # Reduce quadratic coefficients modulo s^2+s-1 at its positive root.
    def reduce2(a, b, c):
        return a+c, b-c
    check(reduce2(10, 10, 5) == (15, 5) and reduce2(3, 2, 2) == (5, 0),
          "leading terms at s=(sqrt(5)-1)/2")
    check(reduce2(4, -4, 1) == (5, -5) and reduce2(2, -2, 1) == (3, -3),
          "correction terms")
    print("PASS  limiting lower bound 3+s = (5+sqrt(5))/2 for s^2+s=1, s>0")
    for s, t in ((Q(3, 5), Q(1)), (Q(3, 5), Q(1, 10)), (Q(55, 89), Q(1, 100))):
        lo, hi, local = witness(s, t, us)
        print(f"s={s}, t={t}: NH >= {lo}, H <= {hi}, NH/H >= {lo/hi}")
        if t == Q(1, 10):
            check(lo/hi > Q(18, 5), "finite benchmark below 18/5")
        if t == Q(1, 100):
            check(lo/hi > Q(36179, 10000), "finite benchmark below 3.6179")
    reject("flipped sign", "off-diagonal Gram block is not skew-Hermitian",
           check_gram, isometries(-1))
    rho, ds, xs = local
    reject("duplicated tangent", "local response", check_local, rho, [ds[1]]+ds[1:], xs)
    print("PASS  benchmark only. The sharp supremum is not certified.")


if __name__ == "__main__":
    main()
