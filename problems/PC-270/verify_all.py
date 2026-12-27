"""Exact finite checks for the dimension and pair-product theorems. Python 3."""
from fractions import Fraction as F
from itertools import combinations, permutations
import sys

if sys.flags.optimize:
    raise SystemExit("Run without -O or -OO.")


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def negative_control(fn, expected):
    try:
        fn()
    except ArithmeticError as error:
        require(str(error) == expected, "unexpected rejection")
        print("EXPECTED FAILURE:", error)
        return
    raise ArithmeticError("negative control passed")


def mul(a, b):
    require(len(a[0]) == len(b), "matrix sizes")
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(r, c)) for c in cols] for r in a]


def trans(a):
    return [list(col) for col in zip(*a)]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def diag(values):
    return [[v * (i == j) for j in range(len(values))]
            for i, v in enumerate(values)]


def add(*matrices):
    return [[sum(vs) for vs in zip(*rows)] for rows in zip(*matrices)]


def scale(k, a):
    return [[k*x for x in row] for row in a]


def kron(a, b):
    return [[x*y for x in row for y in block] for row in a for block in b]


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def norm2(a):
    return sum(x*x for row in a for x in row)


def sandwich(v, x):
    return mul(mul(v, x), trans(v))


def det(a):
    total = 0
    for perm in permutations(range(len(a))):
        term = (-1)**sum(i > j for i, j in combinations(perm, 2))
        for i, j in enumerate(perm):
            term *= a[i][j]
        total += term
    return total


def matrix_checks(L, detailed):
    for G, bounds in [([[2, 1, 0], [1, 1, 0], [0, 0, 0]], (66, 37, 19)),
                      (diag([3, 0, 0]), (52, 42, 26))]:
        a = [[F(1, 2)-4*L/9 + (L-F(1, 2))*(i == j) - G[i][j]/(4*L)
              for j in range(3)] for i in range(3)]
        minors = [det([r[:i] for r in a[:i]]) for i in (1, 2, 3)]
        for m, bound in zip(minors, bounds):
            require(m > (F(bound, 100) if detailed else 0), "Sylvester test")
        print("L =", L, "leading minors =", ", ".join(map(str, minors)))


def scalar_checks():
    M = 25*24//2
    L = F(172322, 100000)
    p = 3
    require(L > F(p, M) and (L-F(p, M))**2 >
            p*(1-F(2*p, M))*(1-F(1, 2*M)), "centered radical")
    require(F(1733, 1000)**2 > 3, "uncentered radical")
    matrix_checks(L, True)
    matrix_checks(F(1733, 1000), False)
    U = F(1502947, 1000000)
    A = (1+L)/3 - 1/(4*L)
    d = 1 - 1/(2*L)
    require(A > 0 and F(3, 2)*d > 1, "monotonicity")

    def f(s):
        return A*s*s + L/16*(d*s-1)**2 - L

    require(f(U) > F(1, 10**6) and f(U-F(1, 10**6)) < 0, "root bracket")
    print("f(U) =", f(U))
    negative_control(lambda: require(f(F(3, 2)) > 0, "f(3/2) is not positive"),
                     "f(3/2) is not positive")
    # For R=sqrt(3), (R-9*((1+R)/3-1/(4*R))/4)/R
    # equals (2-R)^2/16 = 7/16 - R/4. Check the two coefficients.
    require((1-F(3, 4)+F(9, 16*3), -F(3, 4*3)) ==
            (F(4+3, 16), -F(4, 16)), "radical identity")
    lo, hi = F(173205, 100000), F(173206, 100000)
    require(lo**2 < 3 < hi**2 < 4, "sqrt(3) interval")
    require((2-lo)/4 < F(67, 1000), "residual radius")
    require(F(2, 3)*hi*((2-lo)/4)**2/(lo-F(1, 2)) < F(65, 1000)**2,
            "triple radius")
    t = F(133, 200)
    require(t < 1/U < F(2, 3) and F(3, 2)/U > F(998, 1000), "interval")
    require(4 > 2+4*(1-t), "linear condition")
    dist = 25-(25-3*t)**2/(25-6*t+3*t*t)
    require(dist > F(101, 100), "purity comparison")
    print("AS endpoint =", 1/U, "fraction of APPT interval =", F(3, 2)/U)
    print("t = 133/200, squared distance after rescaling =", dist)


def endpoint_checks():
    small, large, other = F(435, 1000), F(567, 1000), F(67, 1000)
    mu, U = F(48, 100), F(1502947, 10**6)
    require(F(1, 2)-F(65, 1000) >= small and U/3+F(65, 1000) < large,
            "four large magnitudes")
    delta_max = F(2, 100)
    require(1-F(3, 4)-mu**2 < delta_max, "deficit")
    gap, loss, internal = F(15, 100), F(36, 100), F(65, 100)
    require(small**2-large*other > gap and large**2+large*other < loss
            and 2*large**2 < internal, "exterior gaps")
    y, threshold = F(35, 100), F(287, 100)
    slope = 2*gap**2/delta_max
    require(slope > internal and (3-internal*y)**2/6+slope*y > 2
            and 3-loss*y > threshold, "leakage")
    q = F(47, 60)
    require(6-3*(2-4*mu)/small**2 > 6*q, "projection overlap")
    require(12*q*q > 1 and threshold > q
            and (threshold-q)**2 > 11*(1-q*q), "projection obstruction")
    lo, hi = F(173205, 100000), F(173206, 100000)
    require(hi*((2-lo)/4)**2/(lo-F(1, 2)) < F(64, 10000),
            "variance bound")
    require(F(3, 4)-mu*F(3, 2)-F(32, 10000) > hi*F(15, 1000),
            "detector purity")
    print("large-negative endpoint: normalized trace forced above and below",
          threshold)


def partial_transpose(a, b):
    return [[a[(i//b)*b+j%b][(j//b)*b+i%b] for j in range(len(a))]
            for i in range(len(a))]


def appt_check():
    # Q on |00>, |11>, (|01>+|10>)/sqrt(2) in a 5 x 5 system.
    q = diag([int(i in (0, 6)) for i in range(25)])
    for i in (1, 5):
        for j in (1, 5):
            q[i][j] = F(1, 2)
    require(mul(q, q) == q and trace(q) == 3, "rank-three projector")
    z = [[int(i in (0, 6))] for i in range(25)]
    g = partial_transpose(q, 5)
    require(mul(g, z) == scale(F(3, 2), z), "sharp pure vector")

    def ppt(t):
        a = add(identity(25), scale(-t, g))
        value = mul(trans(z), mul(a, z))[0][0]
        require(value >= 0, "PPT pairing negative at t = 667/1000")
        return value

    require(ppt(F(2, 3)) == 0, "contact")
    print("rank-three PT pairing at t = 2/3 is zero")
    negative_control(lambda: ppt(F(667, 1000)),
                     "PPT pairing negative at t = 667/1000")


def filter_check():
    # Complex matrices are represented by two real blocks per axis.
    def realify(a, b):
        return [r+[-x for x in s] for r, s in zip(a, b)] + [
            s+r for r, s in zip(a, b)]

    def real(a):
        return realify(a, scale(0, a))

    d, b = 6, 4
    V = [[0]*3 for _ in range(d*b)]
    for j, values in enumerate((
            {0: F(4, 13), 4: -F(3, 13), 5: F(12, 13)},
            {6: F(3, 5), 8: F(4, 5)}, {7: F(12, 13), 13: F(5, 13)})):
        for i, value in values.items():
            V[i][j] = value
    v = real(V)
    require(mul(trans(v), v) == identity(6), "isometry")
    D = [[0]*d for _ in range(d)]
    D[0][0], D[1][0] = F(3, 5), F(4, 5)
    D = kron(D, identity(b))
    R = real(D)
    require(norm2(mul(trans(v), mul(R, v))) == 0, "zero compression")
    X = sandwich(v, real(diag([F(9, 10), F(1, 2), F(1, 5)])))
    I = identity(2*d*b)
    J1 = add(R, trans(R))
    J2 = realify(scale(0, D), add(D, scale(-1, trans(D))))
    h = F(16, 25)
    lifts = []
    for J, a, b0 in [(J1, F(8, 5), F(2, 5)), (J2, F(4, 5), F(4, 5))]:
        require(J == trans(J) and a*b0 == h, "filter signs")
        require(norm2(mul(J, mul(add(J, scale(-a, I)), add(J, scale(b0, I))))) == 0,
                "filter spectrum")
        total = scale(0, I)
        for z, sign in ((b0, 1), (a, -1)):
            T = scale(1/(a+b0), add(scale(z, I), scale(sign, J)))
            alpha = z/(a+b0)
            require(mul(trans(v), mul(T, v)) == scale(alpha, identity(6)),
                    "preserved Gram matrix")
            total = add(total, T, scale(-1/alpha, sandwich(T, X)))
        require(total == add(I, scale(-1, X), scale(-1/h, sandwich(J, X))),
                "pullback sum")
        lifts.append(total)
    correction = scale(1/h, add(sandwich(R, X), sandwich(trans(R), X)))
    require(norm2(correction) > 0 and add(scale(F(1, 2), add(*lifts)), correction)
            == add(I, scale(-1, X)), "averaged correction")
    print("6 x 4 complex filters, three unequal deficits, nonzero correction verified")


def exterior_check():
    # W = (|psi><psi|)^Gamma + 5 |02><02|, psi = 3|00> + 4|11>.
    # Use unnormalized integer coordinates throughout.
    psi = [[3], [0], [0], [0], [4], [0]]
    w = add(partial_transpose(mul(psi, trans(psi)), 3), diag([0, 0, 5, 0, 0, 0]))
    eigs = [16, 12, 9, 5, 0, -12]
    ev = [[0, 0, 0, 0, 1, 0], [0, 1, 0, 1, 0, 0], [1, 0, 0, 0, 0, 0],
          [0, 0, 1, 0, 0, 0], [0, 0, 0, 0, 0, 1], [0, 1, 0, -1, 0, 0]]
    require(det(ev) != 0 and mul(ev, w) == mul(diag(eigs), ev), "eigenbasis")
    delta = trace(w)**2 - norm2(w)
    pairs = list(combinations(range(6), 2))
    z = sorted(a*b for a, b in combinations(eigs, 2))
    require(sum(z)*2 == delta, "pair trace")
    lhs = sum((a+b)**2 for a, b in zip(z, reversed(z)))
    u = [[w[i][k]*w[j][l]-w[i][l]*w[j][k] for k, l in pairs] for i, j in pairs]
    r = [[0]*len(pairs) for _ in pairs]
    for col, (i, j) in enumerate(pairs):
        a, b = (j//3)*3+i%3, (i//3)*3+j%3
        r[pairs.index(tuple(sorted((a, b))))][col] = 1 if a < b else -1
    eye = identity(len(pairs))
    require(mul(r, r) == eye and trans(r) == r, "alternating local swap")
    omega = add(u, sandwich(r, u))
    blocks = [sandwich(scale(F(1, 2), add(eye, scale(sign, r))), u)
              for sign in (1, -1)]
    require(scale(2, add(*blocks)) == omega, "exterior pinching")
    require(lhs <= norm2(omega) == 4*sum(map(norm2, blocks)) <= 2*delta**2,
            "reverse pair inequality")
    for k in (1, 2, 3):
        require((sum(z[:k])+sum(z[-k:]) - F(k, len(z))*delta)**2 <=
                k*(1-F(2*k, len(z)))*(1-F(1, 2*len(z)))*delta**2,
                "centered inequality")

    # Independent exact Gaussian integration of the squared 2-by-2 minors
    # of W_xy. Each monomial in conjugate x and ordinary y has degree 2,2.
    for m, n, block in [(2, 3, blocks[0]), (3, 2, blocks[1])]:
        def entry(i, a, j, b):
            if m == 2:
                return w[3*i+a][3*j+b]
            return w[3*a+i][3*b+j]
        moment = 0
        for a, b in combinations(range(n), 2):
            for c, d in combinations(range(n), 2):
                coeff = {}
                for i in range(m):
                    for j in range(m):
                        for k in range(m):
                            for l in range(m):
                                key = tuple(sorted((i, k))) + tuple(sorted((j, l)))
                                minor = (entry(i, a, j, c)*entry(k, b, l, d)
                                         - entry(i, a, j, d)*entry(k, b, l, c))
                                coeff[key] = coeff.get(key, 0) + minor
                moment += sum(v*v*(1+(i == k))*(1+(j == l))
                              for (i, k, j, l), v in coeff.items())
        require(moment == 4*norm2(block) <= delta**2, "Gaussian minor norm")
    print("exterior comparison (trace 30):", lhs, "<=", norm2(omega),
          "<=", 2*delta**2)
    print("both Gaussian minor integrations agree with the compressed norms")


if __name__ == "__main__":
    scalar_checks()
    endpoint_checks()
    appt_check()
    filter_check()
    exterior_check()
    print("PASS: all exact checks and both expected rejections")

