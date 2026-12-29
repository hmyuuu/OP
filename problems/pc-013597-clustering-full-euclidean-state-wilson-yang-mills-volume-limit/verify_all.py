"""PC-13597. Exact checks of finite identities and test instances in proof.md.

This is an arithmetic verifier, not a proof assistant or a Wilson simulator.
All operations are sequential. No file, environment or network input.
"""

from fractions import Fraction as F
from itertools import product
from math import comb, factorial


class Reject(Exception):
    pass


def require(ok, label):
    if not ok:
        raise Reject(label)


def add(p, q, factor=1):
    out = [0] * max(len(p), len(q))
    for j, x in enumerate(p):
        out[j] += x
    for j, x in enumerate(q):
        out[j] += factor * x
    return out


def times(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for j, x in enumerate(p):
        for k, y in enumerate(q):
            out[j + k] += x * y
    return out


def evaluate(p, x):
    value = 0
    for v in reversed(p):
        value = value * x + v
    return value


def weights(n, corrupt=False):
    # Integer numerator over n^2 for F_n. Build from the cosine expansion.
    old, cur = [1], [-1, 2]
    num = [n]
    for j in range(1, n):
        num = add(num, cur, 2 * (n - j))
        old, cur = cur, add(times([-2, 4], cur), old, -1)
    if corrupt:
        num[0] += 1
        num[1] -= 1
    require(times([2, -2], num) == add([1], cur, -1), "Fejer quotient")
    # Laurent substitution x = (z + 2 + 1/z)/4. Compare every frequency.
    v = [F(0) for _ in range(n)]
    for j, coeff in enumerate(num):
        for k in range(j + 1):
            v[k] += F(coeff * comb(2 * j, j + k), 4 ** j)
    require(v == list(range(n, 0, -1)), "Fejer square")
    poly = [1]
    for _ in range(7):
        poly = times(poly, num)
    q = [F(x, n ** 14) for x in poly]
    require(len(q) == 7 * (n - 1) + 1 and sum(q) == 1, "normalization")
    require(sum(map(abs, q)) <= 7 ** (7 * n), "noise amplification")
    for k in range(65):
        x = F(k, 64)
        y = evaluate(q, x)
        require(0 <= y <= 1 and y * (n * n * (1 - x)) ** 7 <= 1,
                "real filter envelope")
    return q


def cone_test(wrong_sign=False):
    # (3 - u)^2 - 4u = (1 - u)(9 - u), u = |p|^2/E^2.
    require(add(times([3, -1], [3, -1]), [0, -4]) == times([1, -1], [9, -1]),
            "cone factorization")
    # IR integration at arbitrary E > 0 gives 3 - u. Test both cone boundaries.
    for E in [F(1, 23), F(1), F(13, 2)]:
        for t in [F(0), F(1, 3), F(1)]:
            p = [E * t * F(k, 5) for k in (3, 4, 0)]
            u = sum(k * k for k in p) / E ** 2
            val = sum(E / E - k * k / E ** 2 for k in p)
            require(val == 3 - u and val ** 2 >= 4 * u, "cone inequality")
    # Scalar kernel at a point of height t on the axis, K(r)=1/r^2.
    # <v,T(t0,y)v> = 1/((2t+t0)^2+y^2). Compare the differentiated
    # rotated bra minus ket with the independent radial derivatives.
    for h in [F(1, 7), F(3), F(23, 10)]:
        for t0 in [F(1, 2), F(4)]:
            d = 2 * h + t0
            left = 4 * h / d ** 4
            right = 2 / d ** 3 + (1 if wrong_sign else -1) * 2 * t0 / d ** 4
            require(left == right, "rotated translation sign")


def gram(q, heights, c, s, vacuum):
    # Two copies of the same tilted scalar word. K(r)=vacuum+1/r^2.
    require(c * c + s * s == 1, "rotation")
    return sum(q[j] * q[k] * (vacuum + 1 / (
        c ** 2 * (x + y) ** 2 + s ** 2 * (x - y) ** 2))
        for j, x in enumerate(heights) for k, y in enumerate(heights))


def tilt_test(q, n, scale=F(1)):
    v = F(1, 13)
    h = [F(1) + F(j, 14 * n) for j in range(len(q))]
    g = gram(q, h, F(1), F(0), v)
    for t in [F(1, 3), F(1, 100 * n)]:
        c, s = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
        plus = gram(q, h, c, s, v)
        minus = gram(q, h, c, -s, v)
        diff = 3 * (plus + minus - 2 * g) / (4 * s * s)
        lower = g - scale * diff
        require(lower <= v <= g, "tilt bracket")
        if n in (6, 8) and t == F(1, 3):
            require((lower > 0) == (n == 8), "local detection threshold")
    # Width is a measured rational quantity. Report a rational upper bound.
    return diff


def certificate_matrix(perturb=False):
    # Three phases, equal weights, means (1,0),(0,1),(-1,-1).
    # Independent massless scalar fluctuations with unit amplitude.
    means = [(1, 0), (0, 1), (-1, -1)]
    v = [[sum(F(x[i] * x[j], 3) for x in means) for j in range(2)]
         for i in range(2)]
    s, c = F(3, 5), F(4, 5)
    require(F(1, 4) / (s * s) == F(25, 36), "tilt coefficient")
    t = F(2)
    lower = [row[:] for row in v]
    for i in range(2):
        lower[i][i] += 1 / (4 * t * t) - 6 * (1 / (4 * c * c * t * t)
                                               - 1 / (4 * t * t)) / (4 * s * s)
    if perturb:
        lower[0][1] += 1
        lower[1][0] += 1
    det = lower[0][0] * lower[1][1] - lower[0][1] * lower[1][0]
    require(lower[0][0] > 0 and det > 0, "positive index two")
    return det


def flux_test(reverse=False):
    # Free scalar comparison, G(x,z)=|x-z|^-2. The singular gradient on a
    # small sphere about x is -2 n / r^3. Contract the Wick bilinear for
    # -T_canonical/(4 pi^2) with n and area 2 pi^2 r^3. Pi cancels exactly.
    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    def velocity(x, i):
        return [-x[i]] + [x[0] if j == i else 0 for j in (1, 2, 3)]

    x = [F(2), F(1, 3), F(-2, 5), F(7, 11)]
    z = [F(-1), F(3, 5), F(4, 5), F(-1, 2)]
    r = [a-b for a, b in zip(x, z)]
    grad = [-2*k/dot(r, r)**2 for k in r]
    count = 0
    for i in (1, 2, 3):
        v = velocity(x, i)
        target = -2 * (x[i]*z[0] - x[0]*z[i]) / dot(r, r)**2
        for n in ([1, 0, 0, 0], [0, F(3, 5), F(4, 5), 0],
                  [F(1, 2), F(-1, 2), F(1, 2), F(-1, 2)]):
            require(dot(n, n) == 1, "sphere normal")
            g = [-2 * e for e in n]
            stress = [[g[a]*grad[b] + grad[a]*g[b] - (a == b)*dot(g, grad)
                       for b in range(4)] for a in range(4)]
            flux = F(1 if reverse else -1, 2)*dot(n, [dot(row, v) for row in stress])
            require(flux == target, "Ward flux sign")
            count += 1
        # Reflection sends the skew generator to its negative.
        jx = [-x[0]] + x[1:]
        jlj = velocity(jx, i)
        require([-jlj[0]] + jlj[1:] == [-a for a in v], "mirror generator")
    return count


def beta_integer_half(n, k):
    # Integral t^n (1-t)^(k-1/2) on [0,1].
    out = F(2, 2 * k + 1)
    for i in range(1, n + 1):
        out *= F(2 * i, 2 * i + 2 * k + 1)
    return out


def stress_constants(wrong=False):
    # For the outer-square tensor with shell weight ds, integrate at fixed E.
    trace = (8 if wrong else 9) * beta_integer_half(2, 1) * factorial(7)
    tt = beta_integer_half(0, 3) * factorial(7)
    require((trace, tt) == (6912, 1440), "stress shell integrals")
    require(3 ** 5 > 9 ** 2 and 27 * factorial(5) == 3240, "IR constants")
    # e <= 1+1+1/2+(1/6)/(1-1/4) < 3.
    require(2 + F(1, 2) + F(1, 6) / (1 - F(1, 4)) < 3, "exponential majorant")
    require(F(1, 6) + F(1) == F(7, 6) and F(28) / F(2, 3) == 42,
            "filter integral")
    return trace, tt


def trace_test(q, n, wrong=False):
    # Physical test spectrum A ds / 6912 plus random metric covariance.
    # Its trace pair is v+r^-8 and the time-time pair is v/16+(5/24)r^-8.
    c, v = F(2, 3), F(1, 31)
    r = [F(3, 2) + F(j, 14 * n) for j in range(len(q))]
    require(c * min(r) == 1 and max(r) < 2, "sampling window")
    U, W = [sum(x * (v + (d * t) ** -8) for t, x in zip(r, q))
            for d in (F(1), c)]
    B = (9 * U + (4 if wrong else -4) * W) / 5
    require(max(0, B) <= v <= U, "trace bracket")
    require(W - v == (U - v) / c ** 8, "dilation")
    J1, K1 = v / 16 + F(5, 24), v + 1
    bound = F(4, 5) * (F(7, 6) * 27 * J1 * F(42, n) ** 6 + K1 * F(42, n) ** 7)
    require(U - B <= F(4, 5) * (W - v) <= bound, "explicit width")
    if n >= 6:
        require(B > 0, "trace detection")
    # A massless scalar shell saturates the lower estimate.
    u, w = [sum(x * (v + (d * t) ** -2) for t, x in zip(r, q))
            for d in (F(1), c)]
    require((9 * u - 4 * w) / 5 == v, "massless endpoint")
    return U - B


def shell_identity(wrong=False):
    # (19) in powers of 1/r. The double Abel integral uses half-integer
    # beta functions. Store x * pi^p as (x,p), x rational.
    def gamma(twice):
        require(twice > 0, "gamma argument")
        if twice % 2 == 0:
            return F(factorial(twice // 2 - 1)), F(0)
        m = (twice - 1) // 2
        return F(factorial(2*m), 4**m * factorial(m)), F(1, 2)

    def beta(a, b):
        x, p = gamma(a)
        y, q = gamma(b)
        z, r = gamma(a + b)
        return x * y / z, p + q - r

    a = [(-1) ** k * comb(9, k) for k in range(10)]
    if wrong:
        a[4] += 1
    for j in range(9):
        require(sum(x * k**j for k, x in enumerate(a)) == 0, "ninefold cancellation")
    # Independently expand (1 - exp(-u))^9.
    expdiff = [0] + [F((-1)**(j + 1), factorial(j)) for j in range(1, 41)]
    target = [1]
    for _ in range(9):
        target = times(target, expdiff)[:41]
    for b in (0, 4):
        for j in range(9, 41):
            ell = j - b - 1
            p = F(ell, 2)
            # h(u) = u^p. Convolve h'' twice with powers -1/2, +1/2.
            x, m = beta(ell - 2, 1)
            y, l = beta(ell - 1, 3)
            require(m + l == 1 and 2 * p * (p - 1) * x * y == 1, "Abel inverse")
            # J_(b+1) coefficient at series index ell, then Laplace.
            coef = sum(F(ak * (-1)**(b+1+ell) * k**(ell+b+1),
                         factorial(ell)*factorial(b+1+ell)) for k, ak in enumerate(a))
            require(coef * factorial(ell) == target[j], "Laplace coefficients")
    require(target[9] == 1 and target[10] == F(-9, 2), "leading coefficients")


def tensor_test(weight=7):
    axes = range(4)
    # Apply pairs of differential operators to the actual monomials of |x|^4.
    # A fourth derivative is constant and vanishes unless the powers match.
    poly = {}
    for i, j in product(axes, repeat=2):
        powers = tuple(2 * (int(k == i) + int(k == j)) for k in axes)
        poly[powers] = poly.get(powers, 0) + 1

    def pi(a, b):
        yield (-1, a, b)
        if a == b:
            for i in axes:
                yield (1, i, i)

    def A(a, b, c, d):
        val = 0
        for (m, i, j), (n, k, l) in product(pi(a, b), pi(c, d)):
            powers = tuple((i, j, k, l).count(t) for t in axes)
            term = m * n * poly.get(powers, 0)
            for h in powers:
                term *= factorial(h)
            val += term
        return val

    trace = 0
    for a, b, c, d in product(axes, repeat=4):
        outer = A(a, b, c, d)
        cross = F(A(a, c, b, d) + A(a, d, b, c), 2)
        I = int(a == b and c == d)
        C = int(a == c and b == d) + int(a == d and b == c)
        require((outer, cross) == (104*I + 8*C, 8*I + 56*C), "fourth derivatives")
        value = weight * outer - cross
        require(value == 720 * I, "tensor cancellation")
        if I:
            trace += value
    require(trace == 11520, "double trace")
    return trace


def shell_tensor():
    # All nonzero future momenta with integer components in this grid.
    # Check rest-frame projection identities and the spin-zero minor.
    count = 0
    for E in range(1, 7):
        for y in product(range(-3, 4), repeat=3):
            p = (E,) + y
            eta = (1, -1, -1, -1)
            s = sum(k * t * t for k, t in zip(eta, p))
            if s < 0:
                continue
            X = [[p[i] * p[j] - (s * eta[i] if i == j else 0)
                  for j in range(4)] for i in range(4)]
            for row in X:
                require(sum(w*u*v for w, u, v in zip(eta, p, row)) == 0, "transversality")
            tr = sum(eta[i] * X[i][i] for i in range(4))
            require(tr == -3*s and X[0][0] == E*E-s, "scalar projection")
            if s:
                # Gram determinant for trace versus time-time, with B added.
                for tensor_weight in (0, 1, 5):
                    a = 9*s*s + tensor_weight*3*s*s
                    b = -(3 + tensor_weight)*s*X[0][0]
                    c = (1 + tensor_weight)*X[0][0]**2
                    require(a*c >= b*b and b == -F(a*X[0][0], 3*s), "positive minor")
            count += 1
    return count


def controls():
    trials = [
        ("wrong spatial sign", "rotated translation sign", lambda: cone_test(True)),
        ("altered Fejer weights", "Fejer quotient", lambda: weights(5, True)),
        ("missing tilt penalty", "tilt bracket", lambda: tilt_test(weights(2), 2, F(0))),
        ("false rank certificate", "positive index two", lambda: certificate_matrix(True)),
        ("wrong spin coefficient", "stress shell integrals", lambda: stress_constants(True)),
        ("reversed dilation sign", "trace bracket", lambda: trace_test(weights(3), 3, True)),
        ("broken shell difference", "ninefold cancellation", lambda: shell_identity(True)),
        ("wrong tensor ratio", "tensor cancellation", lambda: tensor_test(6)),
        ("reflected flux sign", "Ward flux sign", lambda: flux_test(True)),
    ]
    for name, expected, run in trials:
        try:
            run()
        except Reject as error:
            require(str(error) == expected, "unexpected rejection for " + name)
            print("REJECTED", name, "-", str(error))
        else:
            raise Reject("negative control accepted: " + name)
    return len(trials)


def interval(x):
    lo = x * 10**6 // 1
    require(F(lo, 10**6) <= x < F(lo+1, 10**6), "outward interval")
    return "[{}, {}) / 1000000".format(lo, lo+1)


def main():
    print("PC-13597 | exact finite checks | comparison data only")
    cone_test()
    print("PASS cone identity and rotated scalar derivatives")
    print("PASS positive index 2 | determinant", certificate_matrix())
    trace, tt = stress_constants()
    print("PASS spectral integrals | trace", trace, "| time-time", tt)
    print("PASS forward momenta checked", shell_tensor())
    shell_identity()
    print("PASS signed shells | orders 0 and 4 | series through degree 40")
    print("PASS 256 tensor entries | double trace", tensor_test())
    print("PASS scalar Ward flux and mirror | contractions", flux_test())
    for n in (2, 3, 4, 6, 8, 12):
        q = weights(n)
        tilt = tilt_test(q, n)
        width = trace_test(q, n)
        print("PASS n =", n, "| tilt width", interval(tilt), "| trace width", interval(width))
    print("PASS fixed tilt | scalar variance 1/13 | undetected at 6, detected at 8")
    rejected = controls()
    print("PASS all checks |", rejected, "of", rejected, "negative controls rejected")


if __name__ == "__main__":
    main()

