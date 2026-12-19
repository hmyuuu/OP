"""PC-90382. Offline certificate. Only standard-library integer arithmetic.

Sections in proof.md:
  1-2   kernels, uniform_checks
  3     support_parameters, norm_cell, norm_table, cover
  4-5   stability, upper_checks (ratio control and two sign tests)
  6     sphere_control (limit of the weighted relaxation)
"""

import os
from fractions import Fraction as Q
from math import factorial as fac
from math import isqrt

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"
if not __debug__:
    raise RuntimeError("Run without -O (the certificate uses assertions).")

# All endpoints in I are integers in units 10**(-40).
S = 10**40


def raw(a, b):
    assert a <= b
    z = object.__new__(I)
    z.l, z.h = a, b
    return z


class I:
    __slots__ = ("h", "l")

    def __init__(self, a, b=None):
        if b is None:
            b = a
        assert not isinstance(a, float) and not isinstance(b, float)
        self.l = Q(a) * S // 1
        self.h = -(-Q(b) * S // 1)
        assert self.l <= self.h

    def __add__(x, y):
        if type(y) == int:
            return raw(x.l + y * S, x.h + y * S)
        return raw(x.l + y.l, x.h + y.h)

    __radd__ = __add__

    def __neg__(x):
        return raw(-x.h, -x.l)

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return (-x) + y

    def __mul__(x, y):
        if type(y) == int:
            return raw(x.l * y, x.h * y) if y >= 0 else raw(x.h * y, x.l * y)
        a, b, c, d = x.l * y.l, x.l * y.h, x.h * y.l, x.h * y.h
        return raw(min(a, b, c, d) // S, -(-max(a, b, c, d) // S))

    __rmul__ = __mul__

    def __truediv__(x, y):
        if type(y) == int:
            assert y > 0
            return raw(x.l // y, -(-x.h // y))
        return x * y.inv()

    def __rtruediv__(x, y):
        return x.inv() * y

    def inv(x):
        assert x.l > 0
        return raw(S * S // x.h, -(-S * S // x.l))

    def sqrt(x):
        assert x.l >= 0
        return raw(isqrt(x.l * S), isqrt(x.h * S) + 1)

    def mag(x):
        return max(abs(x.l), abs(x.h))

    def widen(x, a):
        return raw(x.l - a.h, x.h + a.h)

    def __pow__(x, n):
        if n == 0:
            return I(1)
        if n == 1:
            return x
        y = x ** (n // 2)
        s = raw(
            (0 if y.l <= 0 <= y.h else min(y.l * y.l, y.h * y.h)) // S,
            -(-(y.mag() ** 2) // S),
        )
        return s * x if n % 2 else s

    def show(x, n=13):
        k = 10**n

        def fmt(j):
            return (
                ("-" if j < 0 else "")
                + str(abs(j) // k)
                + "."
                + str(abs(j) % k).zfill(n)
            )

        return "[" + fmt(x.l * k // S) + ", " + fmt(-(-x.h * k // S)) + "]"


# Fourier series term with |n|=k and Bessel series index j.
def coeff(k, j):
    return Q((-1) ** j, 2 ** (k + 2 * j - 1) * fac(j) * fac(k + j))


def kernels(m, N):
    for n in range(-N, N + 1):
        if (n - m) % 6:
            continue
        k = abs(n)
        for j in range((N - k) // 2 + 1):
            l = k + 2 * j
            if l:
                yield n, l, coeff(k, j)


def support_parameters(X, Y, Z, s):
    # (6) uses the field. The tangential coefficient in (12) uses Z.
    rf, rt = X / Y, Z / Y
    u = 1 - 1 / (1 + s * X**2)
    v = 1 - 1 / (1 + 6 * s * X**2 / 7)
    tau = 1 - u - v
    return rf, rt, u, v, tau, tau / rf


# Analytic bounds for all radii, including sector exclusion.
GAP = Q(1, 80000)  # strict upper bound on |r_t - r_f| for a <= 1


def uniform_checks():
    A = Q("1.471")

    # Absolute tail after total degree N including one moment derivative.
    def tail(A, N):
        assert 2 * A < N + 1
        return 4 * A**N / fac(N)

    e = tail(A, 24)
    e19 = tail(A, 19)
    assert e < Q("1e-18")
    assert tail(Q(1), 12) < Q("1e-8")

    # Sector 1 principal terms and aliases.
    def alias(a, fun):
        return (
            sum(
                abs(b) * fun(n, l) * a ** (l - 1)
                for n, l, b in kernels(1, 24)
                if n != 1
            )
            + 2 * e
        )

    def aliasd(fun):
        return (
            sum(
                abs(b) * fun(n, l) * (l - 1) * A ** (l - 2)
                for n, l, b in kernels(1, 24)
                if n != 1
            )
            + 30 * e
        )

    for func, b1, b2 in [
        (lambda n, l: 1, ".003", ".009"),
        (lambda n, l: l, ".015", ".041"),
        (lambda n, l: abs(n), ".015", ".041"),
    ]:
        assert alias(A, func) < Q(b1) and aliasd(func) < Q(b2)
    assert alias(A, lambda n, l: abs(n - 1)) < Q(".017")
    assert alias(1, lambda n, l: 1) < Q(".0007")
    assert alias(1, lambda n, l: l) < Q(".0035")
    assert alias(1, lambda n, l: abs(n)) < Q(".0035")
    assert 1 - A * A / 8 > Q(".72")
    assert 1 - 3 * A * A / 8 + 5 * A**4 / 192 - 7 * A**6 / 9216 > Q(".30")
    assert Q(1, 4) - A * A / 48 > Q(".20")
    assert Q(".285") * Q(".717") > Q(".015") * Q(".003")
    assert Q(".285") > Q(".017")
    assert A / 4 < Q(".37") and 3 * A / 4 < Q("1.11")

    # Principal integrals at A, lower alternating truncation.
    def mainmoment(kind):
        return sum(
            coeff(1, j) * A ** (2 * j) * (2 * j + 1) ** kind * 3 / (2 * j + 3)
            for j in range(4)
        )

    eta = Q(".053")
    assert Q(".015") / Q(".285") < eta and Q(".003") / Q(".717") < eta
    assert (Q(".041") + eta * Q("1.11")) / Q(".285") < Q(".36")
    assert (Q(".009") + eta * Q(".37")) / Q(".717") < Q(".36")
    assert (Q(".003") + eta) / Q(".285") < Q(".20")
    q = Q(3, 11)
    assert q * (eta * eta / 2 + eta * Q(".015")) + e19 < Q(".00062")
    assert q * (
        Q(".36") * (eta + Q(".015")) + eta * eta * Q("1.11") / 2 + eta * Q(".041")
    ) + 30 * e19 < Q(".008")
    assert q * Q(".20") * (eta + Q(".015")) < Q(".0038")
    assert mainmoment(0) - Q(".00062") > Q(".84") and mainmoment(1) - Q(".00062") > Q(
        ".55"
    )
    assert 4 * A * A * Q("1.003") ** 2 / 9 < 1
    # Both f_1 and h_1 have principal part f_0. The larger combined
    # alias bound .030 covers both comparisons with the radial moment.
    assert Q(".20") * (1 - eta**2 / 2) > Q(".030") / A**2
    # For z <= 1 the principal lower bounds are .625 and .875.
    assert Q(".0035") / (Q(".625") - Q(".0035")) < Q(".006")
    assert Q(".0007") / (Q(".875") - Q(".0007")) < Q(".006")
    assert Q(".006") ** 2 / 2 + Q(".006") * Q(".0035") + Q("1e-8") < Q(".00012")
    gap = Q(".006") * (Q(".0035") + Q(".0007")) * q / Q(".55")
    assert gap == Q(189, 15125000) and gap < GAP
    print("  1 <= r_t and |r_t - r_f| <=", gap, "<", GAP, "for a <= 1")
    # Scores are divided by 192*a^2/567.
    s = 4 * A * A / 9
    x = Q(".84")
    floor = (x * Q(".55")) ** 2 / ((1 + s * x * x) * (1 + 6 * s * x * x / 7))
    assert floor > Q(".07")
    for m in [0, 2, 3]:

        def bound(fun, m=m):
            return (
                sum(
                    abs(b) * fun(n, l) * A ** (l - 1) * 3 / (l + 2)
                    for n, l, b in kernels(m, 24)
                    if m or l != 2
                )
                + 4 * e
            )

        f = bound(lambda n, l: 1)
        g = bound(lambda n, l: l)
        h = bound(lambda n, l, m=m: abs(n - m))
        if m == 0:
            f += 3 * A / 16
            g += 3 * A / 8
        assert f * f * (g * g + h * h) < Q(".07")
        print("  sector", m, "normalized ceiling", I(f * f * (g * g + h * h)).show(6))
    # Tails for the derivative comparison, using the Fourier norm
    # sum (1+|index|)*|coefficient| in chi=3 theta.
    assert 4 * 19 * 20 * A**18 / fac(18) < Q("1e-8")
    for m in (1, 4):
        for j in (0, 1):
            b = sum(
                (1 + abs((1 - n) // 3)) * l * abs(c) * A ** (l - 1) * (l - 1) ** j
                for n, l, c in kernels(m, 18)
            )
            assert b < 4 and (j or b < 3)
    assert (5 * 3 + 3 * 4 + 18 + 9 + 1) * Q("1e-8") < Q("1e-6")
    # Bounds for a finite phase increment in (26).
    assert sum(l * abs(c) * A ** (l - 1) for _, l, c in kernels(4, 24)) + e < 2
    assert (
        2 * ((1 + Q(".457428")) * Q("1.015") / Q(".84") + Q(".237968") + 1) / Q(".285")
        < 24
    )
    rad = Q("1e-4")
    assert 2 * 24 * rad / (1 - 24 * rad) / Q(".55") < Q(".01")
    assert Q("1.01") ** 2 - 1 < Q(".021") < 1 - Q(".97")
    assert Q("1.01") ** 2 < Q("1.03")
    assert Q("1.01") * (Q("1.015") / Q(".55") + Q(".01")) < Q("1.90")
    assert (Q("1.03") ** 2 + Q("1.90") ** 2) / Q(".97") ** 2 < 6
    print("  sector 1 normalized score > 0.07, sector and series checks PASS")


# Validated finite quadrature for the two nearly critical radii.
def quad_rule():
    # 24 symmetric nodes on [-1,1]; verify the moments instead of
    # relying on the method for obtaining nodes.
    n = 24

    def leg(x):
        a, b = I(1), x
        for k in range(2, n + 1):
            a, b = b, ((2 * k - 1) * x * b - (k - 1) * a) / k
        return b, a

    L = []
    prev = 0
    sig = leg(I(0))[0].l > 0
    for j in range(1, 301):
        u = Q(j, 300)
        if (leg(I(u))[0].l > 0) != sig:
            lo, hi = prev, u
            for _ in range(110):
                mid = (lo + hi) / 2
                if (leg(I(mid))[0].l > 0) == sig:
                    lo = mid
                else:
                    hi = mid
            x = I(lo)
            p, r = leg(x)
            weight = (1 - x * x) / (n * (r - x * p)) ** 2
            L.extend([(x, weight), (-x, weight)])
            sig = not sig
        prev = u
    assert len(L) == n and all(x.mag() <= S and w.l > 0 for x, w in L)
    for j in range(48):
        exact = I(0 if j % 2 else Q(1, j + 1))
        assert (sum(w * x**j for x, w in L) - exact).mag() <= S // 10**24
    return L


def trig(size):
    # cos/sin of 2*pi*j/size. Products integrated below are even and pi-periodic.
    assert size in (64, 128)
    c = I(0)
    for _ in range(size.bit_length() - 3):
        c = ((1 + c) / 2).sqrt()
    s = (1 - c * c).sqrt()
    a, b = I(1), I(0)
    C = []
    for j in range(size // 4 + 1):
        C.append((a, b))
        a, b = c * a - s * b, c * b + s * a

    def pair(j):
        a, b = C[abs(j)]
        return a, b if j >= 0 else -b

    return [
        (1 if j in (0, size // 4) else 2, {0: (I(1), I(0)), 1: C[j], -1: pair(-j)})
        for j in range(size // 4 + 1)
    ]


def angular_rule(size):
    nodes = []
    for wt, D in trig(size):
        c, s = D[1]
        a, b = c, s
        for j in range(2, 10):
            a, b = c * a - s * b, c * b + s * a
            D[j] = a, b
            D[-j] = a, -b
        nodes.append((wt, D))
    return nodes


# Uniform bounds for the analytic integrands of the upper test.
def errors(A, lo, hi, size, panels, allowance):
    assert 0 < lo < hi and (1 + hi) * 4 < 7

    # From total order 25, sum over all Fourier indices at each
    # order, including a factor l for one derivative.
    def tail(x):
        return 4 * x**24 / fac(24)

    assert tail(A) < Q(1, 10**18)
    for rad, zeta in [(Q(17, 16), 1), (Q(1), 2)]:
        # Original frequency n has exponent (1-n)/3 in zeta.
        # For l>=25, zeta^((l+1)/3) <= 2*(13/10)^l for zeta<=2.
        f = 1 if zeta == 1 else Q(13, 10)
        assert f**3 >= zeta and A * rad * f < 2
        err = 2 * f * tail(A * rad * f)
        var = err
        for n, l, b in kernels(1, 24):
            amp = abs(b) * A ** (l - 1) * (l + hi)
            var += amp * (
                rad ** (l - 1) - 1
                if n == 1
                else rad ** (l - 1) * zeta ** abs((1 - n) // 3)
            )
        # lower bound on n=1 K at real r by alternating series
        assert 1 + lo - (3 + lo) * A * A / 8 > Q(1, 4)
        base = (
            1
            + lo
            - (3 + lo) * A * A / 8
            + (5 + lo) * A**4 / 192
            - (7 + lo) * A**6 / 9216
        )
        # the polynomial is decreasing in (ar)^2
        assert 2 * (5 + lo) * A**2 / 192 < (3 + lo) / 8
        assert base - var > Q(1, 5), (base, var)
        for m in [1, 4]:
            bound = err + sum(
                abs(b) * A ** (l - 1) * l * rad ** (l - 1) * zeta ** abs((1 - n) // 3)
                for n, l, b in kernels(m, 24)
            )
            assert bound < 4
    assert 4 * 7**2 * 4**2 * 5**3 < 10**6
    # Angular alias error, radial polynomial tail & moment errors.
    ratio = Q(8, panels)
    assert 0 < ratio < 1
    eps = 2 * 10**6 * Q(1, 2**size - 1) + 10**6 * (
        3 * ratio**48 + Q(2, 10**24)
    ) / (1 - ratio)
    assert eps < allowance
    return I(allowance)


def buildseries(a):
    series = {}
    for m in [1, 4]:
        for n, l, c in kernels(m, 24):
            j = (1 - n) // 3
            # sector 4 has an extra i
            sign = (-1) ** ((abs(n) - 1 - (m == 4)) // 2)
            series.setdefault(j, []).append((l - 1, I(sign * c * a ** (l - 1)), l, n))
    return series


def moments(a, t0, rule, control=False):
    # A finer rule at a=1 resolves Z-X; the two sign tests use the
    # original 20-panel, 64-angle certificate.
    if control:
        A, lo, hi = Q(1), Q(".40"), Q(".41")
        size, panels, tol, radius = 128, 25, Q("2e-17"), Q("1e-15")
    else:
        A, lo, hi = Q("1.471"), Q(".14"), Q(".15")
        size, panels, tol, radius = 64, 20, Q("1e-12"), Q("1e-11")
    left, right = Q(t0) - radius, Q(t0) + radius
    assert 0 < a <= A and lo < left < right < hi
    t = I(left, right)
    err = errors(A, lo, hi, size, panels, tol)
    nodes = angular_rule(size)
    assert sum(w for w, _ in nodes) == size // 2
    total = [I(0) for _ in range(9)]
    tail = I("1e-18")
    ser = buildseries(a)
    pairs = [(i, j) for i in range(3) for j in range(i, 3)]
    for cell in range(panels):
        for node, wt in rule:
            r = (2 * cell + 1 + node) / (2 * panels)
            powers = [I(1)]
            for _ in range(23):
                powers.append(powers[-1] * r)
            rs = {}
            for j, L in ser.items():
                x = y = z = I(0)
                for power, b, l, n in L:
                    tmp = b * powers[power]
                    x += tmp
                    y += l * tmp
                    z += n * tmp
                rs[j] = (x, y, z)
            sums = [I(0) for _ in range(9)]
            for sw, D in nodes:
                U = [I(0)] * 6
                V = [I(0)] * 6
                for j, triple in rs.items():
                    c, s = D[j]
                    k = 0
                    if j % 2:
                        c, s, k = -s, c, 3
                    for i, v in enumerate(triple, k):
                        U[i] += c * v
                        V[i] += s * v
                U = [x.widen(tail) for x in U]
                V = [x.widen(tail) for x in V]
                kr = U[1] + t * U[0]
                ki = V[1] + t * V[0]
                ratio = ki / kr
                cos = (1 + ratio**2).sqrt().inv()
                inv = cos / kr
                val = [(x + ratio * y) * cos for x, y in zip(U, V)]
                val = val[:3] + [val[i + 3] * val[j + 3] * inv for i, j in pairs]
                for i, v in enumerate(val):
                    sums[i] += v * sw
            f = 3 * r * r * wt / (panels * (size // 2))
            for i, v in enumerate(sums):
                total[i] += v * f
    X, Y, Z, *mom = [x.widen(err) for x in total]
    rf, rt, u, v, _, target = support_parameters(X, Y, Z, I(4 * a * a / 9))
    scaled = a * 10**9
    assert scaled.denominator == 1
    whole, frac = divmod(scaled.numerator, 10**9)
    print(
        f"a = {whole}.{frac:09d}  fixed point image",
        target.show(17 if control else 13),
        flush=True,
    )
    assert target.l > I(left).h and target.h < I(right).l
    print("  X, Y, Z =", X.show(), Y.show(), Z.show())
    return X, Y, Z, rf, rt, u, v, mom


def ratio_control(rule):
    # At P=P_* and phi=0, (12) requires Y*z_M=Z. Test the same
    # support_parameters routine as norm_cell on disjoint enclosures.
    X, Y, Z, rf, rt, *_ = moments(Q(1), ".404178772013416", rule, True)
    print("  Z - X =", (Z - X).show(17))
    print("  r_f, r_t =", rf.show(15), rt.show(15))
    assert (Z - X).h < 0 and 0 < (rf - rt).l and (rf - rt).h < I(GAP).l
    assert rt.l >= S

    def consistent(z_main):
        residual = Y * z_main - Z
        return residual.l <= 0 <= residual.h

    assert consistent(rt) and not consistent(rf)
    print("  FAILING CONTROL: using r_f for z_M in (12) contradicts Y*z_M = Z")


def upper(a, t0, rule, positive):
    X, Y, Z, _, _, u, v, mom = moments(a, t0, rule)
    pairs = [(i, j) for i in range(3) for j in range(i, 3)]
    B = I(192 * a * a / 567) * (X * Y) ** 2 * (1 - u) * (1 - v)
    print("  optimal sector score =", B.show())
    G = [[I(0)] * 3 for _ in range(3)]
    for (i, j), q in zip(pairs, mom):
        G[i][j] = G[j][i] = q * Y
    zero = I(0)
    rows = [[-1 / X, zero, zero], [zero, -1 / Y, zero], [-Z / (X * Y), zero, 1 / Y]]

    def dot(a, b):
        return sum(x * y * G[i][j] for i, x in enumerate(a) for j, y in enumerate(b))

    c = u + v
    U, V, W = rows
    H = [c * x - y for x, y in zip(U, V)]

    def cor(a, b):
        return dot(a, b) - dot(a, H) * dot(b, H) / (c + dot(H, H))

    minor = c - cor(V, V)
    det = minor * (1 - cor(W, W)) - cor(W, V) ** 2
    print("  Schur minor and determinant =", minor.show(), det.show())
    assert minor.l > I(".51").h
    f = [I(".457428") * x + I(".237968") * y + z for x, y, z in zip(U, V, W)]
    g, h, k = [dot(f, l) for l in rows]
    gain = 2 * g * h + k * k - c * g * g - dot(f, f)
    print("  relative quadratic coefficient =", gain.show())
    phase, rad = Q("1e-14"), Q("1e-4")
    remainder = 6 * (phase / rad) ** 4 / (1 - (phase / rad) ** 2)
    assert remainder < Q("1e-11") * phase**2
    finite_difference = B * ((gain * I(phase**2)).widen(I(remainder)))
    if positive:
        assert det.h < 0 and gain.l > 0
        assert finite_difference.l > I("4e-39").h
        print("  PASS: at epsilon=1e-14 the score exceeds B by more than 4e-39")
    else:
        assert det.l > 0 and gain.h < 0
        assert finite_difference.h < 0
        print("  FAILING CONTROL: at epsilon=1e-14 the score is below B")
        print("  FAILING CONTROL: no quadratic gain in the tested perturbation space")


def upper_checks():
    rule = quad_rule()
    ratio_control(rule)
    upper(Q("1.470656127"), "0.145711152486", rule, True)
    upper(Q("1.470656126"), "0.145711152874", rule, False)


# Global equality certificate, first the moment norms and then the scalar cover.


def norm_cell(a, nr):
    # X and Z have the same principal polynomial, with independent errors.
    a2 = a * a
    principal = Y = I(0)
    for j in range(7):
        l = 2 * j + 1
        f = I(coeff(1, j) * 3 / (l + 2)) * a2**j
        principal += f
        Y += l * f
    X = principal.widen(I(".00012"))
    Z = principal.widen(I(".00012"))
    Y = Y.widen(I(".00012"))
    rf, rt, u, v, tau, t = support_parameters(X, Y, Z, 4 * a2 / 9)
    H = Y + t * X
    assert (
        tau.l > 0
        and min(rf.l, rt.l) > 0
        and max(rf.h, rt.h) < 2 * S
        and t.h < 2 * S
        and X.l > S // 2
        and Y.l > S // 2
    )
    xi, yi = X.inv(), Y.inv()
    sums = {}
    series = {
        n: [I(coeff(n, j)) for j in range((12 - n) // 2 + 1) if j + n > 0]
        for n in range(13)
    }
    for j in range(nr):
        r = I(Q(j, nr), Q(j + 1, nr))
        z = a * r
        pw = [I(1)]
        for _ in range(11):
            pw.append(pw[-1] * z)
        Xn = []
        Yn = []
        for n, L in series.items():
            x = y = I(0)
            for k, b in enumerate(L):
                l = n + 2 * k if n else 2 + 2 * k
                f = pw[l - 1] * b
                x += f
                y += l * f
            Xn.append(x)
            Yn.append(y)
        den = Yn[1] + t * Xn[1] - (I(".0035") + I(".0007") * t) * z**4
        # tiny errors in the principal terms
        w = H / (den - I("4e-8"))
        assert w.h < 9 * S

        def add(name, vals, w=w):
            b = sum(v.mag() ** 2 for v in vals)
            sums[name] = sums.get(name, 0) + w.h * b

        for m in range(4):
            ns = range(m - 12, 13, 6)
            x = []
            y = []
            g = []
            for n in ns:
                k = abs(n)
                # Drop the constant unit phase i^(k-1); n=0
                # has leading radial coefficient -ar/2.
                xx = r * Xn[k]
                yy = r * Yn[k]
                if n == 0:
                    xx += a * I(".175")
                    yy += a * I(".336")
                x.append(xx * xi)
                y.append(yy * yi)
                g.append(xx * n * yi)
            if m == 1:
                add("delta", [(p - q) / (1 + tau) for p, q in zip(x, y)])
                # Only r_f gives exact cancellation at n=1. The residual
                # correction for r_t is added after upward rounding.
                add("eps_f", [v * (n - 1) * rf for v, n in zip(x, ns)])
            else:
                add("x" + str(m), x)
                add("y" + str(m), y)
                add("z" + str(m), g)
            if m in (0, 2):
                for c in [0, 1]:
                    # sign choices: m=0 uses +z or -z (same bound by symmetry).
                    # m=2 coefficient at 0 uses +z, at 2 uses -z.
                    add(
                        "A" + str(m) + str(c),
                        [
                            q + (1 + (1 if m == 0 else -1) * rt - 5 * c * u) * p + b
                            for p, q, b in zip(x, y, g)
                        ],
                    )
                    add(
                        "D" + str(m) + str(c),
                        [
                            q + (1 + (-1 if m == 0 else 1) * rt - 2 * c * u) * p - b
                            for p, q, b in zip(x, y, g)
                        ],
                    )
                    if m == 2:
                        for sign in [-1, 1]:
                            add(
                                "J" + str(sign) + str(c),
                                [
                                    q + (1 + sign * rt - 2 * c * u) * p + sign * b
                                    for p, q, b in zip(x, y, g)
                                ],
                            )

    def get(name):
        return I(Q(3 * sums[name], nr * S**3)).sqrt() + I(".000002")

    out = {key: get(key) for key in sums if not key.startswith("J")}
    out["J"] = max(
        (get("J-1" + str(c)) + get("J1" + str(c)) for c in [0, 1]), key=lambda x: x.h
    )
    out.update(u=u, v=v, R=rt)
    return out


def norm_table(step=10, nr=160, end=1000):
    dic = {}
    for j in range(0, end, step):
        box = I(Q(j, 1000), Q(min(end, j + step), 1000))
        out = norm_cell(box, nr)
        for k, v in out.items():
            dic[k] = max(dic.get(k, 0), -(-v.h * 10000 // S))
    # All entries are in 1e-4 units. On each residual charge space,
    # ||z - sigma*r_t*x|| <= eps_f + GAP*delta by (13).
    adjusted = dic["eps_f"] + GAP * dic["delta"]
    dic["eps"] = -(-adjusted // 1)
    return dic


def large(*vs):
    return raw(max(x.l for x in vs), max(x.h for x in vs))


def hyp(x, y):
    return (x**2 + y**2).sqrt()


def cover(c):
    assert c["eps"] >= c["eps_f"] + GAP * c["delta"]
    (
        x0,
        y0,
        z0,
        x2,
        y2,
        z2,
        x3,
        y3,
        z3,
        x1,
        eps,
        U,
        V,
        R,
        A00,
        A01,
        A20,
        A21,
        D00,
        D01,
        D20,
        D21,
        J,
    ) = [
        I(Q(c[k], 10000))
        for k in [
            "x0",
            "y0",
            "z0",
            "x2",
            "y2",
            "z2",
            "x3",
            "y3",
            "z3",
            "delta",
            "eps",
            "u",
            "v",
            "R",
            "A00",
            "A01",
            "A20",
            "A21",
            "D00",
            "D01",
            "D20",
            "D21",
            "J",
        ]
    ]
    assert A00.h > A01.h and A20.h > A21.h and D00.h > D01.h and D20.h > D21.h
    y1 = x1
    z1 = R * x1 + eps
    F = large(x0 * y0, x2 * y2)
    G = x3 * y3
    sqrt2 = I(2).sqrt()
    lam = I(".4").sqrt()
    xe = hyp(x0, sqrt2 * x2)
    xh = hyp(x3, sqrt2 * x1)
    B = xe * large(hyp(y0 + U * x0, z0), hyp(y2 + U * x2, z2))
    H = xh * large(hyp(y1 + U * x1, z1), hyp(y3 + U * x3, z3))
    Z = (
        xe * large(hyp(y1, z1), hyp(y3, z3))
        + xh * large(hyp(y0, z0), hyp(y2, z2))
        + 2 * U / lam * xh * large(x0, x2)
    )
    D = large(
        hyp((U + V) * x1, eps),
        (
            (
                ((U + V) * x1) ** 2
                + (2 * R * x1 + eps) ** 2
                + (x3 + y3) ** 2
                + (z3 + R * x3) ** 2
            )
            / 2
        ).sqrt(),
    )
    assert U.h * 2 < S and V.h <= U.h
    assert large(x0, x2, x3).h < S
    assert ((1 - U) / (1 + U * x1**2 + (1 - U) / 6)).l >= I(".6").h
    aTr = hyp(1 + R, R - 1)
    print("  F G B H Z D =", *[v.show(5) for v in (F, G, B, H, Z, D)], flush=True)

    def matrix(a, b, c, d):
        # largest singular value of an entrywise nonnegative matrix.
        # Use entrywise upper bounds before the formula with differences.
        a, b, c, d = [raw(x.h, x.h) for x in (a, b, c, d)]
        return (hyp(a + d, b - c) + hyp(a - d, b + c)) / 2

    def check(mode, b, j, h):
        # t=b*r, p_0=b*l. At least one of r,l is 1. The expressions
        # after cancellation are finite even on boxes touching b=0.
        r, l = (I(1), j) if mode == 0 else (j, I(1))
        t = b * r
        p = b * l
        d = 1 - t**2
        if (d - 2 * p).h < 0:
            return 1
        C = raw(max(0, (d - 2 * p).l), (d - 2 * p).h)
        s = d.sqrt()
        w = (d + 2 * p).sqrt()
        n = C.sqrt()
        e2 = 1 - h**2
        M = D * w * h + t * (B * e2 + H * h**2)
        cost = 2 * (F * e2 + G * h**2)

        def even(q, directional):
            # Equation (17), squared. D00 etc. are called L_0,L_2 in the text.
            A = A00 + (A01 - A00) * q
            P = A20 + (A21 - A20) * q
            L = D00 + (D01 - D00) * q
            K = D20 + (D21 - D20) * q
            if directional:
                norm = matrix(
                    lam * (n * A + w * z0) / sqrt2,
                    lam * s * P / sqrt2,
                    w * L / 2,
                    s * (K + J) / 2,
                )
                return (norm + sqrt2 * Z * t * h) ** 2 * e2
            norm = matrix(
                lam * w * A / 2, lam * s * P / 2, w * L / 2, s * hyp(K, J) / 2
            )
            return (norm + Z * t * h) ** 2 * e2

        if mode == 0:
            # (20) divided by b^2
            # d/(1-U*t^2) is increasing in d.
            cap = raw(d.l, d.l) / (1 - U * (1 - raw(d.l, d.l)))
            cap2 = raw(d.h, d.h) / (1 - U * (1 - raw(d.h, d.h)))
            A = raw(cap.l, cap2.h)
            trace = (
                1
                - V
                + (1 - U) * A
                - 2 * x1 * U * s * t * h
                - A * cost
                - ((aTr * l + M) ** 2 + even(d, False)) / (1 - U)
            )
            if trace.l > 0:
                return 2
        # (21) divided by b
        scale = hyp(large((R - 1) * l, C * U * (t * r + l)), sqrt2 * (R - 1 + C * U) * l)
        direction = (
            (4 * (d - p) - U * C**2) * l
            - 2 * C * r * M
            + b
            * (
                r**2 * (1 - V - U * C**2 + d - C * cost)
                - 2 * U * x1 * s * h * r * (t * r + 2 * l)
                - ((scale + sqrt2 * r * M) ** 2 + r**2 * even(C, True)) / (1 - U)
            )
        )
        if direction.l > 0:
            return 3
        return 0

    for mode in [0, 1]:
        tally = [0] * 4
        depth = 0
        stack = [(I(0, 1 if mode == 0 else Q(1, 2)), I(0, 1), I(0, 1), 0)]
        while stack:
            b, j, h, k = stack.pop()
            depth = max(depth, k)
            flag = check(mode, b, j, h)
            tally[flag] += 1
            if flag:
                continue
            assert k < 60, (mode, b.show(), j.show(), h.show())
            box = [b, j, h]
            i = max(range(3), key=lambda i: (box[i].h - box[i].l) * [4, 4, 1][i])
            x = box[i]
            mid = (x.l + x.h) // 2
            for p in (raw(x.l, mid), raw(mid, x.h)):
                box[i] = p
                stack.append((*box, k + 1))
        assert sum(tally[1:]) == tally[0] + 1
        print(
            "  chart",
            mode,
            "split, infeasible, trace, direction =",
            tally,
            "depth",
            depth,
            flush=True,
        )


# Total derivatives of the three moment kernels along the optimal branch.


class Jet:
    __slots__ = ("d", "q")

    def __init__(self, q, d=0):
        self.q = I(q) if type(q) == int else q
        self.d = I(d) if type(d) == int else d

    def __add__(x, y):
        if type(y) != Jet:
            return Jet(x.q + y, x.d)
        return Jet(x.q + y.q, x.d + y.d)

    __radd__ = __add__

    def __neg__(x):
        return Jet(-x.q, -x.d)

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return -x + y

    def __mul__(x, y):
        if type(y) != Jet:
            return Jet(x.q * y, x.d * y)
        return Jet(x.q * y.q, x.d * y.q + x.q * y.d)

    __rmul__ = __mul__

    def __truediv__(x, y):
        if type(y) != Jet:
            return Jet(x.q / y, x.d / y)
        q = x.q / y.q
        return Jet(q, (x.d - q * y.d) / y.q)


def absup(x):
    return raw(x.mag(), x.mag())


def radius_box(a):
    base = db = rad = dr = I(0)
    for j in range(10):
        l = 2 * j + 1
        term = I(coeff(1, j) * 3 / (l + 2)) * a ** (2 * j)
        base += term
        db += term * (2 * j) / a
        rad += l * term
        dr += l * term * (2 * j) / a
    X = base.widen(I(".00062"))
    Y = rad.widen(I(".00062"))
    xa = db.widen(I(".008"))
    ya = dr.widen(I(".008"))
    u = 1 - 1 / (1 + 4 * a * a * X**2 / 9)
    v = 1 - 1 / (1 + 8 * a * a * X**2 / 21)
    tau = 1 - u - v
    assert tau.l > 0
    b = u * (1 - u) + v * (1 - v)

    def partial(x, y, scale):
        return (tau * y - Y * ((tau + 2 * b) * x / X + 2 * b * scale)) / X

    tiny = I("-.0038", ".0038")
    slope = partial(tiny, tiny, 0)
    assert slope.mag() < S
    dt = partial(xa, ya, 1 / a) / (1 - slope)
    x = Jet(X, xa + tiny * dt)
    y = Jet(Y, ya + tiny * dt)
    t = Jet(tau * Y / X, dt)
    c = Jet(u + v, 2 * b * (1 / a + x.d / X))
    assert t.q.l > 0 and t.q.h < 2 * S and t.d.mag() < 2 * S
    return x, y, t, c, u


def stable_box(a, r, params):
    X, Y, t, c, _ = params
    z = a * r
    p = [I(1)]
    for i in range(17):
        p.append(p[-1] * z)
    fs = {}
    # For sector 4 remove the factor i*r. For sector 1 keep the
    # original radial coefficient. Use chi=3 theta in both cases.
    for n in (n for n in range(-18, 19) if n % 6 in (1, 4)):
        k = abs(n)
        odd = k % 2
        sign = (-1) ** ((k - 1 - (1 - odd)) // 2)
        x = y = dx = dy = I(0)
        for j in range((18 - k) // 2 + 1):
            l = k + 2 * j
            q = I(sign * coeff(k, j)) * p[l - 2 + odd]
            if not odd:
                q = q * a
            x += q
            y += l * q
            dx += (l - 1) * q
            dy += (l - 1) * l * q
        fs[n] = Jet(x, dx / a), Jet(y, dy / a)
    K = {}
    hs = {}
    for n, (x, y) in fs.items():
        if n % 2:
            K[(1 - n) // 3] = y + t * x
        else:
            hs[(1 - n) // 3] = (x, y, x * n)
    k = K[0]
    err = I("1e-8")
    alias = sum(absup(b.q) for j, b in K.items() if j) + 3 * err
    ad = sum(absup(b.d) for j, b in K.items() if j) + 5 * err
    lo = k.q - alias
    assert lo.l > 0
    lk = k.d / k.q
    log = lk.widen((ad + absup(lk) * alias) / lo)
    # Divide the odd part by sin(chi) in (28). The only nontrivial
    # sharp sine-ratio enclosure here is sin(3 chi)/sin(chi) in [-1,3].
    U = [Jet(0) for _ in range(3)]
    for i, b in K.items():
        for j, hsj in hs.items():
            m = j - i
            f = I(1) if abs(m) == 1 else I(-1, 3) if abs(m) == 3 else I(-abs(m), abs(m))
            if m < 0:
                f = -f
            for idx, h in enumerate(hsj):
                U[idx] += b * h * f
    U = [Jet(x.q.widen(I("1e-6")), x.d.widen(I("1e-6"))) for x in U]
    ZZ = Jet(X.q.widen(I(".00124")), X.d.widen(I(".016") + I(".0076") * absup(t.d)))
    R = [U[0] * Y / X, U[1] - U[0] * c * Y / X / 2, -U[2] + U[0] * ZZ / X]
    # derivative up to a common positive scalar
    vals = [m.d - m.q * (3 * log + Y.d / Y.q) / 2 for m in R]
    eve = []
    for i in (0, 1):
        coeffsum = err + sum(absup(h[i].q) for h in hs.values())
        eve.append(
            3
            * r**4
            * Y.q
            / lo
            * (coeffsum * (I(".708") + I(".053")) / [X.q, Y.q][i]) ** 2
        )
    return [x.q for x in R] + vals, eve


def stability(N=88, NR=100):
    mn = [S * 100] * 6
    worst = 0
    for i in range(N):
        a = I(1 + Q(471 * i, 1000 * N), 1 + Q(471 * (i + 1), 1000 * N))
        params = radius_box(a)
        u = params[-1]
        assert 2 * u.h < S
        E = [I(0), I(0)]
        for j in range(NR):
            r = I(Q(j, NR), Q(j + 1, NR))
            out, eve = stable_box(a, r, params)
            mn = [min(z, x.l) for z, x in zip(mn, out)]
            E = [q + w / NR for q, w in zip(E, eve)]
        g, h = [y.sqrt() for y in E]
        eve = (h + (1 - 2 * u) * g) ** 2 + 2 * g * h
        worst = max(worst, eve.h)
    assert min(mn) > 0 and worst < S
    assert all(v * 10000 >= m * S for v, m in zip(mn, (826, 1776, 3348, 314, 1424, 3296)))
    assert worst * 10000 <= 7862 * S
    print(
        "  lower bounds on three numerators and derivative tests (units 1e-4):",
        *[y * 10000 // S for y in mn],
    )
    print("  even perturbation bound (units 1e-4):", -(-worst * 10000 // S))


def sphere_control():
    """At 7/5 the weighted sphere alone admits an improving competitor."""
    a = Q(7, 5)
    x, y, t, c, _ = radius_box(I(a))
    X, Y = x.q, y.q
    Z = X.widen(I(".00124"))
    m = [
        sum(
            coeff(2, j) * (2 + 2 * j) ** i * a ** (2 * j + 1) * 3 / (2 * j + 5)
            for j in range(10)
        )
        for i in (0, 1)
    ]
    f, g = [I(q).widen(I("1e-8")) for q in m]
    # Upper bound on integral |K| r^2 dmu, including aliases and tail.
    cost = sum(
        (2 * j + 1 + t.q) * I(coeff(1, j) * a ** (2 * j) * 3 / (2 * j + 5))
        for j in range(10)
    ) + I(".022")
    lower = (
        2 * f * g / (X * Y)
        + (2 + Z / X) ** 2 * f**2 / Y**2
        - c.q * (f / X) ** 2
        - cost / Y
    )
    assert lower.l > I(".35").h
    print("Weighted sphere control at 1.4: non-phase-only quadratic gain > 0.35")


if __name__ == "__main__":
    print("PC-90382 / exact rational and outward integer-interval verification")
    uniform_checks()
    print("Global comparison on 0 < a <= 1", flush=True)
    bounds = norm_table(10, 160, 1000)
    print("  upper bounds in units of 1e-4:", bounds)
    adjusted = (bounds["eps_f"] + GAP * bounds["delta"]) / 10000
    assert adjusted < Q(".002201") and bounds["eps"] == 23
    print("  corrected residual bound before rounding <=", adjusted, "< 0.002201")
    cover(bounds)
    print("  PASS: no earlier loss through a=1")
    print("Monotonicity and even part on [1,1.471]", flush=True)
    stability()
    upper_checks()
    sphere_control()
    print("PASS: 1 <= a_* < 1.470656127")
    print(
        "First positive threefold second-variation threshold in (1.470656126, 1.470656127)"
    )
    print("The global first loss remains open within the larger interval.")
