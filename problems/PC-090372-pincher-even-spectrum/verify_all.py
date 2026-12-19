#!/usr/bin/env python3
"""Exact interval certificates for the even surface diffusion problem PC-90372.

No packages or input files. Run python3 verify_all.py. See proof.md for
the analytic argument, notation, and the role of each finite test.
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "1"

from fractions import Fraction
from math import comb, isqrt

if not __debug__:
    raise SystemExit("Run without -O")


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


# Dyadic balls (m +/- r) / D. All raw endpoint arithmetic uses integers.
BITS = 176
D = 1 << BITS


def cube_floor(n):
    require(n >= 0, "cube root domain")
    a = 1 << ((n.bit_length() + 2) // 3)
    while a and a**3 > n:
        a = (2 * a + n // (a * a)) // 3
    require(a**3 <= n < (a + 1) ** 3, "cube root")
    return a


class I:
    __slots__ = ("m", "r")

    def __init__(self, m, r=0):
        self.m, self.r = m, r

    def lo(self):
        return self.m - self.r

    def hi(self):
        return self.m + self.r

    def mag(self):
        return abs(self.m) + self.r

    def mid(self):
        return I(self.m)

    def __add__(self, y):
        if type(y) is int:
            return I(self.m + y * D, self.r)
        return I(self.m + y.m, self.r + y.r)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.m, self.r)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if type(y) is int:
            return I(self.m * y, self.r * abs(y))
        if not self.mag() or not y.mag():
            return Z
        m = self.m * y.m
        r = self.r * y.mag() + y.r * abs(self.m)
        return I(m >> BITS, (r + (m % D) + D - 1) >> BITS)

    __rmul__ = __mul__

    def __truediv__(self, y):
        if type(y) is int:
            require(y > 0, "integer divisor")
            return bounds(self.lo() // y, -((-self.hi()) // y))
        return self * y.inv()

    def __rtruediv__(self, y):
        return self.inv() * y

    def inv(self):
        require(self.lo() > 0, "reciprocal")
        return bounds((D * D) // self.hi(), -((-D * D) // self.lo()))

    def __pow__(self, n):
        require(type(n) is int and n >= 0, "power")
        if not n:
            return ONE
        if n == 1:
            return self
        y = self ** (n // 2)
        z = y * y
        return z * self if n % 2 else z

    def sqrt(self):
        require(self.lo() >= 0, "sqrt")
        return bounds(isqrt(self.lo() * D), isqrt(self.hi() * D) + 1)

    def cbrt(self):
        return bounds(cube_floor(self.lo() * D * D), cube_floor(self.hi() * D * D) + 1)


def bounds(low, high):
    require(low <= high, "endpoints")
    return I((low + high) // 2, (high - low + 1) // 2)


Z, ONE = I(0), I(D)
UNIT = I(0, D)


def num(s):
    f = Fraction(s)
    n, d = f.numerator * D, f.denominator
    return bounds(n // d, -((-n) // d))


GM, MM, AM = map(
    num, ("0.63169185949612983", "0.030292801498271463", "1.037079401503446")
)
DG, DM, DA = map(num, ("9.25e-15", "1.362e-15", "1.558e-12"))
MU = MM + UNIT * DM
AL = AM + UNIT * DA
HR = (40 * MU * (1 + AL**2) ** 2).cbrt()
G = num("0.55")
LIMIT = num("4.4")
DEN = 20
N = 24
R = 8
DEG = 26


def tail_coefficients():
    # u = U/x, l = x K, j = x J, t = x^-4. E = -4t d/dt.
    def times(a, b):
        return [conv(a, b, i) for i in range(len(a))]

    def reciprocal(a):
        v = [1 / a[0]]
        for i in range(1, len(a)):
            v.append(-v[0] * conv(a, v, i, 1))
        return v

    def shift(a, offset):
        return [(offset - 4 * i) * v for i, v in enumerate(a)]

    u = [AL]
    for n in range(1, 5):
        p = shift(u, 1)
        w = times(p, p)
        w[0] += 1
        s = [w[0].sqrt()]
        for i in range(1, n):
            s.append((w[i] - conv(s, s, i, 1, i)) / (2 * s[0]))
        b = reciprocal(s)
        c = times(b, reciprocal(u))
        d = times(times(b, reciprocal(w)), shift(p, 0))
        l = [x - y for x, y in zip(c, d)]
        j = times(times(u, b), shift(l, -1))
        u.append(-times(shift(j, -1), reciprocal(u))[-1] / (8 * n * MU))
    return [I(v.mag()) for v in u[1:]]


def profile_input():
    # Upward bounds for the absolute entries of Wheeler (D.12).
    for rad, row in zip(
        (DG, DM, DA),
        [
            ("1.988e-8", "3.8992e-5", "2.69288e-4"),
            ("9.936e-11", "2.81255e-5", "1.72491e-5"),
            ("5.00003e-2", "6.14638e-4", "1.2909e-3"),
        ],
    ):
        require((num("3e-11") * sum(map(num, row))).hi() <= rad.lo(), "cube")
    a = AL
    kap = 3 * HR / (4 * num(20).cbrt())
    require(100 * kap.lo() > 47 * D and 100 * kap.hi() < 49 * D, "kappa")
    coeff = tail_coefficients()
    ell = 4 * num(20).cbrt() / 3
    d = 16 * (num(10**14) / 20**19 + num("1e-11"))
    err = [
        d / 20,
        d * ell,
        d * (ell**2 + ell / 60),
        d * (ell**3 + ell**2 / 20 + ell / 1800),
        d * (1 + 20 * ell),
    ]
    for i, c in enumerate(coeff, 1):
        k = 4 * i - 1
        z = c / 20**k
        for j, f in enumerate(
            (
                ONE / 20,
                num(k) / 20,
                num(k * (k + 1)) / 400,
                num(k * (k + 1) * (k + 2)) / 8000,
                4 * i,
            )
        ):
            err[j] += z * f
    budget = list(map(num, ("2e-5", "5e-5", "2e-5", "1e-5", "0.002")))
    require(all(u.hi() < v.lo() for u, v in zip(err, budget)), "tail budgets")
    return [a + UNIT * budget[0], a + UNIT * budget[1], *(UNIT * v for v in budget[2:])]


def tube(x, y):
    t = x + (1 + UNIT) / (2 * DEN)
    box = y
    for _ in range(24):
        u, p, k, j = box
        w = 1 + p * p
        s = w.sqrt()
        f = [p, w / u - w * s * k, s * j / u, -2 * MU * u * (u - t * p)]
        radii = [v.r + (q.mag() + DEN - 1) // DEN for v, q in zip(y, f)]
        if all(rad <= z.r for rad, z in zip(radii, box)):
            return t, box
        box = [I(v.m, (5 * rad) // 4 + 1) for v, rad in zip(y, radii)]
    raise ArithmeticError("tube")


# Coefficient of a product. Delay dyadic rounding to the end of the dot.
def conv(v, w, n, start=0, stop=None):
    m = r = 0
    for i in range(start, n + 1 if stop is None else stop):
        a, b = v[i], w[n - i]
        m += a.m * b.m
        r += a.r * (abs(b.m) + b.r) + b.r * abs(a.m)
    return I(m >> BITS, (r + (m % D) + D - 1) >> BITS)


def series(x, y, mu, length, matrix):
    # Time argument x+z/DEN. Rows of the flux Jacobian are stored sparsely.
    u, p, k, j = ([v] for v in y)
    rows = [u, p, k, j]
    w, s, iu, ws, su, ph = [], [], [], [], [], []
    pu, sp, ju, ps, jsu = [], [], [], [], []
    A = [[] for _ in range(11)]
    for n in range(length):
        w.append(conv(p, p, n) + int(n == 0))
        if n == 0:
            s.append(w[0].sqrt())
            iu.append(1 / u[0])
            is2 = 1 / (2 * s[0])
            invs = 1 / s[0]
        else:
            s.append((w[n] - conv(s, s, n, 1, n)) * is2)
            iu.append(-conv(u, iu, n, 1) * iu[0])
        ws.append(conv(w, s, n))
        su.append(conv(s, iu, n))
        ph.append(u[n] - x * p[n] - (p[n - 1] / DEN if n else Z))
        kd = conv(su, j, n)
        jd = -2 * mu * conv(u, ph, n)
        if matrix:
            pu.append(conv(p, iu, n))
            sp.append(conv(s, p, n))
            ju.append(conv(j, iu, n))
            ps.append((p[n] - conv(s, ps, n, 1)) * invs)
            jsu.append(kd)
            vals = [
                ONE if n == 0 else Z,
                -conv(su, su, n),
                2 * pu[n] - 3 * conv(sp, k, n),
                -ws[n],
                -conv(jsu, iu, n),
                conv(ps, ju, n),
                su[n],
                -2 * mu * (ph[n] + u[n]),
                2 * mu * (x * u[n] + (u[n - 1] / DEN if n else Z)),
                -jd,
                2 * mu * R * u[n],
            ]
            for a, v in zip(A, vals):
                a.append(v / DEN)
        rhs = [p[n], conv(w, iu, n) - conv(ws, k, n), kd, jd]
        for row, val in zip(rows, rhs):
            row.append(val / (DEN * (n + 1)))
    return rows, A


# The last index identifies a term in q=b/R.
SPARSE = (
    ((1, 0),),
    ((0, 1), (1, 2), (2, 3)),
    ((0, 4), (1, 5), (3, 6)),
    ((0, 7), (1, 8), (4, 9), (0, 10)),
    (),
)


def local_step(A):
    # cell (i,j,d) stores all time coefficients at degree d in q.
    cap = (N + 3) // 4
    T = [[[[] for _ in range(cap + 1)] for j in range(5)] for i in range(5)]
    for i in range(5):
        for j in range(5):
            for d, col in enumerate(T[i][j]):
                col.append(ONE if i == j and d == 0 else Z)
    for n in range(N):
        top = min((n + 4) // 4, cap)
        for i, row in enumerate(SPARSE):
            for j in range(5):
                for d, col in enumerate(T[i][j]):
                    if d > top or not row:
                        col.append(Z)
                        continue
                    h = Z
                    for k, idx in row:
                        l = d - int(idx == 10)
                        if l >= 0:
                            h += conv(A[idx], T[k][j][l], n)
                    col.append(h / (n + 1))
    return [[[sum(c, Z) for c in entry] for entry in row] for row in T]


def step_error(A):
    # Absolute majorant over |q|<=1. One bound per row, all columns.
    B = [[v.mag() for v in a] for a in A]
    g = [D] * 5
    for _ in range(32):
        tmp = [
            D + ((sum(B[idx][0] * g[k] for k, idx in row) + D - 1) >> BITS)
            for row in SPARSE
        ]
        if all(v <= z for v, z in zip(tmp, g)):
            break
        g = [(5 * v) // 4 for v in tmp]
    else:
        raise ArithmeticError("fundamental majorant")
    T = [[v] for v in g]
    for n in range(N + 1):
        scale = (n + 1) * D
        for i, row in enumerate(SPARSE):
            val = sum(B[idx][h] * T[k][n - h] for k, idx in row for h in range(n + 1))
            T[i].append((val + scale - 1) // scale)
    return [[T[i][-1]] * 5 for i in range(5)]


def product(blocks):
    if len(blocks) == 1:
        return blocks[0]
    n = len(blocks) // 2
    P, E = product(blocks[n:])
    Q, F = product(blocks[:n])
    sp = [[sum(v.mag() for v in p) for p in row] for row in P]
    sq = [[sum(v.mag() for v in q) for q in row] for row in Q]
    Rm = [[None] * 5 for _ in range(5)]
    err = [[0] * 5 for _ in range(5)]
    m, l = len(P[0][0]), len(Q[0][0])
    for i in range(5):
        for j in range(5):
            e = sum(
                sp[i][k] * F[k][j] + E[i][k] * (sq[k][j] + F[k][j]) for k in range(5)
            )
            rad = (e + D - 1) // D
            row = []
            for d in range(m + l - 1):
                start, stop = max(0, d - l + 1), min(m, d + 1)
                z = sum((conv(P[i][k], Q[k][j], d, start, stop) for k in range(5)), Z)
                if d <= DEG:
                    row.append(z)
                else:
                    rad += z.mag()
            Rm[i][j], err[i][j] = row, rad
    return Rm, err


def center():
    c = [ONE, Z, 1 - GM, Z]
    model = [[Z, Z], [Z, Z], [-DG, Z], [Z, Z], [Z, -DM / MU]]
    blocks, profiles = [], []
    for i in range(20 * DEN):
        x = num(i) / DEN
        left = [v + I(0, a.mag() + b.mag()) for v, (a, b) in zip(c, model)]
        t, box = tube(x, left)
        wide, B = series(t, box, MU, N + 1, True)
        jets, A = series(x, left, MU, N, True)
        central, _ = series(x, c, MM, N, False)
        profiles.append([js + [ws[-1]] for js, ws in zip(jets, wide)])
        c = [sum(cs, Z) + ws[-1] for cs, ws in zip(central, wide)]
        P = local_step(A)
        model = [
            [sum((P[i][k][0] * model[k][l] for k in range(5)), Z) for l in range(2)]
            for i in range(4)
        ] + [model[4]]
        blocks.append((P, step_error(B)))
    y = [v + I(0, a.mag() + b.mag()) for v, (a, b) in zip(c, model)]
    return profiles, y, product(blocks)


# Energy form. Within [0,20] values are unscaled. At the end we
# rescale by u and powers of x^(1/3). Store Hermitian entries as
# (M00, Re M10, Im M10, M11, Re M20, Im M20, Re M21, Im M21, M22).
C = num("0.0385")
EPS = num("0.006")


def flux_coeff(iu, p, r, s, ju):
    # Coefficients a,k,d,e divided by U. ju = J/U.
    w = 1 + p * p
    a = 1 / (w * w)
    k = 2 * p * r * a / w
    d = (
        3 * (r * r + p * s) * a / w
        - 15 * p * p * r * r * a * a
        - r * iu * a
        + p * p * iu**2 * a
        + 3 * p * p * r * iu * a / w
        - iu**2 / w
        - p * ju / w
    )
    e = 2 * p * iu**3 / w + p * r * iu**2 * a + ju * iu
    return (a, k, d, e)


def matrix(a, k, d, e, t, tp, m, drift, potential, g=G):
    t2 = t * t
    return (
        a * (t2 * t2 - tp * tp)
        - k * t * (tp + t2)
        - d * t2
        - e * t
        + m * (2 * drift * t + potential),
        (-4 * a * t * tp + (tp - t2) * k + e) / 2,
        g * (-4 * a * t * t2 + (tp + 3 * t2) * k + 2 * d * t + e - 2 * m * drift) / 2,
        -4 * a * t2 + 2 * t * k + d,
        (2 * a * t2 - k * t) / 2,
        g * (2 * a * tp + t * k) / 2,
        k / 2,
        g * (4 * a * t - k) / 2,
        a,
    )


def check_energy_identity():
    # Reconstruct the Hermitian part of (6) using exact rational outer
    # products. Interpolate in t, t' and the six linear coefficients.
    g = Fraction(11, 20)
    require(G.lo() <= g * D <= G.hi(), "rotation")
    for t in map(Fraction, range(-2, 3)):
        for tp in map(Fraction, range(-1, 2)):
            left = [1, 0, 0], [-t, 1, 0], [t * t - tp, -2 * t, 1]
            right = [1, 0, 0], [t, 1, 0], [t * t + tp, 2 * t, 1]
            for bit in range(6):
                a, k, d, e, dr, pot = [Fraction(i == bit) for i in range(6)]
                # In the real part the drift's symmetric cross term has
                # been integrated into the potential. Keep its skew part.
                raw = [[Fraction(0) for _ in range(3)] for _ in range(3)]
                for scale, y, z in [
                    (a, 2, 2),
                    (k, 1, 2),
                    (d, 1, 1),
                    (e, 1, 0),
                    (2 * dr, 0, 1),
                    (pot, 0, 0),
                ]:
                    for i in range(3):
                        for j in range(3):
                            raw[i][j] += scale * left[y][i] * right[z][j]
                raw[0][1] -= dr
                raw[1][0] -= dr
                packed = []
                for i in range(3):
                    for j in range(i):
                        packed.extend(
                            [
                                (raw[i][j] + raw[j][i]) / 2,
                                g * (raw[i][j] - raw[j][i]) / 2,
                            ]
                        )
                    packed.append(raw[i][i])
                result = matrix(a, k, d, e, t, tp, Fraction(1), dr, pot, g)
                require(tuple(packed) == result, "rotated energy identity")
    print("rotated energy identity verified by rational interpolation")


def schur(mat, h):
    # Add the non-derivative terms from (jet* H jet)' then eliminate M22.
    a, b, c, d, e, f, g, j, k = mat
    l, m, n, o = h
    e, f, g = e + m, f + n, g + o
    inv = 1 / k
    return (
        a - (e * e + f * f) * inv,
        b + l - (g * e + j * f) * inv,
        c - (g * f - j * e) * inv,
        d + 2 * m - (g * g + j * j) * inv,
    )


def positive2(s):
    a, b, c, d = s
    return a.lo() > 0 and d.lo() > 0 and a.lo() * d.lo() > b.mag() ** 2 + c.mag() ** 2


def energy_end(data, tail_constant=C):
    ux, p, r, s, _ = data
    w = 1 + p * p
    bins = 64
    for i in range(bins):
        delta = (2 * i + 1 + UNIT) / (2 * bins * num(20).cbrt())
        ix = delta**3
        iu = ix / ux
        ju = ((-p * iu + 3 * p * r / w) * r - w * p * iu**2 - s) / (w * w)
        a, k, d, e = flux_coeff(iu, p, r, s, ju)
        y = ix * ix
        z = (1 + y).cbrt()
        t = 1 / (5 * z) - 3 * delta * ix**3 / (10 * (y + ONE / 5) ** 2)
        tp = delta**4 * (y + ONE / 3) / (5 * z**4) - 3 * delta**2 * ix**4 * (
            y - 3 * ONE / 5
        ) / (10 * (y + ONE / 5) ** 3)
        mat = matrix(
            a,
            k * delta,
            d * delta**2,
            e * delta**3,
            t,
            tp,
            MU,
            ONE,
            (2 * LIMIT - 5 + p / ux) * delta**4,
        )
        q = tail_constant / ux
        val = list(schur(mat, (Z, q, Z, Z)))
        val[1] += 5 * q * delta**4 / 3
        require(positive2(val), "infinite energy bin " + str(i))


def horner(row, z):
    v = row[-1]
    for c in reversed(row[:-1]):
        v = v * z + c
    return v


def energy_at(x, jet, z):
    u, p, k, j = [horner(row, z) for row in jet]
    x = x + z / DEN
    w = 1 + p * p
    v = w.sqrt()
    iu = 1 / u
    r = w * (iu - v * k)
    s = (2 * p * iu - 3 * v * p * k) * r - w * p * iu**2 - w * w * j * iu
    a, b, d, e = [u * y for y in flux_coeff(iu, p, r, s, j * iu)]
    y = x * x
    f = (1 + y).cbrt()
    t = x / (5 * f) - 3 * x / (10 * (1 + y / 5) ** 2)
    tp = (1 + y / 3) / (5 * f**4) - 3 * (1 - 3 * y / 5) / (10 * (1 + y / 5) ** 3)
    return u, matrix(a, b, d, e, t, tp, MU * u, x, 2 * LIMIT - 5 + x * p * iu)


def energy_center(profiles):
    # Construct a continuous piecewise linear H backwards. Only its
    # certified pointwise inequality, continuity and endpoints matter.
    counts = [0] * 18

    def piece(x, jet, h, zh, lev):
        width = ONE / (1 << lev)
        thick = width / DEN
        zm = zh - width / 2
        u, M = energy_at(x, jet, zm)
        eps = (EPS * u, Z, Z, EPS * u)
        # Three proposals for the slope, using the updated midpoint.
        # H(left) = H(right) - length*slope.
        hm = h
        for _ in range(3):
            slope = [(y - v).mid() for y, v in zip(eps, schur(M, hm))]
            hm = [b - m * thick / 2 for b, m in zip(h, slope)]
        low = [(b - m * thick).mid() for b, m in zip(h, slope)]
        hull = [
            bounds(min(l.lo(), b.lo()), max(l.hi(), b.hi())) for l, b in zip(low, h)
        ]
        deriv = [(b - l) * (DEN << lev) for l, b in zip(low, h)]
        _, box = energy_at(x, jet, zm + UNIT * width / 2)
        if positive2([a + b for a, b in zip(schur(box, hull), deriv)]):
            counts[lev] += 1
            return low
        require(lev + 1 < len(counts), "energy subdivision")
        return piece(x, jet, piece(x, jet, h, zh, lev + 1), zm, lev + 1)

    hc = C * 20 * num(20).cbrt() ** 2
    # The first segment has the exact, algebraic value hc at its right.
    # Enclose that endpoint throughout the secant computation.
    h = [Z, hc, Z, Z]
    for i in reversed(range(len(profiles))):
        h = piece(num(i) / DEN, profiles[i], h, ONE, 0)
    require(h[0].lo() > 0, "energy boundary at zero")
    require(
        sum(n << (len(counts) - 1 - i) for i, n in enumerate(counts))
        == (20 * DEN) << (len(counts) - 1),
        "energy cover",
    )
    print("energy pieces", sum(counts), "by depth", counts)
    print("floor(10^6 H00(0)) =", h[0].m * 10**6 // D)


# Complex rectangles only needed for a small Hermitian test.
def cmul(a, b):
    x, y = a
    z, t = b
    return x * z - y * t, x * t + y * z


def positive5(M):
    for i in range(5):
        if M[i][i][0].lo() <= 0:
            return False
        inv = 1 / M[i][i][0]
        for j in range(i + 1, 5):
            for k in range(i + 1, 5):
                u, v = M[j][k]
                a, b = cmul(M[j][i], M[i][k])
                M[j][k] = u - inv * a, v - inv * b
    return True


# Rows giving Q are listed in proof.md. P = R^T diag(1,3,-9,-2,-18) R.
TRANS = [
    (0, 1, -1, -2, 0),
    (0, 1, 1, 0, 0),
    (1, 0, 0, 1, 0),
    (0, -1, 1, -1, 0),
    (0, 0, 0, 0, 1),
]
WEIGHTS = (1, 3, -9, -2, -18)
P = [
    [sum(sig * r[i] * r[j] for sig, r in zip(WEIGHTS, TRANS)) for j in range(5)]
    for i in range(5)
]


def cone_bin(data, t, br, bi):
    ux, p, r, s, phi = data
    ih = t / HR
    ix = t**3 / 20
    iu = ix / ux
    w = 1 + p * p
    z = ix * ih
    c = p * r / w
    ju = ((-p * iu + 3 * c) * r - w * p * iu**2 - s) / (w * w)
    f = 2 * MU * w * w * ih**4
    # Real and imaginary parts of B. The only imaginary entry is B30.
    B = [
        [Z, ONE, Z, Z, Z],
        [-w * (iu * ih) ** 2, (-p * iu + 3 * c) * ih - z / 3, ONE, Z, Z],
        [w * w * ju * iu * ih**3, -w * p * ju * ih**2, 3 * c * ih - 2 * z / 3, ONE, Z],
        [
            f * (1 - br + phi * iu),
            -((w / (1 + AL * AL)) ** 2),
            Z,
            (4 * c - p * iu) * ih - z,
            -f * phi,
        ],
        [Z, Z, Z, Z, Z],
    ]
    L = [[sum(P[i][k] * B[k][j] for k in range(5)) for j in range(5)] for i in range(5)]
    M = [
        [
            (
                L[i][j] + L[j][i] - P[i][j] * ONE / 2,
                -bi * f * (P[i][3] * int(j == 0) - P[j][3] * int(i == 0)),
            )
            for j in range(5)
        ]
        for i in range(5)
    ]
    return positive5(M)


def cone_end(data):
    n = 64
    for i in range(n):
        t = (2 * i + 1 + UNIT) / (2 * n)
        for br, bi in [(Z, Z), (LIMIT, Z), (Z, 8), (Z, -8)]:
            require(cone_bin(data, t, br, bi), "growth bin " + str(i))


def determinants(y, result):
    # Each column is a vector polynomial in b/R with real ball
    # coefficients, plus a separate absolute (complex modulus) error.
    u, p, _, _ = y
    w = 1 + p * p
    change = [ONE, 1 / HR, -w * w.sqrt() / HR**2, -w * w / (u * HR**3), ONE]
    T, E = result

    def row(r, j):
        co = [k * v for k, v in zip(r, change)]
        poly = [sum(co[i] * T[i][j][d] for i in range(5)) for d in range(DEG + 1)]
        e = (sum(co[i].mag() * E[i][j] for i in range(5)) + D - 1) // D
        return poly, e

    a, b = [[row(r, j) for r in TRANS] for j in (4, 2)]

    def prod(t, s):
        p, e = t
        q, f = s
        z = [
            conv(p, q, d, max(0, d - DEG), min(d, DEG) + 1) for d in range(2 * DEG + 1)
        ]
        return z, (
            sum(v.mag() for v in p) * f + e * (f + sum(v.mag() for v in q)) + D - 1
        ) // D

    def minor(i, j):
        p, e = prod(a[i], b[j])
        q, f = prod(a[j], b[i])
        return [v - w for v, w in zip(p, q)], e + f

    return [minor(0, 1)] + [minor(i, j) for i in (0, 1) for j in (2, 3, 4)]


def plane_ok(lo, up):
    return (
        len(up) == 6
        and lo > 0
        and 3 * lo**2 > sum(w * v**2 for w, v in zip((9, 2, 18, 27, 6, 54), up))
    )


def disks(polys):
    # Translate determinant expansions using powers of the exact dyadic
    # center. Bound each Taylor coefficient by a complex modulus.
    hist = [0] * 14
    skipped = [0] * len(hist)

    def recurse(x, y, h, level):
        if ((x - h) + G * (y - h) - LIMIT).lo() > 0:
            skipped[level] += 1
            return
        cr, ci = x / R, y / R
        rho = num(2).sqrt() * h / R
        powers = [(ONE, Z)]
        for _ in range(2 * DEG):
            powers.append(cmul(powers[-1], (cr, ci)))

        def enclose(pair, lower):
            p, err = pair
            radius = Z
            for i in reversed(range(len(p))):
                a = b = 0
                ra = rb = 0
                for j in range(i, len(p)):
                    v = p[j]
                    u, w = powers[j - i]
                    k = comb(j, i)
                    a += k * v.m * u.m
                    b += k * v.m * w.m
                    ra += k * (v.r * u.mag() + abs(v.m) * u.r)
                    rb += k * (v.r * w.mag() + abs(v.m) * w.r)
                if i == 0 and lower:
                    mag = (
                        isqrt(max(0, abs(a) - ra) ** 2 + max(0, abs(b) - rb) ** 2) // D
                    )
                    return mag - radius.hi() - err
                mag = isqrt((abs(a) + ra) ** 2 + (abs(b) + rb) ** 2) // D + 1
                if i == 0:
                    return mag + radius.hi() + err
                radius = (radius + I(mag)) * rho

        lo = enclose(polys[0], True)
        if lo > 0 and plane_ok(lo, [enclose(j, False) for j in polys[1:]]):
            hist[level] += 1
            return
        require(level + 1 < len(hist), "spectral square " + str((x.m, y.m)))
        for a in (-1, 1):
            for b in (-1, 1):
                recurse(x + a * h / 2, y + b * h / 2, h / 2, level + 1)

    require(R >= 8, "spectral radius")
    recurse(num(4), num(4), num(4), 0)
    require(
        sum(
            (n + s) * 4 ** (len(hist) - 1 - i)
            for i, (n, s) in enumerate(zip(hist, skipped))
        )
        == 4 ** (len(hist) - 1),
        "spectral cover",
    )
    print("spectral squares", sum(hist), "by depth", hist)
    print("squares strictly outside triangle by depth", skipped)


def symmetry_checks(y, transfer):
    # Diagnostic only. Test against exact profile variations in both parities.
    M, E = transfer
    u, p, k, j = y
    w = 1 + p * p
    r = w * (1 / u - w.sqrt() * k)
    kp = w.sqrt() * j / u
    phi = u - 20 * p
    jp = -2 * MU * u * phi
    gamma = GM + UNIT * DG
    for b, start, expected in [
        (1, [Z, gamma, Z, -2 * MU], [p, r, kp, jp]),
        (4, [ONE, Z, gamma - 1, Z], [phi, -20 * r, -k - 20 * kp, -j - 20 * jp]),
    ]:
        for row, err, v in zip(M, E, expected):
            diff = (
                sum(
                    (horner(poly, num(b) / R) + I(0, e)) * s
                    for poly, e, s in zip(row, err, start)
                )
                - v
            )
            require(diff.lo() <= 0 <= diff.hi(), "symmetry check")
    print("transfer consistent with translation and dilation at x=20")


def negative_controls(data):
    try:
        energy_end(data, Z)
    except ArithmeticError as err:
        require(str(err).startswith("infinite energy bin "), "unexpected failure")
        print("negative control - zero tail correction rejected at", err)
    else:
        raise ArithmeticError("zero tail correction accepted")
    require(not cone_bin(data, ONE, Z, 80), "excessive frequency accepted")
    require(not plane_ok(0, [0] * 6), "singular plane accepted")
    require(not plane_ok(D, [0, 0, 0, 0, 0, D]), "bad mixed minor accepted")
    print(
        "negative controls - b=80i growth test, singular plane and oversized mixed minor rejected"
    )


def main():
    print(
        "PC-90372  dyadic bits",
        BITS,
        "step 1/" + str(DEN),
        "time order",
        N,
        "spectral degree",
        DEG,
    )
    data = profile_input()
    print("cube and five differentiated end bounds verified")
    check_energy_identity()
    negative_controls(data)
    energy_end(data)
    cone_end(data)
    print("infinite end - 64 energy bins, 64 growth bins x 4 spectral tests")
    profiles, y, transfer = center()
    print("profile tubes and transfer steps", len(profiles))
    require(max(v.r for v in y) * 10**7 < D, "endpoint uncertainty")
    require(max(max(row) for row in transfer[1]) * 10**12 < D, "transfer remainder")
    print("at x=20 profile radii < 1e-7, extra transfer errors < 1e-12 per entry")
    symmetry_checks(y, transfer)
    energy_center(profiles)
    print("PASS - eigenvalue bound Re b + (11/20)|Im b| < 22/5")
    disks(determinants(y, transfer))
    print("PASS - forced center plane excluded on the closed triangle")
    print("PASS - only the algebraically simple even dilation for Re b >= 0")


if __name__ == "__main__":
    main()
