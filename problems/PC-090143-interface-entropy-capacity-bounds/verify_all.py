#!/usr/bin/env python3
"""Offline algebra and interval checks for PC-90143. No replica fit is used."""

import os
from fractions import Fraction as F
from math import comb, isqrt

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"
if not __debug__:
    raise SystemExit("Optimized Python is disabled for this verifier.")


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def negative(name, test):
    try:
        test()
    except ArithmeticError:
        print("REJECTED negative control - " + name)
        return
    raise RuntimeError("Missed negative control: " + name)


def residual(c):
    # Coefficients in ascending degree after clearing the recurrence denominators.
    n = len(c) - 1
    p = [F(0)] * (2 * n + 4)
    for i, v in enumerate(c):
        for j, b in enumerate([9, 12, 4]):
            for k in range(n - i + 1):
                p[n + 1 + j + k] += b * v * comb(n - i, k) * 2 ** (n - i - k)
        for j, b in enumerate([1, 4, 4]):
            for k in range(n + 2):
                p[n - i + j + k] -= b * v * comb(n + 1, k) * 2 ** (n + 1 - k)
    return p


def approx(n):
    c = [F(1)]
    for i in range(1, n + 1):
        c.append(residual(c + [0])[i + 2] / (8 * i))
    return c


def pi_log():
    def atan(q):
        # 40 terms end on a negative term
        lo = sum(F((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(40))
        return lo, lo + F(1, 81 * q**81)

    a, b = atan(5)
    c, d = atan(239)
    p0, p1 = 16 * a - 4 * d, 16 * b - 4 * c
    h0 = 2 * sum(F(1, (2 * j + 1) * 7 ** (2 * j + 1)) for j in range(30))
    h1 = h0 + F(2, 61 * 7**61) * F(49, 48)
    check(p0**2 > 34 * h1 and h1 < F(29, 100), "sampling mesh")
    return p0, p1, h0, h1


def tail_polys():
    c = approx(16)
    l = c[:-1] + [F(0)]
    u = c[:-1] + [2 * c[-1]]
    for trial, sign in [(l, 1), (u, -1)]:
        p = residual(trial)
        check(not any(p[19:]), "recurrence degree")
        check(
            sign * p[18] * 128**18 > sum(abs(p[j]) * 128**j for j in range(18)),
            "uniform recurrence sign for m >= 128",
        )
    return l, u


def constant():
    p0, p1, h0, h1 = pi_log()
    lower, upper = tail_polys()
    scale = 10**46

    def recur(m, c):
        # Positive recurrence, endpoint m is rational.
        a, b = m.numerator, m.denominator
        den = 2 * b
        num = 2 * a
        top = bot = 1
        for j in range(64):
            top *= num + 3 * b
            bot *= num + b
            num += 2 * den
        x = F(den, num)
        v = F(0)
        for coeff in reversed(c):
            v = x * (v + coeff)
        return v * F(top**2, bot**2)

    def floor_scaled(x):
        return x.numerator * scale // x.denominator

    lo = hi = 0
    ratio = F(4, 3)
    n = 112
    for j in range(-n, n + 1):
        x = ratio**j
        z = F(9, 4) + x * x
        k = isqrt(floor_scaled(z * scale))
        m0, m1 = F(k, scale), F(k + 1, scale)
        check(m0 * m0 <= z <= m1 * m1, "sqrt bounds")
        # P(m) is decreasing. R(x)=(1-P(m))/x^2.
        low = max(F(0), (1 - p1 * recur(m0, upper) / 2) / x)
        high = min(x / z, (1 - p0 * recur(m1, lower) / 2) / x)
        check(0 <= low <= high, "Stieltjes enclosure")
        lo += floor_scaled(low)
        hi += floor_scaled(high) + 1
    tails = (1 + F(4, 9)) * ratio ** (-n) / (ratio - 1)
    r = F(10, 27) ** 34
    rel = 4 * r / (1 - r)
    a = 2 * h0 * F(lo, scale) / p1 / (1 + rel)
    b = 2 * h1 * (F(hi, scale) + tails) / p0 / (1 - rel)
    unit = 10**12
    l = a.numerator * unit // a.denominator
    u = b.numerator * unit // b.denominator + 1
    check(0 < a <= b < F(4, 9) and u - l <= 2, "constant precision")
    check((l, u) == (406637418866, 406637418867), "printed enclosure in proof")
    print("PASS spectral recurrence signs, 225 nodes, mesh and tails")
    print("CERTIFIED %d/10^12 < A_* < %d/10^12" % (l, u))


# Sparse exact polynomials. f * invf = 1 and eps^2 = 0.
class Poly:
    def __init__(self, value):
        if isinstance(value, dict):
            self.p = {key: v for key, v in value.items() if v}
        elif isinstance(value, str):
            self.p = {(value,): F(1)}
        elif isinstance(value, Poly):
            self.p = value.p.copy()
        else:
            self.p = {(): F(value)} if value else {}

    def __add__(self, other):
        out = self.p.copy()
        for key, v in Poly(other).p.items():
            out[key] = out.get(key, 0) + v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.p.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        out = {}
        other = Poly(other)
        for k, v in self.p.items():
            for l, w in other.p.items():
                key = list(k + l)
                if key.count("eps") > 1:
                    continue
                while "f" in key and "invf" in key:
                    key.remove("f")
                    key.remove("invf")
                key = tuple(sorted(key))
                out[key] = out.get(key, 0) + v * w
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError("Nonnegative powers only")
        v = Poly(1)
        for _ in range(n):
            v = v * self
        return v


def equal(a, b, name):
    diff = Poly(a) - b
    if diff.p:
        raise ArithmeticError(name + " residual " + repr(diff.p))


def symbols(names):
    return [Poly(k) for k in names.split()]


def ricci():
    eps, f, fi, h, q, t, kap, S = symbols("eps f invf h q t kap S")
    hr = fi - q * q
    V = -fi - hr - 2 * h * h + 2 * eps * q * kap * S

    def jet(name):
        return [Poly(name + i) for i in ("", "r", "v", "rr", "rv", "vv")]

    e, er, ev, err, erv, evv = jet("eta")
    b, br, bv, brr, brv, bvv = jet("b")
    a, ar, av, arr, arv, avv = jet("a")
    # Coordinates r,v,tau. Rescale tau by a constant to set cosh(v0)=1
    # at the evaluation point, retaining its logarithmic derivatives.
    idx = range(3)
    metric = []
    inv = []
    dl = []
    ddl = []
    for w, wi, lr, lv, lrr, lvv, jetdata in (
        (1, 1, 0, 0, 0, 0, jet("eta")),
        (f, fi, h, 0, hr, 0, jet("b")),
        (f, fi, h, t, hr, 1 - t * t, jet("a")),
    ):
        z, zr, zv, zrr, zrv, zvv = jetdata
        metric.append(w * (1 + 2 * eps * z))
        inv.append(wi * (1 - 2 * eps * z))
        dl.append([lr + eps * zr, lv + eps * zv, Poly(0)])
        ddl.append(
            [
                [lrr + eps * zrr, eps * zrv, 0],
                [eps * zrv, lvv + eps * zvv, 0],
                [0, 0, 0],
            ]
        )

    def dg(i, r):
        return 2 * metric[i] * dl[i][r]

    def ddg(i, r, s):
        return 2 * metric[i] * (ddl[i][r][s] + 2 * dl[i][r] * dl[i][s])

    gam = {}
    dgam = {}
    for k in idx:
        for i in idx:
            for j in idx:

                def numer(d):
                    return (
                        int(j == k) * d(k, i)
                        + int(i == k) * d(k, j)
                        - int(i == j) * d(i, k)
                    )

                val = F(1, 2) * inv[k] * numer(dg)
                gam[k, i, j] = val
                for l in idx:
                    dgam[l, k, i, j] = (
                        F(1, 2) * inv[k] * numer(lambda u, v: ddg(u, v, l))
                        - 2 * dl[k][l] * val
                    )

    def einstein(i, j):
        ric = sum(dgam[k, k, i, j] - dgam[j, k, i, k] for k in idx)
        ric += sum(
            gam[k, i, j] * gam[l, k, l] - gam[l, i, k] * gam[k, j, l]
            for k in idx
            for l in idx
        )
        kinetic = (q - eps * kap * S) ** 2 if i == j == 0 else 0
        return ric - kinetic - int(i == j) * metric[i] * V

    rr = f * einstein(0, 0)
    rv = einstein(0, 1)
    vv = einstein(1, 1)
    tt = einstein(2, 2)
    j = ar + br - 2 * h * e
    fjr = f * (arr + brr - 2 * hr * e - 2 * h * er + 2 * h * j)
    R = avv + 2 * t * av - t * bv - 2 * b
    equal(rr, eps * (2 * e - evv - t * ev - fjr), "radial Einstein equation")
    equal(rv, eps * (-arv - t * (ar - br) + h * ev), "momentum")
    equal(tt - vv, eps * (f * (brr - arr + 2 * h * (br - ar)) + evv - t * ev), "arc")
    lhs = rr - vv - tt
    equal(
        lhs,
        2 * eps * (R + f * h * j + f * q * q * e + 2 * f * q * kap * S),
        "constraint",
    )
    negative(
        "opposite normal contribution to constraint",
        lambda: equal(
            lhs,
            2 * eps * (R + f * h * j + f * q * q * e - 2 * f * q * kap * S),
            "wrong sign",
        ),
    )
    # Normal projection of Laplace(phi)-grad V/2 from the same connection.
    Sr, Sv, Srr, Svv, Vnn = symbols("Sr Sv Srr Svv Vnn")
    norm2 = [q * kap + eps * (Srr - kap**2 * S), eps * Svv, Poly(0)]
    lap = sum(
        inv[i] * (norm2[i] - eps * (gam[0, i, i] * Sr + gam[1, i, i] * Sv)) for i in idx
    )
    residual_n = f * (lap - q * kap - eps * Vnn * S)
    equal(
        residual_n,
        eps
        * (
            f * (Srr + 2 * h * Sr - (Vnn + kap**2) * S - 2 * e * q * kap) + Svv + t * Sv
        ),
        "normal equation",
    )
    zeta = f * q * q * e + 2 * f * q * kap * S
    equal(
        f * ((Vnn + kap**2) * S + 2 * e * q * kap) * q,
        f * (Vnn - 3 * kap**2) * S * q + 2 * kap * zeta,
        "turning mass shift",
    )
    le, jj = symbols("Leta J")
    equal(
        -h * le - jj + f * hr * jj + h * le,
        -f * q * q * jj,
        "master derivative off tip",
    )
    print("PASS symbolic Ricci, four Einstein combinations, scalar projection and turn")


def angular():
    y, z, t = symbols("y z t")
    # L_y K = -d_z [2 z^3(1-z^2)/(y^2+z^2)^2] for K=z^2/(y^2+z^2)
    d = y * y + z * z
    left = (
        2 * z * z * d * d
        + 2 * z * z * (1 + 3 * y * y) * d
        - 8 * z * z * y * y * (1 + y * y)
    )
    right = -(6 * z * z - 10 * z**4) * d + 8 * z**4 * (1 - z * z)
    equal(left, right, "angular kernel")
    # -d_z [pi t/(z(t+z))] /(2z) after clearing factors
    equal(t * (t + z) + z * t, t * (t + 2 * z), "partial fraction derivative")
    equal(
        (1 - z * z) * (1 + z + z * z - F(3, 2) * z * (1 + z)),
        (1 + z) * (1 - F(3, 2) * z + z**3 * F(1, 2)),
        "kernel norm",
    )
    equal(
        1 - F(3, 2) * z + z**3 * F(1, 2) + z * (1 - z * z) * F(1, 2),
        1 - z,
        "trial density",
    )
    p, dp, ddp, s, c = symbols("p dp ddp sin cos")
    # Total derivative d[p'(1-sin)+p cos] = (p+p'')(1-sin)-p.
    equal(
        ddp * (1 - s) - dp * c + dp * c - p * s,
        (p + ddp) * (1 - s) - p,
        "distance integral",
    )
    x, w = symbols("x w")
    equal(
        2 * (1 + x) * (1 + w) * (x + w)
        - 2 * x * w * (2 + x + w)
        - (2 + x + w) * (x + w),
        (x - w) ** 2,
        "asymmetric slack",
    )

    def flux(v):
        check(v * (F(1, 2) + F(1, 3)) == 2, "arc slope")

    flux(F(12, 5))
    negative("arithmetic instead of harmonic arc length", lambda: flux(F(5, 2)))
    print("PASS angular trial and two-sided matching identities")


def background():
    # On a constant-D tail, h=-p_dot, V=-(2-D)p^2-2h^2.
    # V_theta = -2D p p_dot is the scalar equation times 2 sqrt(D)/p.
    # At the simple zero, V_phi_phi/2 = -p_dot^2 for the BF branch.
    d, p, v = symbols("D p pdot")
    p2 = -(1 - d) * p
    equal(-2 * (2 - d) * p * v - 4 * v * p2, -2 * d * p * v, "tail derivative")
    equal(
        -2 * d * v * v,
        -2 * d * ((1 - d) * p * p + v * v) + 2 * d * (1 - d) * p * p,
        "tail mass",
    )
    # Janus, z=beta cosh(2r), f' squared = z^2-beta^2
    z, beta = symbols("z beta")
    f = (1 + z) * F(1, 2)
    equal(2 * f - 2 * z * f + z * z - beta**2, 1 - beta**2, "Janus 2 f^2 Phi")
    equal(-2 * f - 2 * z * f, -4 * f * f, "Janus 2 f^2 V")
    print("PASS near-transparent tail and Janus background identities")


def finite():
    # Probabilities 2^-i; logs below are in bits with log(2) divided out.
    for n in range(2, 13):
        info = list(range(1, n + 1)) + [n]
        p = [F(1, 2**i) for i in info]
        check(sum(p) == 1, "normalization")

        def cov(u, v):
            return sum(a * b * r for a, b, r in zip(u, v, p)) - sum(
                a * r for a, r in zip(u, p)
            ) * sum(b * r for b, r in zip(v, p))

        for H in (info, [i * i + 1 for i in range(len(p))]):
            check(cov(info, H) ** 2 <= cov(info, info) * cov(H, H), "entropy rate")
            if H == info:
                check(cov(info, H) ** 2 == cov(info, info) * cov(H, H), "saturation")
    # Leading strip constants in units with pi divided out
    Ctotal, E, K = symbols("Ctotal E K")
    equal(
        2 * (Ctotal * F(1, 24)) * (K * F(1, 6)) - (E * F(1, 6)) ** 2,
        (Ctotal * K - 2 * E * E) * F(1, 72),
        "strip coefficient",
    )
    d, b = symbols("degeneracy boost")
    l = d + b
    equal(
        (d * l * F(1, 2)) ** 2,
        2 * (l**2 * F(1, 4)) * (d**2 * F(1, 2)),
        "abstract family",
    )
    negative(
        "twice the strip coefficient at a homogeneous cut",
        lambda: check(4 * 1**2 <= 2 * 1, "factor of two"),
    )
    print("PASS entropy rate, sharp strip normalization and abstract family")


def normal():
    # One-dimensional restrictions of P,M, coupling, Riesz data.
    for p in (F(2, 3), F(7, 5)):
        for s in (F(3, 2), F(4, 9)):
            for b in (F(-1), F(2, 3)):
                for m in (F(3), -2 * b * b / p):
                    ell = F(5, 6)
                    D = m + 4 * b * b / p
                    sigma = -4 * s * b * ell / (p * D)
                    zeta = (2 * s * ell + 2 * b * sigma) / p
                    check(m * sigma == -2 * b * zeta, "normal solve")
                    check(
                        ell * zeta
                        == 2 * s * ell * ell / p - D * sigma * sigma / (2 * s),
                        "Schur identity",
                    )
                    check(ell * zeta <= 2 * s * ell * ell / p, "Schur inequality")
    print("PASS stable Schur correction including indefinite bare mass")


if __name__ == "__main__":
    finite()
    ricci()
    normal()
    background()
    angular()
    constant()
    print(
        "PASS all checks (analytic estimates and physical hypotheses are in proof.md)"
    )
