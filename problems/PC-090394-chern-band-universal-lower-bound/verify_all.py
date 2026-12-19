"""Rational certificate for proof.md. The exclusion uses no momentum mesh."""

import os
import sys
from fractions import Fraction as F
from math import factorial, isqrt

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"

ONE = F(1)
HALF = F(1, 2)
SCALE = 10**9


def check(cond, message):
    if not cond:
        raise ArithmeticError(message)


def up(x):
    return F(-((-x.numerator * SCALE) // x.denominator), SCALE)


def root_lo(x):
    if x < 0:
        raise ArithmeticError("negative lower radicand")
    return F(isqrt(x.numerator * SCALE**2 // x.denominator), SCALE)


def root_hi(x):
    y = root_lo(x)
    return y if y * y == x else y + F(1, SCALE)


class Certificate:
    """All stored constants are rational. tau fixes the definition of D."""

    def __init__(self, e, verbose=False):
        self.e = e
        d = self.d = 2 * e
        L = self.L = 1 + d
        l = self.l = 1 - d
        f = self.f = up(2 * d / l)
        m = self.m = 3 * d
        tau = self.tau = root_hi(4 * d * (1 - d)) + d
        A = self.A = l * l - m * m
        B = self.B = A - f * f
        b = self.b = root_lo(B)
        check(0 < d < HALF and 0 < b < l, "spectral constants")
        diff = root_hi(4 * d * d + ((f + 2 * d * L) / b) ** 2)
        self.c = d + 2 * diff
        self.h0 = 2 * d + m * L
        j0 = 4 * d + 2 * m * L
        self.zcap = up(
            tau * root_hi(L * L + f)
            + root_hi((j0 + self.h0) ** 2 + (f + 4 * d * L + 5 * d) ** 2)
        )
        tcap = (self.zcap + f * f) / B
        angle = 2 * tau + self.c + f + 1 - b
        # Section 3. On |r|>=3/2 the quadratic is increasing and positive.
        top = F(3, 2)
        check((A - tau * L) * top > self.h0, "cut polynomial derivative")
        check(
            (A - tau * L) * top**2 - 2 * self.h0 * top > L * L + tau * L,
            "cut polynomial",
        )
        check(
            tcap < 1
            and all(
                2 * (1 - tcap) * r * r > angle**2 * (1 + r * r) ** 2
                for r in (HALF, top)
            ),
            "angular exclusion",
        )
        check(2 * self.T_hi(HALF) < HALF, "deficit cap")
        if verbose:
            print("Assumed E <=", e, "  delta =", d, "  tau <=", tau)
            print("Global checks passed. z <=", self.zcap, " t <=", up(tcap))
            print("Domain: 0 <= R <= 1/2, 0 <= D <= 1/2")

    def T_hi(self, r):
        return up(self.tau * root_hi(1 + 2 * r * r + 2 * r**4))

    def box(self, rlo, r, dlo, D, passes=5):
        """Enclose a closed rectangle. 'split' is always inconclusive."""
        # In this routine r and D are the UPPER endpoints.
        check(0 <= rlo <= r <= HALF and 0 <= dlo <= D <= HALF, "domain")
        d, L, l, f, m = self.d, self.L, self.l, self.f, self.m
        A, B, b, c = self.A, self.B, self.b, self.c
        T = self.T_hi(r)
        Tlo = self.tau * root_lo(1 + 2 * rlo**2 + 2 * rlo**4)
        x, y = r * r, rlo * rlo
        theta = 2 * self.tau + c + 2 * r * (f + 1 - b)
        W = U = V = L
        margin = None
        for _ in range(passes):
            # Equations (6), (9), (11). Upper bounds except for k.
            h = up(2 * d + m * (L + U) / 2)
            j = 4 * d + 2 * m * W
            z = min(self.zcap, up((L * D + j + 2 * r * h) / (1 - x + Tlo / L)))
            z0 = z + 4 * d + d * W
            t = up((z + f * f) / B)
            n2 = theta**2 * (1 + x) ** 2 - 2 * (1 - t) * y
            if n2 < 0:
                return "angle", None
            n = root_hi(n2)
            k2 = 1 - t * t - n * n
            if k2 <= 0:
                return "split", None
            k = root_lo(k2)
            if k <= 0:
                return "split", None
            g = up((h + f * z0) / b)
            # Equations (12)-(13). Lower bound for the imaginary pairing.
            loss = L * D * D / (2 * Tlo)
            imag = max(
                F(0),
                Tlo * k * B / L - min(L * D, loss + D * root_hi(2 * (L * L - k * B))),
            )
            P = root_hi((L * T) ** 2 - imag**2)
            # Equations (7), (14)-(16). All terms on these RHSs round up.
            block = 4 * d + d * V + f * f
            mixed = 8 * d + c * W + 5 * d * V + f * U
            J = n * L**3 + 2 * L * block + 2 * f * W
            q = up((mixed + P + 3 * f * L * x + r * J) / 2)
            w1 = root_hi(z0**2 + q * q + g * g + ((g * (1 + t) + n * q) / k) ** 2)
            v1 = up(
                W + max(z0, block + (L * L * root_hi(n * n + t * t) + z + f * f) / 2)
            )
            # Equation (17). j2 bounds the squared RMS.
            j2 = 2 * x * x * L * L + 4 * x * W * W + 8 * r**3 * h
            u1 = T + root_hi(j2)
            W, U, V = min(W, w1), min(U, u1), min(V, v1)
            # cost and cross are LOWER bounds, including when cost < 0.
            cost = A * y - 2 * r * h
            p = L * T - L * dlo * dlo / (2 * T) - cost
            cross = (Tlo if cost >= 0 else T) * cost / L
            u2 = min(U * U, T * T - 2 * cross + j2 + 2 * D * root_hi(j2))
            center = (
                L * L
                + m * m
                + 2 * (d + 4 * d * d) * L
                + 5 * d * (5 * d + root_hi(4 * d + U * U))
            ) / 4
            # A positive lower bound contradicts (18) on this whole box.
            margin = l * l - (center + L * L / 2 + p + u2 / 4 + W * W)
            if margin > 0:
                return "energy", margin
        return "split", margin

    def cover(self, limit=15):
        todo = [(F(0), HALF, F(0), HALF, 0)]
        energy = angle = depth_max = 0
        area = F(0)
        worst = ONE
        while todo:
            a, b, c, d, depth = todo.pop()
            depth_max = max(depth_max, depth)
            code, margin = self.box(a, b, c, d)
            if code in ("energy", "angle"):
                area += (b - a) * (d - c)
            if code == "energy":
                energy += 1
                worst = min(worst, margin)
            elif code == "angle":
                angle += 1
            else:
                if depth >= limit:
                    raise ArithmeticError(
                        f"unclosed box {(a, b, c, d)}; margin {margin}"
                    )
                r = (a + b) / 2
                s = (c + d) / 2
                for x, y in ((a, r), (r, b)):
                    for z, w in ((c, s), (s, d)):
                        todo.append((x, y, z, w, depth + 1))
        check(area == F(1, 4), "coverage area")
        print("Area covered:", area)
        print("Exact cover passed:", energy, "energy boxes,", angle, "angular boxes.")
        print("Maximum quadtree depth:", depth_max)
        print(
            "Minimum certified energy slack >=",
            F(worst.numerator * SCALE // worst.denominator, SCALE),
        )
        check(energy > 0 and worst > 0, "coverage")


TARGET = F(7, 2000)


def interpolation_checks():
    # (cos, sin) at the four quarter turns, and the corresponding rows
    # of values and derivatives in the basis 1, cos, sin.
    circle = ((1, 0), (0, 1), (-1, 0), (0, -1))
    val = [(1, c, s) for c, s in circle]
    der = [(0, -s, c) for c, s in circle]
    for i in range(3):
        for j in range(3):

            def entry(x, y, i=i, j=j):
                return val[x][i] * val[y][j]

            center = F(sum(entry(x, y) for x in (0, 2) for y in (0, 2)), 4)
            X = der[0][i] * val[0][j]
            Y = val[0][i] * der[0][j]
            S = der[0][i] * val[2][j]
            R = val[2][i] * der[0][j]
            Z = der[0][i] * der[0][j]
            check(
                der[2][i] * der[0][j] == -Z and der[0][i] * der[2][j] == -Z,
                "mixed derivative signs",
            )
            for x, sg in ((1, 1), (3, -1)):
                check(
                    val[x][i] * der[0][j] == HALF * (Y + R) + sg * Z, "side derivative"
                )
                for y, tg in ((1, 1), (3, -1)):
                    mid = center + HALF * (sg * (X + S) + tg * (Y + R)) + sg * tg * Z
                    check(entry(x, y) == mid, "four midpoint expansion")
            # Both sides after clearing 1+r^2 have degree at most two.
            for r in (-1, 0, 1):
                row = (1 + r * r, r * r - 1, 2 * r)
                check(der[0][i] * row[j] == r * r * X + S + 2 * r * Z, "half angle x")
                check(row[i] * der[0][j] == r * r * Y + R + 2 * r * Z, "half angle y")
    # Check the sign average of the four terms in the midpoint expansion.
    rows = [(1, s, t, s * t) for s in (-1, 1) for t in (-1, 1)]
    for i in range(4):
        for j in range(4):
            check(sum(row[i] * row[j] for row in rows) == 4 * (i == j), "sign average")
    print("PASS: nine basis functions, mixed signs, interpolation and sign average.")


def benchmark_checks():
    # Identity test by unisolvence. Both sides have bidegree at most (2,2).
    for u in (-1, 0, 1):
        for v in (-1, 0, 1):
            norm2 = (
                (3 + 2 * v) ** 2 * (1 - u * u)
                + (3 + 2 * u) ** 2 * (1 - v * v)
                + 6 * (1 - u - v - u * v) ** 2
            )
            check(2 * norm2 == 49 - (2 * u * u - 1) * (2 * v * v - 1), "benchmark norm")
    south = [(u, v) for u in (-1, 1) for v in (-1, 1) if 1 - u - v - u * v < 0]
    check(3 - 2 > 0 and south == [(1, 1)], "south pole preimages")
    u, v = south[0]
    jacobian = (-(3 + 2 * v) * u) * ((3 + 2 * u) * v)
    check(-jacobian > 0, "south pole orientation")

    # e_* = 49/2 - 10 sqrt(6). Since 49/2-x>0 the comparison squares safely.
    def below_star(x):
        return 2 * x < 49 and (F(49, 2) - x) ** 2 > 600

    check(
        TARGET < F(5102, 10**6)
        and below_star(F(5102, 10**6))
        and (F(49, 2) - F(5103, 10**6)) ** 2 < 600,
        "benchmark bracket",
    )
    print(
        "PASS: benchmark squared norm, unique positive south preimage, 0.005102 < e_* < 0.005103."
    )
    # Compare with exp(-1-2 sqrt(2) pi)/4 using lower bounds only.
    pi_low = 16 * (F(1, 5) - F(1, 3 * 5**3)) - F(4, 239)  # Machin's formula
    rt2_low = F(1414, 1000)
    check(rt2_low**2 < 2, "sqrt(2)")
    x = 1 + 2 * rt2_low * pi_low
    ratio = 4 * TARGET * sum(x**i / factorial(i) for i in range(33))
    check(ratio > 270, "comparison with prior bound")
    print("PASS: proved threshold exceeds 270 times the quoted area-bound floor.")


def control():
    # This is a point in a scalar relaxation. Failure cannot certify feasibility.
    test = Certificate(F(37, 10000))
    r = F(3, 25)
    d = F(2, 25)
    verdict, slack = test.box(r, r, d, d, passes=50)
    if verdict != "split":
        print("UNEXPECTED PASS: the stronger control point was excluded.")
        return True
    check(
        verdict == "split" and slack is not None and slack < -F(9, 1000),
        "control should leave a strictly unresolved point",
    )
    print(
        "EXPECTED FAIL: E <= 37/10000, R = 3/25, D = 2/25, computed slack < -9/1000 after 50 passes."
    )
    return False


def main():
    if sys.argv[1:] == ["--control-only"]:
        return 0 if control() else 1
    if len(sys.argv) != 1:
        raise SystemExit("usage: python3 -B verify_all.py [--control-only]")
    interpolation_checks()
    benchmark_checks()
    Certificate(TARGET, verbose=True).cover()
    check(not control(), "negative control")
    print(
        "PASS: E > 7/2000 for odd Chern number. Strict improvement over e_* remains undecided."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
