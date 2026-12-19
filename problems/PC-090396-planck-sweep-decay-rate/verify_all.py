#!/usr/bin/env python3
"""Exact checks for the finite-band Planck sweep proof. Python 3, stdlib only."""

import sys
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("Run without -O or -OO.")

b, d = F(1, 100), F(36, 25)
A, D = F(143, 100), F(9, 625)
ell, R, tau = F(1, 40), F(6, 5), F(1, 3)
v = (d - 1) * (1 - b) / (2 * (b + d))


class Rejected(ValueError):
    """A failed certificate condition."""


def require(condition, message):
    if not condition:
        raise Rejected(message)


def negative_control(test, reason):
    try:
        test()
    except Rejected as exc:
        require(str(exc) == reason, "unexpected rejection: " + str(exc))
        print("PASS negative control rejected:", reason)
    else:
        raise Rejected("false certificate passed: " + reason)


def check_geometry(level):
    require(0 < b < 1 < d and 0 < ell < 1 < R and level > 0, "order")
    # On the open upper semiannulus the imaginary part divided by Im z
    # is >= A(1+r^-2) - 2r |1-D/r^4|. Split at r^4 = D.
    require(A * ell > 2 * D, "small-radius phase")
    require(A * (1 + R**2) > 2 * R**3, "large-radius phase")
    inner2 = 4 * (b + ell) / ((d - ell) * (1 - ell) * (1 - b))
    outer2 = 4 * (R - 1) / ((d + R) * (1 + R) * (R - b))
    require(inner2 < level**2, "inner-circle bound")
    require(level**2 < outer2, "outer-circle bound")
    return inner2, outer2


def check_polynomials():
    require(v == F(1089, 7250), "elliptic parameter")
    a = (b + d) / (b + 1)

    def w(u):
        return a * (u + 1) / (u + d)

    require((w(F(-1)), w(b), w(F(1))) == (0, 1, 1 / (1 - v)), "images")
    # Both claimed polynomial identities have degree at most four after
    # clearing denominators, so five distinct arguments suffice.
    for j in range(5):
        u = F(j, 7)
        q = (u + d) * (u + 1) * (u - b) * (u - 1)
        require(q == u**4 + A*u**3 - F(634, 625)*u**2 - A*u + D,
                "quartic coefficients")
        den, num = u + d, a * (u + 1)
        left = q * (a * (d - 1))**2
        right = 2 * (b + d) * num * (den - num) * (den - (1 - v)*num) * den
        require(left == right, "transformed differential")


def check_phase_identity():
    # Multiply by |z|^4. The identity in x,y now has degree at most
    # six in each variable. A 7 by 7 integer grid is unisolvent.
    for x in range(-3, 4):
        for y in range(1, 8):
            re, im = F(1), F(0)
            # Compute Q(z) * conjugate(z)^2, z = x + i y.
            for root in (-d, -1, b, 1):
                re, im = re*(x-root) - im*y, re*y + im*(x-root)
            for _ in range(2):
                re, im = re*x + im*y, im*x - re*y
            r2 = x*x + y*y
            require(im == y*(A*(r2*r2 + r2) + 2*x*(r2*r2 - D)),
                    "phase identity")


def check_shifts():
    # Spot checks of both weight corrections on every basis vector in
    # several finite sections. q is a rational stand-in for exp(-lambda).
    for n in (1, 2, 3, 8, 19):
        for q in (F(1, 7), F(3, 4)):
            for j in range(1, n + 1):
                h = [F(k == j) for k in range(1, n + 1)]
                dh = [q**k * e for k, e in enumerate(h, 1)]
                for i in range(n):
                    # D B = (Id - q^2 W^2) D
                    before = h[i - 2] if i >= 2 else 0
                    d_before = dh[i - 2] if i >= 2 else 0
                    require(q**(i+1)*(h[i]-before) == dh[i]-q**2*d_before,
                            "input shift")
                    # 2 Y U D = D (Id - q^2 (W*)^2)
                    after = h[i + 2] if i + 2 < n else 0
                    d_after = dh[i + 2] if i + 2 < n else 0
                    require(dh[i]-d_after == q**(i+1)*(h[i]-q**2*after),
                            "output shift")


def atan_bounds(x, terms=50):
    require(0 < x < 1 and terms > 0 and terms % 2 == 0, "atan parameters")
    low = sum((-1)**j * x**(2*j + 1) / (2*j + 1) for j in range(terms))
    return low, low + x**(2*terms + 1) / (2*terms + 1)


def pi_bounds():
    re, im = 1, 0
    for a, c in [(5, 1)] * 4 + [(239, -1)]:
        re, im = a*re - c*im, a*im + c*re
    require(re == im > 0 and F(4, 5) < 1, "Machin identity")
    a, b1 = atan_bounds(F(1, 5))
    c, d1 = atan_bounds(F(1, 239))
    return 16*a - 4*d1, 16*b1 - 4*c


def normalized_K(x, terms=512):
    """Enclose 2 K(x) / pi by positive terms and a geometric majorant."""
    require(0 < x < 1 and terms > 0, "K parameters")
    coefficient = power = low = F(1)
    for j in range(1, terms):
        coefficient *= F(2*j - 1, 2*j)
        power *= x
        low += coefficient**2 * power
    return low, low + power * x / (1 - x)


def rate_bounds():
    p0, p1 = pi_bounds()
    t0, t1 = normalized_K(1 - v)
    u0, u1 = normalized_K(v)
    require(0 < p0 < p1 and 0 < t0 < t1 and 0 < u0 < u1, "positive intervals")
    return p0*t0/u1, p1*t1/u0


def check_rate(bounds, left, right):
    require(left < bounds[0] < bounds[1] < right, "rate enclosure")


def main():
    check_polynomials()
    print("PASS quartic, endpoint images, elliptic differential, v =", v)
    check_phase_identity()
    print("PASS polynomial identity for Im(Q(z)/z^2)")
    inner2, outer2 = check_geometry(tau)
    print("PASS annulus phase inequalities on", ell, "<= r <=", R)
    print("PASS squared bounds:", inner2, "<", tau**2, "<", outer2)
    check_shifts()
    print("PASS finite-section shift identities")
    bounds = rate_bounds()
    lo = "4.588190678618689124435278061921"
    hi = "4.588190678618689124435278061922"
    check_rate(bounds, F(lo), F(hi))
    print("PASS", lo, "< G <", hi)
    negative_control(lambda: check_geometry(F(1, 4)), "inner-circle bound")
    negative_control(lambda: check_geometry(F(7, 20)), "outer-circle bound")
    negative_control(lambda: check_rate(bounds, F("4.56975"), F("4.56976")),
                     "rate enclosure")
    print("All checks passed.")


if __name__ == "__main__":
    main()
