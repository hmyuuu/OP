"""Exact finite checks for the order obstruction. No numerical PDE solves."""

import sys
from fractions import Fraction as Q
from math import factorial

if not __debug__ or sys.flags.optimize:
    raise SystemExit("Run without -O or -OO")


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rejected(label, action):
    try:
        action()
    except ArithmeticError as exc:
        print("PASS negative control ({}): rejected: {}".format(label, exc))
        return
    raise RuntimeError("negative control was accepted: " + label)


# Polynomials in one indeterminate, coefficients in order of increasing degree.
def add(*ps):
    return [sum(p[i] for p in ps if i < len(p))
            for i in range(max(map(len, ps)))]


def mul(*ps):
    result = [Q(1)]
    for p in ps:
        z = [Q(0)] * (len(result) + len(p) - 1)
        for i, a in enumerate(result):
            for j, b in enumerate(p):
                z[i + j] += a * b
        result = z
    return result


def power(p, k):
    return mul(*([p] * k))


def derivative(p, k=1):
    for _ in range(k):
        p = [j * a for j, a in enumerate(p) if j]
    return p


def val(p, x):
    ans = Q(0)
    for z in reversed(p):
        ans = ans * x + z
    return ans


def curvature(K, c):
    # V'' numerator over (1+ct)^(5/2), derived by differentiating twice.
    num = [0, K]
    for i in (1, 3):
        num = add(mul([1, c], derivative(num)), mul([-Q(i, 2)*c], num))
    check(num == [-K*c, -K*c*c/4], "second derivative numerator")
    # Compare fourth powers after multiplying by V^2 and clearing denominators.
    diff = add(mul([K*K], power(num, 4), power([1, 1], 9)),
               mul([0, 0, -16], power([1, c], 11)))
    check(len(diff) == 14 and all(a > 0 for a in diff),
          "comparison has a nonpositive coefficient")
    return diff


def excursions():
    K = Q(11, 5)
    c = Q(3, 10)
    diff = curvature(K, c)
    print("PASS wave barrier: 14 positive coefficients, minimum =", min(diff))
    # t=u^2 cancels the t^(-1/2) weight.
    masses = []
    for j in (1, 2, 3):
        poly = mul([2], power([1, 0, -1], j))
        masses.append(sum(Q(a, i+1) for i, a in enumerate(poly)))
    m1, m2, m3 = masses
    check((m1, m2, m2/m1, m3/m2) ==
          (Q(4, 3), Q(16, 15), Q(4, 5), Q(6, 7)), "Jensen weights")
    C = K / 2
    gcoef = Q(8, 5)
    check((m1+m2)**2 >= gcoef**2 * 2*C, "combined lower estimate")
    root = Q(13, 25)
    d = root**2
    mu = m2/m1
    g = gcoef * root**5 / (1-mu*d)**2
    dg = g * (Q(5, 2)/d + 2*mu/(1-mu*d))
    cut = Q(21, 100)
    check(dg > C and d*dg-g < cut, "upper tangent gap")
    w = Q(3, 4)
    # Ninth power of (16/(15 sqrt(2)))^(2/3) w^2/(1+6w/7)^(14/9).
    ninth = m2**6 / 8 * w**18 / (1+m3/m2*w)**14
    check(ninth > cut**9, "prior maximum gap")
    check(2 > Q(14, 9) and w == 1/(Q(7, 3)-1), "maximum threshold")
    print("PASS excursion separation: tangent intercept =",
          d*dg-g, "< 21/100 < lower bound at w=3/4")
    rejected("weakened curvature barrier", lambda: curvature(Q(2), c))


def limiting_forms(c):
    left = Q(1, 4)
    # Real part for t = tau^2.  Verify the completed square.
    minimum = left - 8*left**4
    poly = [left**4+left, -6*left**2, 1]
    check(poly == add(power([-3*left**2, 1], 2), [minimum])
          and minimum > 0, "left coercivity")
    # b_* = f(r-1), f(t) = t(1-t)(2-t). Check f'>0 on [0,1/3].
    f = mul([0, 1], [-1, 1], [-2, 1])
    check(derivative(f, 2) == [-6, 6]
          and val(derivative(f), Q(1, 3)) > 0, "monotonicity of f")
    r0, r1 = 3/Q(7, 3), 3/Q(9, 4)
    check(0 < r0-1 <= r1-1 == Q(1, 3), "wave exponent interval")
    bmax = val(f, r1-1)
    check(bmax == Q(10, 27), "maximum b")
    shifted = add(mul(power([c, 1], 2), [c-1, 1], [c-2, 1]),
                  mul([-bmax], [c, 1]))
    constant, middle, leading = shifted[0], -shifted[2], shifted[4]
    check(constant == c*(val(f, c)-bmax) > 0 and
          middle == -6*c*c+9*c-2 > 0 and leading == 1, "right coercivity")
    check(0 < c < Q(1, 2) and 1-2*(r0-c) < 0 and 2-r0 < r0,
          "tail powers")
    check(2-r0 < Q(3, 4) < 1, "integrable resolvent exponent")
    return minimum, constant, middle


def quotient_checks():
    # Both sides of each coefficient identity have degree <= 4 in d.
    # Verify at five distinct points, then the formulas hold identically.
    for d in map(Q, range(5)):
        b = d*(1-d)*(2-d)
        p = [0, -b, 2, -3, 1]
        quotient = [0, (1-d)*(2-d), d-3, 1]
        check(mul([-d, 1], quotient) == p, "translation factor")
        q = mul([-d-1, 1], quotient)
        shifted = add(*(mul([a], power([1, 1], j))
                        for j, a in enumerate(q)))
        check([shifted[0], -shifted[2], shifted[4]]
              == [d**2*(2-d), 1+d, 1], "translation-removed symbol")
    check(0 < Q(2, 7) < Q(1, 3) < 2, "positivity interval for quotient")
    print("PASS translation factor, conjugated symbol and small-frequency power")


def spectral_checks():
    margins = limiting_forms(Q(2, 5))
    print("PASS limiting forms: left minimum {}, right constant >= {},"
          " quadratic coefficient {}".format(*margins))
    quotient_checks()
    rejected("wrong right weight", lambda: limiting_forms(Q(7, 25)))
    # Real part of (-sigma + i tau)^4 - sigma with tau^2=3 sigma^2.
    # Work in the ring with u^2 = -3.
    a, b = 1, 0
    for _ in range(4):
        a, b = -a-3*b, a-b
    check(a == -8, "frequency-band sign")
    print("PASS unstable-band multiplier = -8 sigma^4 - sigma")


def flat_test(expected):
    # Ordinary power series, v'''=-v. Derive the order-four Euler value.
    jet = [1, 1, 0]
    for _ in range(6):
        jet.append(-jet[-3])
    v = [Q(x, factorial(j)) for j, x in enumerate(jet)]
    u, w = derivative(v), derivative(v, 3)
    a = derivative(mul(u, w, w))[0]
    b = derivative(mul(u, u, w), 3)[0]
    check(-2*(a+b) == expected, "order-four Euler value mismatch")
    return a, b


def jet_scaling():
    # Substitute l=2+t, m=3*l-1+h. Both degrees are free, t,h >= 0.
    # Each expression below is of degree <= 2 in either variable, so the
    # nine evaluations establish coefficient identities for all t,h.
    for t in range(3):
        for h in range(3):
            ell = 2 + t
            m = 3*ell - 1 + h
            j = m - 1 - ell
            check(j == 2 + 2*t + h, "lowest tested jet")
            check(ell*(m-2) - (m+1)*(ell-1) == h, "V scaling gap")
            check(2*ell*(m-2) - 2*m*(ell-1) == 2*(1+t+h),
                  "W scaling gap")
    check(all(m-2-(m+1)//3 == 1 for m in (4, 5)), "remaining jet count")
    print("PASS next quadratic coefficient: all-order jet scaling identities")


def other_checks():
    # Quadratic completion: 4 a (f' + k a'/a f)^2 - 4 k^2 (a')^2/a f^2.
    k = Q(3, 4)
    check(8*k == 6 and 4*k*k == Q(9, 4) and 1-2*k == -Q(1, 2),
          "scalar rigidity square")
    a, b = flat_test(-22)
    print("PASS scalar square and order-four Euler test: -2*({}+{}) = -22"
          .format(a, b))
    rejected("incorrect Euler value", lambda: flat_test(-20))
    # Coefficient lists in m after multiplying cap minus lower bound by 3.
    coeff_n = add(mul([3], [-1, 2]), [0, -2])
    const = mul([-Q(9, 2)], [-1, 2])
    check(coeff_n == [-3, 4] and const == [Q(9, 2), -9],
          "exponent-cap coefficients")
    check(add(mul([Q(9, 4)], coeff_n), const) == [-Q(9, 4), 0],
          "order threshold identity")
    def threshold(m):
        return -val(const, m)/val(coeff_n, m)
    check(threshold(15) == Q(87, 38) and threshold(16) < Q(87, 38),
          "interval endpoint")
    print("PASS exponent cap: n_15 = {}, n_16 = {}".format(
        threshold(15), threshold(16)))


if __name__ == "__main__":
    excursions()
    spectral_checks()
    jet_scaling()
    other_checks()
    print("All finite checks passed. Analytic arguments are in the proof.")
