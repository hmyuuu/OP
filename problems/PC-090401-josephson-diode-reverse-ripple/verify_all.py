#!/usr/bin/env python3
"""Exact arithmetic checks for the interpolation proof of PC-90401.

No data files, third-party modules, floating point arithmetic or network access.
The analytic comparisons and limiting arguments are proved in the text.
"""
from fractions import Fraction as Q
from math import comb

if not __debug__:
    raise RuntimeError("Optimized Python is disabled for this verifier")


def check(ok, label):
    if not ok:
        raise ValueError(label)


def reject(test, label):
    try:
        test()
    except ValueError as exc:
        check(str(exc) == label, "unexpected failure in mutation")
        print("PASS negative control rejected -> " + label)
    else:
        raise RuntimeError("negative control survived")


def exp_lower(x):
    """Strict lower bound on exp(x) for rational x > 0."""
    x = Q(x)
    check(x > 0, "exponential argument")
    term = total = Q(1)
    for j in range(1, 81):
        term *= x / j
        total += term
    return total


def decay(x):
    return 1 / exp_lower(x)


def atan_bounds(d):
    x = Q(1, d)
    # Even number of terms ends with a negative term.
    lo = sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(10))
    return lo, lo + x**21 / 21


PI = Q(22, 7)
L0 = Q(13, 4)
TOL = Q(1, 100)
GEOM = 1 / (1 - TOL)


def constants():
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    # Machin's identity.
    lo, hi = 16*a - 4*d, 16*b - 4*c
    check(Q(157, 50) < lo < hi < PI, "pi bounds")
    check(lo**2 > 3*L0, "overlap")
    check(2*(lo**2 / 6 - Q(5, 4)) > Q(3, 4), "Euler product tail")
    check(L0 / (exp_lower(L0)-1) < Q(7, 40), "slope lower bound")
    check(Q(3, 2)*L0 + Q(33, 40) == Q(57, 10), "slope endpoint")
    check(Q(9*47, 20)*decay(Q(16, 5)) < Q(7, 8), "left endpoint")
    print("PASS pi, scale overlap, product tail, slopes and endpoint")


def paired_terms(diagonal=2):
    # Divide (3) and (6) by (sin(pi*x)/pi)^2 and test the two
    # independent coefficients, g(m) and g'(m). Neither needs evaluation.
    for m in range(1, 6):
        for j in range(1, 20):
            x = Q(j, 3)
            if x == m:
                continue
            for a, b in [(1, 0), (0, 1)]:
                w = x - m
                lhs = ((a + w*b) / w**2 + (a - (x+m)*b) / (x+m)**2
                       - diagonal*(a + m*b) / x**2)
                rhs = ((2*m*m / (x*(x+m)))**2 / w**2
                       * (a + (b + Q(3, m)*a)*w*(1 + w/(2*m))))
                check(lhs == rhs, "paired Hermite identity")


def mul(*polys):
    result = [1]
    for p in polys:
        new = [0]*(len(p) + len(result) - 1)
        for i, x in enumerate(p):
            for j, y in enumerate(result):
                new[i+j] += x*y
        result = new
    return result


def add(*polys):
    result = [0]*max(map(len, polys))
    for p in polys:
        for i, x in enumerate(p):
            result[i] += x
    return result


def deriv(p):
    return [i*x for i, x in enumerate(p) if i]


def polynomial(b, h, scale, expected):
    # Differentiate (A^2 B^2 C/E) exp(Q) logarithmically and clear ABCE.
    A, B, C, E = [1, -1], [2, -1], [20, -54, -27], [1, 0, -b]
    polys = [A, B, C, E]
    parts = [mul([Q(57, 10), 5], *polys)]
    for i, power in enumerate([2, 2, 1, -1]):
        parts.append(mul([power], deriv(polys[i]), *polys[:i], *polys[i+1:]))
    P = add(*parts)
    check(P[0] == 0 and len(P) == 8, "degree and removable zero")
    result = [scale*sum(P[j+1]*h**j*comb(6-j, i-j) for j in range(i+1))
              for i in range(7)]
    check(result == expected, "cleared polynomial coefficients")
    check(all(x < 0 for x in result[:4]), "initial signs")
    check(all(x*h < 0 for x in result[4:]), "terminal signs")


def narrow():
    paired_terms()
    polynomial(Q(1, 8), -1, 80,
               [-23168, -131136, -252052, -159800, 51413, 90501, 24722])
    polynomial(Q(5, 2), Q(1, 2), 640,
               [-63744, -669312, -2067056, -2829416, -1896862, -608659, -76350])
    print("PASS paired Hermite identity and both degree-six sign certificates")
    rows = [(Q(8, 3), Q(1), Q("0.119"), Q(1, 8)),
            (Q(2), Q(3, 4), Q("0.38"), Q(5, 2)),
            (Q(8, 5), Q(1, 2), Q("2.35"), Q(5, 2))]
    check(Q(3, 2)**3 * decay(L0*Q(9, 2)) < TOL, "narrow ratio")
    for c, t, cap, budget in rows:
        m = 2
        arg = t*(2*m-t-Q(1, 2))
        next_arg = (t+1)*(2*(m+1)-(t+1)-Q(1, 2))
        check(next_arg-arg >= Q(9, 2), "exponent gap")
        loss = (c*m/t)**2 * (1+2*L0*m*t) * decay(L0*arg)
        check(loss < cap and cap*GEOM < budget, "narrow right tail")
    print("PASS all three narrow Gaussian tail budgets")


def dual_identity():
    # Exact coefficient test for the two frequency reindexings in (10)-(11).
    # F is arbitrary even data supported on [-5,5] on each finite mesh.
    for den in (2, 3, 7):
        for i in range(8*den + 1):
            for sample in range(5*den + 1):
                def f(j):
                    return int(abs(j) == sample)

                def s(j):
                    return sum(k*f(k*den + abs(j)) for k in range(1, 8))

                h = 0
                if i <= den:
                    h = sum((1+k)*f(i+k*den) for k in range(-8, 9))
                    u = den-i
                    alt = sum(k*(f(k*den-u)-f(k*den+u)) for k in range(1, 8))
                    check(h == alt, "shifted frequency sum")
                check(s(i-den)+s(i+den)-2*s(i) == f(i)-h, "second difference")
    print("PASS dual Fourier reindexing on three exact meshes")

def broad_derivatives():
    # Hermite recurrence with sign (-1)^j and normalization (2 beta z)^j.
    # Each entry under index i multiplies v^i cos(v) or v^i sin(v).
    hermite = [[1], [1]]
    for j in range(2, 5):
        hermite.append(add(hermite[-1], mul([0, 1-j], hermite[-2])))
    target = {3: [[1, -3], [0, 3, -3], [0, 0, -3], [0, 0, 0, -1]],
              4: [[1, -6, 3], [0, 4, -12], [0, 0, -6, 6],
                  [0, 0, 0, -4], [0, 0, 0, 0, 1]]}
    for j in (3, 4):
        for i in range(j+1):
            m = (-1)**(i//2)*comb(j, i)
            check([0]*i + mul([m], hermite[j-i]) == target[j][i],
                  "Gaussian derivative coefficients")
    r = Q(8, 27)
    check(3-6*r-(PI/9)**2 > 0 and 1-3*r == Q(1, 9), "third derivative")
    r = Q(1, 6)
    check(4-18*r-4*(1+r)*(PI/12)**2 > 0, "fourth derivative remainder")
    check(1-6*r+3*r*r == Q(1, 12), "fourth derivative leading term")
    check(1-6*r/Q(3, 2)**2 == Q(5, 9), "second subinterval")
    # Lower bounds for sin^2 at 5pi/8, 3pi/4, 7pi/8 by half angles.
    check(Q(7, 5)**2 < 2 < Q(99, 70)**2, "sqrt two bounds")
    for angle, sin2, threshold, factor, need in [
            (Q(5, 8), (2+Q(7, 5))/4, Q("0.36"), Q(1, 9), Q(1, 25)),
            (Q(3, 4), Q(1, 2), Q("0.24"), Q(1, 12), Q(1, 50)),
            (Q(7, 8), (2-Q(99, 70))/4, Q("0.135"), Q(5, 9), Q(3, 40))]:
        check(sin2 > (angle*PI*threshold)**2 and threshold*factor >= need,
              "sinc leading bound")
    check((1+PI/21)**3 < 2, "third derivative absolute bound")
    q = PI/24
    check(Q(1, 4)+Q(5, 24)+2*q*q+q**3+q**4/5 < Q(1, 2),
          "fourth derivative negative part")
    print("PASS third and fourth derivative expansions and six sign bounds")


def fourier():
    lead = 4*Q(7, 3)**3*decay(Q(15, 2))
    check(lead < Q("0.03") and Q("0.03")*GEOM < Q(1, 25), "small u tail")
    check(Q(3, 2)*Q(11, 7)**3*decay(Q(27, 2)) < TOL, "small u ratio")
    check(exp_lower(Q(27, 16)) > 4, "minimum endpoint")
    check(Q(7, 4)*exp_lower(Q(21, 16)) > 4, "parameter monotonicity")
    gap = exp_lower(Q(21, 16))-decay(Q(27, 16))-Q(7, 2)
    check(gap > Q("0.03"), "large u first term")
    check(Q(3, 2)**2*decay(15) < TOL, "large u ratio")
    check(PI/2*57*decay(9) < Q("0.012") and Q("0.012")*GEOM < Q(1, 80),
          "large u tail")
    print("PASS Fourier positivity budgets on both intervals")


def pointwise(leading=Q(3, 40)):
    rows = [(1, 2, Q(0), Q("0.002")), (2, 2, Q(3, 8), Q("0.000006")),
            (2, 1, Q(1, 2), Q("0.067")), (3, 1, Q(1, 2), Q("0.00065"))]
    for d, k, v, cap in rows:
        z = k+d*v
        check(z >= 2, "negative tail domain")
        loss = Q(d**3*k, 2)*(z/(1+v))**4 * decay(3*(z*z-(1+v)**2))
        check(loss < cap, "rescaled integral cap")
    check(2*Q(3, 2)**4*decay(15) < TOL, "index tail ratio")
    check(Q(4, 3)**3*Q(6, 5)**4*decay(Q(33, 4)) < TOL, "dilation ratio")
    small = (rows[0][3]+rows[1][3])*GEOM
    large = small + rows[2][3] + rows[3][3]*GEOM**2
    check(small < Q(1, 50), "first integral budget")
    check(large < leading, "second integral budget")
    print("PASS four integral tail estimates and both combined budgets")


def main():
    print("Scope: exact identities and finite bounds in the cell proof. "
          "Continuous estimates and the physical limit are analytic.")
    constants()
    narrow()
    dual_identity()
    broad_derivatives()
    fourier()
    pointwise()
    check(Q(1, 4)+Q(4, 5) > 1 and Q(1, 5)+Q(5, 6) > 1, "cutoff exponents")
    check(Q(2, 3) < Q(3, 4) < 1, "forward margin")
    print("PASS physical rounding and forward margin exponents")
    reject(lambda: paired_terms(1), "paired Hermite identity")
    reject(lambda: pointwise(Q(1, 16)), "second integral budget")
    print("All checks passed.")


if __name__ == "__main__":
    main()
