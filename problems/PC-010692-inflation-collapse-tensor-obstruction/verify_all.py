#!/usr/bin/env python3
"""Checks for PC-10692. Only the final ODE check uses inexact arithmetic."""
import sys
from fractions import Fraction as F
from itertools import product
from math import cos, sin, exp, sqrt, pi

if not __debug__:
    raise SystemExit("Optimized Python is disabled for this verifier.")


class Failure(Exception):
    pass


def check(condition, message):
    if not condition:
        raise Failure(message)


def negative(label, test):
    try:
        test()
    except Failure as exc:
        print("PASS negative control, rejected " + label + " (" + str(exc) + ")")
        return
    raise Failure("negative control was accepted: " + label)


def root_test(c, is_lower, t=F(0)):
    # y = 1/sqrt(c). Test y[atanh(y) - atanh(t*y)] + t/(c+t*t)
    # against 1. The uniform result is t=0. Use a geometric tail bound.
    n = 110
    y = 1/c
    lo = t/(c+t*t)+sum(y**(j+1)*(1-t**(2*j+1))/(2*j+1) for j in range(n))
    hi = lo + y**(n+1)/((2*n+1)*(1-y))
    check(lo > 1 if is_lower else hi < 1, "wrong side of root")


def sharp_constant():
    lo, hi = F("1.43922883989064"), F("1.43922883989065")
    root_test(lo, True)
    root_test(hi, False)
    # Rational polynomial trial function w(1)=0 in the limiting quotient.
    # A truncated expansion of 1-y artanh(y), shifted to satisfy the endpoint.
    terms = [(2*j, -1/((2*j-1)*lo**j)) for j in range(1, 28)]
    terms.append((0, -sum(a for _, a in terms)))
    check(sum(a for _, a in terms) == 0, "trial function endpoint")
    num = den = F(0)
    for i, a in terms:
        for j, b in terms:
            num += a*b*(i*j+2)/(i+j+1)
            if i*j:
                den += a*b*i*j/(i+j-1)
    check(den > 0 and F("1.43922883") < num/den < hi, "near-extremizer")
    print("PASS rational c* bracket (1.43922883989064, 1.43922883989065)")
    print("PASS degree-54 trial quotient exceeds 1.43922883")
    for A, lower, upper in [(1, "1.37435069", "1.37435070"),
                            (9, "1.43866569", "1.43866570"),
                            (99, "1.43922827", "1.43922828")]:
        t = F(1, 1+A)
        root_test(F(lower), True, t)
        root_test(F(upper), False, t)
        print(f"PASS fixed A={A} coefficient in ({lower}, {upper})")
    negative("c* < 1.43", lambda: root_test(F("1.43"), False))


def mode_identities(sign=-1):
    # x, cos(x), sin(x) treated as independent indeterminates. After clearing
    # the mode equation all identities have individual degrees at most 4.
    # Five values per indeterminate suffice by polynomial interpolation.
    for x, c, s in product(range(1, 6), range(-2, 3), range(-2, 3)):
        l = (c+x*s, sign*(s-x*c))
        lp = (x*c, sign*x*s)
        lpp = (c-x*s, sign*(s+x*c))
        d, dp = (c, -s), (-s, -c)
        for i in (0, 1):
            check(x*lpp[i]-2*lp[i]+x*l[i] == 0, "free mode equation")
            check(lp[i] == x*d[i], "BD derivative")
            check(l[i] == d[i]-x*dp[i], "mode decomposition")
        check(l[1]*lp[0]-l[0]*lp[1] == x*x*(c*c+s*s), "Wronskian")
        check(sum(a*a for a in l) == (1+x*x)*(c*c+s*s), "trace")
        for i, j in product(range(2), repeat=2):
            ld = l[i]*l[j]
            dd = d[i]*d[j]
            D = ld+x*x*dd
            Dp = (lp[i]*l[j]+l[i]*lp[j]+2*x*dd
                  + x*x*(dp[i]*d[j]+d[i]*dp[j]))
            check(Dp == 4*x*dd, "D derivative")
            check(6*D-x*Dp == 6*ld+2*x*x*dd, "matrix monotonicity")
        # det(T) for a general formal cosine and sine.
        check(x*(l[1]*d[0]-l[0]*d[1]) == x*x*(c*c+s*s), "det T")


def matrix_coverage():
    mode_identities()
    print("PASS polynomial BD, Wronskian, tensor matrix and derivative identities")
    negative("reversed BD conjugate sign", lambda: mode_identities(1))
    # A finite exact test of (14), (16) at nontrivial rational phases.
    for x, c, s in [(F(1, 5), F(3, 5), F(4, 5)),
                    (F(2), F(5, 13), F(12, 13))]:
        f, g = c+x*s, s-x*c
        d11, d12, d22 = f*f+x*x*c*c, -f*g-x*x*c*s, g*g+x*x*s*s
        check(d11*d22-d12*d12 == x**4, "det D")
        a, b = x*s/x**2, g/x**2  # T^{-1} e_1
        check(f*a-x*c*b == 1 and -g*a+x*s*b == 0, "zero disturbance")
        check(1/(a*a+b*b) == x**4/d22, "sharp efficiency")
        for j, k in product(range(-2, 3), repeat=2):
            u, v = f*j-x*c*k, -g*j+x*s*k
            w = j*j+k*k
            m, n, p = w*d11-u*u, w*d12-u*v, w*d22-v*v
            check(m >= 0 and p >= 0 and m*p-n*n >= 0, "matrix majorant")
    print("PASS tensor efficiency and positive semidefinite majorants")


def pulse_test():
    # Exact constant-channel, unit-time Riccati flow. J n is orthogonal
    # to n, so S n evolves by scalar attenuation on each pulse.
    cases = [(F(2), F(0)), (F(0), F(1, 3)), (F(1), F(-1, 2)),
             (F(-2, 3), F(1, 4)), (F(1, 8), F(4, 5))]
    count = 0
    for pulses in product(cases, repeat=4):
        q, r, p = F(1), F(0), F(1)
        A = B = C = F(0)
        for a, d in pulses:
            i, j = q*a+r*d, r*a+p*d
            den = 1+a*i+d*j
            q, r, p = q+d*d-i*i/den, r-a*d-i*j/den, p+a*a-j*j/den
            A, B, C = A+a*a, B+d*d, C+a*d
        check(q*p-r*r == 1 and q > 0, "purity")
        check(1+B-q >= 0 and 1+A-p >= 0 and
              (1+B-q)*(1+A-p) >= (C+r)**2, "total covariance")
        check(1/(1+A) <= q <= 1/(1+A)+F("1.43922883989065")*B, "sandwich")
        if B == 0:
            check(q == 1/(1+A), "nondemolition equality")
        count += 1
    print("PASS", count, "exact four-pulse covariance and localization tests")


def calibration(f, spin_weight=6):
    c0, c2 = (1-f)/4, spin_weight*f
    # k along z, Ricci scalar-sector diagonal (1,1,2) in p^2 zeta units.
    trace = F(4)
    tf_norm = sum((t-trace/3)**2 for t in (1, 1, 2))
    norm = trace**2*c0 + tf_norm*c2
    check(norm/4 == 1, "Newtonian mass norm")
    check(c2/4 == 3*f/2, "unit TT polarization strength")


def rates():
    for f in (F(0), F(1, 3), F(7, 13), F(1)):
        calibration(f)
    # Gaussian moments without sqrt(pi), b=1.
    moments = [F(1, 2)]
    for n in (1, 2, 3):
        moments.append(moments[-1]*(2*n-1)/2)
    check(2*moments[1] == F(1, 2), "energy-density B bound")
    check(2*moments[3]/9 == F(5, 24), "curvature B bound")
    # Injection (13), after stripping f lambda M^2 / (m0^2 r_C^4).
    coeff = F(3, 2)*4*8*moments[3]/2
    check(coeff == F(45, 2) and 6*8/coeff == F(32, 15), "heating prefactor")
    print("PASS Newtonian kernel, TT strength, Gaussian moments and heating")
    negative("traceless weight 5 f", lambda: calibration(F(1, 3), 5))


def arctan_bounds(n):
    # Alternating series at 1/n. Machin's identity is used below.
    x = F(1, n)
    lo = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(12))
    return lo, lo+x**25/25


def certificates():
    l5, h5 = arctan_bounds(5)
    l239, h239 = arctan_bounds(239)
    pl, ph = 16*l5-4*h239, 16*h5-4*l239
    sl, sh = F("1.77245385"), F("1.77245386")
    check(sl**2 < pl < ph < sh**2, "sqrt(pi) bounds")
    z = F("1.43922883989065")
    M, H, r, lam, eps = map(F, ("2.4e18", "1e13", "5e8", "1e-40", "1e-4"))
    b = H*r
    check(b == F("5e21"), "physical radius")
    # m0 = 1.  pi^(3/2) = pi sqrt(pi).
    base = 8*lam*M*M*r**3*H**2
    dl, dh = base*pl*sl, base*ph*sh
    check(F("3.207e50") < dl < dh < F("3.208e50"), "D0")
    check((1-1/(2*b*b))**2 > F(1, 2), "lower squared cosine on test window")
    # exp(1) < 3 follows from j! >= 2^(j-1) for j>=1, strict at j=4.
    def window(lo, hi, density=False):
        a_lo = lo*dl/(6*b)
        t_hi = sh*hi*dh/b*(1 if density else 1+1/(2*b*b))
        b_hi = sh*hi*dh/(2*b**3) if density else 5*sh*hi*dh/(24*b**7)
        s_hi = 1/(1+a_lo)+z*b_hi
        u_hi = 1/(2*b)
        be_hi = 2*b_hi+2*u_hi**6*t_hi/9
        check(a_lo > be_hi, "rotated signal")
        se_hi = 1/(1+a_lo-be_hi)+z*be_hi
        # Return lower and upper mean POWER DEFICIT, avoiding float cancellation.
        return a_lo, t_hi, b_hi, s_hi, se_hi, 1/(1+t_hi)-b_hi, 1/(1+a_lo)+(z-1)*b_hi

    data = [window(2*eps, 2*eps, True), window(2/eps, 2/eps), window(F(2), F(2))]
    limits = [("2e24", "5e-19", "8e-19"), ("2e32", "4e-98", "6e-33"),
              ("2e28", "4e-102", "6e-29")]
    for row, (alo, bhi, shi) in zip(data, limits):
        check(row[0] > F(alo) and row[2] < F(bhi) and row[3] < F(shi), "table")
    check(data[0][4] < F("2e-18") and data[0][6] < F("6e-19")
          and data[0][5] > -F("6e-19"), "instantaneous width and frozen correction")
    print("PASS all three finite-window rows and instantaneous scalar bound")
    p_flat = F(15, 2)*lam*M**2/r**4
    check(p_flat == F("6.912e-38"), "flat injection")
    budget, pmin = F("1e-89"), F("1e-10")
    delta = 4*ph**2*H*budget*(1+2*(pmin/H)**2)/pmin**6
    check(delta < F("4e-15"), "arbitrary tensor filters")
    trace = F(32, 15)*ph**2*budget*H*r**6*(1+1/(2*b*b))
    gt = F(32, 15)*ph*sh*budget*H**2*r**7
    check(trace < F("3.3e-23") and gt < F("0.093"), "constant-rate bounds")
    u, kappa = F("0.01"), F("1.02")
    check((1+u)*(1+u**2/2)+u**2 < kappa, "radiation solution norm")
    check(4*kappa**2 < F("4.2") and trace+F("4.2")*gt < F("0.4"), "radiation")
    check(2/(1+F("0.4")) > 1+F("0.4"), "residual exceeds signal")
    print("PASS conditional heating budget, inflation and continued radiation bounds")
    g1 = 2*b*b/(1+b*b)
    one = window(g1, g1)
    # b < sqrt(1+b^2) < b+1.
    two = window(g1/(b+1), g1/b)
    check(one[6] < F("6e-29") and one[5] > -F("4e-102"), "model 1")
    check(two[0] > F("4e6") and two[1] < F("4.6e7") and two[2] < F("7e-124"), "model 2 budget")
    check(two[6] < F("3e-7") and two[5] > F("2e-8"), "model 2")
    check(max(one[3], two[3], one[4], two[4]) < F("3e-7"), "tensor widths")
    check(one[6] < two[5], "disjoint tensor powers")
    print("PASS disjoint tensor predictions and localization in both models")


def numerical():
    """Independent floating point check of smooth histories, not an enclosure."""
    # Integrate the 2x2 Riccati solution, integrated signal/noise, and
    # quadratic variation of the conditional mean. Compare (5) by also
    # evolving the two columns of (Y,V) without using the Riccati solution.
    def run(b, g, intrinsic, steps):
        end = 8.0/b
        ds = end/steps
        def rhs(x, state):
            q, r, p = state[:3]
            a, d = cos(x), -sin(x)
            if intrinsic:
                a, d = a-x*d, d+x*a
            w = 2*g*exp(-(b*x)**2)
            v, t = q*a+r*d, r*a+p*d
            deriv = [d*d-v*v, -a*d-v*t, a*a-t*t, a*a, d*d, v*v]
            for offset in (6, 10):
                y1, y2, v1, v2 = state[offset:offset+4]
                jv, ny = d*v1-a*v2, a*y1+d*y2
                deriv += [d*jv, -a*jv, a*ny, d*ny]
            return [w*u for u in deriv]

        def shift(state, factor, diff):
            return [a+factor*b0 for a, b0 in zip(state, diff)]

        state = [1., 0., 1., 0., 0., 0., 1., 0., 1., 0., 0., 1., 0., 1.]
        for m in range(steps):
            x = end-m*ds
            k1 = rhs(x, state)
            k2 = rhs(x-ds/2, shift(state, ds/2, k1))
            k3 = rhs(x-ds/2, shift(state, ds/2, k2))
            k4 = rhs(x-ds, shift(state, ds, k3))
            state = [v+ds*(a+2*b0+2*c+d)/6 for v, a, b0, c, d
                     in zip(state, k1, k2, k3, k4)]
        q, r, p, A, B, R, y11, y21, v11, v21, y12, y22, v12, v22 = state
        det = v11*v22-v12*v21
        eps = 2.e-8
        check(abs(q*p-r*r-1) < eps, "smooth purity")
        check(abs(R+q-1-B) < eps, "smooth total variance")
        check(abs((y11*v22-y12*v21)/det-q) < eps, "linearized flow")
        check(1/(1+A)-eps < q < 1/(1+A)+1.439229*B+eps, "smooth sandwich")
        if intrinsic:
            check(abs(A+B-sqrt(pi)*g/b*(1+1/(2*b*b))) < eps, "trace integral")
            check(B <= 5*sqrt(pi)*g/(24*b**7)+eps, "angular leakage")
        else:
            scale = sqrt(pi)*g/(2*b)
            check(abs(A-scale*(1+exp(-1/b**2))) < eps, "cosine integral")
            check(abs(B-scale*(1-exp(-1/b**2))) < eps, "sine integral")
        return q, R

    for intrinsic in (False, True):
        for b, g in ((0.8, 0.3), (2., 3.), (10., 100.)):
            q, R = run(b, g, intrinsic, 3000)
            q2, R2 = run(b, g, intrinsic, 6000)
            check(max(abs(q-q2), abs(R-R2)) < 2.e-8, "step refinement")
            name = "intrinsic" if intrinsic else "density"
            print(f"PASS RK4 {name:9} b={b:4g} g={g:4g}  S={q2:.8f}  R={R2:.8f}")


if __name__ == "__main__":
    sharp_constant()
    matrix_coverage()
    pulse_test()
    rates()
    certificates()
    numerical()
    print("ALL CHECKS PASSED")
