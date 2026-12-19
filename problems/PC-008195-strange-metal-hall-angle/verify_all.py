#!/usr/bin/env python3
"""PC-8195. Check the rational bounds in proof.md, then a geometry cross-check.

Only the last, explicitly diagnostic, integration uses floating point.
No data files, fitted slopes, external packages, or network access.
"""
import sys
from fractions import Fraction as F
from math import cos, exp, pi, sin, sqrt

if not __debug__:
    raise SystemExit("Verification requires Python without -O or -OO.")


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def show(x):
    """Round a nonnegative rational upwards to nine decimal places."""
    check(x >= 0, "negative display argument")
    n = -((-x * 10**9) // 1)
    return "%d.%09d" % divmod(n, 10**9)


def exp_lower(x, n):
    check(x >= 0, "positive Taylor series only")
    term = total = F(1)
    for j in range(1, n + 1):
        term *= x / j
        total += term
    return total


def atan_lower(x):
    # Four terms of the alternating series
    return x - x**3 / 3 + x**5 / 5 - x**7 / 7


Q = F(23, 50)
M = 16
A2 = F(2, M*M - 1)
W = F(1, 4000)
DELTA = F(1, 25000)
ETA = F(1, 100000)
T0, T1 = F(1, 500), F(1, 125)
CORE = F(3, 20)
X0 = F(187, 10)
TAIL = F(1, 10**8)
MU = F(1, 10**7)
DRIFT = F(1, 8000)
R = F(3, 8)
ZMAX = F(3, 20)


def geometry(a2=A2, twist=F(1, 4)):
    check(1 + (1-M*M)*a2/2 == 0, "nonzero unrotated Hall weight")
    # Machin's identity and atan(x)<x
    pi_lo = 16*atan_lower(F(1, 5)) - 4*F(1, 239)
    check(pi_lo > F(314, 100), "pi lower bound")
    a_hi = F(89, 1000)
    check(0 < a2 < a_hi**2, "corrugation")
    check(4*F(64, 100) < pi_lo*(1-a_hi)**2, "contour leaves zone")
    check(2*(Q+W)*twist*M*a_hi/(1-a_hi) < R, "nesting")
    check(F(64, 100)/(1-R**2) < 1, "X/C <= D")
    # On |q-Q| <= W/2, psi >= exp(-1/3) >= 2/3 > 1/2.
    # j=1 positive term, c^2<=1, pi^2<10 (Machin upper bound).
    pi_hi = 16*(F(1, 5)-F(1, 5)**3/3+F(1, 5)**5/5) - 4*atan_lower(F(1, 239))
    check(pi_hi**2 < 10, "pi upper bound")
    qlo = Q-W/2
    beta_lo = qlo*twist
    area_lo = W*qlo/20 * 3*beta_lo**2 * M*M*a2/2
    check(area_lo > F(1, 5000000), "no certified positive Hall pulse")
    return area_lo


def density():
    check(Q-CORE-DELTA-2*ETA > F(4, 100), "linear core left")
    check(Q+CORE+DELTA+2*ETA < F(63, 100), "linear core right")
    check((CORE-MU)/T1 > X0, "Fermi tail start")
    check(exp_lower(X0, 60)*TAIL > 1, "exponential tail bound")
    check(TAIL < MU*(1-2*TAIL), "chemical potential bracket")
    drift = (X0/T0+2*(X0+1))*TAIL/(1-2*TAIL)
    check(drift < DRIFT, "chemical potential derivative")
    return drift


def bosons():
    r = 2*ETA/T0
    check(2*ETA <= DELTA/2, "one shifted offset density dominates")
    check((1-r)/4 > F(24, 100), "global L lower bound")
    check(2+1+DRIFT/4 < 4 and 4*r/(1-r) < F(1, 20), "global log derivative")
    # f' <= 1/4 in magnitude, |a f''(a)| <= 1, |f''| <= 1/4
    check(2*(F(1,4)+1+DRIFT/4) < 3, "pair derivative")
    check(F(1, 2)+F(1, 4)+F(3, 2) < 3, "L derivative constant")
    check(r <= F(1, 100), "boson frequency bound")
    return r


def bounds(t, w=W):
    # Valid simultaneously on [t,T1]. All entries are upper bounds.
    check(T0 <= t <= T1, "temperature domain")
    z = (w+DELTA+MU)/t
    check(z < ZMAX, "thermal width condition")
    r = 2*ETA/t
    d, dd = r*r, 3*r*r
    inv = 1/(1-d)
    logl = dd*inv
    j = z*(z+DRIFT)/2
    pmax = (Q+w)*R**2/(1-R**2)
    pulse = pmax*(w+DELTA)/(2*t)*inv
    dpulse = pulse*(1+j+logl)
    smooth = (Q+CORE)*d*inv
    dsmooth = (Q+CORE)*(4*d*inv + dd*inv**2)
    # Outside the core use 6+|x| and (2+|x|)(6+|x|)+1.
    tail = 2*TAIL*(X0+7)
    dtail = 2*TAIL*((X0+2)*(X0+6)+2*X0+8+2+1)
    ds = T1*DRIFT + dpulse + dsmooth + dtail
    s_err = MU+pulse+smooth+tail
    check(s_err < F(6, 1000), "longitudinal amplitude")
    check(ds < F(61, 10000), "longitudinal derivative")
    s_slope = ds/(Q-s_err)
    h_slope = j+2*logl
    h_lo = (1-z*z/4)/(1+d)**2
    h_hi = inv**2
    check(h_lo > F(994, 1000) and h_hi < F(1006, 1000), "Hall amplitude")
    check(s_slope < F(14, 1000), "resistivity exponent")
    check(h_slope < F(12, 1000), "normalized Hall exponent")
    check(s_slope+h_slope < F(26, 1000), "inverse-angle exponent")
    rho_amp = s_err/(Q-s_err)
    angle_amp = max((1+s_err/Q)/h_lo-1, 1-(1-s_err/Q)/h_hi)
    check(rho_amp < F(14, 1000), "rho amplitude")
    check(angle_amp < F(20, 1000), "inverse-angle amplitude")
    return s_err, ds, s_slope, h_slope, s_slope+h_slope, rho_amp, angle_amp


def must_fail(test, reason):
    try:
        test()
    except ArithmeticError as exc:
        check(str(exc) == reason, "unexpected reason for control failure")
        print("PASS negative control rejected (" + reason + ")")
    else:
        raise ArithmeticError("negative control passed")


def angular_diagnostic(n):
    # Midpoints in t=M*alpha and u=(q-Q)/W. Integrate the original
    # determinant and longitudinal shell weights, without the series proof.
    a = sqrt(float(A2))
    c2 = (1-float(A2))**1.5
    grid = []
    for j in range(n):
        t = 2*pi*(j+0.5)/n
        h = 1+a*cos(t)
        hp = -M*a*sin(t)
        hpp = -M*M*a*cos(t)
        grid.append((hp/h, h*(h+hpp)))
    norm = sum(1+d*d for d, _ in grid)/n
    base = sum(k for _, k in grid)/n
    check(abs(base) < 1e-12, "sampled background")
    area = 0.0
    for i in range(n):
        u = 2*(i+0.5)/n-1
        q = float(Q)+float(W)*u
        beta = q/2*exp(-u*u/(1-u*u))
        hall = xx = 0.0
        for d, k in grid:
            inv = 1/(1+beta*d)
            hall += k*inv*inv
            xx += (1+d*d)*inv
        check(hall/n >= -1e-12, "sampled Hall sign")
        check(1-1e-12 <= xx/(n*norm) <= 1/(1-float(R)**2), "sampled X")
        area += q*hall/n/(2*pi*pi*c2)
    return norm/(2*pi), area*2*float(W)/n


def main():
    print("PC-8195 | exact rational inequalities for the weak-coupling limit")
    print("PASS geometry and positive Hall area >", geometry())
    print("PASS fixed-density |d mu/d log(T)| / T <=", show(density()))
    print("PASS positive-frequency kernel, max nu/T =", bosons())
    vals = bounds(T0)
    # Check all printed claims of Section 4.3 at their stated precision.
    limits = (5523, 5960, 13113, 11129, 24242, 12152, 17560)
    check(len(vals) == len(limits), "missing reported quantity")
    for value, limit in zip(vals, limits):
        check(isinstance(value, F) and value < F(limit, 10**6),
              "stated rational bound was not certified")
    print("Uniform upper bounds, rounded up")
    print("|s-Q| <=", show(vals[0]), "  |ds/d log(T)| <=", show(vals[1]))
    print("relative errors for rho, |B cot| <=", show(vals[5]), show(vals[6]))
    print("T interval          |alpha_rho-1|   |d log H/d log T|   |alpha_cot-2|")
    for t in (T0, F(3,1000), F(4,1000), F(6,1000)):
        b = bounds(t)
        interval = "[%s,%s]" % (t, T1)
        print("%-20s%s     %s         %s" %
              (interval, show(b[2]), show(b[3]), show(b[4])))
    print("PASS strict margins for the analytic C^1 continuation")
    must_fail(lambda: geometry(twist=F(0)), "no certified positive Hall pulse")
    must_fail(lambda: geometry(a2=F(1,128)), "nonzero unrotated Hall weight")
    must_fail(lambda: bounds(T0, w=4*W), "thermal width condition")
    print("Floating-point diagnostic only, direct angular and radial integration")
    a = angular_diagnostic(128)
    b = angular_diagnostic(512)
    for n, (c, y) in zip((128,512), (a,b)):
        print("n=%d  C=%.10f  integral Y=%.10e" % (n,c,y))
    check(abs(a[1]/b[1]-1) < 1e-5 and b[1] > float(geometry()), "area check")
    print("PASS. No finite-coupling threshold is computed by this program.")


if __name__ == "__main__":
    main()
