#!/usr/bin/env python3
"""PC-5030. Exact checks of finite certificates in proof.md, not a proof assistant."""
import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

if not __debug__:
    raise SystemExit("Optimization (-O/-OO) is disabled for this verifier.")


class CertificateError(Exception):
    pass


def check(condition, reason):
    if not condition:
        raise CertificateError(reason)


def sign(x):
    return int(x > 0) - int(x < 0)


def negative_control(label, fn):
    try:
        fn()
    except CertificateError as exc:
        print("Negative control rejected (%s) - %s" % (label, exc))
        return
    raise CertificateError("Negative control unexpectedly passed - " + label)


def chern_and_gap(u):
    """Direct pole formula in the stated orientation, not a lookup table."""
    chern = 0
    radii = []
    for a, b in product((-1, 1), repeat=2):
        mass = u + a + b
        check(mass != 0, "gap closes at a sine zero")
        radii.append(abs(mass))
        if mass > 0:
            chern -= a * b
    return chern, min(radii)


def obstruction(m, p):
    check(m > 1 and 0 <= p < m, "power must be strictly below the compact-mode threshold")
    return (m - 1) * (1 - F(p, m))


def interior_and_exterior_masses(u):
    check(-2 < u < 2 and u != 0, "bare mass is not in the noncritical interior regime")
    sigma = sign(u)
    return u - sigma, u + sigma


def check_theorem_2b_signs():
    """Check the sign condition that excludes exterior roots in the c>0 case."""
    safe = 0
    opposite = 0
    for u in (F(-3, 2), F(-1, 2), F(1, 2), F(3, 2)):
        m_in, m_ext = interior_and_exterior_masses(u)
        for kappa in (F(-3, 2), F(3, 2)):
            c = sign(kappa) * m_in
            matches_kappa = sign(m_ext) == sign(kappa)
            check(matches_kappa == (kappa * u > 0),
                  "exterior sign relation failed for a u/kappa case")
            check(abs(m_ext) > 1, "exterior mass is not outside the unit channel")
            if c > 0:
                if kappa * u > 0:
                    safe += 1
                    check(sign(m_ext) == sign(kappa),
                          "exterior mass sign does not match kappa")
                    check(sign(kappa) * m_ext > 1,
                          "exterior mass is not beyond the unit decay threshold")
                    # The displayed inequality is exact for every rho >= 0:
                    # sgn(kappa)*(m_ext+kappa*rho) > 1.
                else:
                    opposite += 1
                    check(sign(m_ext) == -sign(kappa),
                          "opposite-sign exterior case was not detected")
    check((safe, opposite) == (2, 2), "incomplete c>0 sign audit")
    print("Theorem 2B sign audit - safe c>0 cases=2, opposite-sign cases=2, kappa*u condition verified")

    def false_c_only_rule():
        u, kappa = -F(1, 2), F(3, 2)
        m_in, m_ext = interior_and_exterior_masses(u)
        check(sign(kappa) * m_in > 0, "counterexample does not have c>0")
        check(kappa * u > 0, "c>0 alone was incorrectly used to exclude exterior roots")
        check(sign(m_ext) == sign(kappa), "counterexample exterior signs unexpectedly agree")

    negative_control("c>0 without kappa*u>0", false_c_only_rule)


def check_accidental_exterior_zero():
    """Verify the exact one-row exterior zero requested by the reviewer."""
    u, kappa, power, w = -F(1, 2), F(3, 2), F(1), F(1)
    sine, cosine, energy = F(0), F(-1), F(0)  # k=pi, E=0
    m = u + cosine
    a = [F(1), F(0), F(0)]
    b = [F(0), F(0), F(0)]
    rho = [x*x + y*y for x, y in zip(a, b)]
    d = [m + kappa*x for x in rho]
    check(sine == 0 and cosine == -1 and energy == 0, "wrong reviewer momentum or energy")
    check(sum(rho) == power == w == 1, "reviewer profile has the wrong power")
    check(m == -F(3, 2) and d[0] == 0 and d[1] == m and d[2] == m,
          "reviewer diagonal cancellation failed")

    da = []
    dstarb = []
    for j in range(len(a)):
        a_next = a[j+1] if j+1 < len(a) else F(0)
        b_prev = b[j-1] if j > 0 else F(0)
        da.append(d[j]*a[j] + a_next)
        dstarb.append(d[j]*b[j] + b_prev)
    check(all(x == 0 for x in da), "reviewer profile does not satisfy Da=0")
    check(all(x == 0 for x in dstarb), "reviewer profile does not satisfy D*b=0")
    check(all((energy-sine)*x == y for x, y in zip(a, dstarb)),
          "reviewer profile fails the first equation")
    check(all((energy+sine)*x == y for x, y in zip(b, da)),
          "reviewer profile fails the second equation")
    print("Accidental exterior zero - u=-1/2, kappa=3/2, P=w=1, k=pi, E=0, a1=1")


def check_qwz():
    for u, c in [(-3, 0), (-1, -1), (1, 1), (3, 0)]:
        check(chern_and_gap(u) == (c, 1), "calibration")
        # The forward solution can only decay for |u+cos(k)|<1.
        sf = sum(s for s in (-1, 1) if abs(u + s) < 1)
        check(sf == -c, "orientation")
    m, p = 4, F(7, 2)
    check(chern_and_gap(-1-m+p) == (-1, F(1, 2)), "shifted Chern / gap")
    check(obstruction(m, p) == F(3, 8), "uniform inverse estimate")
    check(-1-m+1+m == 0, "compact endpoint residual")
    print("QWZ exclusion - M=4, p=7/2, C_NL=-1, Bloch half-gap=1/2, strip radius=3/8")
    negative_control("false extension of strict gap", lambda: obstruction(4, 4))
    negative_control("ungapped Bloch claim", lambda: chern_and_gap(-2))

    a = F(3, 10)
    lo = F(19, 20)
    check(lo**2 < 1-a*a and 2*a < 1-F(1, 2)**2, "right endpoint separation")
    for u, power, c in [(F(1, 2), F(5, 4), 1), (F(5, 4), F(1), 0)]:
        check(chern_and_gap(u+power) == (c, F(1, 4)), "whole-gap pair")
        check(chern_and_gap(u)[1] > a > F(1, 4), "common vacuum window")
        check(max(abs(u-1), abs(u-lo)) <= F(1, 2), "recurrence parameter range")
        check(u+1 > 1, "exterior channel")
        print("Strip bridge - u=%s, P=%s, C_NL=%s, slope=-1, energy endpoints +/-3/10"
              % (u, power, c))


# Exact interval certificate. Integers in the tail loop represent multiples of 1/S.
S = 10**28
H = F(49, 50)
HS = 49*S//50
P = F(6, 5)
STEPS = 180


def up(n, d):
    return -((-n)//d)


def lower_scaled(x):
    return x.numerator*S//x.denominator


def upper_scaled(x):
    return up(x.numerator*S, x.denominator)


def cubic(t):
    return t*(t-H)**2


def dcubic(t):
    return (t-H)*(3*t-H)


def exact_range(fn, lo, hi, critical):
    values = [fn(lo), fn(hi)]
    values.extend(fn(x) for x in critical if lo < x < hi)
    return min(values), max(values)


@lru_cache(None)
def bounds(lo, hi):
    """Joint enclosure of N(t) and N'(t) for all t in a rational interval."""
    check(0 <= lo <= hi <= P, "interval outside power range")
    ylo, yhi = exact_range(cubic, lo, hi, [H/3, H])
    dlo, dhi = exact_range(dcubic, lo, hi, [2*H/3])
    l, r = lower_scaled(ylo), upper_scaled(yhi)
    dl, dr = S, S  # derivative with respect to y, not t
    sl = sr = sdl = sdr = 0
    for _ in range(STEPS):
        check(0 <= l <= r and 3*r <= HS, "iterate exited the monotonicity interval")
        check(0 <= dl <= dr, "invalid derivative bounds")
        sl += l
        sr += r
        sdl += dl
        sdr += dr
        # F increasing, F' nonnegative decreasing. All products use old endpoints.
        dl, dr = (dl*(HS-r)*(HS-3*r)//(S*S),
                  up(dr*(HS-l)*(HS-3*l), S*S))
        l, r = l*(HS-l)**2//(S*S), up(r*(HS-r)**2, S*S)
    check(0 <= l <= r and 3*r <= HS, "invalid tail")
    # At the next iterate, the remaining sum starts with the indicated value.
    ysum = (F(sl, S), F(sr, S)+F(r, S)/(1-H*H))
    dsum = (F(sdl, S), F(sdr, S)+F(dr, S)/(1-H*H))
    products = [v*w for v, w in product((dlo, dhi), dsum)]
    return lo+ysum[0], hi+ysum[1], 1+min(products), 1+max(products)


def verify_box(lo, hi, mode, merit, depth=0):
    a, b, c, d = bounds(lo, hi)
    check(a <= b and c <= d, "bad enclosure order")
    if mode == "slope":
        valid = c > F(3, 2) if merit > 0 else d < -F(3, 2)
    elif mode == "residual":
        valid = a > P+F(1, 200) if merit > 0 else b < P-F(1, 200)
    else:
        raise CertificateError("unknown box type")
    if valid:
        return [hi]
    check(depth < 24, "unresolved %s on [%s,%s]" % (mode, lo, hi))
    mid = (lo+hi)/2
    return (verify_box(lo, mid, mode, merit, depth+1)
            + verify_box(mid, hi, mode, merit, depth+1))


def require_point_sign(t, expected):
    a, b, _, _ = bounds(t, t)
    check((a > P if expected == 1 else b < P), "wrong power residual sign at t=%s" % t)


def triple():
    u = F(1, 50)
    check(u-1 == -H and u+1 > 1, "channel data")
    check(chern_and_gap(u)[0] == chern_and_gap(u+P)[0] == 1, "triple Chern values")
    check(exact_range(cubic, F(0), P, [H/3, H])[1] < H/3, "first step bound")
    cuts = [F(x, 100) for x in (0, 20, 24, 80, 82, 104, 108, 120)]
    check(cuts[0] == 0 and cuts[-1] == P, "missing endpoints")
    endpoints = [F(0)]
    roots = []
    residual = -1
    for i, (lo, hi) in enumerate(zip(cuts, cuts[1:])):
        check(lo < hi, "gap in partition")
        require_point_sign(lo, residual)
        if i % 2:
            residual *= -1
            endpoints.extend(verify_box(lo, hi, "slope", residual))
            roots.append(residual)
            print("Simple root - %s < t < %s, sign(N')=%+d" % (lo, hi, residual))
        else:
            endpoints.extend(verify_box(lo, hi, "residual", residual))
        require_point_sign(hi, residual)
    check(roots == [1, -1, 1], "wrong roots")
    check([800*x for x in endpoints] == [0, 160, 192, 304, 416, 528, 584, 612, 626,
          633, 640, 656, 667, 678, 700, 744, 832, 864, 960], "certificate partition")
    print("Complete [0,6/5] partition - %d certified boxes, %d steps plus geometric tails"
          % (len(endpoints)-1, STEPS))
    print("Strict margins - |N-p| > 1/200 on excluded boxes, |N'| > 3/2 on root boxes")
    check(-len(roots) == -3 and -sum(roots) == -1, "multiplicity")
    print("Ordinary signed flow=-3, oriented degree=-1")
    negative_control("mutated root bracket", lambda: require_point_sign(F(1, 5), 1))


def kerr_coexistence():
    u, power = -F(17, 10), F(171, 50)
    m = 1-u
    target = power-m
    check(chern_and_gap(u) == (-1, F(3, 10)), "coexistence vacuum")
    check(chern_and_gap(u+power) == (1, F(7, 25)), "coexistence Bloch band")

    def f(y):
        return y*(m-y)**2

    check(f(m/3) > m and 2*m/3 > 1, "inverse branch")
    a, b, c = F(63, 100), F(9, 100), F(22, 100)
    check(max(a, b, c) < m/3, "outside inverse interval")
    check(f(a) < m and f(b) < a and a+b == target, "one-tail lower bound")
    check(f(c) > m/2 and m-c > 1 and 2*c/(1-1/(m-c)**2) < target,
          "two-tail upper bound")
    s, h = F(29, 100), F(3, 4)
    check(F(7, 25) < s < F(3, 10) and 1-s*s > F(19, 20)**2
          and u+F(19, 20) == -h, "bridge window")
    check(1-h*h/(3*(1-h*h)) > 0, "power derivative")
    check(2*s < 2*(1-h*h), "right termination")
    print("Kerr coexistence - P=171/50, bulk tail sum=18/25 by bracketing, "
          "C_NL=1, C_vac=-1, left slope=+1")


def q(e, z, sine):
    x = 1-e
    return 8-3*z*z+2*sine-e-z*z/x-8*x*x/(x*x+z*z)


def qe(e, z):
    x = 1-e
    return -1-z*z/(x*x)+16*x*z*z/(x*x+z*z)**2


def hamiltonian_pair():
    for strength in (2, 128):
        jump = strength+F(1, 128)
        bare = -2-strength
        check(chern_and_gap(bare+jump) == (-1, F(1, 128)), "selected QWZ line")
        check(chern_and_gap(bare) == (0, strength), "vacuum")
    check(2*F(3, 5) > 1, "bulk gate is not inactive")
    check(F(5, 32)-F(1, 32) == F(1, 8)
          and F(7, 32)+F(1, 32) == F(1, 4), "step support")
    t = 100
    eps = F(1, 100)
    lo, hi = 1-eps, 1+eps
    check(F(1, 128) < eps, "bridge does not cover the Bloch gap")
    check(10+5-F(t*t, 6) < 0, "isolation from remote bands")
    vmax = 8+4*16+4*16
    check(vmax == 136 and 10+vmax+eps-t*t/hi < 0, "full-line exclusion")
    check(3-eps-1/lo > 0, "empty dimer")
    check(lo*lo/(lo*lo+1) > F(1, 4), "power gate")
    # Verify the cleared E=0 rational identity as a polynomial of degree <=4
    # by five exact evaluations, with the linear sine term canceled.
    for integer in range(5):
        z = F(integer, 4)
        check((1+z*z)*q(F(0), z, 0) == 4*z*z*(1-z*z), "cleared identity")
    # Strict signs throughout the two +/-1/8 sine arcs and their complement.
    margin = F(49, 50)
    check(1+1/lo**2+4/lo < 7 and 7*eps < F(1, 8), "energy localization")
    check(1-F(1, 8)**2 > margin*margin, "cosine bound")
    check((3+1/lo+8/lo**2)/8 < 2*margin, "angular monotonicity")
    check(-1+16*hi*eps**2/lo**4 < 0, "small-z derivative sign")
    check(-1-1/lo**2+16*lo*(1-eps)**2/(hi**2+1)**2 > 0, "large-z derivative sign")
    slopes = []
    for z in [F(0), F(1)]:
        x = F(1)
        power = x*x/(x*x+z*z)
        check(q(F(0), z, 0) == 0, "zero equation")
        check((8-3*z*z-8*power)-z*z == 0, "active dimer residual")
        check(power*(1+z*z) == 1, "dimer normalization")
        slopes.append(-2*(1-2*z)/qe(F(0), z))
    check(slopes == [2, 1], "unexpected dimer slopes")
    check(6-12*F(1, 2) == 0, "coexistence example")
    print("Hamiltonian pair - isolation and Schur margins pass, C_NL=-1, C_vac=0")
    print("Dimer bridges - window=[-1/100,1/100], slopes in theta=2,1, flow=2n vs 0")


def main():
    check_qwz()
    check_theorem_2b_signs()
    check_accidental_exterior_zero()
    triple()
    kerr_coexistence()
    hamiltonian_pair()
    print("PASS - all finite certificates verified using integer/rational arithmetic")


if __name__ == "__main__":
    main()

