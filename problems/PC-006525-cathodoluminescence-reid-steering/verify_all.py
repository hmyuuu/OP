#!/usr/bin/env python3
"""Exact arithmetic checks for PC-6525. No data are read and no counts simulated."""
from fractions import Fraction as F
from math import comb, factorial

if not __debug__:
    raise SystemExit("Please remove -O or -OO to run this verifier.")


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def show(value, places=9):
    # Round for display only. Comparisons below use rational bounds.
    k = round(value * 10**places)
    return "{}{}.{:0{}d}".format("-" if k < 0 else "", abs(k) // 10**places,
                                  abs(k) % 10**places, places)


def negative(label, test, expected):
    try:
        test()
    except ValueError as err:
        check(str(err) == expected, "wrong reason for negative control")
        print("Negative control rejected:", label, "-", err)
    else:
        raise RuntimeError("Negative control passed unexpectedly: " + label)


# Power basis, ascending degree.
def add(p, q):
    return [(p[j] if j < len(p) else 0) + (q[j] if j < len(q) else 0)
            for j in range(max(len(p), len(q)))]


def scale(p, a):
    return [a*x for x in p]


def mul(p, q):
    c = [0]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            c[i+j] += a*b
    return c


def cheb(arg, n):
    t = [[1], arg]
    for _ in range(2, n+1):
        t.append(add(scale(mul(arg, t[-1]), 2), scale(t[-2], -1)))
    return t


def bern(p, n):
    check(len(p) <= n+1, "undersized Bernstein basis")
    return [sum(p[j]*F(comb(i, j), comb(n, j))
                for j in range(min(i+1, len(p)))) for i in range(n+1)]


def positive(b, depth=0):
    # de Casteljau at 1/2. Both children must certify.
    if min(b) > 0:
        return depth
    check(depth < 18 and b[0] > 0 and b[-1] > 0, "Bernstein certificate failed")
    left, right = [b[0]], [b[-1]]
    while len(b) > 1:
        b = [(x+y)/2 for x, y in zip(b, b[1:])]
        left.append(b[0])
        right.append(b[-1])
    return max(positive(left, depth+1), positive(right[::-1], depth+1))


# Rows at c=.690, .707, .724. Common scale immaterial.
RATIO = [
    [100000000,111228380,27159919,4355651,629909,115864,61694,113837,136714,57596,12087,1814,263,47],
    [100000000,113494476,28571605,4673418,671032,114388,44640,71376,104097,55868,13716,2207,312,49],
    [100000000,115844960,30120176,5039161,721550,115909,34293,42192,70750,49735,14821,2647,379,55],
]
EQUAL = [
    [100000000,127107823,40370855,8807908,1757590,441146,234100,273385,257713,118658,31143,6108,1114],
    [100000000,129011023,42038912,9327057,1844648,431732,187907,195190,205601,112783,33661,6998,1252],
    [100000000,130977637,43851079,9919075,1952770,431641,156519,136538,154047,101487,35329,8012,1449],
]
BR = F(".83171")
BE = F(".8276")


def supersolution(rows, w, bound):
    n = len(rows[0])-1
    check(len(rows) == 3 and all(len(r) == n+1 for r in rows), "bad table")
    # z=2u-1 and c=.690+.034v, both u,v in [0,1].
    z = [-1, 2]
    tz = cheb(z, n)
    tc = cheb([F(".690"), F(".034")], n)
    a = [[l, 4*m-3*l-r, 2*(l+r-2*m)] for l, m, r in zip(*rows)]
    # Collect the coefficients of B_i^{n+2}(v) as polynomials in u.
    av = [bern(p, n+2) for p in a]
    bv = [bern(mul(p, c), n+2) for p, c in zip(a, tc)]
    depths = [0, 0]
    for i in range(n+3):
        f, h = [0], [0]
        for j in range(n+1):
            f = add(f, scale(tz[j], av[j][i]))
            h = add(h, scale(tz[j], bv[j][i]))
        g = add(mul([bound+w, -2*w], f), scale(h, w-1))
        for k, p in enumerate((f, g)):
            depths[k] = max(depths[k], positive(bern(p, n+1)))
    print("Certified entire c interval [0.690,0.724]: w =", w, "upper =", show(bound, 5),
          "degrees =", (n+1, n+2), "max depths =", tuple(depths))


def rayleigh(w, v):
    # Limiting Rayleigh quotient of narrow packets centred at j*t in K.
    c = F(".724")
    diag = [p[0] for p in cheb([c], len(v)-1)]
    vals = v[:0:-1]+v
    den = sum(x*x for x in vals)
    a = sum(x*y for x, y in zip(vals, vals[1:]))
    b = sum(x*x*diag[abs(i-len(v)+1)] for i, x in enumerate(vals))
    return (w*a+(1-w)*b)/den


def spectral_checks():
    supersolution(RATIO, F(2,5), BR)
    supersolution(EQUAL, F(1,2), BE)
    lo = rayleigh(F(2,5), [1000000,579225,150601,25196,3607,575,145,91,75])
    eq = rayleigh(F(1,2), [1000000,654888,219255,49595,9763,2151,744,527,391])
    check(F(".831689") < lo < BR and F(".827444") < eq < BE, "Rayleigh check")
    print("Limiting packet scores:", show(lo), "(ratio),", show(eq), "(equal)")
    reason = "packet score exceeds cap"
    negative("extended interval, ratio cap 0.83168",
             lambda: check(lo <= F(".83168"), reason), reason)


# Every transcendental comparison uses enclosures, not binary floating point.
def atan_small(x):
    s = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(14))
    return s, s+x**29/29


def pi_check():
    # Machin formula: tan(4 atan(1/5)-atan(1/239))=1, angle in (0,pi/2).
    a, b = atan_small(F(1,5))
    c, d = atan_small(F(1,239))
    check(PI0 < 16*a-4*d < 16*b-4*c < PI1, "pi bounds")


PI0, PI1 = F("3.14159265358979"), F("3.14159265358980")


def cos_bounds(x):
    check(0 <= x <= 1, "cosine argument")
    s = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(10))
    return s, s+x**20/factorial(20)


def exp_lower(x):
    # Positive Taylor terms through degree 100.
    check(x >= 0, "exponential argument")
    return sum(F(x)**j/factorial(j) for j in range(101))


def exp_upper(x):
    check(0 <= x < 102, "exponential remainder")
    return exp_lower(x)+x**101/factorial(101)/(1-x/102)


B, DX, DK, P = F("2.25"), F(".27"), F(".16"), F(".46")
U, V = F("1.5"), F(".9")
GAIN = (F(".99"), F("1.01"))
C2 = F(".56")
R = F(2, 3)
FLOOR = R/(1+R)**2
N, MIN_MATCH = 10**11, 250000
ETA = F(1, 10**6)
L, T = 10, F(1, 800)
TAIL = F(3, 10**13)
CUT = F(".45")


def unique_mark(row, center):
    # Keep multiplicity, even for hits sharing a timestamp. None is unreadable.
    hits = [mark for time, mark in row if abs(time-center) <= 25]
    return hits[0] if len(hits) == 1 else None


def diagnostic(rows):
    # One setting. Each row has one H electron. Mark is the clipped cost W.
    counts, moments = [], []
    for center in (0, -200, 200):
        marks = [mark for row in rows if (mark := unique_mark(row, center)) is not None]
        counts.append(len(marks))
        moments.append(sum(marks))
    den = counts[0]-F(sum(counts[1:]), 2)
    num = moments[0]-F(sum(moments[1:]), 2)
    return (counts, moments, den, num/den if den > 0 else None)


def protocol_checks():
    # Exact-edge, double, empty, out-of-window and two different side gates.
    rows = [[(-25, 2), (-200, 1)], [(25, 4), (200, 3)], [(0, 8), (1, 9)],
            [(0, 8), (0, 9)], [], [(26, 5)], [(0, None)], [(0, 1), (1, None)]]
    counts, sums, den, estimate = diagnostic(rows)
    check(counts == [2, 1, 1] and sums == [6, 1, 3], "matching rule")
    check(den == 1 and estimate == 4 and F(sums[0], counts[0]) == 3,
          "side-window arithmetic")
    check(diagnostic([[(0, 1), (-200, 2), (200, 3)]])[-1] is None, "zero denominator")
    check(diagnostic([[(0, 1), (-200, 4)]])[-1] == -2, "signed estimate")
    print("Synthetic matching audit | raw W mean 3 | diagnostic 4 | zero and signed cases OK")


def require_ratio(a, b):
    check(0 <= min(a, b) <= max(a, b) <= 1, "probability")
    check(min(a, b) >= R*max(a, b), "pointwise restriction fails")


def loss_checks():
    # ab - r(a+b)^2/(1+r)^2 = (a-rb)(b-ra)/(1+r)^2.
    check(FLOOR == F(".24"), "restricted floor")
    for a, b in [(0, 0), (1, R), (R, 1), (1, 1)]:
        require_ratio(a, b)
        check(a*b-FLOOR*(a+b)**2 == (a-R*b)*(b-R*a)/(1+R)**2 >= 0,
              "ratio identity")
    # Endpoint mixture. Divide both selected variances by sqrt(r) first.
    scaled_x, scaled_k = (1+R/R)/(2*(1+R)), (R/R+1)/(2*(1+R))
    check(R*scaled_x*scaled_k == FLOOR, "endpoint product")
    print("Pointwise r =", R, "| selected LHS floor =", FLOOR)
    # Two minimum-uncertainty Gaussian states after the same filter.
    # Each is achievable with positive incident variance before that filter.
    kvars = [F(3, 4), F(1, 8)]
    pulses = [(0, 50), (50, 0)]
    probs = [[int(unique_mark([(time, 0)], 0) is not None) for time in pair]
             for pair in pulses]
    A, D = [F(sum(z), 2) for z in zip(*probs)]
    for y in kvars:
        check(y < V**2 and y*V**2/(V**2-y)-1/(4*U**2) > 0,
              "unreachable counterexample")
    require_ratio(A, D)  # exactly equal aggregate efficiencies
    x = sum(F(a, 4)/y for (a, b), y in zip(probs, kvars))/(2*A)
    k = sum(b*y for (a, b), y in zip(probs, kvars))/(2*D)
    product = (x+DX**2/2)*(k+DK**2/2)  # report photon prediction zero
    check(A == D == F(1, 2) and x*k == F(1, 24) and product < FLOOR, "false violation")
    print("Fixed +/-25 ns LHS | (a,b) =", probs, "| A = D = 1/2 | ideal", x*k,
          "| with electron noise", show(product))
    negative("gate and equal marginals imply valid restricted analysis",
             lambda: require_ratio(*probs[0]), "pointwise restriction fails")
    unrestricted = max(0, A+D-1)**2/(4*A*D)
    check(unrestricted == 0, "overlap bound")
    reason = "does not beat unrestricted overlap bound"
    negative("claim steering from the selected sample alone",
             lambda: check(product < unrestricted, reason), reason)


def pupil_checks():
    # Integrals on [-1,1]. For j >= 1, integral t^2 cos(j*pi*t)
    # is 4*(-1)^j/(j*pi)^2. f is proportional to 1 + cos(pi*t).
    norm = 2+1
    check(F(1, norm) == F(1, 3) and (2*(-4)+F(1, 2))/norm == -F(5, 2),
          "pupil moments")
    d0, d1 = [pi**2/(3*B**2) for pi in (PI0, PI1)]
    h0, h1 = [B**2*(F(1, 3)-F(5, 2)/pi**2) for pi in (PI0, PI1)]
    check(F(".40515") < h0 < h1 < F(".40516"), "photon momentum variance")
    vx0, vx1, vk = d0+DX**2, d1+DX**2, P**2+DK**2
    check(F(".72275") < vx0 < vx1 < F(".722751") and vk == F(".2372"),
          "nominal MSE")
    check(F(".171436") < vx0*vk < vx1*vk < F(".171437") < FLOOR, "product")
    threshold = FLOOR/vk-DX**2
    check(3*F("1.8718")**2*threshold < PI0**2 < PI1**2
          < 3*F("1.8719")**2*threshold, "pupil cutoff")
    print("Pupil Var(U), Var(q) (rounded):", show(d1), show(h1))
    print("Nominal MSEs and product:", show(vx1), show(vk), show(vx1*vk),
          "| critical B in (1.8718,1.8719)")
    # Preparation by a relay and two common Gaussian amplitude masks.
    alpha = V**2/(V**2-P**2)
    p1sq = alpha*P**2
    p0sq = p1sq-1/(4*U**2)
    check(1/p1sq+1/V**2 == 1/P**2 and alpha/p1sq == 1/P**2,
          "filtered Gaussian width or shift")
    check(alpha**2/p1sq-1/P**2 == 1/(V**2-P**2), "pupil compensation")
    check(F(".3093")**2 < p0sq/alpha**2 < F(".3094")**2, "incident width")
    # Squared norm of the compensated input pupil, bounded by a secant.
    check(exp_upper(B**2/(2*(V**2-P**2))) < 70, "edge compensation")
    zhi = 1+69*h1/B**2
    check(P**2*p0sq/(p1sq*zhi)**2 > F(".10")**2,
          "filter transmission")
    ke0, ke1 = [2*pi/F(".0000025079") for pi in (PI0, PI1)]
    kg0, kg1 = [2*pi/F(".5") for pi in (PI0, PI1)]
    check(F("250.53") < ke0/10000 < ke1/10000 < F("250.54"), "electron length m")
    check(F("12.566") < kg0 < kg1 < F("12.567") and
          B**2+4**2 < (kg0*F(".37"))**2, "photon relay and acceptance")
    check(F("4.51")**2 < DK**2/2*(10**8/ke1)**2
          < DK**2/2*(10**8/ke0)**2 < F("4.52")**2, "electron angular rms")
    for d, scale, lo, hi in [(DX, 100, "19.09", "19.10"), (DX, 20, "3.81", "3.82"),
                             (DK, 100, "11.31", "11.32"), (DK, 1000, "113.13", "113.14")]:
        check(F(lo)**2 < d**2*scale**2/2 < F(hi)**2, "detector-plane rms")
    print("Relay alpha", show(alpha), "| incident rms in (.3093,.3094) | pair-branch filter pass > .10")
    return d1, h1


def gain_checks(d, hq):
    # Work with upper endpoints for independent, nonnegative moment terms.
    # The covariance identity is algebraic and holds at either endpoint.
    a = 1/(4*P**2)
    mx, mk, fx, fk = [], [], [], []
    for g in GAIN:
        for h in GAIN:
            for name, c2, var_e, var_q, cov, var_g, coef, var_z, fourth, means, fourths in [
                ("X", C2, a+DX**2/2, a+d+DX**2/2, a,
                 (g-h)**2*a+(g*g+h*h)*DX**2/2, h, d, PI1**4/(3*B**4), mx, fx),
                ("K", 1/C2, P**2+hq+DK**2/2, hq+DK**2/2, hq,
                 g*g*P**2+(g*g+h*h)*DK**2/2, g-h, hq, B**2*hq, mk, fk),
            ]:
                # Q_K includes the minus sign. Residual at unit gain is E-Q.
                direct = g*g*var_e+h*h*var_q-2*g*h*cov
                expanded = (g*g*(var_e+var_q-2*cov)+(g-h)**2*var_q
                            +2*g*(g-h)*(cov-var_q))
                check(direct == expanded == var_g+coef**2*var_z, name+" covariance")
                means.append(c2*direct)
                fourths.append(c2**2*(3*var_g**2+6*var_g*coef**2*var_z+coef**4*fourth))
    check(max(mx) < F(".412876") and max(mk) < F(".432086"), "gain box means")
    check(max(fx) < F(".512") and max(fk) < F(".561"), "gain box fourths")
    print("Independent gains | sup E[R^2] (rounded):", show(max(mx)), show(max(mk)))
    print("Clean E[R^4] corner bounds (rounded):", show(max(fx)), show(max(fk)))
    g = GAIN[0]
    # Separate the bounds even after allowing for the pi enclosure.
    x_lower = mx[1]-C2*GAIN[1]**2*(PI1**2-PI0**2)/(3*B**2)
    naive_upper = C2*g*g*(d+DX**2)
    check(x_lower > naive_upper, "differential-gain interval separation")
    reason = "differential gain changes the residual"
    negative("multiply nominal X MSE by electron gain squared",
             lambda: check(x_lower <= naive_upper, reason), reason)


def raw_cost(z, y):
    def clip(x):
        return max(-L, min(L, x))
    target = (z-clip(y))**2
    w = (clip(z)-clip(y))**2
    check(0 <= target-w <= 2*max(0, z*z-L*L), "sample tail correction")
    check(w <= (z-y)**2 and w <= 4*L**2, "projection contraction and range")
    return target, w, w+T*w*w


def confidence_checks():
    # Covers arbitrary transverse input states. No null fourth moment is used.
    check(2/exp_lower(F(25, 2)) < F(".0005") and 8*F(".0005") == F(".004"),
          "simultaneous reference calibration")
    u_hi, v_lo, v_hi = F("1.51"), F(".89"), F(".91")
    s = F("1.25")
    sx2 = GAIN[1]**2*C2*(u_hi**2+1/(4*v_lo**2)+F(".20")**2)
    sk2 = GAIN[1]**2*(v_hi**2+F(".12")**2)/C2
    check(max(sx2, sk2) < s*s and u_hi*v_hi < F("1.4"), "trusted envelope")
    offset = F(".01")
    tail_upper = (8*F("1.4")*s**2*L/(L-offset)
                  /exp_lower((L-offset)**2/(2*s*s)))
    check(tail_upper < TAIL and TAIL/ETA == F(".0000003"), "clipping remainder")
    # Range and elementary polynomial used in the exponential test.
    check(T*4*L**2 == F(1, 2), "test range")
    check(raw_cost(11, -15) == (441, 400, 600) and raw_cost(-11, -11) == (1, 0, 0)
          and raw_cost(1, 0) == (1, 1, 1+T), "target, clipped and penalized costs")
    check(exp_lower(6) > 400, "mean error per arm")
    # log(2) >= 1/2 by integration. Even N (all pulses) trials suffice.
    check(F(MIN_MATCH, 2)-N*ETA >= 25000, "small-rate count exponent")
    risk = F(".004")+F(2, 400)+F(2, 10000)
    check(1+25000 > 10000 and risk == F(".0092") < F(".01"), "joint coverage")
    mean_ucb = CUT+6/(T*MIN_MATCH)+TAIL/ETA
    limit = F(".47")**2/GAIN[0]**4
    check(mean_ucb == F(".4692003") < F(".47") and limit < F(".229962") < FLOOR,
          "decision rule")
    print("Trusted tail per input < 3e-13 | per match <= 3e-7 on rate event")
    print("N =", N, "| minimum raw matches per arm", MIN_MATCH, "| mean T cut", show(CUT, 2))
    print("UCB per normalized mean <=", show(mean_ucb), "| product < .47^2/.99^4 ~",
          show(limit), "| total false claim probability <=", show(risk, 4))
    # An admissible centered, broad squeezed Gaussian refutes a universal
    # E[Y^2] <= 1 premise even with the filters. Use zero photon prediction.
    k = F(1, 8)
    lower = 3*(C2/(4*k))**2
    reason = "Gaussian LHS fourth moment exceeds one"
    negative("universal unit moment cap", lambda: check(lower <= 1, reason), reason)
    # Chebyshev for T <= 1.5 R^2 under the clean alternative only.
    failure = F(0)
    for mean, fourth in [(F(".412876"), F(".512")), (F(".432086"), F(".561"))]:
        gap = CUT-mean-T*fourth
        check(gap > 0, "no forecast margin")
        failure += F(9, 4)*fourth/(MIN_MATCH*gap**2)
    mu = N*F(".00001")/2
    check(exp_lower(F(3, 4)) > 2 and MIN_MATCH == mu/2 and mu/8 >= 62500
          and exp_lower(20) > 10**6,
          "clean count tail")
    check(failure < F(".020504") and failure+F(2, 10**6) < F(".021"), "clean power")
    print("Clean design only | sum of conditional miss bounds", show(failure, 8),
          "(rounded) | power > .979 including count gate")


def ancillary_checks():
    tx, tk = F(2, 3), F("1.18")
    cl = cos_bounds(tx*tk*GAIN[1]**2)[0]
    ch = cos_bounds(tx*tk*GAIN[0]**2)[1]
    check(F(".690") < cl < ch < F(".724"), "spectral calibration")
    check(R/(1+R) == F(2, 5), "click endpoint")
    v0 = 2*BE-1
    check(v0 <= (1+v0)/2 == BE, "no-report vertices")
    print("Ancillary population checks only | c endpoints", show(cl), show(ch))
    spectral_checks()


if __name__ == "__main__":
    print("PC-6525 | revision 1 | conditional design only | no experimental data")
    pi_check()
    loss_checks()
    protocol_checks()
    gain_checks(*pupil_checks())
    confidence_checks()
    ancillary_checks()
    print("PASS: all certificate checks and five negative controls")
