#!/usr/bin/env python3
"""Exact arithmetic checks for PC-6525. No data are read and no counts simulated."""
import sys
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


def negative(label, test):
    try:
        test()
    except ValueError as err:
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
    negative("ratio cap 0.83168", lambda: check(lo <= F(".83168"), "packet score exceeds cap"))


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


def trig(x, odd=False):
    check(0 <= x <= 1, "trig argument")
    j0 = int(odd)
    s = sum((-1)**j*x**(2*j+j0)/factorial(2*j+j0) for j in range(10))
    return s, s+x**(20+j0)/factorial(20+j0)


def exp_neg_lower(x):
    check(0 <= x < 1, "exponential argument")
    return sum((-x)**i/factorial(i) for i in range(12))


def log_bounds(x):
    check(x > 0, "log argument")
    r = (x-1)/(x+1)
    v = 2*sum(r**(2*j+1)/(2*j+1) for j in range(32))
    e = 2*abs(r)**65/(65*(1-r*r))
    return v-e, v+e


def tail_check(x, b, decimal_power):
    # Binomial KL tail for a variable in [-1,1]. x>b for type I, x<b for type II.
    p, q = (1+x)/2, (1+b)/2
    dl = p*log_bounds(p/q)[0]+(1-p)*log_bounds((1-p)/(1-q))[0]
    log10_hi = log_bounds(F(10))[1]
    check(200000*dl > decimal_power*log10_hi, "insufficient KL exponent")
    print("  Cut", show(x,3), "vs mean", show(b,5), "N*D >=", 
          str(int(200000*dl*1000)/1000), "=> tail < 10^(-%s)" % decimal_power)


def loss_checks():
    # Convex envelope at r=2/3. The code uses Q(sqrt(6)) via pairs.
    # sqrt(r)=sqrt(6)/3. Verify supporting faces on the four vertices.
    r = F(2,3)
    def nonnegative(a,b):
        if b == 0:
            return a >= 0
        if b > 0:
            return a >= 0 or 6*b*b >= a*a
        return a >= 0 and a*a >= 6*b*b
    for x,y,s,t in [(0,0,0,0),(1,r,0,F(1,3)),(r,1,0,F(1,3)),(1,1,1,0)]:
        check(nonnegative(s, t-F(x+y,5)), "first supporting plane")
        # 1/(1+sqrt(r))=3-sqrt(6).
        check(nonnegative(s-1+3*(2-x-y), t-(2-x-y)), "second supporting plane")
    check(r/(1+r)**2 == F(".24"), "restricted variance floor")
    # Two equiprobable squeezed packets: X and K variances (1/10,5/2)
    # and the reverse, reporting only the well-predicted setting.
    small, large = F(1,10), F(5,2)
    check(small*large == F(1,4) and small**2 == F(1,100), "selective LHS")
    def reject_lhs(product, px, pk):
        lower = max(0,px+pk-1)**2/(4*px*pk)
        check(product < lower, "does not beat the unrestricted LHS floor")
    negative("claim on selected product 0.01 at 50% efficiency",
             lambda: reject_lhs(small**2,F(1,2),F(1,2)))
    # The naive cross-paper product and the published two-plane central fit.
    x, k = F("1.164"), F(".487")
    check((x*k)**2 > F(1,4) > (F(".87")*k)**2, "paper arithmetic")
    print("Published fit inputs squared product:", show((x*k)**2,10))
    print("Cross-run planning value only:", show((F('.87')*k)**2,10),
          "Reid x cutoff at 0.487:", show(1/(2*k)), "um")
    print("Rate scales (illustrative):", F(7,300000), "masked,", F(14,300000), "open")
    cross_eta = 1/(2-2*F(".87")*k)
    check(F(".86758") < cross_eta < F(".86759"), "efficiency crossover")
    print("Unrestricted equal-efficiency crossover at planning value:", show(cross_eta))


def design_checks():
    B, dx, dk, p = F(9,4), F(".27"), F(".16"), F(".46")
    gmin, gmax, a = F(".99"), F("1.01"), F(".56")
    tx, tk = F(2,3), F("1.18")
    # cos is decreasing here. All calibration products must fit the certificate.
    cl = trig(tx*tk*gmax**2)[0]
    ch = trig(tx*tk*gmin**2)[1]
    check(F(".690") < cl < ch < F(".724"), "gain box outside certificate")
    print("Gain box implies c between", show(cl), "and", show(ch), "(rounded)")
    vx0, vx1 = (pi**2/(3*B**2) for pi in (PI0, PI1))
    vx, vk = vx1+dx**2, p**2+dk**2
    check(F(".72275") < vx0+dx**2 < vx < F(".722751"), "position MSE")
    check(vk == F(".2372") and F(".171436") < (vx0+dx**2)*vk
          < vx*vk < F(".171437"), "forecast product")
    check(F("1.4451") < p*PI0 < p*PI1 < F("1.4452"), "minimax cutoff")
    print("Design residual MSEs and product (rounded):", show(vx), show(vk), show(vx*vk))
    check(F("63.86") < dk*F("2507.9")/(2*PI1) < dk*F("2507.9")/(2*PI0)
          < F("63.87"), "angle conversion")
    check(F(".661")**2 < 6*dx**2 < F(".662")**2 and
          F(".391")**2 < 6*dk**2 < F(".392")**2, "pitch budget")
    threshold = F(".24")/vk-dx**2
    check(3*F("1.8718")**2*threshold < PI0**2 < PI1**2
          < 3*F("1.8719")**2*threshold, "pupil half width cutoff")
    # Exact two moment tests. Noise in the physical units precedes the gains.
    mx, mk = a*gmax**2*vx, gmax**2*vk/a
    mxx = a*a*gmax**4*(PI1**4/(3*B**4)+6*vx1*dx**2+3*dx**4)
    mkk = 3*mk**2
    check(mx < F(".413") and mk < F(".433") and mxx < F(".512")
          and mkk < F(".561"), "moment forecasts")
    limit = F(".47")**2/gmin**4
    check(limit < F(".23") < F(".24"), "Reid upper bound")
    check(100000*F(".02")**2/2 == 20 and
          2*10**9 < 5*sum(F(20**j,factorial(j)) for j in range(60)), "Reid error")
    # Upper bound on failure by Chebyshev under the clean design.
    fail = (mxx/(F(".45")-mx)**2+mkk/(F(".45")-mk)**2)/100000
    check(fail < F(".022"), "variance test power")
    print("Reid forecast E[Y] at max gain:", show(mx), show(mk),
          "E[Y^2]:", show(mxx), show(mkk))
    print("If both means <= 0.45: product UCB", show(limit),
          "error < 5e-9 under moment cap, clean model power > 0.978")
    # Worst clean score for gains in the box. The apodized pupil's
    # autocorrelation is decreasing on positive shifts.
    z = tx*gmax/B
    ac = ((2-z)*(1+trig(PI1*z)[0]/2)+F(3,2)*trig(PI0*z,True)[0]/PI1)/3
    cx = ac*exp_neg_lower((tx*gmax*dx)**2/2)
    ck = exp_neg_lower((tk*gmax)**2*vk/2)
    check(cx > F(".84846") and ck > F(".84496"), "clean score")
    bad = F(".001")
    mean = (1-bad)*min((2*cx+3*ck)/5,(3*cx+2*ck)/5)-bad
    check(mean > F(".844"), "contaminated score")
    print("Clean score lower bounds > 0.84846, 0.84496; with 0.1% contamination > 0.844")
    print("Restricted click score: type I then type II")
    tail_check(F(".840"), BR, 9)
    tail_check(F(".840"), F(".844"), 2)
    check(F(".98")*F(".844")+F(".02")*(2*BE-1) > F(".8402"), "all-trial score")
    print("All-trial score at stated alternative: type I then type II")
    tail_check(F(".836"), BE, 9)
    tail_check(F(".836"), F(".8402"), 2)


if __name__ == "__main__":
    print("PC-6525 | theory and hypothetical designs only | no experimental data")
    pi_check()
    loss_checks()
    spectral_checks()
    design_checks()
    print("PASS: all certificate checks and both negative controls")
