#!/usr/bin/env python3
"""Reproduce the analytic design bounds in proof.md. No experimental inputs."""
import os
import sys
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"
if sys.flags.optimize:
    raise SystemExit("Refusing optimized mode. Run with python3 verify_all.py.")

from fractions import Fraction as Q
from itertools import product
from math import factorial, isqrt, prod


class VerificationError(Exception):
    pass


def check(ok, why):
    if not ok:
        raise VerificationError(why)


# Intervals with rational endpoints rounded OUT to a fixed grid.
GRID = 10**36


def down(x):
    return Q(x * GRID // 1, GRID)


class I:
    def __init__(self, a, b=None):
        if isinstance(a, I) and b is None:
            self.l, self.h = a.l, a.h
            return
        a, b = Q(a), Q(a if b is None else b)
        check(a <= b, "reversed interval")
        self.l, self.h = down(a), -down(-b)

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, other):
        y = I(other)
        return I(self.l + y.l, self.h + y.h)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-I(other))

    def __rsub__(self, other):
        return I(other) - self

    def __mul__(self, other):
        y = I(other)
        vals = [a*b for a in (self.l, self.h) for b in (y.l, y.h)]
        return I(min(vals), max(vals))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = I(other)
        check(y.l > 0, "nonpositive divisor")
        return self * I(1/y.h, 1/y.l)

    def __rtruediv__(self, other):
        return I(other) / self

    def __pow__(self, n):
        check(isinstance(n, int) and n >= 0, "exponent")
        ans = I(1)
        for _ in range(n):
            ans = ans * self
        return ans

    def sqrt(self):
        check(self.l >= 0, "negative square root")
        return I(Q(isqrt(self.l*GRID**2 // 1), GRID),
                 Q(1+isqrt(self.h*GRID**2 // 1), GRID))

    def has(self, x):
        return self.l <= x <= self.h

    def show(self, places=8):
        base = 10**places
        def dec(n):
            return ("-" if n < 0 else "") + str(abs(n)//base) + "." + str(abs(n)%base).zfill(places)
        return "[" + dec(self.l*base // 1) + "," + dec(-(-self.h*base // 1)) + "]"


def atan_inv(d):
    s = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(32))
    return I(s, s+Q(1, 65*d**65))


PI = 16*atan_inv(5) - 4*atan_inv(239)


def trig(x, parity):
    check(0 <= x.l and x.h < 2, "angle range")
    p = sum(Q((-1)**j, factorial(2*j+parity))*x**(2*j+parity)
            for j in range(19))
    err = Q(2**38, factorial(38))  # Taylor through degree 37
    return p + I(-err, err)


def dot(x, y):
    check(len(x) == len(y), "dot sizes")
    return sum(a*b for a, b in zip(x, y))


def apply(A, x):
    return [dot(row, x) for row in A]


def inverse(A):
    n = len(A)
    H = [row + [Q(i == j) for j in range(n)] for i, row in enumerate(A)]
    for i in range(n):
        check(H[i][i] > 0, "matrix pivot")
        H[i] = [x/H[i][i] for x in H[i]]
        for j in range(n):
            if i != j:
                H[j] = [x-H[j][i]*y for x, y in zip(H[j], H[i])]
    return [row[n:] for row in H]


def df(n):
    return prod(range(n, 0, -2))


def mom(e):
    return Q(prod(df(2*j-1) for j in e), df(2*sum(e)+1))


def add_exp(a, b):
    return tuple(x+y for x, y in zip(a, b))


# All geometry is exact, including pi-free values of recoil / frequency.
names = ("x", "y", "z", "xy", "xz", "yz")
pairs = ((0, 1), (0, 2), (1, 2))
axes = range(3)
rho = 2200
r = [Q(n, 10**9) for n in (50, 40, 30)]
vol_pi = Q(4, 3)*prod(r)  # V / pi
a = [Q(1), Q(9, 10), Q(4, 5)]
pol = [1, 0, 0]
k = [4002000, 4001000, 4000000]
w = [165, 275, 500]
W = [sum(w[i] for i in axes if pol[i] == j) for j in axes]
u = [sum(w[i]*k[i]**5*a[j]**2 for i in axes if pol[i] == j) for j in axes]
v = [sum(w[i]*k[i]**3 for i in axes if pol[i] == j) for j in axes]


def sym(c):
    return [(c[3*i+j] + c[3*j+i])/2 for i, j in product(axes, repeat=2)]


def kernels():
    # Coefficient of s_i s_j, using sum s_i = 1 to homogenize.
    ij = list(product(axes, repeat=2))
    exps = [tuple((x, y).count(i) for i in axes) for x, y in ij]
    raw = [[int(x == i)*(sum(u)-u[y]) for x, y in ij] for i in axes]
    for i, j in pairs:
        raw.append([v[i]*int(y != j)+v[j]*int(y != i) for x, y in ij])
    norm = apply(raw, list(map(mom, exps)))
    P = [sym([t/d for t in row]) for row, d in zip(raw, norm)]
    check(P[4] == P[5], "tilt patterns")
    gram = [[sum(p*q*mom(add_exp(e, g)) for p, e in zip(A, exps)
                 for q, g in zip(B, exps)) for B in P[:5]] for A in P[:5]]
    inv = inverse(gram)
    alpha = apply(inv, [1]*5)
    check(min(alpha) > 0 and sum(alpha) == 1, "positive dual")
    check(apply(list(zip(*P[:5])), alpha) == [1]*9, "constant dual polynomial")
    return P, inv, alpha, norm


P, GI, alpha, norm = kernels()


def caps(c):
    # Integral of the nine s_i s_j on |n_z| >= c.
    g0, g1, g2 = [(1-c**m)/m for m in (1, 3, 5)]
    h = (g0-2*g1+g2)/8
    t = (g1-g2)/2
    return apply(P, [3*h, h, t, h, 3*h, t, t, t, g2])


def particle():
    ranges = []
    for i in axes:
        trap = 2*k[i]**2*w[i]*a[pol[i]]
        check(norm[i] == (4*sum(u)-2*u[i])/15, "translation normalization")
        # Dipole density 3(1-s_j)/2 integrates to one.
        normalized = sum(u[j]*Q(2-int(i == j), 5) for j in axes)
        check(normalized == Q(3, 2)*norm[i], "dipole normalization")
        ranges.append((I(trap/rho).sqrt(), vol_pi*normalized/(3*trap)))
    for m, (i, j) in enumerate(pairs, 3):
        trap = 2*(W[i]-W[j])*(a[i]-a[j])
        check(norm[m] == Q(2, 3)*(v[i]+v[j]), "angle normalization")
        om = I(5*trap/(rho*(r[i]**2+r[j]**2))).sqrt()
        R = vol_pi*(a[i]-a[j])**2*(v[i]+v[j])/(3*trap)
        ranges.append((om, R))
    return ranges


modes = particle()
delay = Q(1, 10**7)
budget = Q(5, 10**6)
through = Q(7, 10)
# Threshold certificates. Both working settings use scale_work times these gains.
gains = [Q(i, 10**9) for i in
         (6956967, 7974607, 13424639, 63356617, 48808460, 97625933)]
centers = [Q(i, 10**9) for i in
           (219697487, 212133604, 197724954, 190799806, 191044354, 190611549)]
targets = [I(f-Q(1, 10**8), f+Q(1, 10**8)) for f in centers]


def setup(i):
    om, R = modes[i]
    y = om*delay
    return R, y, trig(y, 1), trig(y, 0)


constants = [setup(i) for i in range(6)]


def performance(i, f, scale=1):
    # Work in local oscillator time. Closed-form predictor and state feedback.
    R, y, sn, cs = constants[i]
    D = Q(6, 5)*R
    lam = 4*through*R*f
    c = D/(1+I(1+lam*D).sqrt())
    A = (2*c/lam).sqrt()
    B = A*(1+lam*c)
    check((A*B-c*c).has(D/lam), "conditional determinant")
    L = I(lam).sqrt()*(A*cs+c*sn)
    M = I(lam).sqrt()*(c*cs-A*sn)
    check((L**2+M**2).has(D), "innovation norm")
    b = scale*gains[i]
    j = I(4+b*b).sqrt()-2
    st = -L*L/2
    pp = ((1+j)*L*L+M*M)/(2*b)
    qq = (pp-b*st+L*M)/(1+j)
    check(qq.l > 0 and pp.l > 0 and (qq*pp-st*st).l >= 0, "mean covariance")
    power = j*j*qq+2*j*b*st+b*b*pp
    n = (A+B+y*D+pp+qq-1)/2
    rho_c = 1/(j*j+2*j)
    # Independent quadratic completion check against stationary covariance.
    value = rho_c*((1+j)*b*L*L+2*j*L*M+b*M*M)
    check((value-qq-pp-rho_c*power).has(0), "quadratic cost identity")
    lb = (A+B+y*D+value-rho_c*budget-1)/2
    return n, power, lb, lam*A


def require_pass(i, f, scale=1):
    n, power, _, _ = performance(i, f, scale)
    check(power.h < budget, names[i]+" actuator budget")
    check(n.h < 1, names[i]+" occupation fails")
    return n, power


def test_limits():
    print("Scalar necessary/sufficient geometric fractions and certified margins")
    for i, f in enumerate(targets):
        lower = performance(i, f.l)[2]
        upper, power = require_pass(i, f.h)
        check(lower.l > 1, "lower bound too weak")
        print(f"{names[i]:2} {f.show(9)}  lower n @ left {lower.show(10)}"
              f"  achieved n @ right {upper.show(10)}")
    check(targets[4].l > targets[5].h, "xz must dominate yz")
    t = targets[:5]
    coeff = apply(list(zip(*P[:5])), apply(GI, t))
    # Repair the polynomial near the x poles with a step function having
    # the same three marginal moments as L(s_x).
    lower = [Q(t, 1000) for t in (-193, 568, 568, 568, 76, 76, 568, 76, 76)]
    check(all(d.l > h and d.h-h < Q("0.154") for d, h in zip(coeff, lower)),
          "interior polynomial residual")
    edges = [Q(t, 10) for t in (0, 3, 6, 8)]
    A = [[(x**j-y**j)/j for x, y in zip(edges[1:], edges)] for j in (1, 3, 5)]
    h = [Q(66, 1000)/j+Q(984, 1000)/(j+2)-Q(1253, 1000)/(j+4) for j in (1, 3, 5)]
    steps = apply(inverse(A), h)
    check(apply(A, steps) == h and min(steps) > 0 and max(steps) < Q("0.33"),
          "moment-preserving step correction")
    print("Step increments above 0.01", *(I(x).show(7) for x in steps))
    frac = dot(alpha, t)
    print("Positive dual weights", *(I(x).show(7) for x in alpha))
    print("Pre-correction polynomial coefficients bounding the threshold box")
    for j in axes:
        print(*(c.show(6) for c in coeff[3*j:3*j+3]))
    print("Optimal common solid-angle fraction (infimum)", frac.show(9))
    check(frac.l > Q("0.196408258") and frac.h < Q("0.196408279"), "area")
    c0, c1 = Q("0.61796779"), Q("0.61796785")
    check(all(x > y.h for x, y in zip(caps(c0), targets)), "caps too small")
    check(caps(c1)[4] < targets[4].l, "caps lower certificate")
    NA = (1-I(c0, c1)**2).sqrt()
    check(NA.l > Q("0.78620336") and NA.h < Q("0.78620342"), "NA")
    print("Opposed z cones, NA infimum", NA.show(8))
    for i in range(6):
        require_pass(i, Q("0.220"))
    print("Equal-fraction sector mask at 0.220 passes all six.")


def exp_lower(x):
    return sum(Q(x)**j/factorial(j) for j in range(32))


scale_work = Q(4, 5)


def resolution():
    # Enclose poles for any fraction >= 0.19, including both cap settings.
    windows = []
    print("Modes, frequency (kHz), recoil B (/s), certificate b, pole band up to b=0.12 (kHz)")
    for i, (om, R) in enumerate(modes):
        hz = om/(2000*PI)
        mass = rho*vol_pi*PI
        check(mass.l > Q("5.5e-19"), "mass scale")
        if i >= 3:
            p, q = pairs[i-3]
            mass = mass*((r[p]**2+r[q]**2)/5)
        rms = (Q("3.3e-34")/(mass*om)).sqrt()
        check(rms.h < (Q("21e-12") if i < 3 else Q("0.00048")), "motion scale")
        check(Q("0.000085") < R < Q("0.0012"), "recoil scale")
        check(Q("0.12")*Q(6, 5)*R/(2*Q("1.004")) > budget, "budget crossing")
        b = gains[i]
        check(Q("0.006") < b < Q("0.098"), "drag range")
        # ||H|| ||K|| = sqrt(lam*D). It dominates lam*A.
        check(4*through*R*R*Q(6, 5) < Q("0.0023")**2, "filter scale")
        band = hz*I("0.879", "1.121")
        windows.append(band)
        print(f"{names[i]:2}", hz.show(3), (om*R).show(3), str(b), band.show(2))
    windows.sort(key=lambda x: x.l)
    check(all(x.h < y.l for x, y in zip(windows, windows[1:])), "unresolved bands")


def settings():
    for cut in (Q(3, 5), Q(1, 2)):
        print("Opposing objectives, cos(half-angle) =", cut)
        print("mode   fraction        occupation               power / 1e-6")
        worst = 0
        for i, f in enumerate(caps(cut)):
            n, power = require_pass(i, f, scale_work)
            check(power.h < Q("0.00000401"), "actuator headroom")
            worst = max(worst, n.h)
            print(f"{names[i]:2} {I(f).show(6)} {n.show(8)} {(10**6*power).show(10)}")
        check(worst < (Q("0.939") if cut == Q(3, 5) else Q("0.706")), "peak n")


def calibration():
    # Single-record Gaussian concentration bound with a separate monitor.
    e, M = Q("0.013"), 140000
    check(exp_lower(12) > 100000, "mixing exponent")
    rate = M*e**2/(4*Q("1.01")*(1+e))
    check(12/exp_lower(rate) < Q("0.037018"), "simultaneous confidence")
    print("Prospective calibration only, cos(half-angle) = 1/2")
    print("140,000 windows/mode, simultaneous failure probability bound",
          I(12/exp_lower(rate)).show(6))
    print("mode  cycles   seconds incl gaps     E|Y_*|^2         forecast upper n on event")
    for i, f in enumerate(caps(Q(1, 2))):
        om, R = modes[i]
        n, _, _, drift = performance(i, f, scale_work)
        b = scale_work*gains[i]
        lam = 4*through*f*R
        D = Q(6, 5)*R
        gain = I(lam*D).sqrt()
        check((6+18*gain/(b-drift)).h < 20, "mixing prefactor")
        check(1+Q(40, 99999) < Q("1.01"), "covariance row sum")
        # Each integration window is an integer number of half cycles.
        m = (Q(5, 2)/(R*PI)).h // 1 + 1
        T = m*PI
        check(((m-1)*PI*R).h < Q(5, 2) < (T*R).l, "window ceiling")
        J = T/3+1/T
        shot = 4/(T*(4*Q(1, 5)*f*R))
        mu = 2*n+1+D*J+shot
        # Allow rms 0.01 in the recovered two-vector AND in the data bound.
        upper_trace = (((1+e)*mu).sqrt()+Q("0.02"))**2/(1-e) - R*J-shot
        upper_n = (upper_trace-1)/2
        duration = M*((T+24/drift)/om+delay)
        check(duration.h < 7753, "record duration")
        check(upper_n.h < Q((864, 972, 410, 565, 950, 948)[i], 1000),
              "insufficient monitor precision")
        print(f"{names[i]:2} {str(Q(m, 2)):>7}  {duration.show(1)}  "
              f"{mu.show(5)}  {upper_n.show(6)}")


def negative_controls():
    bad = caps(Q(31, 50))
    i = 4
    lower = performance(i, bad[i])[2]
    check(lower.l > 1, "negative example is not impossible")
    try:
        require_pass(i, bad[i])
    except VerificationError as exc:
        check(str(exc) == "xz occupation fails", "unexpected negative-control failure")
        print("Expected rejection:", exc, "at cos(half-angle) = 0.62,"
              " lower bound on optimal n", lower.show(7), "(excluded)")
    else:
        raise VerificationError("undersized aperture was accepted")


if __name__ == "__main__":
    resolution()
    test_limits()
    settings()
    calibration()
    negative_controls()
    print("PASS: theoretical certificates only. No experimental data were supplied.")
