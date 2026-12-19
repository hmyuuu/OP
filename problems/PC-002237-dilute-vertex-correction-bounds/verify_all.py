#!/usr/bin/env python3
"""Exact checks of the finite algebra and enclosures in proof.md, PC-2237.

Only standard-library rational and integer arithmetic. Does not solve GW or
check the analytic limiting arguments. Run with python3 -I -B -S verify_all.py.
"""
import sys
from fractions import Fraction as Q
from math import prod

if sys.flags.optimize:
    raise SystemExit("Refusing optimized Python. Use python3 without -O.")


def check(test, why):
    if not test:
        raise ArithmeticError(why)


def atan_inv(q):
    # Alternating series brackets with 22 and 23 terms.
    s = sum(Q((-1)**i, (2*i+1) * q**(2*i+1)) for i in range(22))
    return s, s + Q(1, 45 * q**45)


def root_floor(a, n):
    """floor of 10^24 times the nth root of a nonnegative rational."""
    check(a >= 0, "negative radicand")
    scale = 10**24
    num = a.numerator * scale**n
    den = a.denominator
    u, v = 0, scale
    while v**n * den <= num:
        v *= 2
    while v-u > 1:
        m = (u+v)//2
        if m**n * den <= num:
            u = m
        else:
            v = m
    check(u**n * den <= num < (u+1)**n * den, "root bracket")
    return Q(u, scale)


def as_interval(a):
    return a if isinstance(a, Interval) else Interval(a)


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = self.lo if hi is None else Q(hi)
        check(self.lo <= self.hi, "reversed interval")

    def __add__(self, other):
        other = as_interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-as_interval(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = as_interval(other)
        vals = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(vals), max(vals))

    __rmul__ = __mul__

    def inverse(self):
        check(self.lo * self.hi > 0, "division by interval touching zero")
        return Interval(1/self.hi, 1/self.lo)

    def __truediv__(self, other):
        return self * as_interval(other).inverse()

    def __rtruediv__(self, other):
        return other * self.inverse()

    def __pow__(self, n):
        check(type(n) is int and n >= 0, "invalid exponent")
        return prod([self]*n, start=Interval(1))

    def root(self, n=2):
        return Interval(root_floor(self.lo, n), root_floor(self.hi, n)+Q(1, 10**24))

    def show(self, places=9):
        scale = 10**places

        def fmt(num):
            return ("-" if num < 0 else "") + str(abs(num)//scale) + "." + str(
                abs(num) % scale).zfill(places)
        return "[" + fmt(self.lo*scale//1) + ", " + fmt(-((-self.hi*scale)//1)) + "]"


# Machin identity, pi = 16 atan(1/5) - 4 atan(1/239).
pi = 16*Interval(*atan_inv(5)) - 4*Interval(*atan_inv(239))
check(pi.lo > Q("3.14159265358979323846") and pi.hi < Q("3.14159265358979323847"),
      "Machin enclosure")


def cancellation(cross_sign):
    # B + C after multiplication by 2 (v^2+a^2)(v^2+b^2).
    # Polynomial coefficients in the order a^2, b^2, ab, v^2.
    ladder = (1, 1, 0, 2)
    cross = (0, 0, 2, -2)
    coeff = tuple(i+cross_sign*j for i, j in zip(ladder, cross))
    check(coeff == (1, 1, 2, 0), "crossed sign does not yield (a+b)^2")
    for a in (-5, -1, 0, 2, 7):
        for b in (-4, -1, 0, 2, 3):
            for v in (1, 2, 5):
                u, w = v*v+a*a, v*v+b*b
                lhs = (Q(1, u)+Q(1, w))/2 + cross_sign*Q(a*b-v*v, u*w)
                check(lhs == Q((a+b)**2, 2*u*w), "rational cancellation")


def constants(poles, weights):
    sq = [Interval(a).root() for a in poles]
    check(all(a > 0 for a in poles) and all(c > 0 for c in weights), "pole data")
    bstar, j4 = Q(0), Q(0)
    ls, ls_r = Interval(0), Interval(0)
    for i, a in enumerate(poles):
        for j, b in enumerate(poles):
            pair = weights[i]*weights[j]/(a+b)
            bstar += pair/4
            j4 += pair/(2*a*b)
            term = pair/(sq[i]+sq[j])
            ls += term
            ls_r += term/(sq[i]*sq[j])
    h0 = sum(c/a**2 for c, a in zip(weights, poles))
    return Interval(bstar), ls/(4*pi), ls_r/ls, h0, j4


def trial_bound(k, temp, ratio, radius, g, bs, h0, j4, f):
    # Positive lower bound on minus the crossed Rayleigh quotient, Eq. (23).
    r, u = Q(ratio), Q(radius)
    z = k**2/temp
    check(r >= 1 and (k*r).hi < u, "ball and tail radii")
    gamma = 2 if z.lo >= 1 else 5
    check(z.lo >= Q(1, 16), "thermal range for mu")
    mass = Q(0)
    for i in range(128):
        a, b = r*i/128, r*(i+1)/128
        energy = max((z*(1-a*a)).hi, (z*(b*b-1)+gamma).hi)
        piece = Q(4, 3)*z.lo*(b**3-a**3)/(pi.hi**2+energy**2)
        mass += Q((piece*10**15)//1, 10**15)
    plasma2 = 8*g*k**3 / (3*pi)
    space = 1/(2*r) - (2*k/(3*pi**2*u))*(1+2/(1-(k*r/u)**2))
    j2 = 2*bs
    freq = (j2**2/(j2+3*j4*(u+k*r)**4)
            - 9*plasma2*f*j4 - 22*pi*temp*(j2*j4).root())
    check(space.lo > 0 and freq.lo > 0 and mass > 0, "positive trial factors")
    return g**2 * space * freq * mass / (1+plasma2*h0)**3


def run():
    check(2*Q(8, 7)**2+2+7/pi.lo < 8, "thermal tail constant")
    check(sum(Q(5)**i/prod(range(1, i+1)) for i in range(8)) > 96,
          "Boltzmann bound")
    check(sum(Q("4.9")**i/prod(range(1, i+1)) for i in range(11)) > 96,
          "trial chemical potential bound")
    cancellation(1)
    try:
        cancellation(-1)
    except ArithmeticError as exc:
        print("Negative control PASS (reversed crossed sign rejected):", exc)
    else:
        raise ArithmeticError("negative control survived")
    print("Cancellation polynomial and 75 rational samples PASS")
    b1, d1, r1, h1, j1 = constants([Q(1)], [Q(1)])
    check(b1.lo == b1.hi == Q(1, 8) and h1 == 1 and j1 == Q(1, 4), "one pole")
    for obj in [d1 * 16 * pi, r1]:
        check(obj.lo <= 1 <= obj.hi and obj.hi-obj.lo < Q(1, 10**21), "one-pole limit")
    print("Single-mode constants PASS")
    # Input frequencies in hundredths of a meV. Ratio cancels the common unit.
    a = [Q(v, 8426) for v in (2180, 5572, 10214)]
    tau = [Q(v, 8426) for v in (124, 2239, 7324)]
    c = [prod(x*x-y*y for y in tau) /
         (x*x*prod(x*x-y*y for y in a if x != y)) for x in a]
    f = prod((t/x)**2 for x, t in zip(a, tau))
    check(1-sum(c) == f > 0, "static factor")
    # Four distinct evaluations certify the cleared cubic identity in nu^2.
    for y in map(Q, (0, 1, 2, 3)):
        check(prod((y+t*t)/(y+x*x) for x, t in zip(a, tau)) ==
              f + sum(z*y/(y+x*x) for z, x in zip(c, a)), "partial fractions")
    print("Three-pole polynomial identity PASS")
    print("c =", ", ".join(Interval(z).show(12) for z in c))
    print("f =", Interval(f).show(12))
    bs, ds, rs, h0, j4 = constants(a, c)
    for val, left in [(Interval(f), "0.000268609469"), (bs, "0.124779717961"),
                      (ds, "0.020298488730"), (rs, "1.102285220602")]:
        check(Q(left) < val.lo <= val.hi < Q(left)+Q(1, 10**12), "constant bound")
    print("B* =", bs.show(12), "D* =", ds.show(12), "R* =", rs.show(12))
    print("H0 =", Interval(h0).show(12), "J4 =", Interval(j4).show(12))
    # The stated rounded unit conventions are inputs, not fitted quantities.
    eunit = Q("0.08426") / Q("27.211386")
    qstar = Interval(Q("4.2") * eunit).root()
    g = qstar / (Q("6.16") * eunit)
    check(Q("5.978") < g.lo <= g.hi < Q("5.979"), "scaled coupling")
    print("q* (1/bohr) =", qstar.show(), "physical g =", g.show())
    a0_cm = Q("5.2917721e-9")
    # n, conservative bracket for b/d, lower bound for -x_RPA.
    rows = [("1.6e13", 1697, 1698, "4.45", "0.17", "4.39"),
            ("1e16", 196, 200, "4.38", "0.79", "4.11"),
            ("1e17", 88, 96, "4.28", "2", "3.59"),
            ("1e18", 38, 56, "3.91", "3.5", "2.75"),
            ("6.3e18", 17, 198, "2.72", "3.5", "1.85")]
    trials = [("14", "0.25", "0.49"), ("2.5", "0.27", "1.09"),
              ("1.7", "0.28", "1.08"), ("1.2", "0.31", "1.05"),
              ("1", "0.39", "0.42")]
    eig = {"1.6e13": (61819, 61820), "1e16": (61940, 61947),
           "1e17": (62075, 62134), "1e18": (62126, 62713),
           "6.3e18": (60777, 64621)}
    check(len(rows) == len(trials) == len(eig) == 5, "density rows")
    for row, (r, u, bound) in zip(rows, trials):
        density, lo, hi, threshold, kelvin, warm_threshold = row
        k = (3*pi**2 * Q(density)).root(3) * a0_cm / qstar
        ef = k**2 * Q("84.26")
        y = k**2 * rs
        b = Interval((bs-2*k*ds*(1+y)).lo, (bs-2*k*ds*(1-2*y)).hi)
        d = Interval((k*ds*(1-Q(23, 2)*y)).lo, (k*ds*(1+3*y)).hi)
        check(0 < d.lo <= d.hi < b.lo <= b.hi, "strict signed bounds")
        ratio = b/d
        check(lo < ratio.lo and ratio.hi < hi, "b/d enclosure for "+density)
        loss = 1-d/b
        # Positive root of lambda^2 + loss * lambda - 1 = 0 at t=1/b.
        lam = ((loss**2+4).root()-loss)/2
        e_lo, e_hi = eig[density]
        check(Q(e_lo, 100000) < lam.lo <= lam.hi < Q(e_hi, 100000),
              "eigenvalue interval")
        check(lam.lo**2 + loss.hi*lam.lo <= 1 <= lam.hi**2 + loss.lo*lam.hi,
              "eigenvalue via direct polynomial")
        plasma2 = 8*g*k**3 / (3*pi)
        lower = g**2 * (b-d-Q(9, 2)*plasma2*f*j4) / (1+plasma2*h0)**3
        check(lower.lo > Q(threshold), "RPA lower bound for "+density)
        print("n =", density, "cm^-3  k =", k.show(), "EF (meV) =", ef.show())
        print("  b =", b.show(), "d =", d.show(), "b/d =", ratio.show(5))
        print("  -x/b =", loss.show(7), "lambda at GW onset =", lam.show(7))
        print("  -x_RPA >", lower.show(6).split(",")[0][1:])
        temp = Q(kelvin)*Q("0.08617333")/Q("84.26")
        check(temp <= (16*k**2).lo, "finite-temperature hypothesis")
        thermal_loss = 11*pi*temp*(2*bs*j4).root()
        warm = lower - g**2 * thermal_loss / (1+plasma2*h0)**3
        check(warm.lo > Q(warm_threshold), "thermal lower bound for "+density)
        print("  -x_RPA("+kelvin+" K) >", warm.show(6).split(",")[0][1:])
        trial = trial_bound(k, temp, r, u, g, bs, h0, j4, f)
        check(trial.lo > Q(bound), "trial bound for "+density)
        print("  R/k =", r, "L =", u, "negative of X trial quotient >",
              trial.show(6).split(",")[0][1:])
    print("PASS: all finite checks and enclosures. Analytical limits require the proof.")


if __name__ == "__main__":
    run()

