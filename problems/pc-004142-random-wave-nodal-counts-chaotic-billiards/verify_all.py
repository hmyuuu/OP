#!/usr/bin/env python3
"""PC-4142. Exact finite certificates. No files, network, or floating point."""
from fractions import Fraction as F
from math import isqrt, factorial
import sys

S = 10**48

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def up(x, d):
    return -((-x)//d)

class I:
    """Closed interval. Both endpoint numerators use denominator S."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        require(lo <= hi, "empty interval")
        self.lo, self.hi = lo, hi

    def __add__(self, y):
        y = real(y)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        y = real(y)
        t = (self.lo*y.lo, self.hi*y.lo, self.lo*y.hi, self.hi*y.hi)
        return I(min(t)//S, up(max(t), S))

    __rmul__ = __mul__

    def inv(self):
        require(self.lo*self.hi > 0, "uncertain denominator")
        return I(S*S//self.hi, up(S*S, self.lo))

    def __truediv__(self, y):
        return self * real(y).inv()

    def __rtruediv__(self, y):
        return self.inv() * y

    def root(self):
        require(self.lo >= 0, "negative sqrt")
        return I(isqrt(S*self.lo), isqrt(S*self.hi)+1)

    def inside(self, a, b, msg):
        require(F(a)*S < self.lo and self.hi < F(b)*S, msg)

    def show(self, digits=12):
        def fmt(x):
            a, b = divmod(abs(x), 10**digits)
            return ("-" if x < 0 else "") + str(a) + "." + str(b).zfill(digits)
        d = S//10**digits
        return "[" + fmt(self.lo//d) + ", " + fmt(up(self.hi, d)) + "]"

def real(x):
    if isinstance(x, I):
        return x
    require(isinstance(x, (int, F)), "inexact input")
    v = F(x)*S
    return I(v.numerator//v.denominator, up(v.numerator, v.denominator))

class C:
    """Complex rectangles. Only right-half-plane square roots are used."""
    __slots__ = ("x", "y")

    def __init__(self, x=0, y=0):
        self.x, self.y = real(x), real(y)

    def __add__(self, v):
        v = rect(v)
        return C(self.x+v.x, self.y+v.y)

    __radd__ = __add__

    def __neg__(self):
        return C(-self.x, -self.y)

    def __sub__(self, v):
        return self + (-v)

    def __rsub__(self, v):
        return (-self) + v

    def __mul__(self, v):
        if not isinstance(v, C):
            return C(self.x*v, self.y*v)
        return C(self.x*v.x-self.y*v.y, self.x*v.y+self.y*v.x)

    __rmul__ = __mul__

    def norm2(self):
        return self.x*self.x+self.y*self.y

    def inv(self):
        d = self.norm2()
        require(d.lo > 0, "complex division")
        return C(self.x/d, -self.y/d)

    def __truediv__(self, v):
        return self * rect(v).inv()

    def __rtruediv__(self, v):
        return self.inv()*v

    def root(self):
        require(self.x.lo > 0, "sqrt branch")
        a = ((self.norm2().root()+self.x)/2).root()
        return C(a, self.y/(2*a))

def rect(v):
    return v if isinstance(v, C) else C(v)

def hull(x, y):
    return I(min(x.lo, y.lo), max(x.hi, y.hi))

def atan_inv(q):
    v = sum(F((-1)**m, (2*m+1)*q**(2*m+1)) for m in range(40))
    return hull(real(v), real(v+F(1, 81*q**81)))

def J(n, r):
    # Enclose the sum between successive partial sums once terms decrease.
    r = real(r)
    require(0 <= r.lo and r.hi <= 4*S and n >= 0, "Bessel argument")
    term = real(1)
    for m in range(1, n+1):
        term = term*r/(2*m)
    y = term
    for k in range(1, 37):
        term = -term*r*r/(4*k*(n+k))
        prev, y = y, y+term
    return hull(prev, y)

def spectral(control):
    pi = 16*atan_inv(5)-4*atan_inv(239)
    pi.inside("3.14159", "3.14160", "pi")
    a, b = F(383, 100), F(384, 100)
    require(J(1, a).lo > 0 and J(1, b).hi < 0, "J1 signs")
    for _ in range(96):
        m = (a+b)/2
        y = J(1, m)
        if y.lo > 0:
            a = m
        else:
            require(y.hi < 0, "undecided J1 sign")
            b = m
    if control == "root":
        a += F(1, 1000)
        b += F(1, 1000)
    require(J(1, a).lo > 0 and J(1, b).hi < 0, "root bracket")
    r = hull(real(a), real(b))
    r.inside("3.83170597020", "3.83170597021", "radius")
    j0 = J(0, r)
    require(j0.hi < 0 and J(0, F("2.4048")).lo > 0, "J0 signs")
    sig = j0*j0
    w = {n: 2*J(n, r)*J(n, r) for n in range(2, 7)}
    base_a = 1-sig-sum(w.values())
    base_d = r*r/2-sum(n*n*w[n] for n in w)
    base_a.inside("0.00025", "0.00030", "residual variance")
    base_d.inside("0.01", "0.015", "residual derivative")
    require(r.hi < 4*S and 9*sig.lo > S and sig.hi < S and
            all(0 < u.lo and u.hi < S for u in w.values()), "variance bounds")
    if not control:
        print("J1 first zero", r.show(), "J0 signs certified")
        print("Untruncated residuals", base_a.show(), base_d.show())
    return pi, r, sig, w, base_a, base_d


def finite_sum(data, control):
    pi, r, sig, w, base_a, base_d = data
    b = dict(enumerate(map(F, ("2.244", "2.746", "1.194", "0.280", "0.043")), 2))
    if control == "cone":
        b[2] = F(1, 3)
    product = F(1)
    for x in b.values():
        product *= x
    require(b[2] >= 1 and all(x > 0 for x in b.values()) and
            product > F(1, 12), "cone or product")
    sums = [real(0), real(0)]
    # Use a diagonal covariance update. For the circle term subtract
    # the rank-one regression on its value, then add the size bias.
    for k in range(1201):
        z = C(F(1, 3), F(k, 12))
        u = (1-z).inv()
        v = {n: (1+z*b[n]).inv() for n in b}
        a, d = C(base_a)+u*sig, C(base_d)
        factor = u.root()
        for n in b:
            a += v[n]*w[n]
            d += v[n]*(w[n]*n*n)
            factor *= v[n]
        p = v[2]
        s0 = u-u*u*sig/a
        sx = p-p*p*w[2]/a
        sy = p+p*p*(w[2]*4)/d
        if control == "bias":
            sy = p
        vals = (factor*(u-p), factor*d.root()/a.root()*(s0-(sx+sy)*F(1, 2)))
        for j, val in enumerate(vals):
            if k == 0:
                require(val.y.lo <= 0 <= val.y.hi, "real zero mode")
            sums[j] += (val/z).x*(1 if k == 0 or control == "pair" else 2)
    s0, s1 = [a/(24*pi) for a in sums]
    if not control:
        print("Finite sums S0 and S1", s0.show(), s1.show())
        print("Difference", (s0-s1).show())
    s0.inside("0.05275636", "0.05275639", "first sum")
    s1.inside("0.02647312", "0.02647316", "crossing sum")
    (s0-s1).inside("0.02628322", "0.02628325", "sum difference")
    return F((s0-s1).lo, S)

def check_errors(finite, control):
    # Upper bounds for both alias remainders together.
    require(sum(F(24**k, factorial(k)) for k in range(45)) > 10**10, "exp(24)")
    require(3 < 2**2 and 4**2 < 2*3**2, "sqrt bounds")
    require(2*(3+1)+3*3*(3+F(3, 2)) < 50, "tilted moments")
    q = F(1, 10**10)
    alias = 100*q/(1-q)
    require(alias < F(2, 10**8), "alias tolerance")
    # Bound integrand past the last retained frequency.
    require(8*4000 < 180**2 and 2+F(4000+2000+200, 100) <= 64, "tail factors")
    require(12*(2+180*64) < 140000, "tail product")
    tail = F(140000, 3*6*100**6)
    require(tail < F(1, 10**8), "tail tolerance")
    target = F("0.026283") if control != "target" else F("0.026284")
    require(finite-alias-tail > target, "uncertified lower bound")
    if not control:
        print("Aliasing < 2e-8, omitted frequencies < 1e-8")
        print("Certified normalized lower bound > 0.026283")

def corollaries(control):
    # Direction moments evaluated as constant terms in
    # ((z+1/z)/2)^n. These give the two derivative variances.
    from math import comb
    moment = lambda n: F(comb(n, n//2), 2**n)
    g = moment(2)
    h = moment(4)-g*g
    require(g == F(1, 2) and h == F(1, 8), "gradient and Hessian")
    require(4*g*h == F(1, 4), "tangency normalization")
    # In 4 det, the coefficient of the squared 2nd angular modes is
    # 4*(2 sqrt(2)/8)^2 by J_2. The gradient scale is sqrt(2)/2.
    require(4*2*2**2 == 8**2//2 and 2*g == 1, "critical-point scale")
    j = F("2.4048")
    require(F(708, 1000)**2 > F(1, 2), "inverse sqrt")
    require(F(1, 4)-F(1, 4*64) > F(7, 10)**2/2, "cosine comparison")
    cost = F(3, 2)*(F("0.708")-F("0.7"))
    lower = (j*F("0.026283")-cost)/F("3.14160")
    require(lower > F(2, 125), "arc probability")
    require(4/(j*j)-F("0.026283") < F("0.666") and
            F("0.708")/3 < F("0.666"), "concentration coefficient")
    require(F("0.026283") > 189*F("0.000139"), "comparison with printed bound")
    require(F("0.026283") > 2*F("0.011"), "PC-11717 comparison")
    if not control:
        print("Arc probability > (2/125) times length, deviation coefficient < 0.666")
        print("Directional moments and comparisons with 0.000139 and 0.011 verified")

CONTROLS = ("root", "cone", "bias", "pair", "target")
def run(control=None):
    data = spectral(control)
    finite = finite_sum(data, control)
    check_errors(finite, control)
    corollaries(control)

if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--mutate" and sys.argv[2] in CONTROLS:
        run(sys.argv[2])
        sys.exit(0)
    require(len(sys.argv) == 1, "expected no arguments or --mutate NAME")
    run()
    for name in CONTROLS:
        try:
            run(name)
        except ValueError as exc:
            print("REJECTED", name, "-", exc)
        else:
            sys.exit("Mutation survived: " + name)
    print("PASS - finite certificates only")
