#!/usr/bin/env python3
"""Exact certificates for the two static obstacle problems in proof.md."""
import sys
if not __debug__:
    raise SystemExit("Please run without -O or -OO")
from fractions import Fraction as F
from math import comb, isqrt, factorial

def check(condition, what):
    if not condition:
        raise ValueError(what)

def cell(x):
    return x if isinstance(x, I) else I(x)

class I:
    """Closed rational intervals, with directed rounding only for roots."""
    def __init__(self, a, b=None):
        self.a, self.b = F(a), F(b if b is not None else a)
        check(self.a <= self.b, "empty interval")
    def __add__(self, rhs):
        y = cell(rhs)
        return I(self.a+y.a, self.b+y.b)
    __radd__ = __add__
    def __neg__(self):
        return I(-self.b, -self.a)
    def __sub__(self, rhs):
        return self + (-cell(rhs))
    def __rsub__(self, lhs):
        return cell(lhs) + (-self)
    def __mul__(self, rhs):
        y = cell(rhs)
        z = [u*v for u in (self.a,self.b) for v in (y.a,y.b)]
        return I(min(z), max(z))
    __rmul__ = __mul__
    def __truediv__(self, rhs):
        y = cell(rhs)
        check(y.a > 0, "nonpositive divisor")
        return self * I(1/y.b, 1/y.a)
    def __rtruediv__(self, lhs):
        return cell(lhs)/self
    def __pow__(self, n):
        check(n >= 0 and self.a >= 0, "power domain")
        return I(self.a**n,self.b**n)
    def root(self):
        d = 10**55
        def down(a):
            return isqrt((a.numerator*d*d)//a.denominator)
        return I(F(down(self.a), d), F(down(self.b)+1, d))

def show(tag, val, places=10):
    x = cell(val)
    scale = 10**places
    def decimal(n):
        a, b = divmod(abs(n),scale)
        return ("-" if n<0 else "")+str(a)+"."+str(b).zfill(places)
    low = (scale*x.a)//1
    high = -((-scale*x.b)//1)
    check(high - low <= 3, "wide interval: " + tag)
    print("  %-22s [%s, %s]" % (tag, decimal(low), decimal(high)))

def integral(p, base, coeff, upper=F(1)):
    """Integral of sqrt(A), using q=t^2 for p=3. Rational Simpson enclosure."""
    n = 65536
    power = 7 if p==2 else 18
    m = 0 if p==2 else 2
    mult = 1 if p==2 else 2
    check(0 < upper <= 1 and (p==2 or upper==1), "integration domain")
    # g=sqrt(base+coeff*t^power), bound g^(k) recursively using (g^2)^(k)
    small = I(base).root().a
    bounds = [I(base+coeff).root().b]
    for j in range(1,5):
        rhs = coeff * (factorial(power)//factorial(power-j))
        rhs += sum(comb(j,i)*bounds[i]*bounds[j-i] for i in range(1,j))
        bounds.append(rhs/(2*small))
    fourth = mult * sum(comb(4,i)*(factorial(m)//factorial(m-i))*bounds[4-i]
                        for i in range(m+1))
    # At t = a*i/b the root is rounded down in units 10^-30.
    a, b = upper.numerator, upper.denominator*n
    scale = 10**30
    u = base.numerator*coeff.denominator*b**power*scale**2
    v = coeff.numerator*base.denominator*a**power*scale**2
    den = base.denominator*coeff.denominator*b**power
    total = 0
    for i in range(n+1):
        weight = 1 if i==0 or i==n else (4 if i%2 else 2)
        total += weight * (a*i)**m * isqrt((u+v*i**power)//den)
    approx = F(mult*total, b**m*scale)*upper/(3*n)
    error = fourth*upper**5/(180*n**4)
    return I(approx-error, approx+F(mult,scale)+error)

def solve(p,s,lam):
    print("p=%d  s=%d  lambda=%s" % (p,s,lam))
    d = {p:lam/2, s:(1-lam)/2}
    g = {j-1:j*v for j,v in d.items()}
    h = {j-1:j*v for j,v in g.items()}
    def evaluate(poly, t):
        return sum(c*t**j for j,c in poly.items())
    f = lambda t: evaluate(d,t)
    G = lambda t: evaluate(g,t)
    A = lambda t: evaluate(h,t)
    root = lambda t: cell(A(t)).root()
    def poly(t):
        return (G(1)-G(t))**2-(1-t)**2*A(t)*A(1)
    lo,hi = (F(60,100),F(61,100)) if p==2 else (F(64,100),F(65,100))
    sign = poly(lo)
    check(sign*poly(hi)<0,"breakpoint bracket")
    for _ in range(132):
        mid = (lo+hi)/2
        if sign*poly(mid)>0:
            lo = mid
        else:
            hi = mid
    a = I(lo,hi)
    ca, c = 1/root(a), 1/root(1)
    top = (ca-c)/(1-a)
    one = root(1)/G(1)-c
    check(top.a>0, "top slope")
    show("a",a,14)
    show("chi(1-)", c,14)
    show("X upper",top,14)
    def affine(l,r,L,U,order):
        # Polynomial (G(q)-G(l))*chi(l)*chi(q) - (q-l) in q=l+(r-l)t.
        # The endpoint zeros are proved symbolically in proof.md.
        w = r-l
        n = s
        b = [I(0) for _ in range(n+1)]
        b[1] = -w
        for j,coef in g.items():
            for i in range(1,j+1):
                z = coef*comb(j,i)*l**(j-i)*w**i*L
                b[i] = b[i]+z*L
                b[i+1] = b[i+1]+z*(U-L)
        bern = [sum(b[i]*F(comb(k,i),comb(n,i)) for i in range(k+1))
                for k in range(n+1)]
        for i,z in enumerate(bern):
            if i<order or i>=n-1:
                check(z.a<=0<=z.b, "endpoint consistency")
            else:
                check(z.b<0, "strict Bernstein sign")
        print("  affine degree %d: %d strictly negative, %d endpoint zeros" %
              (n,n-order-1,order+2))
    affine(a,I(1),ca,c,2)
    depth = c*G(1)+top*(f(1)-f(a))
    if p==2:
        check((12*h[0]-9*h[7]*a**7).a>0, "lower concavity")
        bottom = 7*h[7]*a**6/(2*A(a)*root(a))
        small = integral(2,h[0],h[7],lo)
        partial = I(small.a, small.b+(hi-lo)*root(1).b)
        depth = depth + partial-G(a)*ca
        show("X lower at a-",bottom,14)
    else:
        bottom = root(a)/G(a)-ca/a
        affine(I(0),a,ca+a*bottom,ca,1)
        depth = depth + bottom*f(a)
        show("X lower",bottom,14)
    check(0<bottom.a and bottom.b<top.a, "strict slope jump")
    alg = integral(p,h[p-2],h[s-2])
    # Explicit instance of the unconditional finite-delta bound (14).
    delta, j = F(1,10000), 10
    q0 = 1-delta
    slope_ratio = sum(k*v for k,v in h.items())/A(1)
    mass = (root(1)/A(q0) * F(j+1,j)
            / (1-I(2*delta*(1+j*slope_ratio)).root()))
    radial = 1+A(1)/G(1)
    radial_low = 1+q0*A(q0)/G(q0)
    upper = -(2*root(1)-(radial-radial_low)*G(1)*mass)/radial_low
    check((2*root(1)/radial+upper).b<0, "strict energy improvement")
    check((upper+depth).a>0, "energy bracket")
    e1 = -(c*G(1)+one*f(1))
    show("e predicted",-depth)
    show("e single line",e1)
    show("E_alg",-alg)
    show("e predicted - E_alg",alg-depth)
    show("limsup mass bound",mass)
    show("energy upper bound",upper)
    check((alg-depth).a>0, "energy gap")
    check(((-depth)-e1).a>0, "single line ordering")
    if p==2:
        check((e1+alg).b<0, "single line violates energy bound")
    q = F(1,2) if p==2 else F(64,100)
    def feasible_at_q(slope):
        spare = q/((c+slope)*(c+(1-q)*slope))-G(q)
        if spare.b<0:
            raise ValueError("majorization violated at q="+str(q))
        check(spare.a>=0, "inconclusive")
    try:
        feasible_at_q(one)
    except ValueError as err:
        if not str(err).startswith("majorization violated"):
            raise
        print("  negative control rejected (single line):",err)
    else:
        raise ValueError("negative control incorrectly accepted")

if __name__=="__main__":
    solve(2,9,F(857,1000))
    solve(3,12,F(829,1000))
    print("PASS: static certificates and bounds. No test of dynamical limit hypotheses.")
