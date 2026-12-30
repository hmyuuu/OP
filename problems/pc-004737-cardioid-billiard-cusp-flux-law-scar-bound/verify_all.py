"""Offline finite certificates for PC-4737. Uses only integer and rational arithmetic."""
from math import isqrt
from fractions import Fraction as Q


class Rejected(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Rejected(message)


BITS = 8192
S = 1 << BITS
STEPS = 672


class I:
    """Closed interval with integer endpoints in units of 2**(-BITS)."""
    __slots__ = ('l', 'u')

    def __init__(self, l, u):
        require(l <= u, "inverted interval")
        self.l, self.u = l, u

    def __add__(self, other):
        if isinstance(other, int):
            return I(self.l + other*S, self.u + other*S)
        return I(self.l + other.l, self.u + other.u)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.u, -self.l)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            a, b = self.l * other, self.u * other
            return I(min(a,b), max(a,b))
        z = (self.l * other.l, self.l * other.u,
             self.u * other.l, self.u * other.u)
        return I(min(z) >> BITS, -((-max(z)) >> BITS))

    __rmul__ = __mul__

    def __truediv__(self, other):
        require(other.l > 0, "denominator touches zero")
        return I((self.l << BITS) // (other.u if self.l >= 0 else other.l),
                 -((-self.u << BITS) // (other.l if self.u >= 0 else other.u)))

    def mid(self):
        return (self.l + self.u) // 2

    def has(self, k):
        return self.l <= k*S <= self.u


def guess(A, B, C):
    """Untrusted root finder. Small integer bisection, then Newton refinement."""
    a, b, c = A.mid(), B.mid(), C.mid()
    p = 72
    g = 1 << p
    aa, bb, cc = [i >> (BITS-p) for i in (a,b,c)]

    def val(t):
        return ((t+aa)*t + bb*g)*t + cc*g*g

    low, high = 0, 6*g
    disc = aa*aa - 3*bb*g
    if aa < 0 and bb > 0 and disc > 0:
        peak = (-aa - isqrt(disc))//3
        if peak > 0 and val(peak) > 0:
            high = peak
    while high-low > 1:
        t = (high+low)//2
        if val(t) > 0:
            high = t
        else:
            low = t
    t = high
    while p < BITS:
        q = min(BITS, 2*p-24)
        t <<= q-p
        p = q
        aa, bb, cc = [i >> (BITS-p) for i in (a,b,c)]
        t -= (((((t+aa)*t >> p)+bb)*t >> p)+cc << p) // (
            ((3*t+2*aa)*t >> p) + bb)
    return t


def cubic(t, A, B, C):
    return ((t+A)*t+B)*t+C


def check_bracket(T, A, B, C):
    """Exclude all earlier nonnegative roots by a quadratic difference quotient."""
    l, u = I(T.l,T.l), I(T.u,T.u)
    require(T.l > 0 and C.u < 0, "ray not strictly inward")
    require(cubic(l,A,B,C).u < 0 and cubic(u,A,B,C).l > 0,
            "end signs do not certify a crossing")
    p = l+A
    q = l*p+B
    if p.l >= 0:
        lower = q.l
    elif (2*l+p).u <= 0:
        lower = (l*(l+p)+q).l
    else:
        lower = (4*q-p*p).l
    require(lower > 0, "cannot exclude earlier collision")


def next_time(A, B, C):
    k = guess(A,B,C)
    m = I(k,k)
    e = cubic(m,A,B,C)
    slope = ((3*m+2*A)*m+B).l
    require(slope > 0, "invalid trial derivative")
    width = ((max(-e.l,e.u) << (BITS+1)) // slope) + 4
    t = I(k-width,k+width)
    check_bracket(t,A,B,C)
    return t


def trajectory(steps=STEPS, fault=''):
    s = isqrt((S*S)//2)
    f = I(s,s+1)
    require(2*s*s < S*S < 2*(s+1)**2, "radical bound")
    dx, dy = -f, f
    if fault == "angle":
        dx = f
    require(dx.u < 0 < dy.l and (dx+dy).has(0), "wrong supplementary ray")
    r = 1+dx
    x, y = r*dx, r*dy
    length = r
    for i in range(steps):
        require(r.l > 0 and (x*x+y*y-x-r).has(0) and
                (x*x+y*y-r*r).has(0), "wall enclosure")
        nx, ny = (2*r-1)*x-r, (2*r-1)*y
        d = dx*nx + dy*ny
        require(d.l > 0, "nontransverse incoming collision")
        factor = d/(r*r*r)
        if fault == "normal" and i == 1:
            factor = 2*factor
        dx, dy = dx-factor*nx, dy-factor*ny
        require((dx*dx+dy*dy).has(1), "reflection fails unit speed")
        a = x*dx+y*dy
        b = 2*a-dx
        A, B, C = 2*b, b*b+2*r-1, 2*(r*b-a)
        if fault == "bracket" and i == 1:
            check_bracket(I(8*S,9*S),A,B,C)
        t = next_time(A,B,C)
        x, y = x+t*dx, y+t*dy
        r = r+t*(t+b)
        require(r.l > 0, "potential cusp")
        length += t
    return length


class Poly:
    """Sparse exact Laurent polynomials in four independent variables."""
    def __init__(self, terms):
        self.terms = {k: Q(v) for k, v in terms.items() if v}

    @staticmethod
    def cast(x):
        return x if isinstance(x, Poly) else Poly({(0,0,0,0): x})

    def __add__(self, other):
        d = self.terms.copy()
        for k, v in self.cast(other).terms.items():
            d[k] = d.get(k, 0) + v
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        d = {}
        for k, v in self.terms.items():
            for j, w in self.cast(other).terms.items():
                e = tuple(a+b for a,b in zip(k,j))
                d[e] = d.get(e, 0) + v*w
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        require(n >= 0, "polynomial power")
        a = self.cast(1)
        for _ in range(n):
            a *= self
        return a

    def star(self):
        return Poly({tuple(-x for x in k): v for k, v in self.terms.items()})


def identity(a, b, name):
    require(not (a-b).terms, name)


def dot(z, w):
    return (z.star()*w + w.star()*z)*Q(1,2)


def algebra(fault=''):
    variables = [Poly({tuple(int(i==j) for i in range(4)): 1}) for j in range(4)]
    # Here z_1 and z_2 are unit complex exponentials of half angles.
    z1, z2 = variables[:2]
    points = []
    for z in (z1,z2):
        c = Q(1,2)*(z+z.star())
        n = z**3
        p = Q(1,2)*(1+z*z)**2
        r = 2*c*c
        identity(dot(p,p),r*r,"radius")
        identity(dot(n,n),1,"normal length")
        identity(dot(n,Poly.cast(1)),4*c**3-3*c,"horizontal normal")
        identity(dot(p,n),2*c**3,"wall dilation")
        # d p/d theta = i times half the Laurent Euler derivative.
        deriv = Poly({k: v*Q(k[0]+k[1],2) for k,v in p.terms.items()})
        identity(deriv, 2*c*n, "arclength and tangent")
        N = (2*r-1)*p-r
        identity(dot(N,N),2*r**3,"polynomial normal")
        identity(N,4*c**3*n,"outward orientation")
        points.append((p,c*n))
    ((p,hp),(q,hq)) = points
    gap = dot(q-p,q-p) - Q(4,3)*dot(hq-hp,q-p)
    w = z2*z2-z1*z1
    identity(gap,Q(1, 11 if fault=="gap" else 12)*dot(w,w)**2,
             "chord Hessian gap")
    r,a,b,t = variables
    squared = r*r + 2*a*t + t*t
    H = (r + b*t + t*t)**2 - squared
    coeff = b*b+2*r-(2 if fault=="cubic" else 1)
    identity(H,t*cubic(t,2*b,coeff,2*(r*b-a)),"intersection cubic")
    A,B,l,t = variables
    identity(cubic(t,A,B,0)-cubic(l,A,B,0),
             (t-l)*(t*t+(l+A)*t+l*(l+A)+B),"first-root quotient")
    # One moving end in (8), with z = alpha', w = r^(-2), v_theta = k.
    z,w,k = variables[:3]
    radial = -z*k
    cross = -2 if fault != "flux" else 2
    identity(z*(radial**2-w*k*k)+cross*w*k*radial,
             z*(z*z+w)*k*k,"moving endpoint sign")
    # The critical Hardy coefficient from v=sqrt(r)*u.
    beta = Q(-1,2)
    require(beta*(beta-1)+beta == Q(1,4) and 2*beta+1 == 0,
            "radial conjugation")


def triangle(fault=''):
    # All entries are in the exact quadratic field Q[d], d^2=1/2.
    def add(a,b):
        return (a[0]+b[0], a[1]+b[1])

    def mul(a,b):
        return (a[0]*b[0]+Q(1,2)*a[1]*b[1], a[0]*b[1]+a[1]*b[0])

    def neg(a):
        return (-a[0],-a[1])

    d = (0,1)
    r = (1,1)
    x = mul(r,d)
    nx = add(mul((1,2),x),neg(r))
    ny = mul((1,2),x)
    dotprod = mul(d,add(nx,ny))
    cube = mul(r,mul(r,r))
    end = (1,0) if fault == "triangle" else (-1,0)
    require(mul(d,cube)==mul(dotprod,nx) and
            mul(add(d,neg(end)),cube)==mul(dotprod,ny),"triangle reflection")
    require(mul((2,0),add(r,x))==(3,4),"triangle length")


def cap(length, denominator=216, threshold=1258):
    require(length.l > threshold*S and length.u < 1259*S, "flight length threshold")
    # l_triangle = 3 + 2 sqrt(2). Prove (denominator-1)*l_triangle < threshold.
    n = denominator - 1
    margin = threshold - 3*n
    require(n > 0 and margin > 0 and margin**2 > 8*n*n, "claimed scar bound")


def expect_rejection(name, expected, action):
    try:
        action()
    except Rejected as error:
        require(str(error)==expected, "unexpected cause in "+name+": "+str(error))
        print("REJECT", name, "-", error)
        return
    raise Rejected("negative control passed: "+name)


def check_controls(length):
    expect_rejection("wrong Hessian constant","chord Hessian gap",lambda: algebra("gap"))
    expect_rejection("flipped endpoint term","moving endpoint sign",lambda: algebra("flux"))
    expect_rejection("wrong ray coefficient","intersection cubic",lambda: algebra("cubic"))
    expect_rejection("upward triangle","triangle reflection",lambda: triangle("triangle"))
    expect_rejection("wrong initial angle","wrong supplementary ray",lambda: trajectory(2,"angle"))
    expect_rejection("doubled reflection","reflection fails unit speed",lambda: trajectory(2,"normal"))
    expect_rejection("displaced interval","end signs do not certify a crossing",
                     lambda: trajectory(2,"bracket"))
    # For (t-1)(t-2)(t-3), a bracket around 3 has correct endpoint signs.
    def exact(k):
        return I(k*S,k*S)
    coeffs = (exact(-6),exact(11),exact(-6))
    check_bracket(I(7*S//8,9*S//8),*coeffs)
    expect_rejection("skipped earlier root","cannot exclude earlier collision",
                     lambda: check_bracket(I(23*S//8,25*S//8),*coeffs))
    expect_rejection("inflated length","flight length threshold",
                     lambda: cap(length,threshold=1259))
    expect_rejection("overstated exclusion","claimed scar bound",lambda: cap(length,217))


def main():
    print("PC-004737 | Partial Result | exact finite checks")
    algebra()
    triangle()
    print("PASS wall, chord gap, endpoint, ray polynomial and triangle identities")
    length = trajectory()
    cap(length)
    print("PASS dyadic precision", BITS, "bits | initial leg plus", STEPS, "flights")
    print("PASS first collision at every step | all endpoint radii positive")
    print("PASS 1258 < certified length < 1259")
    print("PASS 215*(3+2*sqrt(2)) < 1258 | analytic flux law implies T < 1/216")
    check_controls(length)
    print("PASS all 10 negative controls rejected at their intended checks")
    print("Finite checks complete. The analytic arguments are in proof.md.")


if __name__ == "__main__":
    main()
