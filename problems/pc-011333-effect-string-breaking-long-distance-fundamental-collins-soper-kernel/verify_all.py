"""Exact algebra and outward interval certificates for proof.md. Python 3 only."""
from fractions import Fraction as F
from math import factorial


class Rejected(Exception):
    pass


def need(condition, label):
    if not condition:
        raise Rejected(label)


class Poly:
    """Sparse polynomials over Q, monomials represented by sorted tuples."""

    def __init__(self, terms):
        self.a = {key: val for key, val in terms.items() if val}

    def __add__(self, b):
        out = self.a.copy()
        for k, y in poly(b).a.items():
            out[k] = out.get(k, 0) + y
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -x for k, x in self.a.items()})

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return (-self) + b

    def __mul__(self, b):
        out = {}
        for k, x in self.a.items():
            for l, y in poly(b).a.items():
                key = tuple(sorted(k + l))
                out[key] = out.get(key, 0) + x*y
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        out = poly(1)
        for _ in range(n):
            out = out*self
        return out

    def diff(self, name):
        out = {}
        for k, val in self.a.items():
            if name in k:
                i = k.index(name)
                out[k[:i] + k[i+1:]] = val*k.count(name)
        return Poly(out)


def poly(x):
    return x if isinstance(x, Poly) else Poly({(): F(x)})


def symbols(names):
    return [Poly({(n,): F(1)}) for n in names.split()]


def algebra(mutation=None):
    count = 0

    def eq(a, b, label):
        nonlocal count
        need(not (poly(a)-b).a, label)
        count += 1

    v, z, g, p, X, E, S, C, e, N = symbols("v z g p X E S C e N")
    # p = g'. Numerator of 1-|grad t|^2 before the cap.
    t2 = (v*z)**2 + g**2
    eq(t2-(v**2*z)**2-(g*p)**2,
       (1-v**2)*(v*z)**2 + g**2*(1-p**2), "graph gradient")
    # X=dx, E=d eta. Subtract e^2 dz^2, so v dz = p S X + g C E.
    time = p*C*X + (-1 if mutation == "metric" else 1)*g*S*E
    eq(X**2 + (p*S*X+g*C*E)**2 - time**2,
       (1-p**2)*X**2 + g**2*E**2 + (C**2-S**2-1)*(g**2*E**2-p**2*X**2),
       "pullback metric")
    U, V = symbols("U V")
    eq((1-p**2+e**2*U**2)*(g**2+e**2*V**2)-(e**2*U*V)**2,
       (1-p**2)*g**2+e**2*((1-p**2)*V**2+g**2*U**2), "area minor")

    # Cauchy remainders for bulk and boundary, before imposing unit norms.
    c, n, q, f, x, y, j, l = symbols("c n q f x y j l")
    eq((c*c+n*n+q*q)*(f*f+x*x+y*y)-(c*f+n*x+q*y)**2,
       (c*x-n*f)**2+(c*y-q*f)**2+(n*y-q*x)**2, "bulk support")
    eq((l*l+j*j)*(f*f+x*x)-(l*f+j*x)**2, (l*x-j*f)**2, "line support")

    # g''=-g/N^2. Multiply the derivative of N*g'/g by N*g^2.
    # The zero constraint on either arc is g^2+N^2*p^2-N^2=0.
    residual = g*g+N*N*p*p-N*N
    eq(-g*g-N*N*p*p, -N*N-residual, "stream derivative")
    sign = -1 if mutation == "flux" else 1
    # div of (N*g'/g, sign*N*z/g^2) multiplied by N*g^2.
    eq(-g*g-N*N*p*p+sign*N*N, -residual, "stream divergence")
    eq(g**4+(N*p*g)**2+(N*z)**2, N*N*(g*g+z*z)+g*g*residual,
       "unclamped norm")
    # y=z/g, q=sqrt(1+y^2), f=asinh(y). Apply q*d/dy.
    primitive = f+y*q-(2 if mutation == "primitive" else 1)*v*y*y
    differentiated = primitive.diff("f")+q*primitive.diff("y")+y*primitive.diff("q")
    eq(differentiated, 2*q*(q-v*y) + 1+y*y-q*q, "dual primitive")
    # Squared clamped support identity after multiplying by e^2 and
    # substituting w=v/e. Both unsquared sides are positive.
    eq(e*e+v*v-(e*e+v*v)**2, (e*e+v*v)*(1-e*e-v*v), "flat normalization")

    # J_l and J_i differentials. S=sin angle, C=cos angle here.
    # Parameterize each circular arc by scale N and angle a.
    a, D, h, R, r, P, B, M, lam = symbols("a D h R r P B M lam")
    circle = S*S+C*C-1

    def da(expr):
        return expr.diff("a")+C*expr.diff("S")-S*expr.diff("C")

    # outer: r=N*a, h=N*S, B_l=N*C. inner: D=N*a, h=N*C, B_i=N*S.
    twice_left = N*N*(a-S*C)
    twice_inner = N*N*(a+S*C)
    eq(da(twice_left), N*N*(2*S*S-circle), "outer integral")
    eq(da(twice_inner), N*N*(2*C*C-circle), "inner integral")
    # d(2 J_l) = 2 N dr - 2 B_l dh, d(2 J_i) = 2 N dD + 2 B_i dh.
    for label, expr, height, force in [
        ("outer", twice_left, N*S, -N*C), ("inner", twice_inner, N*C, N*S)
    ]:
        eq(expr.diff("N"), 2*N*a+2*force*height.diff("N"), label+" scale")
        eq(da(expr), 2*N*N+2*force*da(height)+N*N*circle, label+" angle")

    k = 1-lam
    Bl = k*B+lam*M
    lower = R*r-h*Bl+k*(P*D+h*B)+2*lam*M*h
    eq(lower, R*r+k*P*D+lam*M*h, "value match")
    eq(-Bl+k*B+lam*M, 0, "first variation")
    # Across the collar, multiply the stream jump by h.
    eq(z*Bl-k*z*B, (2 if mutation == "mass" else 1)*lam*M*z, "line mass")
    w, u, F0, t = symbols("w u F0 t")
    # F0 is the initial stream on the left at r. At Z1 jump=lam*w*D.
    collar = u*F0-(1-u)*w*D
    core = u*(F0+lam*w*D)-(1-u)*k*w*D
    eq(core - (0 if mutation == "ramp" else 1)*lam*w*D,
       collar, "closure continuity")
    # u=t^3, s=H-D*t^2, z=Z2-wD*t^3. Check the jump current and taper.
    s = r+D-D*t*t
    zz = z-w*D*t**3
    eq(3*w*t*s.diff("t"), 2*zz.diff("t"), "tip velocity")
    moving_jump = lam*w*(r+D-s)
    eq(moving_jump.diff("t"), -lam*w*s.diff("t"), "tip transfer")
    exponent = F(1) if mutation == "taper" else F(2, 3)
    # 1/j, s'^2 and j*s'^2 must be integrable at the tip.
    need(min(-exponent, 2*exponent-2, 3*exponent-2) > -1, "tip integrability")
    # In (21), y*(sqrt(1+y^2)-y) <= 1/2 by rationalization.
    # The second term is <= 9/2 from y<=3w and 1-v<=1/(2w^2).
    # Include the integral of -log(x/d), which contributes 1.
    allowance = 5 if mutation == "cutoff" else 6
    need(F(1, 2)+F(3**2, 2)+1 <= allowance, "cutoff allowance")
    return count


# Endpoints are integers in units of 2^-180. Each operation rounds outwards.
UNIT = 1 << 180


def ceil_div(a, b):
    return -((-a)//b)


class Box:
    def __init__(self, lo, hi):
        need(lo <= hi, "nonempty interval")
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, other):
        b = box(other)
        return Box(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        b = box(other)
        products = [x*y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return Box(min(products)//UNIT, ceil_div(max(products), UNIT))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = box(other)
        need(b.lo > 0, "positive divisor")
        return self * Box(UNIT**2//b.hi, ceil_div(UNIT**2, b.lo))

    def __rtruediv__(self, other):
        return box(other)/self

    def __lt__(self, other):
        return self.hi < box(other).lo

    def __gt__(self, other):
        return box(other) < self

    def show(self):
        digits = 10
        scale = 10**digits
        need(self.lo >= 0 and (self.hi-self.lo)*10**16 < UNIT, "report precision")
        a = self.lo*scale//UNIT
        b = ceil_div(self.hi*scale, UNIT)
        def decimal(n):
            return str(n//scale)+"."+str(n % scale).zfill(digits)
        return "["+decimal(a)+", "+decimal(b)+"]"


def box(x):
    if isinstance(x, Box):
        return x
    need(isinstance(x, (int, F)), "exact input")
    y = F(x)*UNIT
    return Box(y.numerator//y.denominator, ceil_div(y.numerator, y.denominator))


def overlap(a, b, label):
    d = box(a)-b
    need(d.lo <= 0 <= d.hi and (d.hi-d.lo)*10**15 < UNIT, label)


def trig(x, parity):
    # Taylor through degree 50 (cos) or 51 (sin), Lagrange remainder.
    x = box(x)
    need(0 <= x.lo and x.hi <= 2*UNIT, "Taylor domain")
    degree = 50+parity
    a = x if parity else box(1)
    total, step = a, -x*x
    for i in range(parity+2, degree+1, 2):
        a = a*step/(i*(i-1))
        total = total+a
    error = ceil_div(UNIT*(1 << (degree+1)), factorial(degree+1))
    return total+Box(-error, error)


def sin(x):
    return trig(x, 1)


def cos(x):
    return trig(x, 0)


def root(fn, low, high, steps):
    # A continuous function with a unique crossing from minus to plus.
    a, b = box(low).lo, box(high).hi
    need(fn(Box(a, a)) < 0 and fn(Box(b, b)) > 0, "initial signs")
    for _ in range(steps):
        m = (a+b)//2
        val = fn(Box(m, m))
        if val.hi < 0:
            a = m
        elif val.lo > 0:
            b = m
        else:
            raise Rejected("ambiguous midpoint")
    need(fn(Box(a, a)) < 0 and fn(Box(b, b)) > 0, "certified root bracket")
    return Box(a, b)


def certificate(mutation=None):
    halfpi = root(lambda t: -cos(t), 1, 2, 132)
    pi = 2*halfpi
    need(3 < pi < 4 and 1+halfpi < 3, "cutoff constants")
    r, M = box(F(1, 4)), box(1)
    alpha = root(lambda t: M*t-r*cos(t), 0, 1, 112)
    Rs = r/alpha
    hs = Rs*sin(alpha)
    Cs = Rs*r+M*hs
    overlap(Rs*cos(alpha), M, "screened junction")
    need(box(F(50509, 100000)) < Cs < box(F(50511, 100000)), "plateau window")

    def shape(t):
        return (1/cos(t)+sin(t)/t)/(1 if mutation == "threshold" else 2)

    def d0(t):
        return r*t/(halfpi-t)

    def ds(t):
        return hs*t/cos(t)

    angles = [root(lambda t: d(t)*shape(t)-M, F(1, 2), F(3, 2), 92)
              for d in (d0, ds)]
    D0, Ds = d0(angles[0]), ds(angles[1])
    D = box(F(16, 25))
    need(0 < D0 < D < Ds < M, "threshold order at test separation")
    b0, bs, bstat = 2*(r+D0), 2*(r+Ds), 2*(r+M)
    need(box(F(1775, 1000)) < b0 < box(F(1776, 1000)), "unaltered endpoint")
    need(box(F(1784, 1000)) < bs < box(F(1785, 1000)), "plateau endpoint")
    delta = root(lambda t: D*shape(t)-M, F(1, 2), F(3, 2), 92)
    P = D/delta
    h = P*cos(delta)
    H = r+D
    R0 = H/halfpi
    need(R0*sin(r/R0) < h < hs, "interior height")
    al = root(lambda t: h-r*sin(t)/t, F(1, 8), F(3, 2), 70)
    R = r/al
    Bl, Bi = R*cos(al), P*sin(delta)
    need(R0 < R < Rs and 0 < Bi < Bl < M, "interior junction")
    lam = (Bl-Bi)/(M-Bi)
    need(0 < lam < 1, "convex combination")
    overlap(R*sin(al), h, "joined profile")
    overlap((P*D+h*Bi)/2, M*h, "inner area equals mass")
    overlap((1-lam)*Bi+lam*M, Bl, "matched flux")
    if mutation == "coefficient":
        Cs_candidate = R*r-h*Bl+M*h
    else:
        Cs_candidate = R*r-h*Bl+2*M*h
    overlap(Cs_candidate, R*r+(1-lam)*P*D+lam*M*h, "interior coefficient")
    C0 = (2*H)*(2*H)/(2*pi)
    overlap(C0, R0*H, "intact normalization")
    need(Cs_candidate < C0 and Cs_candidate < Cs, "strict improvement")
    need(b0*b0 < 2*pi*Cs < bs*bs, "crossing inside transition")
    return [("pi", pi), ("R_s", Rs), ("h_s", hs), ("C_s", Cs),
            ("b_0", b0), ("b_s", bs), ("b_static", bstat),
            ("lambda", lam), ("C_0", C0), ("C_star", Cs_candidate)]


def main():
    print("PC-11333 | effective string | exact algebra and interval certificates")
    print("PASS", algebra(), "polynomial identities, taper integrability and cutoff constants")
    values = certificate()
    print("PASS 180-bit outward intervals, Taylor remainders and root signs")
    print("r = 1/4, M = 1, interior test b = 89/50")
    for name, value in values:
        print(name, value.show())
    controls = [
        (algebra, "metric", "pullback metric"),
        (algebra, "flux", "stream divergence"),
        (algebra, "primitive", "dual primitive"),
        (algebra, "mass", "line mass"),
        (algebra, "ramp", "closure continuity"),
        (algebra, "taper", "tip integrability"),
        (algebra, "cutoff", "cutoff allowance"),
        (certificate, "threshold", "threshold order at test separation"),
        (certificate, "coefficient", "interior coefficient"),
    ]
    for test, mutation, expected in controls:
        try:
            test(mutation)
        except Rejected as exc:
            need(str(exc) == expected, "unexpected rejection for "+mutation+": "+str(exc))
            print("REJECT", mutation, "|", exc)
        else:
            raise Rejected("mutation survived: "+mutation)
    print("PASS", len(controls), "of", len(controls), "negative controls rejected")
    print("Scope: finite checks only. No gauge-theory matching or lattice simulation.")


if __name__ == "__main__":
    main()
