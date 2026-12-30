"""PC-14105. Exact identities and outward bounds for the conditional transfer theorem.
Run with Python 3.9+ in isolated mode. No inputs, external packages, or network.
"""
from fractions import Fraction as Q


class Failure(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Failure(label)


# Sparse commutative polynomials over Q. Variables are single letters.
class P(dict):
    def __init__(self, x):
        if isinstance(x, dict):
            super().__init__((k, v) for k, v in x.items() if v)
        elif isinstance(x, str):
            super().__init__({x: Q(1)})
        else:
            super().__init__({"": Q(x)} if x else {})

    def __add__(self, other):
        z = dict(self)
        for k, v in P(other).items():
            z[k] = z.get(k, 0) + v
        return P(z)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        z = {}
        for k, v in self.items():
            for h, w in P(other).items():
                key = ''.join(sorted(k + h))
                z[key] = z.get(key, 0) + v*w
        return P(z)

    __rmul__ = __mul__

    def derivative(self, symbol):
        result = P(0)
        for key, coeff in self.items():
            if symbol in key:
                result += P({key.replace(symbol, "", 1): key.count(symbol)*coeff})
        return result

    def __truediv__(self, n):
        return self * Q(1, n)


def zero(poly, label):
    check(not P(poly), label)


def identities(fault=""):
    s, g, e, y, u, f, b, t, R, V, d, h, H = map(P, "sgeyufbtRVdhH")
    # y = Psi in the first-order equations, f = raw matter fluctuation.
    o = 2*s*s - 1
    sx = 1 - s*s
    q = e*g
    gx = (4 if fault != "redshift" else 3)*s*g/3
    df = t
    db = (-o if fault != "shift" else -1)*t
    dy = (-s if fault != "metric" else s)*t/3
    zero(dy + s*df/3, "curvature gauge variation")
    zero(o*df + db, "matter gauge variation")
    zero(o*dy - s*db/3, "potential gauge variation")
    zero(o*(y + s*f/3) - (o*y - s*b/3) - s*(o*f+b)/3,
         "cancellation in the physical curvature")
    zero(s*s - sx - o, "Raychaudhuri identity")

    yx = -s*y/3 + (o if fault != "momentum" else 1)*u/3
    ux = (1 - (3 if fault != "laplacian" else 2)*q)*y - s*u
    zero(-o*q*y - s*yx - sx*y/3 - o*ux/3, "energy constraint")
    zero(yx + sx*u/3 + s*ux/3 + s*q*y, "curvature evolution")
    uxx = -3*e*gx*y + (1-3*q)*yx - sx*u - s*ux
    zero(uxx + o*q*u - 4*yx, "matter equation")
    zero(yx.derivative("y") + ux.derivative("u") + 4*s/3, "weighted Wronskian")
    # General regularization A=d+h*s^2. Verify the singular equation
    # after multiplication by s^2, without sampling s.
    c = h + (7 if fault != "pump" else 6)*d/3
    rx = e*(s*s*V + d*s*g*R)
    vx = -c*g*R - e*(d*d*g*g*R + d*s*g*V)
    zero(s*s*vx + d*(s*gx*R + s*g*rx - sx*g*R) + (d+h*s*s)*g*R,
         "regularized pump equation")
    zero(rx.derivative("R") + vx.derivative("V"), "regular flow trace")
    rr = y + s*u/3
    vv = g*u/3
    zero(e*(s*s*vv - s*g*rr) + s*q*y, "physical R in regular chart")
    zero((gx*u+g*ux)/3 - (g*rr/3 - e*(g*g*rr-s*g*vv)),
         "physical V in regular chart")
    # Reflection of a regular solution, and the shear conversion at s=0.
    zero(e*(d*(-s)*g*R+s*s*(-V))+rx, "odd curvature derivative")
    zero(-c*g*R-e*(d*d*g*g*R+d*(-s)*g*(-V))-vx, "even V derivative")
    ob = o.get("",0) if fault != "reflection" else 1
    zero(ob*V + V, "bounce reflection")
    # GR: H=exp(-4 tau/3), H'=-4H/3. Check nested integral primitive.
    tau = P("T")
    F = 3*tau/4 - Q(9,16)*(1-H)
    def gr_derivative(poly):
        return poly.derivative("T") - 4*H*poly.derivative("H")/3
    zero(gr_derivative(F) - Q(3,4)*(1-H), "GR first primitive")
    zero(gr_derivative(gr_derivative(F)) - H, "GR second primitive")
    # Reflection sum of incomplete integrals for even g.
    z, j, a = map(P, "zja")
    zero((V-c*R*z)+(V-c*R*(2*j-z))-2*(V-c*R*j), "reflection")
    # Derivative of 4 J/3 - W/r multiplied by r^2 (s stands for r).
    zero(4*g*s*s/3 - gx*s + g*sx - g*(1-s*s), "gradient zero monotonicity")
    # Threshold polynomial after multiplying by r*Omega.
    zero((a-s)*(1-o) - s*o - (2*a*(1-s*s)-s), "threshold factor")


class I:
    """Closed rational intervals. No binary floating point."""
    def __init__(self, lo, hi=None):
        self.l = Q(lo)
        self.h = Q(lo if hi is None else hi)
        check(self.l <= self.h, "ordered interval")

    def __add__(self, other):
        b = iv(other)
        return I(self.l + b.l, self.h + b.h)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.h, -self.l)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        b = iv(other)
        p = [x*y for x in (self.l, self.h) for y in (b.l, b.h)]
        return I(min(p), max(p))

    __rmul__ = __mul__

    def inv(self):
        check(self.l*self.h > 0, "nonzero divisor")
        return I(1/self.h, 1/self.l)

    def __truediv__(self, other):
        return self * iv(other).inv()

    def __rtruediv__(self, other):
        return other * self.inv()

    def mag(self):
        return max(abs(self.l), abs(self.h))

    def widen(self, radius):
        check(radius >= 0, "nonnegative error")
        return I(self.l-radius, self.h+radius)

    def inside(self, lo, hi, tag):
        check(Q(lo) < self.l and self.h < Q(hi), tag)


def iv(x):
    return x if isinstance(x, I) else I(x)


UNIT = 1 << 100


def dyadic(a):
    return I(Q((a.l*UNIT)//1, UNIT), Q(-((-a.h*UNIT)//1), UNIT))


def expq(x):
    x = Q(x)
    if x < 0:
        return expq(-x).inv()
    check(x <= 12, "exponential range")
    term = total = Q(1)
    for n in range(1, 81):
        term = term*x/n
        total += term
    tail = term*x/81/(1-x/82)
    return dyadic(I(total, total+tail))


def cosh_power(ex):
    # enclose (cosh x)^(4/3) from an enclosure of exp(x)
    t = (ex+1/ex)/2
    def floor_scaled(a):
        m = ((a**4)*(UNIT**3))//1
        lo, hi = 0, 1 << ((m.bit_length()+2)//3)
        while hi-lo > 1:
            mid = (lo+hi)//2
            if mid**3 <= m:
                lo = mid
            else:
                hi = mid
        check(lo**3 <= m < (lo+1)**3, "cube root")
        return lo
    return I(Q(floor_scaled(t.l), UNIT), Q(floor_scaled(t.h)+1, UNIT))


def integrals(L):
    # Simpson for j = integral_0^L cosh(x)^(4/3) dx / cosh(L)^(4/3)
    N = 256
    step = expq(L/N)
    ex, total = I(1), I(0)
    for k in range(N+1):
        weight = 1 if k in (0, N) else 4 if k % 2 else 2
        total += weight*cosh_power(ex)
        ex = dyadic(ex*step)
    eL = expq(L)
    r = (eL*eL-1)/(eL*eL+1)
    W = cosh_power(eL)
    derivative = Q(1)
    for m in range(4):
        derivative *= Q(4,3)+2*m
    err = L*(L/N)**4*derivative/180
    j = dyadic((total*L/(3*N)/W).widen(err))
    check(0 < j.l <= j.h < r.l < 1 and j.h-j.l < Q(1,1000000),
          "normalized integral width and range")
    return dyadic(r), j, dyadic(expq(-8*L/3))


E = Q(1, 10**6)   # covers the full open-closed band 0 < epsilon <= E


def remainder(L, vi, c, initial, fault=""):
    # Invert the 2-by-2 majorant from the proof. Uses complex l1 bounds.
    v = vi + 2*abs(c)*initial
    a = 1-2*E
    b = 2*L*E
    h = 2*(abs(c)+E)
    det = a*a-b*h
    check(a > 0 and det > 0, "majorant inverse positivity")
    m, n = E*(2*initial+2*L*v), 2*E*(initial+v)
    X, Y = (a*m+b*n)/det, (h*m+a*n)/det
    if fault == "radius":
        Y /= 2
    check(X >= E*(2*(initial+X)+2*L*(v+Y)) and
          Y >= 2*abs(c)*X+2*E*(initial+X+v+Y), "majorant supersolution")
    return 2*X+2*L*Y


def solve(L, data, pure=False, fault="", resting=False):
    r, j, decay = data
    o = 2*r*r-1
    check(o.l > 0, "positive entrance deformation")
    duration = 2*(L-r)
    # Initial R and complex S on the uniform field section.
    R, Sr, Si = (0, Q(1), Q(0)) if pure else (1, Q(-3,4), Q(1,4))
    if resting:
        R, Sr, Si = 1, Q(0), Q(0)
    out = {}
    for name in ("G", "P", "B", "D", "F"):
        # G=GR matched shear, P=GR matched p, B=pump only,
        # D=deformed evolution with classical extraction, F=correct extraction.
        factor = 1/o if name == "F" and fault != "projector" else I(1)
        if name in ("G","P"):
            c = Q(1)
            base = I(1) if name == "G" else 1/r
            M = I(2*L)
            J = Q(3,2)*L-Q(9,16)*(1-decay)
        else:
            c = Q(7,3) if name == "B" else Q(-1,3)
            base = 2/r if name == "B" else I(0)
            if fault == "initial" and name == "B":
                base = 1/r
            M = duration
            J = M*j
        vr, vi = base*R+factor*Sr/3, factor*Si/3
        cr, ci = M*vr-c*J*R, M*vi
        radius = remainder(L, vr.mag()+vi.mag(), c, R, fault)
        out[name] = cr.widen(radius), ci.widen(radius)
    return out


def amp(out, a, b):
    return out[a][0]-out[b][0]


def power(out, a, b):
    # Real initial R=1. Return change of squared modulus divided by 2 epsilon.
    def value(label):
        x, y = out[label]
        return x+I(0,E)*(x*x+y*y)/2
    return value(a)-value(b)


def certify(inputs, fault=""):
    for L, bands in [
        (Q(19,20), [("-1.007","-1.006"), ("-0.825","-0.824"),
                    ("-0.372","-0.370"), ("-0.157","-0.155"),
                    ("1.21","1.23"),("6.4","6.5")]),
        (Q(3), [("-0.021","-0.019"), ("-0.711","-0.707"),
                ("0.138","0.141"), ("-0.682","-0.677"),
                ("0.026","0.031"),("0.027","0.032")])]:
        out = solve(L, inputs[L], False, fault)
        for fn in (amp, power):
            projection = fn(out,"F","D")
            pump = fn(out,"B","P")
            gradient = fn(out,"D","B")
            raw = fn(out,"B","G")
            for a, pair, tag in zip([projection,pump,gradient,raw,projection/pump,projection/raw],
                                     bands, ["projection","pump","gradient","matched shear",
                                             "canonical ratio","shear ratio"]):
                a.inside(*pair, tag+" band")
    for L, lo, hi in [(Q(1),"1.64","1.65"),(Q(2),"0.176","0.178")]:
        out = solve(L, inputs[L], True, fault)
        for ref in ("P","G"):
            ratio = -amp(out,"F","D") / amp(out,"B",ref)
            ratio.inside(lo,hi,"pure shear amplitude ratio")
    # The mirror identity implies output T=1 for this input, so z_T=0.
    out = solve(Q(4), inputs[4], fault=fault, resting=True)
    out["T"] = I(0), I(0)
    for fn in (amp, power):
        reflection = fn(out, "F", "T")
        reflection.inside("1.511","1.512","reflection error")
        for ref in ("P","G"):
            (-reflection/fn(out,"B",ref)).inside("1.32","1.35","reflection ratio")
    for L, sign in [(Q("1.088"),-1), (Q("1.089"),1)]:
        z = expq(2*L)
        check((sign*((z-1/z)/2-4*L)).l > 0, "shear threshold")
    for L, sign in [(Q("1.86"),-1), (Q("1.87"),1)]:
        r,j,_ = inputs[L]
        check((sign*(4*j/3-1/r)).l > 0, "gradient zero")
        out = solve(L, inputs[L])
        check((sign*amp(out,"D","B")).l > 0, "finite gradient signs")


def main():
    identities()
    print("PASS exact polynomial identities: gauge, constraints, matter, regular flow, transfer")
    inputs = {x: integrals(x) for x in map(Q, ("0.95","1","1.86","1.87","2","3","4"))}
    certify(inputs)
    print("PASS exp and cube-root bounds, 256-panel Simpson enclosures, ODE majorants")
    print("PASS leading shear threshold in (1.088,1.089), gradient zero in (1.86,1.87)")
    print("PASS finite gradient signs at 1.86 and 1.87")
    print("Certified band: 0 < epsilon <= 1/1000000")
    print("Pure shear |projection/pump|: L=1 (1.64,1.65), L=2 (0.176,0.178)")
    print("Complex mode: real amplitude / epsilon and power / (2 epsilon) differences")
    print("L=0.95: F-D (-1.007,-1.006), B-P (-0.825,-0.824), D-B (-0.372,-0.370)")
    print("        B-G (-0.157,-0.155), ratios to B-P (1.21,1.23), B-G (6.4,6.5)")
    print("L=3:    F-D (-0.021,-0.019), B-P (-0.711,-0.707), D-B (0.138,0.141)")
    print("        B-G (-0.682,-0.677), ratios to B-P (0.026,0.031), B-G (0.027,0.032)")
    print("Bounce reconstruction at L=4: F-T (1.511,1.512), both absolute ratios (1.32,1.35)")
    controls = [
        ("shift","matter gauge variation"), ("metric","curvature gauge variation"),
        ("momentum","energy constraint"), ("laplacian","energy constraint"),
        ("redshift","matter equation"), ("pump","regularized pump equation"),
        ("projector","projection band"), ("initial","pump band"),
        ("reflection","bounce reflection"), ("radius","majorant supersolution")]
    for key, reason in controls:
        try:
            identities(key)
            certify(inputs,key)
        except Failure as exc:
            check(str(exc) == reason, "unexpected failure for "+key+" at "+str(exc))
            print("REJECT",key,"mutation at",reason)
        else:
            raise Failure("undetected mutation: "+key)
    print("PASS 10/10 negative controls. Conditional effective model only.")


if __name__ == "__main__":
    main()
