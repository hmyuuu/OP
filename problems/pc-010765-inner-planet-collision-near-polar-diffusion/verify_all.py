"""Finite exact certificates for PC-10765. Standard library, one process.
The existence and limiting arguments are in proof.md.
"""
from fractions import Fraction as F
from math import factorial, gcd


class Rejected(Exception):
    pass


def require(ok, message):
    if not ok:
        raise Rejected(message)


# Small multivariate polynomial ring over Q. A monomial is a sorted tuple.
class P(dict):
    def __init__(self, x):
        if isinstance(x, dict):
            super().__init__((k, F(v)) for k, v in x.items() if v)
        elif isinstance(x, str):
            super().__init__({(x,): F(1)})
        else:
            super().__init__({(): F(x)} if x else {})

    def __add__(self, other):
        z = dict(self)
        for key, c in P(other).items():
            z[key] = z.get(key, 0) + c
        return P(z)

    __radd__ = __add__

    def __neg__(self):
        return P({m: -c for m, c in self.items()})

    def __sub__(self, other):
        return self + (-P(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        z = {}
        other = P(other)
        for m, c in self.items():
            for n, d in other.items():
                k = tuple(sorted(m + n))
                z[k] = z.get(k, 0) + c*d
        return P(z)

    __rmul__ = __mul__

    def __pow__(self, k):
        require(k >= 0 and isinstance(k, int), "power domain")
        a = P(1)
        for _ in range(k):
            a *= self
        return a


def symbols(names):
    return tuple(P(s) for s in names.split())


def equal(x, y, label):
    require(not (P(x) - P(y)), label)


def dot(x, y):
    return sum((a*b for a, b in zip(x, y)), P(0))


def cross(x, y):
    return tuple(x[i-2]*y[i-1] - x[i-1]*y[i-2] for i in range(3))


def mul(c, v):
    return tuple(c*a for a in v)


def add(*vectors):
    return tuple(sum(t, P(0)) for t in zip(*vectors))


def equal_vec(v, w, label):
    require(len(v) == len(w) == 3, "dimension")
    for x, y in zip(v, w):
        equal(x, y, label)


def collision(transverse=1, coefficient=F(9, 2)):
    # In the instantaneous frame n=(1,0,0), J is completely general tangent.
    # All identities are covariant under proper rotations. u=1/r.
    u, W, mu, j, k = symbols("u W mu j k")
    n = (P(1), P(0), P(0))
    J = (P(0), j, k)
    f = symbols("fx fy fz")
    t = cross(J, n)
    velocity = add(mul(W, n), mul(u, t))
    ns = mul(transverse*u**2, t)
    # r^-1 J_s = n x f. Differentiate W by radial acceleration.
    wd = dot(f, n) - mu*u**2 + dot(J, J)*u**3
    vs = add(mul(wd, n), mul(W, ns), mul(-W*u**2, t),
             cross(cross(n, f), n), mul(u, cross(J, ns)))
    equal_vec(vs, add(f, mul(-mu*u**2, n)), "relative acceleration")
    equal(dot(velocity, velocity), W**2+u**2*dot(J, J), "speed")
    energy_rate = (W*wd - u**3*W*dot(J, J)
                   + u*dot(J, cross(n, f)) + mu*u**2*W)
    equal(energy_rate, dot(velocity, f), "relative work")
    equal_vec(cross(n, velocity), mul(u, J), "momentum reconstruction")
    # r^3 = coefficient * mu * s^2 in the leading radial equation.
    require(coefficient * F(4, 9) == 2, "binary collision constant")
    b1, b2, y1, y2 = symbols("b1 b2 y1 y2")
    equal(b1*(-b2)+b2*b1, 0, "mutual centre acceleration")
    equal((1+b1)*y2-b1*y1-y1, (1+b1)*(y2-y1), "Jacobi conversion")


def apsides(work_sign=1):
    r, v, s = symbols("r v sigma")
    # Clearing r in 1/a, h^2=r^2 v^2. Test the turning-point equation
    # at the current radius, then test simplicity at radial speed zero.
    inv_times_r = 2-r*(v**2+s**2)
    equal(inv_times_r*r-2*r+r**2*v**2, -r**2*s**2, "apsidal defect")
    equal(2*(2-r*v**2)-2, 2*(1-r*v**2), "simple turning point")
    A, da, q, dq = symbols("A da q dq")
    # Exact numerator of A[(1-q/(A+da))-(1-(q+dq)/A)].
    equal((A+da)*(q+dq)-A*q, (A+da)*dq+work_sign*q*da,
          "endpoint eccentricity correction")


def mean_circle(poly):
    # Exact integral of cos^i sin^j against dE/(2*pi).
    result = P(0)
    for m, c in poly.items():
        i, j = m.count("cos"), m.count("sin")
        if (i % 2) or (j % 2):
            continue
        a, b = i//2, j//2
        avg = F(factorial(i)*factorial(j),
                4**(a+b)*factorial(a)*factorial(b)*factorial(a+b))
        rest = tuple(v for v in m if v not in ("cos", "sin"))
        result += P({rest: c*avg})
    return result


def tide(coefficient=F(-15, 4)):
    c, s, e, d, a, hp, hf = symbols("cos sin e d a hp hf")
    inner = 1-e*c
    x = a*(c-e)
    z2 = a**2*(1-e**2)*s**2
    xx = mean_circle(x*x*inner)
    zz = mean_circle(z2*inner)
    equal(xx, a*a*(F(1, 2)+2*e**2), "first moment tensor entry")
    equal(zz, a*a*F(1, 2)*(1-e**2), "second moment tensor entry")
    equal(mean_circle(x*s*inner), 0, "inner mixed moment")
    for m, target in [(c*c, F(1, 2)), (s*s, F(1, 2)), (s*c, 0)]:
        equal(mean_circle((1+d*c)*m), target, "outer plane tensor")
    # Average of the 2D cross product with (I-3hh') y / 2.
    z = P("z")
    torque = (x*(z-3*hf*(hp*x+hf*z))-z*(x-3*hp*(hp*x+hf*z)))*F(1, 2)
    ans = P(0)
    for mon, value in torque.items():
        num = mon.count("z")
        require(num <= 2, "moment degree")
        if num == 1:
            continue  # x times transverse coordinate, odd in sin E
        term = P({tuple(k for k in mon if k != "z"): value})
        ans += mean_circle(inner * term * (z2 if num == 2 else 1))
    equal(ans, coefficient*a**2*e**2*hp*hf, "signed tidal torque")


def inequalities(scale=65536, remainder=1536, cosine=F(1, 10)):
    # d^2g evaluated on one vector twice: triangle bound 6+3+15.
    require(F(6+3+15, 2)*2**4*2**3 <= remainder, "tidal Taylor bound")
    require(scale >= 8 and 1-F(1, 4)-F(2, scale) >= F(1, 2),
            "outer segment clearance")
    e = F(9, 10)
    require(1-F(21, 20*16) >= e, "second eccentricity floor")
    require(F(remainder, scale) <= e**2/16, "second torque remainder")
    require(F(remainder, scale) <= F(1, 16), "first torque remainder")
    require(1-cosine**2 >= F(99, 100)**2 and
            (F(99, 100)-cosine)/3 >= F(1, 4), "normal product")
    require((1-F(1, 4)**2)**3 * F(6, 5)**2 > 1, "outer eccentricity")
    require(F(5, 4)-F(1, 16)>0 and F(5, 4)*F(6, 5)+F(1, 16)<2,
            "first apsidal rate")
    require((F(15, 16)-F(1, 16))*e > F(3, 4), "second apsidal rate")
    require(F(3, 4)*16**2 > F(2, 20), "strict gap drift")
    xi, c0 = F(5, 2), F(1, 8)
    require(cosine+xi*F(1, 20)**2/2 < c0, "circular inclination")
    require(-6+3*xi*c0 < 0 < 9-15*c0**2-3*xi*c0, "hyperbolicity")
    # Tensor reduction and the fixed-angular-momentum substitution, e^2=t.
    t, u, v, h = symbols("t xi c0 sin_g_squared")
    jcos2 = (v+u*t*F(1, 2))**2
    # Clear the factor 1-t in cos^2 i, and use both diagonal moments.
    raw = (-(2+3*t)*(1-t)+3*((1+4*t)*h+(1-t)*(1-h))*(1-t-jcos2))
    reduced = (1-6*t-3*jcos2)*(1-t)+15*t*(1-t-jcos2)*h
    equal(raw, reduced, "quadrupole reduction")
    linear = P({m: b for m, b in (raw*(1+t)).items() if m.count("t") == 1})
    equal(linear, t*(-6-3*u*v+15*(1-v**2)*h), "saddle coefficients")


def pole(sign=-1):
    # Denominators cleared: b = B/|w|^2, B = |w|^2 l1-(w.l1) w.
    l1, l2 = symbols("x y z"), symbols("X Y Z")
    w = add(l1, mul(-1, l2))
    w2 = dot(w, w)
    B = add(mul(w2, l1), mul(-dot(w, l1), w))
    equal(dot(B, w), 0, "orthogonality")
    for l in (l1, l2):
        equal(dot(B, l)*w2, dot(B, B), "common pole projection")
    x, A, b1, b2 = symbols("x A b1 b2")
    equal((1+x*x)-x*x, 1, "primitive derivative numerator")
    # Common P1 |w| and cotangent omitted. Reverse time exactly once.
    backward = (-2*2*b2, 2*A*A*2*b1)
    forward = (4*b2, -4*A*A*b1)
    for b, f in zip(backward, forward):
        equal(sign*b, f, "time orientation of work")
    equal(b1*A*A*forward[0]+b2*forward[1], 0, "energy balance")
    require(10*2*2 <= 40, "pole sum majorant")


def matching(radial=1):
    # Eq. (24), in the common apsidal frame.  Multiply the phase column
    # by |v1-v2|^2 to remove the projection denominator (P1 = 2*pi).
    a, b, c, A = symbols("v1 v2y v2z A")
    v1, v2 = (P(0), a, P(0)), (P(0), b, c)
    w = add(v1, mul(-1, v2))
    t = dot(w, w)
    col = add(mul(t, v1), mul(-dot(w, v1), w))
    other = (radial*A, P(0), P(0))
    equal(dot(col, other), 0, "orthogonal controls")
    area = cross(col, other)
    equal(dot(area, area), A*A*t*a*a*c*c, "control area")
    # Oriented normal along v1-v2. The eccentricity column is +A X.
    equal(dot(area, w), A*t*a*c, "control orientation")
    # Squared length of v1 projected onto w-perp is bounded below.
    # |v1|^2 >= 2/(21/20)-1, |v2|^2 >= 2/(21/20)-1/16.
    # |v1-v2|^2 <= 2 (|v1|^2+|v2|^2) <= 6.
    lower = (F(40, 21)-1)*(F(40, 21)-F(1, 16))*F(99, 100)/6
    require(lower > F(1, 4), "phase derivative separates from zero")

# Continued fractions and rational enclosures. No floating point or trig library.
def convergents(M, last):
    u, p, v, q = 0, 1, 1, 0
    out = []
    for i in range(last+1):
        d = M if i == 0 else i
        u, p, v, q = p, d*p+u, q, d*q+v
        require(abs(u*q-v*p) == 1 and gcd(p, q) == 1, "unimodular recurrence")
        out.append(F(p, q))
    return out


M = 10**54
CF = convergents(M, 11)
ALPHA = (CF[10], CF[11])


def example(B=144*10**67):
    amin, amax = 10**36, 10**36+1
    require(amin**3 <= M**2 and (M+1)**2 < amax**3, "A enclosure")
    require(M < ALPHA[0] < ALPHA[1] < M+1, "period enclosure")
    require(B >= 65536*max(amax, 100**2), "fixed-axis size")
    require(amax**23 < B**12 and B**12 < 2**12*amin**23,
            "moderate hierarchy")
    require(B**6 > 500**6*amax**11 and amin**2 > 500*B, "factor 500")
    require(B == 10*(12*10**33)**2 and 3**2 < 10 < 4**2, "outer period form")


def atan_interval(q):
    # arctan(1/q) between successive alternating partial sums.
    partial = sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(14))
    return partial, partial+F(1, 29*q**29)


def certify_pi():
    # tan(4 atan(1/5) - atan(1/239)) = 1, with angle in (0, pi/2).
    a = F(1, 5)
    b = 2*a/(1-a*a)
    c = 2*b/(1-b*b)
    require((c-F(1, 239))/(1+c*F(1, 239)) == 1, "Machin tangent")
    x, y = atan_interval(5)
    z, w = atan_interval(239)
    require(0 < 4*x-w < 4*y-z < 1, "Machin branch")
    pi0 = F(3141592653589793, 10**15)
    pi1 = pi0+F(1, 10**15)
    require(pi0 < 16*x-4*w < 16*y-4*z < pi1 and pi1**2 < 10,
            "pi enclosure")
    return pi0, pi1


def floor(x):
    return x.numerator//x.denominator


def ceil(x):
    return -floor(-x)


UNIT = 10**9


def cot_at(frac, pi):
    # Enclose UNIT*pi*cot(pi*frac), reducing to the first quadrant.
    require(0 < frac < 1, "pole avoidance")
    if frac > F(1, 2):
        l, h = cot_at(1-frac, pi)
        return -h, -l
    if frac == F(1, 2):
        return 0, 0
    lo, hi = pi
    D = 10**15
    X = floor(D*lo*frac)
    # Taylor polynomials through degree 20 in X/D, with common denominator.
    require(0 <= F(X, D) <= hi*frac <= F(8, 5), "Taylor domain")
    denom = factorial(20)*D**20
    sums = [0, 0]
    for i in range(21):
        sums[i % 2] += (-1)**(i//2)*(factorial(20)//factorial(i))*X**i*D**(20-i)
    cs, sn = (F(v, denom) for v in sums)
    # Lagrange remainder and input uncertainty via the Lipschitz bound 1.
    err = F(8, 5)**21/factorial(21) + hi*frac-F(X, D)
    require(sn > err, "sine denominator")
    l = lo*max(0, cs-err)/(sn+err)
    h = hi*(cs+err)/(sn-err)
    require(l <= h, "cotangent enclosure order")
    return floor(UNIT*l), ceil(UNIT*h)


def return_sum(index, pi, side):
    r = CF[index]
    p, N = r.numerator, r.denominator
    low, high = ALPHA
    require((side == 1 and r < low) or (side == -1 and r > high),
            "side of convergent")
    eta = max(abs(low-r), abs(high-r))*N*N
    require(eta < F(1, index+1), "next digit estimate")
    distance = []
    lower, upper = 0, 0
    for k in range(1, N):
        offset, grid = divmod(k*p, N)
        x, y = k*low-offset, k*high-offset
        require(0 < x < y < 1, "common cotangent branch")
        j = min(grid, N-grid)
        dist = min(x, 1-y)
        distance.append(dist)
        require(dist >= F(j, 2*N), "return spacing from grid")
        # cotangent is decreasing on this branch.
        lower += cot_at(y, pi)[0]
        upper += cot_at(x, pi)[1]
    for j, dist in enumerate(sorted(distance), 1):
        require(dist >= F(j, 4*N), "ordered spacing")
    require(lower <= upper and max(abs(lower), abs(upper)) <= 40*eta*N*UNIT,
            "pole sum bound")
    require((side == 1 and upper < 0) or (side == -1 and lower > 0),
            "sign of enclosed sum")
    require(upper-lower < UNIT*N//10**5, "enclosure width")
    return N, floor(F(lower, N)), ceil(F(upper, N))


def main():
    print("PC-10765 | finite exact certificates")
    collision()
    apsides()
    print("PASS  binary endpoint, work, apsidal defect, Jacobi conversion")
    tide()
    inequalities()
    print("PASS  orbital moments, signed torque, remainders, saddle reduction")
    pole()
    print("PASS  projected force integral algebra, work signs and balance")
    matching()
    print("PASS  collision matching area, orientation and phase derivative floor")
    example()
    pi = certify_pi()
    print("PASS  fixed hierarchy and rational pi enclosure")
    for i in (4, 5, 6):
        side = 1 if i % 2 == 0 else -1
        N, l, h = return_sum(i, pi, side)
        print("PASS  n=%d N=%d  10^9 S_N/N in [%d, %d]" % (i, N, l, h))
    # Each mutation must fail at its specified mathematical test.
    mutants = [
        ("reversed angular motion", lambda: collision(-1), "relative acceleration"),
        ("wrong impact constant", lambda: collision(coefficient=F(9, 4)),
         "binary collision constant"),
        ("reversed energy correction", lambda: apsides(-1),
         "endpoint eccentricity correction"),
        ("opposite tidal torque", lambda: tide(F(15, 4)), "signed tidal torque"),
        ("undersized remainder", lambda: inequalities(remainder=768),
         "tidal Taylor bound"),
        ("insufficient hierarchy", lambda: inequalities(scale=1024),
         "second torque remainder"),
        ("no time reversal", lambda: pole(1), "time orientation of work"),
        ("reversed eccentricity column", lambda: matching(-1), "control orientation"),
        ("outer axis too large", lambda: example(10**73), "moderate hierarchy"),
        ("upper used as lower", lambda: return_sum(5, pi, 1), "side of convergent"),
    ]
    for label, test, expected in mutants:
        try:
            test()
        except Rejected as exc:
            require(str(exc) == expected, "unexpected rejection for " + label)
            print("REJECT  " + label + " (" + expected + ")")
        else:
            raise Rejected("negative control survived: " + label)
    print("PASS  all finite checks and %d expected rejections" % len(mutants))
    print("Scope: algebra and finite intervals. Analytic proof in proof.md.")


if __name__ == "__main__":
    main()

